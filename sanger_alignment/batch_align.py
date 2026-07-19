#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_align.py — 批量 Sanger 测序比对工具

功能：
  1. 读取当前目录下的 standard.fasta 作为参考序列 (Reference)。
  2. 自动扫描当前目录所有其他 *.fasta / *.fa 作为待比对样本 (Samples)，排除参考文件。
  3. 使用【局部比对 (Smith-Waterman)】自动忽略两端低质量毛刺，只对齐中间高质量片段。
  4. 自动判断样本是正向 (Forward) 还是反向互补 (Reverse Complement)，反向的自动转换后再比对。
  5. 比对后对两端做【质量修剪 (Mott 算法)】，切除 Sanger 3' 端低质量拖尾，
     只保留高质量核心区，避免拖尾里的假错配/假 indel 淹没真实突变位点。
  6. 终端打印汇总表格，生成 alignment_summary.csv；并为每个样本生成：
     - *_details.txt   详细比对文本（经典生信对齐格式，逐条列出错配/缺失位点）；
     - *_aligned.fasta 对齐后的双序列 FASTA（参考区 + 样本，缺口用 '-'），
       可直接导入 SnapGene / Jalview / MEGA 等比对查看器；
     - *_report.html   带颜色高亮（错配标红、插入/缺失标色）且完美等宽对齐的
       网页报告，方便人眼逐碱基核对。

依赖：
  pip install biopython
"""

import os        # 路径拼接、文件判断
import sys        # 标准输出编码设置、异常退出
import csv        # 写出汇总 CSV
import glob       # 通配符扫描目录下的 .fasta / .fa 文件
import fnmatch    # 用 glob 通配模式（大小写不敏感）排除指定样本文件
import html       # 转义文件名等文本，防止破坏 HTML 结构
import json       # 读取 Gateway 模拟器生成的 feature_map.json
import argparse   # 解析命令行参数

# 让 Windows 终端也能正常显示中文（避免 GBK 控制台乱码）。
# 老版本 Python 没有 stdout.reconfigure()，捕获异常后直接跳过即可。
try:
    sys.stdout.reconfigure(encoding="utf-8")
except (AttributeError, ValueError):
    pass

# ----------------------------------------------------------------------
# 依赖检查
# 整个脚本的比对功能依赖 Biopython。若未安装，给出友好的中文提示并退出，
# 而不是在后续代码里抛出难懂的 ImportError。
# ----------------------------------------------------------------------
try:
    from Bio import Align      # PairwiseAligner：成对序列比对器
    from Bio.Seq import Seq    # Seq：序列对象，提供 reverse_complement() 等方法
except ImportError:
    sys.exit(
        "\n[Missing dependency] This script requires Biopython. Please install it first:\n\n"
        "    pip install biopython\n\n"
        "(For faster download in mainland China: pip install biopython -i https://pypi.tuna.tsinghua.edu.cn/simple)\n"
    )


# ----------------------------------------------------------------------
# 序列读取与清洗
# ----------------------------------------------------------------------
# 合法碱基集合：除常规 ACGT 外，还包含 N（未知）和 IUPAC 简并碱基
# （R/Y/S/W/K/M/B/D/H/V 代表"可能是某几种碱基之一"，U 为 RNA 尿嘧啶）。
# Sanger 测序结果常含这些字符，需一并保留。
VALID_BASES = set("ACGTNRYSWKMBDHVU")


def read_sequence(path):
    """读取一个 txt 文件并返回纯净的大写 DNA 序列字符串。

    - 自动跳过 FASTA 头行 (以 '>' 开头)。
    - 去除空白、换行、数字等非碱基字符。
    """
    # errors="ignore"：遇到无法解码的字节直接忽略，避免因个别乱码字符崩溃
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        lines = fh.readlines()
    seq_chars = []
    for line in lines:
        line = line.strip()               # 去掉行首尾的空白与换行
        if not line or line.startswith(">"):  # 跳过空行和 FASTA 头
            continue
        for ch in line.upper():           # 统一转大写后逐字符筛选
            if ch in VALID_BASES:         # 只保留合法碱基，过滤数字/标点/空格
                seq_chars.append(ch)
    return "".join(seq_chars)


# ----------------------------------------------------------------------
# Feature Map（区间碰撞检测）——与 gateway_lr_simulator.py 生成的 feature_map.json 对接
# ----------------------------------------------------------------------
def load_feature_map(path):
    """读取 gateway_lr_simulator.py 生成的 feature_map.json；失败/为空返回 None。"""
    if not path:
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            fmap = json.load(fh)
        if fmap.get("regions") or fmap.get("features"):
            return fmap
    except Exception as e:
        print(f"[warn] 无法读取 feature map（将忽略区间标注）：{e}")
    return None


def region_name_at(feature_map, pos):
    """返回 1-based 参考坐标 pos 落在的“大区间”名（启动子/中间插入/polyA/骨架）。

    只返回大片段名，用于按元件分组；找不到或 pos 为 None 时返回空串。
    """
    if not feature_map or pos is None:
        return ""
    for reg in feature_map.get("regions", []):
        if any(s["start"] <= pos <= s["end"] for s in reg.get("segments", [])):
            return reg["name"]
    return ""


def scar_at(feature_map, pos):
    """若 pos 恰好落在某个 attB 疤痕上，返回该疤痕名（如 'attB1'），否则空串。"""
    if not feature_map or pos is None:
        return ""
    for sc in feature_map.get("att_scars", []):
        if sc["start"] <= pos <= sc["end"]:
            return sc["name"]
    return ""


def region_overlaps(reg, cov_start, cov_end):
    """判断某个大区间 reg 是否与已测序覆盖区间 [cov_start, cov_end] 有交集。"""
    for s in reg.get("segments", []):
        if s["start"] <= cov_end and s["end"] >= cov_start:
            return True
    return False


# ----------------------------------------------------------------------
# 变异事件收集与合并
# 把逐列比对结果合并成“单一变异事件”：同一位置的连续插入拼成一个字符串、
# 连续坐标的缺失/错配合并成一个区间，避免产出零碎的一行一碱基列表。
# ----------------------------------------------------------------------
def format_mutation(ev):
    """把一个变异事件渲染成简洁的英文描述（不含区间标注）。"""
    t, s, e, n = ev["type"], ev["start"], ev["end"], ev["length"]
    span = f"{s}" if s == e else f"{s}-{e}"
    if t == "insertion":
        return f"Insertion before {s}: - -> {ev['sample']} ({n} bp)"
    if t == "deletion":
        return f"Deletion at {span}: {ev['ref']} -> - ({n} bp)"
    if n == 1:
        return f"Mismatch at {s}: {ev['ref']} -> {ev['sample']}"
    return f"Substitution at {span}: {ev['ref']} -> {ev['sample']} ({n} bp)"


def _finalize_event(ev, feature_map):
    """补全一个变异事件的长度、所属大区间、attB 疤痕与文字描述。"""
    ev["length"] = len(ev["sample"]) if ev["type"] == "insertion" else len(ev["ref"])
    ev["region"] = region_name_at(feature_map, ev["start"])
    ev["scar"] = scar_at(feature_map, ev["start"])
    ev["desc"] = format_mutation(ev)
    return ev


def collect_mutations(aligned_ref, aligned_sample, ref_start, sample_start, feature_map=None):
    """遍历一次比对结果，返回【已合并】的变异事件列表。

    合并规则（仅连续同类才合并，被匹配碱基打断即分段）：
      - 同一参考位置之前的连续插入 → 合并成一个 Insertion（碱基拼成字符串）
      - 连续参考坐标上的缺失       → 合并成一个 Deletion（区间 start-end）
      - 连续参考坐标上的错配       → 合并成一个 Substitution（区间 start-end）

    每个事件是 dict：type / start / end (1-based 参考坐标) / ref / sample /
    length / region（分组用大片段名）/ scar（attB 疤痕名）/ desc（文字描述）。
    ref_start / sample_start 为 0-based 起始坐标。
    """
    events = []
    ref_pos = ref_start      # 下一个待消费的参考碱基 (0-based)
    sam_pos = sample_start   # 下一个待消费的样本碱基 (0-based)
    cur = None               # 当前正在累积的同类事件

    def flush():
        nonlocal cur
        if cur is not None:
            events.append(_finalize_event(cur, feature_map))
            cur = None

    for a, b in zip(aligned_ref, aligned_sample):
        ref_1based = ref_pos + 1
        if a == "-":            # 参考为缺口 → 插入，发生在参考第 ref_1based 位之前
            if cur and cur["type"] == "insertion" and cur["start"] == ref_1based:
                cur["sample"] += b          # 同一锚点的连续插入 → 追加碱基
            else:
                flush()
                cur = {"type": "insertion", "start": ref_1based, "end": ref_1based,
                       "ref": "-", "sample": b}
            sam_pos += 1
        elif b == "-":          # 样本为缺口 → 缺失，位于参考第 ref_1based 位
            if cur and cur["type"] == "deletion" and cur["end"] == ref_1based - 1:
                cur["ref"] += a             # 紧邻上一缺失坐标 → 延伸区间
                cur["end"] = ref_1based
            else:
                flush()
                cur = {"type": "deletion", "start": ref_1based, "end": ref_1based,
                       "ref": a, "sample": "-"}
            ref_pos += 1
        elif a == b:            # 匹配 → 打断任何正在累积的事件
            flush()
            ref_pos += 1
            sam_pos += 1
        else:                   # 错配，位于参考第 ref_1based 位
            if cur and cur["type"] == "mismatch" and cur["end"] == ref_1based - 1:
                cur["ref"] += a
                cur["sample"] += b
                cur["end"] = ref_1based
            else:
                flush()
                cur = {"type": "mismatch", "start": ref_1based, "end": ref_1based,
                       "ref": a, "sample": b}
            ref_pos += 1
            sam_pos += 1
    flush()
    return events


def _region_tag(ev):
    """由事件的 region + scar 拼出方括号里的区间标注文字；都没有返回空串。"""
    reg, scar = ev["region"], ev["scar"]
    if reg and scar:
        return f"{reg} / att scar {scar}"
    if scar:
        return f"att scar {scar}"
    return reg


def annotate_desc(ev):
    """事件描述 + 区间标注（用于无分组的扁平列表，如文本详情文件）。"""
    tag = _region_tag(ev)
    return f"{ev['desc']}  [{tag}]" if tag else ev["desc"]


def desc_with_scar(ev):
    """事件描述 + 仅 attB 疤痕标注（HTML 卡片里区间名已是卡片标题，故省略）。"""
    return f"{ev['desc']}  [att scar {ev['scar']}]" if ev["scar"] else ev["desc"]


def soft_trim(seq, n):
    """从两端各软切 n 个碱基（用于去掉最外层毛刺）；序列太短则不切。

    局部比对本身已能忽略两端低质量区，这里额外切除是"双保险"。
    """
    # 安全阈值：若切完后剩不到 20 bp（len <= 2n+20），说明序列太短，直接原样返回
    if n <= 0 or len(seq) <= 2 * n + 20:
        return seq
    return seq[n:-n]  # 掐头去尾，各去掉 n 个碱基


# ----------------------------------------------------------------------
# 比对
# ----------------------------------------------------------------------
def build_aligner():
    """构建局部比对器：局部比对天然忽略两端不匹配区域。"""
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5
    return aligner


def analyze_pair(aligned_ref, aligned_sample):
    """对两条已对齐（等长、含 '-'）的序列统计 匹配 / 错配 / 缺失(gap) 数量。"""
    matches = mismatches = gaps = 0
    # 逐列（逐个碱基位置）比较两条已对齐序列
    for a, b in zip(aligned_ref, aligned_sample):
        if a == "-" or b == "-":   # 任一方是缺口 → 计为 gap
            gaps += 1
        elif a == b:               # 碱基相同 → 匹配
            matches += 1
        else:                      # 碱基不同 → 错配
            mismatches += 1
    aligned_len = len(aligned_ref)
    # 匹配率 = 匹配数 / 对齐长度；对齐长度为 0 时防止除零
    match_rate = (matches / aligned_len * 100.0) if aligned_len else 0.0
    return {
        "aligned_len": aligned_len,
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "match_rate": match_rate,
    }


def trim_alignment_quality(aligned_ref, aligned_sample, ref_start, sample_start, penalty):
    """修剪比对两端持续低质量的区域（典型如 Sanger 测序 3' 端拖尾）。

    采用经典的 Mott 修剪思想 + 最大子段和(Kadane)算法：

    1. 给每个比对列打分：匹配 +1，错配/缺口 -penalty。
    2. 找出得分总和最高的一段【连续区间】作为"高质量核心"。
       - 持续低质量区（错误率高）累计得分为负，会被自动排除在核心区之外；
       - 核心区内偶发的单个真实突变（错误率低）不影响其为正得分，得以保留。

    penalty 决定"能容忍的错误率上限"约为 1/(1+penalty)：
      penalty=3 → 错误率持续超过约 25% 的区域会被切掉。

    返回修剪后的 (aligned_ref, aligned_sample, new_ref_start, new_sample_start)；
    坐标按被切掉的前缀里消费的真实碱基数做相应平移。
    找不到正得分区间（整体都很差）时，原样返回不修剪。
    """
    n = len(aligned_ref)
    if n == 0 or penalty <= 0:
        return aligned_ref, aligned_sample, ref_start, sample_start

    # 步骤 1：逐列打分
    scores = []
    for a, b in zip(aligned_ref, aligned_sample):
        if a == "-" or b == "-" or a != b:
            scores.append(-penalty)   # 错配或缺口 → 扣分
        else:
            scores.append(1.0)        # 匹配 → 加分

    # 步骤 2：Kadane 最大子段和，记录最佳区间 [best_i, best_j)
    best_sum = float("-inf")
    best_i = best_j = 0
    cur_sum = 0.0
    cur_start = 0
    for k, s in enumerate(scores):
        if cur_sum <= 0:      # 之前的累积拖累了得分，从当前列重新起头
            cur_start = k
            cur_sum = s
        else:
            cur_sum += s
        if cur_sum > best_sum:   # 刷新历史最佳区间
            best_sum = cur_sum
            best_i = cur_start
            best_j = k + 1

    if best_sum <= 0:  # 整条比对都是低质量，不做修剪，交给使用者判断
        return aligned_ref, aligned_sample, ref_start, sample_start

    # 步骤 3：修正起始坐标——统计被切掉的前缀 [0, best_i) 里各消费了多少真实碱基
    ref_offset = sum(1 for c in aligned_ref[:best_i] if c != "-")
    sam_offset = sum(1 for c in aligned_sample[:best_i] if c != "-")

    return (
        aligned_ref[best_i:best_j],
        aligned_sample[best_i:best_j],
        ref_start + ref_offset,
        sample_start + sam_offset,
    )


def align_sample(aligner, ref, sample, quality_penalty=3.0):
    """比对样本：正链和反向互补链各试一次，取高分方向。返回统计结果。

    quality_penalty > 0 时，会在比对后对两端做质量修剪（切除低质量拖尾）；
    设为 0 则关闭修剪，保留完整比对。
    """
    if not sample:
        return None

    sample_seq = Seq(sample)
    rc_seq = sample_seq.reverse_complement()

    # 正向与反向互补分别打分，取高分方向（自动判断测序链方向）
    score_fwd = aligner.score(ref, str(sample_seq))
    score_rev = aligner.score(ref, str(rc_seq))

    if score_rev > score_fwd:
        orientation = "Reverse"
        used = str(rc_seq)
    else:
        orientation = "Forward"
        used = str(sample_seq)

    best = aligner.align(ref, used)[0]
    aligned_ref = str(best[0])
    aligned_sample = str(best[1])
    # coordinates 为 0-based 起始/终止坐标；[行][列] -> 行0=参考, 行1=样本
    ref_start = int(best.coordinates[0][0])
    sample_start = int(best.coordinates[1][0])

    # 关键改进：切除两端持续低质量区（如 Sanger 3' 端拖尾），
    # 避免拖尾里的大量假错配/假 indel 淹没真实突变位点
    aligned_ref, aligned_sample, ref_start, sample_start = trim_alignment_quality(
        aligned_ref, aligned_sample, ref_start, sample_start, quality_penalty)

    # 基于（修剪后的）对齐结果统计
    stats = analyze_pair(aligned_ref, aligned_sample)
    stats["orientation"] = orientation
    # 保存对齐明细，供生成详细比对文本文件使用
    stats["aligned_ref"] = aligned_ref
    stats["aligned_sample"] = aligned_sample
    stats["ref_start"] = ref_start
    stats["sample_start"] = sample_start
    return stats


# ----------------------------------------------------------------------
# 表格打印
# ----------------------------------------------------------------------
def print_table(rows):
    """在终端打印对齐的汇总表格。"""
    headers = ["File", "Orient", "Aligned", "Match%", "Mismatch", "Gap"]
    table = [headers]
    for r in rows:
        if r.get("error"):
            table.append([r["file"], "-", "-", "-", "ERROR", r["error"]])
            continue
        mism = f"Yes ({r['mismatches']})" if r["mismatches"] > 0 else "No"
        gap = f"Yes ({r['gaps']})" if r["gaps"] > 0 else "No"
        table.append([
            r["file"],
            r["orientation"],
            str(r["aligned_len"]),
            f"{r['match_rate']:.2f}",
            mism,
            gap,
        ])

    widths = [max(len(str(row[i])) for row in table) for i in range(len(headers))]
    sep = "+" + "+".join("-" * (w + 2) for w in widths) + "+"

    def fmt(row):
        return "| " + " | ".join(str(c).ljust(widths[i]) for i, c in enumerate(row)) + " |"

    print("\n" + sep)
    print(fmt(table[0]))
    print(sep)
    for row in table[1:]:
        print(fmt(row))
    print(sep)


# ----------------------------------------------------------------------
# CSV 输出
# ----------------------------------------------------------------------
def write_csv(rows, out_path):
    fieldnames = [
        "File", "Orientation", "Aligned_Length", "Match_Rate(%)",
        "Matches", "Mismatches", "Gaps", "Has_Mismatch", "Has_Gap", "Note",
    ]
    # 用 utf-8-sig 让中文/Excel 打开不乱码
    with open(out_path, "w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            if r.get("error"):
                writer.writerow({
                    "File": r["file"], "Orientation": "", "Aligned_Length": "",
                    "Match_Rate(%)": "", "Matches": "", "Mismatches": "",
                    "Gaps": "", "Has_Mismatch": "", "Has_Gap": "", "Note": r["error"],
                })
                continue
            writer.writerow({
                "File": r["file"],
                "Orientation": r["orientation"],
                "Aligned_Length": r["aligned_len"],
                "Match_Rate(%)": f"{r['match_rate']:.2f}",
                "Matches": r["matches"],
                "Mismatches": r["mismatches"],
                "Gaps": r["gaps"],
                "Has_Mismatch": "Yes" if r["mismatches"] > 0 else "No",
                "Has_Gap": "Yes" if r["gaps"] > 0 else "No",
                "Note": "",
            })


# ----------------------------------------------------------------------
# 每个样本的详细比对文本 (经典生信对齐格式)
# ----------------------------------------------------------------------
def render_text_blocks(aligned_ref, aligned_sample, ref_start, sample_start, width=60):
    """把一段比对渲染成经典生信对齐文本块（仅序列可视化，不含逐列注释）。

    ref_start / sample_start 为 0-based 起始坐标。返回文本字符串。
    突变的【合并】列表由 collect_mutations() 单独产出，这里只负责画对齐图。

    输出示例::

        Standard: 101 ATCGAAATCG 110
                      ||||.|||||
        Sample:   101 ATCGGAATCG 110
    """
    # 预估最大坐标，用于对齐位置数字的宽度
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    sam_bases = sum(1 for c in aligned_sample if c != "-")
    max_coord = max(ref_start + ref_bases, sample_start + sam_bases, 1)
    pos_w = len(str(max_coord))

    label_w = len("Standard:")
    lbl_std = "Standard:".ljust(label_w)
    lbl_sam = "Sample:".ljust(label_w)
    seq_indent = label_w + 1 + pos_w + 1  # 标签 + 空格 + 位置数字 + 空格

    ref_pos = ref_start      # 下一个待消费的参考碱基 (0-based)
    sam_pos = sample_start   # 下一个待消费的样本碱基 (0-based)
    blocks = []

    for i in range(0, len(aligned_ref), width):
        ref_chunk = aligned_ref[i:i + width]
        sam_chunk = aligned_sample[i:i + width]

        ref_block_start = ref_pos + 1  # 1-based
        sam_block_start = sam_pos + 1

        symbols = []
        for a, b in zip(ref_chunk, sam_chunk):
            if a == "-":
                symbols.append(" "); sam_pos += 1
            elif b == "-":
                symbols.append(" "); ref_pos += 1
            elif a == b:
                symbols.append("|"); ref_pos += 1; sam_pos += 1
            else:
                symbols.append("."); ref_pos += 1; sam_pos += 1

        std_line = (f"{lbl_std} {ref_block_start:>{pos_w}} {ref_chunk} "
                    f"{ref_pos:>{pos_w}}")
        mid_line = " " * seq_indent + "".join(symbols)
        sam_line = (f"{lbl_sam} {sam_block_start:>{pos_w}} {sam_chunk} "
                    f"{sam_pos:>{pos_w}}")
        blocks.append("\n".join([std_line, mid_line, sam_line]))

    return "\n\n".join(blocks)


def derive_output_name(sample_fname, suffix, ext):
    """由样本文件名推导输出文件名: <stem><suffix><ext> (去掉常见的 _contig 后缀)。

    例: ("sox10_..._contig.fasta", "_aligned", ".fasta") -> "sox10_..._aligned.fasta"
    """
    stem = os.path.splitext(sample_fname)[0]
    if stem.lower().endswith("_contig"):
        stem = stem[: -len("_contig")]
    return f"{stem}{suffix}{ext}"


def write_details(stats, sample_fname, ref_name, out_dir, width=60, feature_map=None):
    """为单个样本写出详细比对文本文件，返回生成的文件路径。"""
    events = collect_mutations(
        stats["aligned_ref"], stats["aligned_sample"],
        stats["ref_start"], stats["sample_start"], feature_map=feature_map,
    )
    report = render_text_blocks(
        stats["aligned_ref"], stats["aligned_sample"],
        stats["ref_start"], stats["sample_start"], width=width,
    )

    out_path = os.path.join(out_dir, derive_output_name(sample_fname, "_details", ".txt"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("=" * 70 + "\n")
        fh.write(f"Sample    : {sample_fname}\n")
        fh.write(f"Reference : {ref_name}\n")
        fh.write(f"Orientation : {stats['orientation']}"
                 f"  (Reverse means the sample was reverse-complemented before alignment)\n")
        fh.write(f"Aligned length : {stats['aligned_len']} bp\n")
        fh.write(f"Match rate : {stats['match_rate']:.2f}%   "
                 f"Matches: {stats['matches']}  "
                 f"Mismatches: {stats['mismatches']}  "
                 f"Gaps: {stats['gaps']}\n")
        fh.write("=" * 70 + "\n\n")

        if events:
            # 已按“单一变异事件”合并：连续插入/缺失/错配各合成一行
            fh.write(f"Mutations ({len(events)} event(s), merged):\n")
            for e in events:
                fh.write(f"  - {annotate_desc(e)}\n")
            fh.write("\n")
        else:
            fh.write("Perfect match: no mismatches or gaps found within the aligned region.\n\n")

        fh.write("-" * 70 + "\n")
        fh.write("Alignment detail (Standard = reference, Sample = sample; "
                 "'|' match, '.' mismatch, ' ' gap):\n")
        fh.write("-" * 70 + "\n\n")
        fh.write(report)
        fh.write("\n")

    return out_path


# ----------------------------------------------------------------------
# 每个样本的对齐 FASTA 输出 (成对比对 FASTA)
# ----------------------------------------------------------------------
def write_aligned_fasta(stats, sample_fname, ref_name, out_dir, width=60):
    """为单个样本写出对齐后的双序列 FASTA 文件，返回生成的文件路径。

    两条记录等长（含缺口 '-'）：参考区 + 样本；即标准的成对比对 FASTA，
    可直接导入 SnapGene / Jalview / MEGA 等查看器。
    """
    aligned_ref = stats["aligned_ref"]
    aligned_sample = stats["aligned_sample"]

    # 由 0-based 起点 + 非缺口碱基数换算 1-based 起止坐标
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    sam_bases = sum(1 for c in aligned_sample if c != "-")
    ref_s, ref_e = stats["ref_start"] + 1, stats["ref_start"] + ref_bases
    sam_s, sam_e = stats["sample_start"] + 1, stats["sample_start"] + sam_bases

    ref_stem = os.path.splitext(ref_name)[0]
    sam_stem = os.path.splitext(sample_fname)[0]

    def wrap(seq):
        """按 width 折行，符合 FASTA 惯例。"""
        return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))

    out_path = os.path.join(out_dir, derive_output_name(sample_fname, "_aligned", ".fasta"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f">{ref_stem} | reference | aligned {ref_s}-{ref_e}\n")
        fh.write(wrap(aligned_ref) + "\n")
        fh.write(f">{sam_stem} | {stats['orientation']} | aligned {sam_s}-{sam_e}"
                 f" | match {stats['match_rate']:.2f}%\n")
        fh.write(wrap(aligned_sample) + "\n")

    return out_path


# ----------------------------------------------------------------------
# 每个样本的 HTML 网页报告 (颜色高亮 + 等宽对齐, 方便人眼核对)
# ----------------------------------------------------------------------
# 页面样式：等宽字体保证碱基完美对齐；错配标红、插入标蓝、缺失标橙。
HTML_STYLE = """
  body { background:#1e1e1e; color:#d4d4d4; font-family:"Segoe UI",Arial,sans-serif;
         margin:0; padding:24px; }
  h1 { font-size:20px; margin:0 0 12px; }
  .meta { line-height:1.7; margin-bottom:16px; }
  .meta b { color:#9cdcfe; }
  .legend span { display:inline-block; padding:2px 8px; margin-right:8px; border-radius:4px;
                 font-family:monospace; }
  .box { background:#252526; border:1px solid #3c3c3c; border-radius:6px;
         padding:12px 16px; margin-bottom:16px; }
  .diffs { max-height:240px; overflow:auto; }
  .diffs ul { margin:6px 0 0; padding-left:20px; }
  pre { font-family:"Consolas","Courier New",monospace; font-size:14px; line-height:1.5;
        white-space:pre; overflow-x:auto; margin:0;
        -webkit-font-feature-settings:"liga" 0; font-variant-ligatures:none; }
  /* Highlight colors for the three difference types: mismatch red, insertion teal, deletion orange */
  .mm  { color:#f14c4c; background:#5a1d1d; font-weight:bold; }
  .ins { color:#4ec9b0; background:#123d38; font-weight:bold; }
  .del { color:#e0a44c; background:#4a3410; font-weight:bold; }
  /* Mutation cards grouped by element */
  .cards { margin-bottom:16px; }
  .card { border:1px solid #3c3c3c; border-radius:6px; margin-bottom:10px;
          background:#252526; overflow:hidden; }
  .card > summary { list-style:none; cursor:pointer; padding:10px 14px;
          display:flex; align-items:center; justify-content:space-between;
          font-weight:600; user-select:none; }
  .card > summary::-webkit-details-marker { display:none; }
  .card.ok    { border-left:4px solid #4ec9b0; }
  .card.bad   { border-left:4px solid #f14c4c; }
  .card-title { color:#9cdcfe; }
  .badge { font-family:monospace; font-size:12px; padding:2px 10px; border-radius:12px;
           margin-left:12px; white-space:nowrap; }
  .badge.ok  { color:#0d1f1c; background:#4ec9b0; }
  .badge.bad { color:#2a0d0d; background:#f1a4a4; }
  .mut-list { margin:0; padding:4px 0 12px; list-style:none; }
  .mut-list li { font-family:"Consolas","Courier New",monospace; font-size:13px;
                 padding:4px 14px 4px 30px; border-top:1px solid #333;
                 position:relative; }
  .mut-list li::before { position:absolute; left:12px; }
  .mut-list li.mm::before  { content:"\\25CF"; color:#f14c4c; }
  .mut-list li.ins::before { content:"\\25B2"; color:#4ec9b0; }
  .mut-list li.del::before { content:"\\25BC"; color:#e0a44c; }
  .box.perfect { color:#4ec9b0; }
"""


def render_html_blocks(aligned_ref, aligned_sample, ref_start, sample_start, width=60):
    """把比对渲染成带颜色高亮的 HTML 区块序列（仅序列可视化，返回 blocks_html）。

    每个碱基外面包一层 <span> 以着色：错配 .mm(红)、插入 .ins(蓝)、缺失 .del(橙)。
    碱基与坐标数字都是安全字符，放进 <pre> 即可保证等宽对齐。
    突变的【合并分组】列表由 collect_mutations() 单独产出。
    """
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    sam_bases = sum(1 for c in aligned_sample if c != "-")
    max_coord = max(ref_start + ref_bases, sample_start + sam_bases, 1)
    pos_w = len(str(max_coord))

    label_w = len("Standard:")
    lbl_std = "Standard:".ljust(label_w)
    lbl_sam = "Sample:".ljust(label_w)
    seq_indent = label_w + 1 + pos_w + 1

    ref_pos = ref_start      # 下一个待消费的参考碱基 (0-based)
    sam_pos = sample_start   # 下一个待消费的样本碱基 (0-based)
    blocks = []

    for i in range(0, len(aligned_ref), width):
        ref_chunk = aligned_ref[i:i + width]
        sam_chunk = aligned_sample[i:i + width]

        ref_block_start = ref_pos + 1  # 1-based
        sam_block_start = sam_pos + 1

        ref_html, sam_html, mid_html = [], [], []
        for a, b in zip(ref_chunk, sam_chunk):
            if a == "-":            # 参考为缺口 → 插入 (样本多碱基)
                ref_html.append('<span class="ins">-</span>')
                sam_html.append(f'<span class="ins">{b}</span>')
                mid_html.append(" ")
                sam_pos += 1
            elif b == "-":          # 样本为缺口 → 缺失/删除
                ref_html.append(f'<span class="del">{a}</span>')
                sam_html.append('<span class="del">-</span>')
                mid_html.append(" ")
                ref_pos += 1
            elif a == b:            # 匹配
                ref_html.append(a)
                sam_html.append(b)
                mid_html.append("|")
                ref_pos += 1; sam_pos += 1
            else:                   # 错配
                ref_html.append(f'<span class="mm">{a}</span>')
                sam_html.append(f'<span class="mm">{b}</span>')
                mid_html.append('<span class="mm">.</span>')
                ref_pos += 1; sam_pos += 1

        std_line = (f"{lbl_std} {ref_block_start:>{pos_w}} {''.join(ref_html)} "
                    f"{ref_pos:>{pos_w}}")
        mid_line = " " * seq_indent + "".join(mid_html)
        sam_line = (f"{lbl_sam} {sam_block_start:>{pos_w}} {''.join(sam_html)} "
                    f"{sam_pos:>{pos_w}}")
        blocks.append("\n".join([std_line, mid_line, sam_line]))

    return "\n\n".join(blocks)


# ----------------------------------------------------------------------
# HTML 突变分组卡片（按 feature_map 元件折叠展示）
# ----------------------------------------------------------------------
TYPE_CLASS = {"mismatch": "mm", "insertion": "ins", "deletion": "del"}


def _mut_summary(events):
    """把一组事件汇总成英文计数短语，如 '2 substitutions, 1 insertion'。"""
    n_mm = sum(1 for e in events if e["type"] == "mismatch")
    n_ins = sum(1 for e in events if e["type"] == "insertion")
    n_del = sum(1 for e in events if e["type"] == "deletion")
    parts = []
    if n_mm:
        parts.append(f"{n_mm} substitution" + ("s" if n_mm > 1 else ""))
    if n_ins:
        parts.append(f"{n_ins} insertion" + ("s" if n_ins > 1 else ""))
    if n_del:
        parts.append(f"{n_del} deletion" + ("s" if n_del > 1 else ""))
    return ", ".join(parts)


def _render_card(name, events):
    """渲染单个元件卡片：无突变→绿色“完美匹配”徽标；有突变→红色徽标 + 事件列表。"""
    esc = html.escape
    if not events:
        return (
            '<details class="card ok">'
            f'<summary><span class="card-title">{esc(name)}</span>'
            '<span class="badge ok">&#10004; No mutations / Perfect match</span></summary>'
            '</details>'
        )
    items = "\n".join(
        f'<li class="{TYPE_CLASS[e["type"]]}">{esc(desc_with_scar(e))}</li>'
        for e in events
    )
    return (
        '<details class="card bad" open>'
        f'<summary><span class="card-title">{esc(name)}</span>'
        f'<span class="badge bad">{esc(_mut_summary(events))}</span></summary>'
        f'<ul class="mut-list">{items}</ul>'
        '</details>'
    )


def build_grouped_diff_html(events, feature_map, cov_start, cov_end):
    """按 feature_map 元件把合并后的变异事件分组成卡片；无 feature_map 时退化为扁平列表。

    cov_start / cov_end 为样本实际覆盖的 1-based 参考区间：只展示与之有交集的元件，
    未测到的元件不显示（避免把“没测到”误标成“完美匹配”）。
    """
    esc = html.escape

    # 没有 feature_map：退化为一个合并后的扁平列表
    if not feature_map:
        if not events:
            return ('<div class="box perfect">&#10004; Perfect match: no mismatches '
                    'or gaps found within the aligned region.</div>')
        items = "\n".join(
            f'<li class="{TYPE_CLASS[e["type"]]}">{esc(annotate_desc(e))}</li>'
            for e in events
        )
        return (f'<div class="box"><b>Mutations ({len(events)} event(s), merged)</b>'
                f'<ul class="mut-list">{items}</ul></div>')

    # 按大区间名分组
    groups = {}
    for e in events:
        key = e["region"] or "Unassigned / outside annotated fragments"
        groups.setdefault(key, []).append(e)

    cards = []
    for reg in feature_map.get("regions", []):
        name = reg["name"]
        if not region_overlaps(reg, cov_start, cov_end):
            continue  # 该元件没被这条 read 覆盖到，跳过
        cards.append(_render_card(name, groups.get(name, [])))

    # 落在任何注释区间之外的变异（如骨架未标注处）单独归一组
    extra = groups.get("Unassigned / outside annotated fragments")
    if extra:
        cards.append(_render_card("Unassigned / outside annotated fragments", extra))

    return f'<div class="cards">{"".join(cards)}</div>'


def write_html(stats, sample_fname, ref_name, out_dir, width=60, feature_map=None):
    """为单个样本写出带颜色高亮的 HTML 网页报告，返回生成的文件路径。"""
    aligned_ref = stats["aligned_ref"]
    aligned_sample = stats["aligned_sample"]

    # 合并后的变异事件（供分组卡片使用）
    events = collect_mutations(
        aligned_ref, aligned_sample,
        stats["ref_start"], stats["sample_start"], feature_map=feature_map,
    )
    # 带高亮的序列对齐图
    blocks_html = render_html_blocks(
        aligned_ref, aligned_sample,
        stats["ref_start"], stats["sample_start"], width=width,
    )
    esc = html.escape

    # 样本实际覆盖的 1-based 参考区间（用于只展示测到的元件）
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    cov_start = stats["ref_start"] + 1
    cov_end = stats["ref_start"] + ref_bases

    diff_section = build_grouped_diff_html(events, feature_map, cov_start, cov_end)

    out_path = os.path.join(out_dir, derive_output_name(sample_fname, "_report", ".html"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{esc(sample_fname)} alignment report</title>
<style>{HTML_STYLE}</style>
</head>
<body>
<h1>Sanger alignment report — {esc(sample_fname)}</h1>
<div class="box meta">
  <b>Sample</b>: {esc(sample_fname)}<br>
  <b>Reference</b>: {esc(ref_name)}<br>
  <b>Orientation</b>: {esc(stats['orientation'])}
    (Reverse means the sample was reverse-complemented before alignment)<br>
  <b>Aligned length</b>: {stats['aligned_len']} bp<br>
  <b>Match rate</b>: {stats['match_rate']:.2f}%
    Matches: {stats['matches']}&nbsp;&nbsp;Mismatches: {stats['mismatches']}&nbsp;&nbsp;Gaps: {stats['gaps']}
</div>
<div class="box legend">
  <span class="mm">Mismatch</span>
  <span class="ins">Insertion</span>
  <span class="del">Deletion</span>
  <span>| Match</span>
</div>
<h2 style="font-size:16px;margin:18px 0 10px;">Mutations by element</h2>
{diff_section}
<h2 style="font-size:16px;margin:18px 0 10px;">Alignment detail</h2>
<div class="box"><pre>{blocks_html}</pre></div>
</body>
</html>
""")

    return out_path


# ----------------------------------------------------------------------
# 主流程
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Batch Sanger sequencing alignment tool")
    parser.add_argument("-d", "--dir", default=".", help="Working directory (default: current directory)")
    parser.add_argument("-r", "--ref", default="standard.fasta", help="Reference sequence file name")
    parser.add_argument("-t", "--trim", type=int, default=20,
                        help="Extra bases to soft-trim from each end (local alignment already "
                             "ignores end noise; this is a safety margin, default 20)")
    parser.add_argument("-o", "--output", default="alignment_summary.csv", help="Output CSV file name")
    parser.add_argument("--no-details", action="store_true",
                        help="Do not generate a detailed alignment text file per sample (*_details.txt)")
    parser.add_argument("--no-fasta", action="store_true",
                        help="Do not generate an aligned FASTA file per sample (*_aligned.fasta)")
    parser.add_argument("--no-html", action="store_true",
                        help="Do not generate an HTML report per sample (*_report.html)")
    parser.add_argument("--width", type=int, default=60,
                        help="Number of bases shown per line in the detail file (default 60)")
    parser.add_argument("--exclude", nargs="*", default=["Final_Ref.fasta", "Final_Ref.fa"],
                        help="Filename glob patterns (case-insensitive) to skip when scanning "
                             "for samples. Defaults to the gateway_lr_simulator.py assembly output "
                             "(Final_Ref.fasta / Final_Ref.fa), which is itself a reference and "
                             "must not be re-aligned as a sample. Pass your own patterns to override, "
                             "or '--exclude' with no value to clear the default. "
                             "(*_aligned.fasta and the reference file are always excluded.)")
    parser.add_argument("--feature-map", default=None,
                        help="Path to feature_map.json (from gateway_lr_simulator.py). When given, "
                             "each mismatch/indel is annotated with the plasmid fragment it falls in "
                             "(promoter / middle insert / polyA / backbone / attB scar).")
    parser.add_argument("-q", "--quality-penalty", type=float, default=3.0,
                        help="Mismatch/gap penalty for quality trimming: higher values trim "
                             "low-quality tails more aggressively; trims regions whose error "
                             "rate stays above about 1/(1+q) (default 3, i.e. ~25%%); "
                             "set to 0 to disable trimming and keep the full alignment")
    args = parser.parse_args()

    work_dir = os.path.abspath(args.dir)
    ref_path = os.path.join(work_dir, args.ref)

    if not os.path.isfile(ref_path):
        sys.exit(f"[Error] Reference sequence file not found: {ref_path}")

    ref_seq = read_sequence(ref_path)
    if not ref_seq:
        sys.exit(f"[Error] Reference sequence is empty or could not be parsed: {ref_path}")

    print(f"Reference : {args.ref}  (length {len(ref_seq)} bp)")

    # 可选：加载 Gateway 模拟器生成的 Feature Map，用于把突变定位到具体片段
    fmap_path = args.feature_map
    if fmap_path is None:
        cand = os.path.join(work_dir, "feature_map.json")
        if os.path.isfile(cand):
            fmap_path = cand
    feature_map = load_feature_map(fmap_path)
    if feature_map:
        print(f"Feature map : {os.path.basename(fmap_path)}  "
              f"({len(feature_map.get('regions', []))} regions) — mutations will be located to fragments")

    # 扫描样本：支持 .fasta / .fa 输入。排除以下三类，避免把非样本文件当成测序样本：
    #   1) 参考文件本身；
    #   2) 本脚本自己生成的 *_aligned.fasta（否则每次运行都会把上轮对齐结果当新样本）；
    #   3) --exclude 指定的文件（默认含 gateway_lr_simulator.py 产出的 Final_Ref.*，
    #      它本身就是拼装出来的参考，内容等同 reference，不应再作为样本重复比对）。
    exclude_patterns = [pat.strip() for pat in args.exclude if pat.strip()]

    def is_excluded(basename):
        low = basename.lower()
        if low.endswith("_aligned.fasta"):
            return True
        return any(fnmatch.fnmatch(low, pat.lower()) for pat in exclude_patterns)

    all_seq = sorted({
        p for pat in ("*.fasta", "*.fa")
        for p in glob.glob(os.path.join(work_dir, pat))
    })
    ref_abs = os.path.abspath(ref_path)
    samples, skipped = [], []
    for p in all_seq:
        if os.path.abspath(p) == ref_abs:
            continue  # 参考文件本身，静默跳过
        if is_excluded(os.path.basename(p)):
            skipped.append(os.path.basename(p))
            continue
        samples.append(p)

    if skipped:
        print(f"Excluded (not treated as samples): {', '.join(skipped)}")

    if not samples:
        sys.exit("[Note] No sample files (.fasta / .fa) to align were found in the directory.")

    print(f"Samples to align: {len(samples)}\nAligning...")

    aligner = build_aligner()
    rows = []
    for path in samples:
        fname = os.path.basename(path)
        try:
            raw = read_sequence(path)
            if not raw:
                rows.append({"file": fname, "error": "Empty sequence / parse failed"})
                continue
            trimmed = soft_trim(raw, args.trim)
            stats = align_sample(aligner, ref_seq, trimmed,
                                 quality_penalty=args.quality_penalty)
            if stats is None:
                rows.append({"file": fname, "error": "Alignment failed"})
                continue
            stats["file"] = fname
            rows.append(stats)

            # 为该样本生成详细比对文本文件
            if not args.no_details:
                detail_path = write_details(
                    stats, fname, args.ref, work_dir, width=args.width,
                    feature_map=feature_map)
                print(f"  [Details] {fname} -> {os.path.basename(detail_path)}")

            # 为该样本生成对齐 FASTA 文件
            if not args.no_fasta:
                fasta_path = write_aligned_fasta(
                    stats, fname, args.ref, work_dir, width=args.width)
                print(f"  [FASTA] {fname} -> {os.path.basename(fasta_path)}")

            # 为该样本生成 HTML 网页报告
            if not args.no_html:
                html_path = write_html(
                    stats, fname, args.ref, work_dir, width=args.width,
                    feature_map=feature_map)
                print(f"  [HTML] {fname} -> {os.path.basename(html_path)}")
        except Exception as e:  # 单个文件出错不影响整体
            rows.append({"file": fname, "error": str(e)})

    # 输出
    print_table(rows)
    out_path = os.path.join(work_dir, args.output)
    write_csv(rows, out_path)
    print(f"\nSummary report generated: {out_path}")


if __name__ == "__main__":
    main()
