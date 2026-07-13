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
import html       # 转义文件名等文本，防止破坏 HTML 结构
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
        "\n[缺少依赖] 本脚本需要 Biopython。请先运行安装命令：\n\n"
        "    pip install biopython\n\n"
        "（如使用国内网络可加速：pip install biopython -i https://pypi.tuna.tsinghua.edu.cn/simple）\n"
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
def build_alignment_report(aligned_ref, aligned_sample, ref_start, sample_start, width=60):
    """把一段比对渲染成经典生信对齐文本块。

    ref_start / sample_start 为 0-based 起始坐标。返回 (文本字符串, 差异列表)。

    输出示例::

        Standard: 101 ATCGAAATCG 110
                      ||||.|||||
        Sample:   101 ATCGGAATCG 110
                      (Mismatch at 105: A -> G)
    """
    # 预估最大坐标，用于对齐位置数字的宽度
    ref_bases = sum(1 for c in aligned_ref if c != "-")
    sam_bases = sum(1 for c in aligned_sample if c != "-")
    max_coord = max(ref_start + ref_bases, sample_start + sam_bases, 1)
    pos_w = len(str(max_coord))

    label_w = len("Standard:")
    lbl_std = "Standard:".ljust(label_w)
    lbl_sam = "Sample:".ljust(label_w)
    # 序列正文相对行首的缩进 = 标签 + 空格 + 位置数字 + 空格
    seq_indent = label_w + 1 + pos_w + 1

    ref_pos = ref_start      # 下一个待消费的参考碱基 (0-based)
    sam_pos = sample_start   # 下一个待消费的样本碱基 (0-based)

    blocks = []
    diffs = []  # 全局差异汇总

    for i in range(0, len(aligned_ref), width):
        ref_chunk = aligned_ref[i:i + width]
        sam_chunk = aligned_sample[i:i + width]

        ref_block_start = ref_pos + 1  # 1-based
        sam_block_start = sam_pos + 1

        symbols = []
        notes = []
        for a, b in zip(ref_chunk, sam_chunk):
            if a == "-":
                # 参考为缺口 → 样本相对参考多出一个碱基 (插入)
                symbols.append(" ")
                msg = f"Insertion after {ref_pos}: - -> {b}"
                notes.append(msg)
                diffs.append(msg)
                sam_pos += 1
            elif b == "-":
                # 样本为缺口 → 参考的碱基在样本中缺失 (缺失/删除)
                symbols.append(" ")
                msg = f"Deletion at {ref_pos + 1}: {a} -> -"
                notes.append(msg)
                diffs.append(msg)
                ref_pos += 1
            elif a == b:
                symbols.append("|")
                ref_pos += 1
                sam_pos += 1
            else:
                symbols.append(".")
                msg = f"Mismatch at {ref_pos + 1}: {a} -> {b}"
                notes.append(msg)
                diffs.append(msg)
                ref_pos += 1
                sam_pos += 1

        ref_block_end = ref_pos   # 已消费的最后一个参考碱基的 1-based 坐标
        sam_block_end = sam_pos

        std_line = (f"{lbl_std} {ref_block_start:>{pos_w}} {ref_chunk} "
                    f"{ref_block_end:>{pos_w}}")
        mid_line = " " * seq_indent + "".join(symbols)
        sam_line = (f"{lbl_sam} {sam_block_start:>{pos_w}} {sam_chunk} "
                    f"{sam_block_end:>{pos_w}}")

        block_lines = [std_line, mid_line, sam_line]
        for note in notes:
            block_lines.append(" " * seq_indent + f"({note})")
        blocks.append("\n".join(block_lines))

    return "\n\n".join(blocks), diffs


def derive_output_name(sample_fname, suffix, ext):
    """由样本文件名推导输出文件名: <stem><suffix><ext> (去掉常见的 _contig 后缀)。

    例: ("sox10_..._contig.fasta", "_aligned", ".fasta") -> "sox10_..._aligned.fasta"
    """
    stem = os.path.splitext(sample_fname)[0]
    if stem.lower().endswith("_contig"):
        stem = stem[: -len("_contig")]
    return f"{stem}{suffix}{ext}"


def write_details(stats, sample_fname, ref_name, out_dir, width=60):
    """为单个样本写出详细比对文本文件，返回生成的文件路径。"""
    report, diffs = build_alignment_report(
        stats["aligned_ref"], stats["aligned_sample"],
        stats["ref_start"], stats["sample_start"], width=width,
    )

    out_path = os.path.join(out_dir, derive_output_name(sample_fname, "_details", ".txt"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("=" * 70 + "\n")
        fh.write(f"Sample    : {sample_fname}\n")
        fh.write(f"Reference : {ref_name}\n")
        fh.write(f"Orientation : {stats['orientation']}"
                 f"  (Reverse 表示样本已做反向互补后再比对)\n")
        fh.write(f"Aligned length : {stats['aligned_len']} bp\n")
        fh.write(f"Match rate : {stats['match_rate']:.2f}%   "
                 f"Matches: {stats['matches']}  "
                 f"Mismatches: {stats['mismatches']}  "
                 f"Gaps: {stats['gaps']}\n")
        fh.write("=" * 70 + "\n\n")

        if diffs:
            fh.write(f"差异汇总 ({len(diffs)} 处):\n")
            for d in diffs:
                fh.write(f"  - {d}\n")
            fh.write("\n")
        else:
            fh.write("完全匹配：在对齐区间内未发现错配或缺失。\n\n")

        fh.write("-" * 70 + "\n")
        fh.write("比对明细 (Standard = 参考, Sample = 样本; '|'匹配 '.'错配 ' '缺口):\n")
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
  /* 三种差异的高亮：错配红、插入蓝、缺失橙 */
  .mm  { color:#f14c4c; background:#5a1d1d; font-weight:bold; }
  .ins { color:#4ec9b0; background:#123d38; font-weight:bold; }
  .del { color:#e0a44c; background:#4a3410; font-weight:bold; }
"""


def build_html_report(aligned_ref, aligned_sample, ref_start, sample_start, width=60):
    """把比对渲染成带颜色高亮的 HTML 区块序列。返回 (blocks_html, diffs)。

    与 build_alignment_report() 的逐列遍历/坐标推进逻辑一致，但每个碱基外面
    包一层 <span> 以着色：错配 .mm(红)、插入 .ins(蓝)、缺失 .del(橙)。
    碱基与坐标数字都是安全字符，放进 <pre> 即可保证等宽对齐。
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
    diffs = []

    for i in range(0, len(aligned_ref), width):
        ref_chunk = aligned_ref[i:i + width]
        sam_chunk = aligned_sample[i:i + width]

        ref_block_start = ref_pos + 1  # 1-based
        sam_block_start = sam_pos + 1

        ref_html, sam_html, mid_html = [], [], []
        notes = []
        for a, b in zip(ref_chunk, sam_chunk):
            if a == "-":            # 参考为缺口 → 插入 (样本多碱基)
                ref_html.append('<span class="ins">-</span>')
                sam_html.append(f'<span class="ins">{b}</span>')
                mid_html.append(" ")
                msg = f"Insertion after {ref_pos}: - -> {b}"
                notes.append(msg); diffs.append(msg)
                sam_pos += 1
            elif b == "-":          # 样本为缺口 → 缺失/删除
                ref_html.append(f'<span class="del">{a}</span>')
                sam_html.append('<span class="del">-</span>')
                mid_html.append(" ")
                msg = f"Deletion at {ref_pos + 1}: {a} -> -"
                notes.append(msg); diffs.append(msg)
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
                msg = f"Mismatch at {ref_pos + 1}: {a} -> {b}"
                notes.append(msg); diffs.append(msg)
                ref_pos += 1; sam_pos += 1

        ref_block_end = ref_pos
        sam_block_end = sam_pos

        std_line = (f"{lbl_std} {ref_block_start:>{pos_w}} {''.join(ref_html)} "
                    f"{ref_block_end:>{pos_w}}")
        mid_line = " " * seq_indent + "".join(mid_html)
        sam_line = (f"{lbl_sam} {sam_block_start:>{pos_w}} {''.join(sam_html)} "
                    f"{sam_block_end:>{pos_w}}")

        block_lines = [std_line, mid_line, sam_line]
        for note in notes:
            block_lines.append(" " * seq_indent + f"({note})")
        blocks.append("\n".join(block_lines))

    return "\n\n".join(blocks), diffs


def write_html(stats, sample_fname, ref_name, out_dir, width=60):
    """为单个样本写出带颜色高亮的 HTML 网页报告，返回生成的文件路径。"""
    blocks_html, diffs = build_html_report(
        stats["aligned_ref"], stats["aligned_sample"],
        stats["ref_start"], stats["sample_start"], width=width,
    )
    esc = html.escape

    if diffs:
        diff_items = "\n".join(f"<li>{esc(d)}</li>" for d in diffs)
        diff_section = (f'<div class="box diffs"><b>差异汇总 ({len(diffs)} 处)</b>'
                        f'<ul>{diff_items}</ul></div>')
    else:
        diff_section = ('<div class="box">完全匹配：在对齐区间内未发现错配或缺失。</div>')

    out_path = os.path.join(out_dir, derive_output_name(sample_fname, "_report", ".html"))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"""<!DOCTYPE html>
<html lang="zh">
<head>
<meta charset="utf-8">
<title>{esc(sample_fname)} 比对报告</title>
<style>{HTML_STYLE}</style>
</head>
<body>
<h1>Sanger 比对报告 — {esc(sample_fname)}</h1>
<div class="box meta">
  <b>Sample</b>: {esc(sample_fname)}<br>
  <b>Reference</b>: {esc(ref_name)}<br>
  <b>Orientation</b>: {esc(stats['orientation'])}
    （Reverse 表示样本已做反向互补后再比对）<br>
  <b>Aligned length</b>: {stats['aligned_len']} bp<br>
  <b>Match rate</b>: {stats['match_rate']:.2f}%
    Matches: {stats['matches']}　Mismatches: {stats['mismatches']}　Gaps: {stats['gaps']}
</div>
<div class="box legend">
  <span class="mm">错配 Mismatch</span>
  <span class="ins">插入 Insertion</span>
  <span class="del">缺失 Deletion</span>
  <span>| 匹配</span>
</div>
{diff_section}
<div class="box"><pre>{blocks_html}</pre></div>
</body>
</html>
""")

    return out_path


# ----------------------------------------------------------------------
# 主流程
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="批量 Sanger 测序比对工具")
    parser.add_argument("-d", "--dir", default=".", help="工作目录（默认当前目录）")
    parser.add_argument("-r", "--ref", default="standard.fasta", help="参考序列文件名")
    parser.add_argument("-t", "--trim", type=int, default=20,
                        help="额外从两端软切除的碱基数（局部比对已忽略毛刺，这里作双保险，默认 20）")
    parser.add_argument("-o", "--output", default="alignment_summary.csv", help="输出 CSV 文件名")
    parser.add_argument("--no-details", action="store_true",
                        help="不为每个样本生成详细比对文本文件 (*_details.txt)")
    parser.add_argument("--no-fasta", action="store_true",
                        help="不为每个样本生成对齐 FASTA 文件 (*_aligned.fasta)")
    parser.add_argument("--no-html", action="store_true",
                        help="不为每个样本生成 HTML 网页报告 (*_report.html)")
    parser.add_argument("--width", type=int, default=60,
                        help="详细文件中每行显示的碱基数 (默认 60)")
    parser.add_argument("-q", "--quality-penalty", type=float, default=3.0,
                        help="质量修剪的错配/缺口惩罚值：值越大越激进地切除低质量拖尾；"
                             "约切除错误率持续超过 1/(1+q) 的区域（默认 3，即约 25%%）；"
                             "设为 0 关闭修剪、保留完整比对")
    args = parser.parse_args()

    work_dir = os.path.abspath(args.dir)
    ref_path = os.path.join(work_dir, args.ref)

    if not os.path.isfile(ref_path):
        sys.exit(f"[错误] 未找到参考序列文件：{ref_path}")

    ref_seq = read_sequence(ref_path)
    if not ref_seq:
        sys.exit(f"[错误] 参考序列为空或无法解析：{ref_path}")

    print(f"参考序列 : {args.ref}  (长度 {len(ref_seq)} bp)")

    # 扫描样本：支持 .fasta / .fa 输入；排除参考文件本身，以及本脚本自己生成的
    # *_aligned.fasta，否则每次运行都会把上一轮的对齐结果当成新样本
    all_seq = sorted({
        p for pat in ("*.fasta", "*.fa")
        for p in glob.glob(os.path.join(work_dir, pat))
    })
    ref_abs = os.path.abspath(ref_path)
    samples = [
        p for p in all_seq
        if os.path.abspath(p) != ref_abs
        and not os.path.basename(p).lower().endswith("_aligned.fasta")
    ]

    if not samples:
        sys.exit("[提示] 当前目录未找到任何待比对样本 (.fasta / .fa)。")

    print(f"待比对样本: {len(samples)} 个\n正在比对...")

    aligner = build_aligner()
    rows = []
    for path in samples:
        fname = os.path.basename(path)
        try:
            raw = read_sequence(path)
            if not raw:
                rows.append({"file": fname, "error": "空序列/无法解析"})
                continue
            trimmed = soft_trim(raw, args.trim)
            stats = align_sample(aligner, ref_seq, trimmed,
                                 quality_penalty=args.quality_penalty)
            if stats is None:
                rows.append({"file": fname, "error": "比对失败"})
                continue
            stats["file"] = fname
            rows.append(stats)

            # 为该样本生成详细比对文本文件
            if not args.no_details:
                detail_path = write_details(
                    stats, fname, args.ref, work_dir, width=args.width)
                print(f"  [详细] {fname} -> {os.path.basename(detail_path)}")

            # 为该样本生成对齐 FASTA 文件
            if not args.no_fasta:
                fasta_path = write_aligned_fasta(
                    stats, fname, args.ref, work_dir, width=args.width)
                print(f"  [FASTA] {fname} -> {os.path.basename(fasta_path)}")

            # 为该样本生成 HTML 网页报告
            if not args.no_html:
                html_path = write_html(
                    stats, fname, args.ref, work_dir, width=args.width)
                print(f"  [HTML] {fname} -> {os.path.basename(html_path)}")
        except Exception as e:  # 单个文件出错不影响整体
            rows.append({"file": fname, "error": str(e)})

    # 输出
    print_table(rows)
    out_path = os.path.join(work_dir, args.output)
    write_csv(rows, out_path)
    print(f"\n完整报告已生成: {out_path}")


if __name__ == "__main__":
    main()
