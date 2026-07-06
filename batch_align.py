#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
batch_align.py — 批量 Sanger 测序比对工具

功能：
  1. 读取当前目录下的 standard.txt 作为参考序列 (Reference)。
  2. 自动扫描当前目录所有其他 *.txt 作为待比对样本 (Samples)，排除 standard.txt。
  3. 使用【局部比对 (Smith-Waterman)】自动忽略两端低质量毛刺，只对齐中间高质量片段。
  4. 自动判断样本是正向 (Forward) 还是反向互补 (Reverse Complement)，反向的自动转换后再比对。
  5. 终端打印汇总表格，并生成 alignment_summary.csv。

依赖：
  pip install biopython
"""

import os
import sys
import csv
import glob
import argparse

# 让 Windows 终端也能正常显示中文（避免 GBK 控制台乱码）
try:
    sys.stdout.reconfigure(encoding="utf-8")
except (AttributeError, ValueError):
    pass

# ----------------------------------------------------------------------
# 依赖检查
# ----------------------------------------------------------------------
try:
    from Bio import Align
    from Bio.Seq import Seq
except ImportError:
    sys.exit(
        "\n[缺少依赖] 本脚本需要 Biopython。请先运行安装命令：\n\n"
        "    pip install biopython\n\n"
        "（如使用国内网络可加速：pip install biopython -i https://pypi.tuna.tsinghua.edu.cn/simple）\n"
    )


# ----------------------------------------------------------------------
# 序列读取与清洗
# ----------------------------------------------------------------------
VALID_BASES = set("ACGTNRYSWKMBDHVU")  # 含 IUPAC 简并碱基


def read_sequence(path):
    """读取一个 txt 文件并返回纯净的大写 DNA 序列字符串。

    - 自动跳过 FASTA 头行 (以 '>' 开头)。
    - 去除空白、换行、数字等非碱基字符。
    """
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        lines = fh.readlines()
    seq_chars = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith(">"):  # 跳过空行和 FASTA 头
            continue
        for ch in line.upper():
            if ch in VALID_BASES:
                seq_chars.append(ch)
    return "".join(seq_chars)


def soft_trim(seq, n):
    """从两端各软切 n 个碱基（用于去掉最外层毛刺）；序列太短则不切。"""
    if n <= 0 or len(seq) <= 2 * n + 20:
        return seq
    return seq[n:-n]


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


def analyze_alignment(alignment):
    """从最佳比对中统计 匹配 / 错配 / 缺失(gap) 数量。"""
    aligned_ref = str(alignment[0])
    aligned_sample = str(alignment[1])
    matches = mismatches = gaps = 0
    for a, b in zip(aligned_ref, aligned_sample):
        if a == "-" or b == "-":
            gaps += 1
        elif a == b:
            matches += 1
        else:
            mismatches += 1
    aligned_len = len(aligned_ref)
    match_rate = (matches / aligned_len * 100.0) if aligned_len else 0.0
    return {
        "aligned_len": aligned_len,
        "matches": matches,
        "mismatches": mismatches,
        "gaps": gaps,
        "match_rate": match_rate,
    }


def align_sample(aligner, ref, sample):
    """比对样本：正链和反向互补链各试一次，取高分方向。返回统计结果。"""
    if not sample:
        return None

    sample_seq = Seq(sample)
    rc_seq = sample_seq.reverse_complement()

    score_fwd = aligner.score(ref, str(sample_seq))
    score_rev = aligner.score(ref, str(rc_seq))

    if score_rev > score_fwd:
        orientation = "Reverse"
        used = str(rc_seq)
    else:
        orientation = "Forward"
        used = str(sample_seq)

    best = aligner.align(ref, used)[0]
    stats = analyze_alignment(best)
    stats["orientation"] = orientation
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
# 主流程
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="批量 Sanger 测序比对工具")
    parser.add_argument("-d", "--dir", default=".", help="工作目录（默认当前目录）")
    parser.add_argument("-r", "--ref", default="standard.txt", help="参考序列文件名")
    parser.add_argument("-t", "--trim", type=int, default=20,
                        help="额外从两端软切除的碱基数（局部比对已忽略毛刺，这里作双保险，默认 20）")
    parser.add_argument("-o", "--output", default="alignment_summary.csv", help="输出 CSV 文件名")
    args = parser.parse_args()

    work_dir = os.path.abspath(args.dir)
    ref_path = os.path.join(work_dir, args.ref)

    if not os.path.isfile(ref_path):
        sys.exit(f"[错误] 未找到参考序列文件：{ref_path}")

    ref_seq = read_sequence(ref_path)
    if not ref_seq:
        sys.exit(f"[错误] 参考序列为空或无法解析：{ref_path}")

    print(f"参考序列 : {args.ref}  (长度 {len(ref_seq)} bp)")

    # 扫描样本
    all_txt = sorted(glob.glob(os.path.join(work_dir, "*.txt")))
    ref_abs = os.path.abspath(ref_path)
    samples = [p for p in all_txt if os.path.abspath(p) != ref_abs]

    if not samples:
        sys.exit("[提示] 当前目录未找到任何待比对样本 (.txt)。")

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
            stats = align_sample(aligner, ref_seq, trimmed)
            if stats is None:
                rows.append({"file": fname, "error": "比对失败"})
                continue
            stats["file"] = fname
            rows.append(stats)
        except Exception as e:  # 单个文件出错不影响整体
            rows.append({"file": fname, "error": str(e)})

    # 输出
    print_table(rows)
    out_path = os.path.join(work_dir, args.output)
    write_csv(rows, out_path)
    print(f"\n完整报告已生成: {out_path}")


if __name__ == "__main__":
    main()
