#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gateway_lr_simulator.py — 基于 att 位点精准切割的 MultiSite Gateway LR 克隆模拟器

用途 (What)：
  在本地把三个入门克隆 (Entry Clone) 与一个目的载体 (Destination Vector) 在
  【计算机里】做一次 LR 重组，拼出与真实质粒 100% 一致的最终参考序列
  (Final_Ref)，并同时输出每个元件在最终质粒里的【绝对坐标 Feature Map】。
  这个 Final_Ref 直接作为 batch_align.py (Mott + Kadane 修剪比对) 的参考序列，
  Feature Map 则用于“区间碰撞检测”——当测序样本出现突变时，准确报告突变
  落在了哪个片段 (启动子 / 中间插入片段 / polyA / 骨架)。

生物学原理 (Why it works)：
  MultiSite Gateway (如 Tol2kit) 的 LR 反应本质是四对 att 位点的定点重组：
      attL4 (p5E)  × attR4 (pDest) → attB4
      attR1 (p5E)  × attL1 (pME)   → attB1
      attL2 (pME)  × attR2 (p3E)   → attB2
      attL3 (p3E)  × attR3 (pDest) → attB3
  每一对 attL/attR 在重组时都在一段【完全相同的核心序列 (shared core)】处发生
  交换。因此最终质粒可以无歧义地由四段拼成，接缝就落在这四个 shared core 上：

      attB4 ─[5' 元件]─ attB1 ─[中间插入片段]─ attB2 ─[3' 元件]─ attB3 ─[骨架]─ (环化)

  本程序不去“猜”重组化学，而是：
    1) 从 4 个质粒的 att 位点注释里，用【最长公共子串】自动求出每对 att 的
       shared core（无需硬编码，天然自校准；也内置标准 core 作为无注释时的兜底）；
    2) 以 core 为接缝，从各源质粒切下 core→core 之间的片段；
    3) 首尾拼接，每个 core 只保留一次 → 得到与真实质粒逐碱基一致的 Final_Ref。
  （已在本项目 sox10 质粒上验证：拼出的序列与人工预测的 standard.fasta 完全相同。）

本地无前端运行 (How)：
  方案 A：命令行显式传入 4 个文件路径
      python gateway_lr_simulator.py --p5e ... --pme ... --p3e ... --pdest ...
  方案 B（默认，优先）：不传参数时自动扫描 ./input（或 ./inputs）文件夹，
      按文件名关键字 (p5E/sox10、pME/dSarm/pDONR、p3E/polyA、pDest/Tol2 等)
      智能分配这 4 个角色。
  输出：Final_Ref.fasta、Final_Ref.gb（带元件注释）、feature_map.json。
  可选：--validate standard.fasta 做环状一致性校验。

依赖：
  pip install biopython
"""

import os
import sys
import json
import glob
import argparse
from difflib import SequenceMatcher

try:
    sys.stdout.reconfigure(encoding="utf-8")
except (AttributeError, ValueError):
    pass

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
except ImportError:
    sys.exit(
        "\n[Missing dependency] This script requires Biopython. Please install it first:\n\n"
        "    pip install biopython\n\n"
        "(China mirror: pip install biopython -i https://pypi.tuna.tsinghua.edu.cn/simple)\n"
    )


# ======================================================================
# 配置区：att 位点标签、标准 shared core（兜底）、文件角色启发式关键字
# ======================================================================

# 四段拼接的“配方”。每一段 (piece) 记录：
#   role         : 该片段来自哪个入门/目的克隆
#   open_labels  : 片段 5' 端（起始接缝）att 位点在源质粒里的可能标签
#   close_labels : 片段 3' 端（结束接缝）att 位点的可能标签
#   scar         : 该起始接缝重组后形成的 attB 疤痕名
#   region       : 该片段在 Feature Map 里的“大区间”名字
# 说明：接缝 core 归属于“下游片段的开头”，所以每段都以自己的 open core 开头，
#       以【下一段的 open core 之前】结束——拼接后每个 core 恰好出现一次。
PIECE_SPECS = [
    {"role": "p5e",   "open_labels": ["attL4"], "close_labels": ["attR1"],
     "scar": "attB4", "region": "5' Element"},
    {"role": "pme",   "open_labels": ["attL1"], "close_labels": ["attL2"],
     "scar": "attB1", "region": "Middle Insert"},
    {"role": "p3e",   "open_labels": ["attR2"], "close_labels": ["attL3"],
     "scar": "attB2", "region": "3' Element"},
    {"role": "pdest", "open_labels": ["attR3"], "close_labels": ["attR4"],
     "scar": "attB3", "region": "Vector Backbone", "exclude": ["ccdb", "ccdb "]},
]

# 无 att 注释（如纯 FASTA 输入）时的兜底：标准 MultiSite Gateway 的 shared core。
# 这些即本项目质粒实测得到的交换核心序列，与文献一致。允许 1-2 bp 模糊匹配。
CANONICAL_CORES = {
    "attB4": "CAACTTTGTATAGAAAAGTTG",   # attL4 × attR4
    "attB1": "TTTGTACAAAAAAG",          # attR1 × attL1
    "attB2": "CTTTCTTGTACAAAGT",        # attL2 × attR2
    "attB3": "CAACTTTATTATACA",         # attL3 × attR3
}

# 启发式文件名关键字 → 角色。命中越靠前的关键字，得分越高。
ROLE_KEYWORDS = {
    "p5e":   ["p5e", "5e", "sox10", "elavl3", "elavl", "promoter", "5'entry", "5' entry"],
    "pme":   ["pme", "dsarm", "sarm", "turquoise", "turquoice", "mturq", "p2a",
              "pdonr221", "pdonr", "middle", "gene"],
    "p3e":   ["p3e", "3e", "polya", "poly-a", "poly_a", "sv40", "3'entry", "3' entry"],
    "pdest": ["pdest", "destination", "tol2", "tol2pa", "gateway", "ccdb", "dest"],
}

# 识别“该 att 位点”的标签匹配用；大小写不敏感、允许 attL/attR/attB 前缀噪声。
def _label_of(feature):
    for key in ("label", "note", "gene", "product"):
        vals = feature.qualifiers.get(key)
        if vals:
            return vals[0]
    return feature.type


# ======================================================================
# 序列读取（.dna / .gb / .gbk / .fasta 统一入口）
# ======================================================================
def load_record(path):
    """把一个 .dna(SnapGene) / .gb/.gbk(GenBank) / .fasta 文件读成 SeqRecord。

    - SnapGene .dna 与 GenBank 会带上 feature 注释（att 位点、启动子、CDS 等）；
    - 纯 FASTA 没有注释，att 位点只能靠 CANONICAL_CORES 兜底模糊定位。
    序列一律转大写，便于后续子串比对。
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".dna":
        rec = SeqIO.read(path, "snapgene")
    elif ext in (".gb", ".gbk", ".genbank"):
        rec = SeqIO.read(path, "genbank")
    elif ext in (".fasta", ".fa", ".fna", ".txt"):
        rec = SeqIO.read(path, "fasta")
    else:
        # 未知后缀：先试 GenBank，失败再试 FASTA
        try:
            rec = SeqIO.read(path, "genbank")
        except Exception:
            rec = SeqIO.read(path, "fasta")
    rec.seq = Seq(str(rec.seq).upper())
    return rec


# ======================================================================
# 基础工具：最长公共子串、（模糊）子串定位、反向互补
# ======================================================================
def longest_common_substring(a, b):
    """返回字符串 a、b 的最长公共连续子串（用于自动求 att 的 shared core）。"""
    m = SequenceMatcher(None, a, b, autojunk=False).find_longest_match(0, len(a), 0, len(b))
    return a[m.a:m.a + m.size]


def _hamming_leq(s1, s2, max_mm):
    """两条等长序列的错配数是否 <= max_mm。"""
    mm = 0
    for x, y in zip(s1, s2):
        if x != y:
            mm += 1
            if mm > max_mm:
                return False
    return True


def find_core(seq, core, max_mm=2, region=None):
    """在 seq 里定位 core，返回 0-based 起点；找不到返回 -1。

    - 优先在 region=(start,end) 限定的窗口内精确查找（att 注释区间，最可靠）；
    - 再全局精确查找；
    - 最后允许 max_mm 个错配的模糊滑窗查找（应对测序/克隆图谱的个别碱基差异）。
    """
    n = len(core)
    if n == 0:
        return -1

    def _search(lo, hi):
        window = seq[lo:hi]
        idx = window.find(core)          # 先精确
        if idx >= 0:
            return lo + idx
        if max_mm > 0:                   # 再模糊
            for i in range(0, len(window) - n + 1):
                if _hamming_leq(window[i:i + n], core, max_mm):
                    return lo + i
        return -1

    if region is not None:
        r0, r1 = max(0, region[0]), min(len(seq), region[1])
        hit = _search(r0, r1)
        if hit >= 0:
            return hit
    return _search(0, len(seq))


def get_feature_region(record, labels):
    """按标签（大小写不敏感、允许包含匹配）找出第一个匹配的 feature 区间。

    返回 (start, end, strand)（0-based, 半开），找不到返回 None。
    """
    wanted = [w.lower() for w in labels]
    for f in record.features:
        lab = _label_of(f).lower()
        if any(w == lab or w in lab for w in wanted):
            loc = f.location
            return (int(loc.start), int(loc.end), loc.strand)
    return None


# ======================================================================
# 核心：求四个 shared core，再切下四段插入片段
# ======================================================================
def resolve_cores(recs):
    """求出四个 attB 接缝的 shared core 序列，以及每段的开合位置。

    recs: {"p5e":rec, "pme":rec, "p3e":rec, "pdest":rec}
    返回列表 pieces，每个元素描述一段：
      {role, scar, region, seq, arcs:[(s,e),...], src_len, exclude_ok}
    其中 arcs 是该片段在源质粒 + 链上的取材区间（骨架跨越复制起点时为两段）。
    """
    # 1) 先用相邻两段的 att 注释区间，求每个接缝的 shared core。
    #    接缝 j 的两侧：本段 open 与“上一段 close”其实是同一个物理接缝，但注释在
    #    不同质粒里。这里按 attB 疤痕逐个求 core：core = 两侧 att 序列的最长公共子串。
    #    att 配对关系（哪两个 att 形成哪个 attB）：
    scar_partners = {
        "attB4": [("p5e", ["attL4"]), ("pdest", ["attR4"])],
        "attB1": [("p5e", ["attR1"]), ("pme", ["attL1"])],
        "attB2": [("pme", ["attL2"]), ("p3e", ["attR2"])],
        "attB3": [("p3e", ["attL3"]), ("pdest", ["attR3"])],
    }
    cores = {}
    for scar, partners in scar_partners.items():
        seqs = []
        for role, labels in partners:
            reg = get_feature_region(recs[role], labels)
            if reg is not None:
                s, e, strand = reg
                sub = str(recs[role].seq[s:e])
                # att 位点在最终质粒里以 + 链读，若注释在 - 链，取其 + 链片段即可
                seqs.append(sub)
        if len(seqs) == 2:
            core = longest_common_substring(seqs[0], seqs[1])
        else:
            core = ""
        # core 太短或缺失 → 用标准 core 兜底
        if len(core) < 10:
            core = CANONICAL_CORES[scar]
        cores[scar] = core

    # 2) 逐段切材：确定每段 open core / close core 在源质粒 + 链上的位置。
    #    open core 是本段起始接缝，close core 是下一段起始接缝。
    order = ["attB4", "attB1", "attB2", "attB3"]  # 拼接顺序对应的 open 接缝
    close_for = {"attB4": "attB1", "attB1": "attB2",
                 "attB2": "attB3", "attB3": "attB4"}

    pieces = []
    for spec in PIECE_SPECS:
        role = spec["role"]
        rec = recs[role]
        seq = str(rec.seq)
        L = len(seq)
        open_scar = spec["scar"]
        close_scar = close_for[open_scar]
        open_core = cores[open_scar]
        close_core = cores[close_scar]

        open_reg = get_feature_region(rec, spec["open_labels"])
        close_reg = get_feature_region(rec, spec["close_labels"])
        open_win = (open_reg[0], open_reg[1]) if open_reg else None
        close_win = (close_reg[0], close_reg[1]) if close_reg else None

        po = find_core(seq, open_core, region=open_win)
        pc = find_core(seq, close_core, region=close_win)
        if po < 0 or pc < 0:
            raise ValueError(
                f"[{role}] 无法定位接缝 core：open({open_scar})={po}, close({close_scar})={pc}。"
                f" 请检查该文件是否为对应的 {role} 质粒，或 att 位点注释是否缺失。")

        # 决定取材区间：
        #  - 入门克隆：直接取 po→pc（插入片段就在两 att 之间的顺读弧）；若 po>pc 则跨环。
        #  - 目的载体：骨架是 attR3→attR4 且【不含 ccdB】的那条弧；同样用 po→pc 定义，
        #    这天然排除了夹在 attR4/attR3 之间的 ccdB 盒。
        if po <= pc:
            arcs = [(po, pc)]
        else:
            arcs = [(po, L), (0, pc)]  # 跨复制起点

        # 可选校验：目的载体骨架不应包含 ccdB（若源文件有该注释）
        exclude_labels = spec.get("exclude")
        if exclude_labels:
            ex_reg = get_feature_region(rec, exclude_labels)
            if ex_reg is not None:
                ex_mid = (ex_reg[0] + ex_reg[1]) // 2
                in_backbone = any(a <= ex_mid < b for a, b in arcs)
                if in_backbone:
                    raise ValueError(
                        f"[{role}] 骨架片段意外包含 ccdB（位于取材弧内），"
                        f"att 位点方向可能异常，请人工核对。")

        piece_seq = "".join(seq[a:b] for a, b in arcs)
        pieces.append({
            "role": role, "scar": open_scar, "region": spec["region"],
            "seq": piece_seq, "arcs": arcs, "src_rec": rec, "src_len": L,
            "core_len": len(open_core),
        })

    return pieces, cores


# ======================================================================
# 组装：拼接四段 + 携带源注释 + 合成 attB 疤痕与四大区间 → SeqRecord
# ======================================================================
def _map_source_feature(feat, arcs, piece_offset, final_len):
    """把源质粒里的一个 feature 映射到最终质粒坐标，返回若干 FeatureLocation。

    feature 只有完全落在某条取材弧内才会被携带；跨弧（骑跨复制起点）的会被拆成两段。
    """
    out_parts = []
    cum = 0  # 该弧在本片段内的累计偏移
    for (a, b) in arcs:
        for part in feat.location.parts:
            ps, pe = int(part.start), int(part.end)
            # 求 [ps,pe) 与本弧 [a,b) 的交集
            s = max(ps, a)
            e = min(pe, b)
            if s < e:
                fs = piece_offset + cum + (s - a)
                fe = piece_offset + cum + (e - a)
                out_parts.append(FeatureLocation(fs, fe, part.strand))
        cum += (b - a)
    return out_parts


def generate_gateway_reference(p5e_path, pme_path, p3e_path, pdest_path,
                               name="Final_Ref", match_reference=None, verbose=True):
    """【核心入口】模拟一次 MultiSite Gateway LR 反应，返回最终质粒 SeqRecord。

    参数：
      p5e_path/pme_path/p3e_path/pdest_path : 四个源质粒文件 (.dna/.gb/.fasta)
      name            : 最终质粒名称
      match_reference : 可选，一条已有参考序列的路径；若给定，会把最终质粒【旋转】到
                        与它相同的起点/朝向，方便无缝替换旧参考（如 standard.fasta）。
      verbose         : 是否打印组装日志

    返回：SeqRecord（.seq 为最终环状序列，.features 为映射后的元件注释），
          并在 record.annotations["feature_map"] 上附带 Feature Map 字典。
    """
    recs = {
        "p5e":   load_record(p5e_path),
        "pme":   load_record(pme_path),
        "p3e":   load_record(p3e_path),
        "pdest": load_record(pdest_path),
    }
    if verbose:
        print("Loaded source plasmids:")
        for role, path in [("p5E", p5e_path), ("pME", pme_path),
                           ("p3E", p3e_path), ("pDest", pdest_path)]:
            r = recs[role.lower()]
            print(f"  {role:6s} {os.path.basename(path):45s} {len(r.seq):>6} bp")

    pieces, cores = resolve_cores(recs)

    if verbose:
        print("\nRecombination cores (shared cores at each attB junction):")
        for scar in ("attB4", "attB1", "attB2", "attB3"):
            print(f"  {scar}: {cores[scar]}  ({len(cores[scar])} bp)")

    # ---- 拼接序列，并记录每段在最终质粒里的起始偏移 ----
    final_seq = ""
    offsets = []
    for p in pieces:
        offsets.append(len(final_seq))
        final_seq += p["seq"]
    final_len = len(final_seq)

    # ---- 组装 SeqRecord ----
    record = SeqRecord(Seq(final_seq), id=name, name=name,
                       description="Simulated Gateway LR product (attB4-5'-attB1-Mid-attB2-3'-attB3-backbone)")
    record.annotations["topology"] = "circular"
    record.annotations["molecule_type"] = "ds-DNA"

    features = []

    # (a) 携带每个源质粒落在取材弧内的注释
    for p, off in zip(pieces, offsets):
        for feat in p["src_rec"].features:
            if feat.type in ("source",):
                continue
            parts = _map_source_feature(feat, p["arcs"], off, final_len)
            if not parts:
                continue
            loc = parts[0] if len(parts) == 1 else CompoundLocation(parts)
            nf = SeqFeature(loc, type=feat.type)
            nf.qualifiers = dict(feat.qualifiers)
            nf.qualifiers["source_plasmid"] = [p["role"]]
            features.append(nf)

    # (b) 合成四个 attB 疤痕（各段开头的 shared core）
    for p, off in zip(pieces, offsets):
        clen = p["core_len"]
        f = SeqFeature(FeatureLocation(off, off + clen, 1), type="misc_recomb")
        f.qualifiers = {"label": [p["scar"]], "note": ["attB scar (Gateway recombination junction)"]}
        features.append(f)

    # (c) 合成四个“大区间”（用于突变区间碰撞检测）。
    #     区间标签取自【已实际拼进最终质粒】的元件，避免把入门载体骨架里的
    #     KanR/ori 等未保留元件误纳入命名。
    carried = list(features)  # 此刻 features 只含携带过来的源注释
    region_labels = _describe_regions(pieces, offsets, carried)
    for p, off, label in zip(pieces, offsets, region_labels):
        end = off + len(p["seq"])
        f = SeqFeature(FeatureLocation(off, end, 1), type="misc_feature")
        f.qualifiers = {"label": [label], "note": ["gateway_region"], "region_role": [p["region"]]}
        features.append(f)

    record.features = features

    # ---- 可选：旋转到与已有参考一致的起点/朝向 ----
    if match_reference:
        ref_seq = str(load_record(match_reference).seq).upper()
        record = _rotate_to_match(record, ref_seq, verbose=verbose)

    # ---- 生成 Feature Map 并附加 ----
    fmap = build_feature_map(record)
    record.annotations["feature_map"] = fmap

    if verbose:
        print(f"\nAssembled Final_Ref: {len(record.seq)} bp (circular)")
        for reg in fmap["regions"]:
            segs = ", ".join(f"{s['start']}-{s['end']}" for s in reg["segments"])
            print(f"  {reg['name']:32s} {segs}")

    return record


def _describe_regions(pieces, offsets, carried):
    """给四大区间起一个带元件名的可读标签，如 '5' Element (sox10 promoter)'。

    只依据【已拼进最终质粒】的元件 (carried) 命名：
      5' 元件 → 该区间内的 promoter；
      中间插入 → 该区间内的 CDS / misc_feature（按坐标排序、去 att）；
      3' 元件 → 该区间内的 polyA。
    """
    labels = []
    for p, off in zip(pieces, offsets):
        span = (off, off + len(p["seq"]))
        role = p["role"]
        # 落在本区间内的携带元件（按起点排序）
        inside = sorted(
            (f for f in carried
             if f.qualifiers.get("source_plasmid", [""])[0] == role
             and int(f.location.start) >= span[0] and int(f.location.end) <= span[1]),
            key=lambda f: int(f.location.start))
        detail = None
        if role == "p5e":
            proms = [_label_of(f) for f in inside if f.type == "promoter"
                     and "t7" not in _label_of(f).lower() and "t3" not in _label_of(f).lower()]
            detail = proms[0] if proms else None
        elif role == "pme":
            names = [_label_of(f) for f in inside
                     if f.type in ("CDS", "misc_feature")
                     and "att" not in _label_of(f).lower()]
            detail = "-".join(names[:3]) if names else None
        elif role == "p3e":
            polys = [_label_of(f) for f in inside
                     if "polya" in f.type.lower() or "polya" in _label_of(f).lower()]
            detail = polys[0] if polys else None
        labels.append(f"{p['region']} ({detail})" if detail else p["region"])
    return labels


# ======================================================================
# 旋转对齐（可选，用于无缝替换旧参考）
# ======================================================================
def _rotate_seq_to(seq, target_prefix):
    """把环状 seq 旋转，使其从 target_prefix 首次出现处开始；找不到返回 (seq,0)。"""
    dbl = seq + seq
    idx = dbl.find(target_prefix)
    if 0 <= idx < len(seq):
        return seq[idx:] + seq[:idx], idx
    return seq, 0


def _rotate_record(record, offset):
    """把 SeqRecord 环状旋转 offset：新序列从原 offset 处起。feature 坐标同步平移，
    跨越新起点的 feature 用 CompoundLocation 拆成两段。"""
    L = len(record.seq)
    new_seq = str(record.seq)[offset:] + str(record.seq)[:offset]
    new = SeqRecord(Seq(new_seq), id=record.id, name=record.name,
                    description=record.description)
    new.annotations = dict(record.annotations)
    for feat in record.features:
        parts = []
        for part in feat.location.parts:
            length = int(part.end) - int(part.start)
            ns = (int(part.start) - offset) % L
            ne = ns + length
            if ne <= L:
                parts.append(FeatureLocation(ns, ne, part.strand))
            else:
                parts.append(FeatureLocation(ns, L, part.strand))
                parts.append(FeatureLocation(0, ne - L, part.strand))
        loc = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        nf = SeqFeature(loc, type=feat.type)
        nf.qualifiers = dict(feat.qualifiers)
        new.features.append(nf)
    return new


def _rotate_to_match(record, ref_seq, verbose=True):
    """把 record 旋转（必要时反向互补）到与 ref_seq 相同的起点与朝向。"""
    seq = str(record.seq)
    if len(seq) != len(ref_seq):
        if verbose:
            print(f"[warn] 长度不一致（组装 {len(seq)} vs 参考 {len(ref_seq)}），"
                  f"跳过旋转对齐。")
        return record
    probe = ref_seq[:40]
    # 正向
    _, idx = _rotate_seq_to(seq, probe)
    if (seq + seq).find(probe) >= 0:
        rotated = _rotate_record(record, idx)
        if verbose:
            print(f"Rotated to match reference origin (offset {idx}).")
        return rotated
    # 反向互补
    rc = str(Seq(seq).reverse_complement())
    if (rc + rc).find(probe) >= 0:
        rc_rec = SeqRecord(Seq(rc), id=record.id, name=record.name,
                           description=record.description)
        rc_rec.annotations = dict(record.annotations)
        # 反向互补后 feature 坐标需翻转
        L = len(seq)
        for feat in record.features:
            parts = []
            for part in feat.location.parts:
                ns = L - int(part.end)
                ne = L - int(part.start)
                st = None if part.strand is None else -part.strand
                parts.append(FeatureLocation(ns, ne, st))
            loc = parts[0] if len(parts) == 1 else CompoundLocation(parts)
            nf = SeqFeature(loc, type=feat.type); nf.qualifiers = dict(feat.qualifiers)
            rc_rec.features.append(nf)
        _, idx = _rotate_seq_to(rc, probe)
        if verbose:
            print(f"Reverse-complemented and rotated to match reference (offset {idx}).")
        return _rotate_record(rc_rec, idx)
    if verbose:
        print("[warn] 未能在参考里定位组装序列，跳过旋转对齐。")
    return record


# ======================================================================
# Feature Map 生成与区间碰撞检测（供 Mott + Kadane 比对脚本调用）
# ======================================================================
def _loc_segments(location, L):
    """把（可能跨环的）FeatureLocation 转成 1-based 闭区间段列表。"""
    segs = []
    for part in location.parts:
        s = int(part.start) + 1
        e = int(part.end)
        if e >= s:
            segs.append({"start": s, "end": e})
    return segs


def build_feature_map(record):
    """由最终 SeqRecord 生成 Feature Map（可 JSON 序列化）。

    结构：
      {
        "reference_name": str, "length": int, "topology": "circular",
        "regions":  [ {name, role, segments:[{start,end}]} ],   # 四大区间（碰撞检测主用）
        "att_scars":[ {name, start, end} ],                      # 四个 attB 疤痕
        "features": [ {name, type, source, segments:[{start,end}], strand} ]  # 细粒度元件
      }
    坐标均为 1-based 闭区间，直接对应 batch_align.py 报告里的参考坐标。
    """
    L = len(record.seq)
    regions, att_scars, feats = [], [], []
    for f in record.features:
        label = _label_of(f)
        segs = _loc_segments(f.location, L)
        note = " ".join(f.qualifiers.get("note", []))
        if "gateway_region" in note:
            regions.append({
                "name": label,
                "role": f.qualifiers.get("region_role", [label])[0],
                "segments": segs,
            })
        elif "attB scar" in note or label.startswith("attB"):
            if segs:
                att_scars.append({"name": label, "start": segs[0]["start"], "end": segs[-1]["end"]})
        else:
            feats.append({
                "name": label,
                "type": f.type,
                "source": f.qualifiers.get("source_plasmid", [""])[0],
                "strand": f.location.strand,
                "segments": segs,
            })
    return {
        "reference_name": record.id,
        "length": L,
        "topology": record.annotations.get("topology", "circular"),
        "regions": regions,
        "att_scars": att_scars,
        "features": feats,
    }


def _pos_in_segments(pos, segments):
    return any(s["start"] <= pos <= s["end"] for s in segments)


def locate_feature(feature_map, pos):
    """区间碰撞检测：给定 1-based 参考坐标 pos，返回它落在哪些元件里。

    返回 dict：
      {"region": "5' Element (sox10 promoter)",   # 四大区间中的归属（必有其一）
       "att_scar": "attB1" or None,               # 是否恰好落在某个 attB 疤痕
       "features": ["sox10 promoter", ...]}        # 命中的细粒度元件（可能多个/为空）
    供 Mott + Kadane 比对脚本在报告突变时调用，准确说明“突变落在哪个片段”。
    """
    region_hit = None
    for reg in feature_map.get("regions", []):
        if _pos_in_segments(pos, reg["segments"]):
            region_hit = reg["name"]
            break
    scar_hit = None
    for sc in feature_map.get("att_scars", []):
        if sc["start"] <= pos <= sc["end"]:
            scar_hit = sc["name"]
            break
    feat_hits = [f["name"] for f in feature_map.get("features", [])
                 if _pos_in_segments(pos, f["segments"])]
    return {"region": region_hit, "att_scar": scar_hit, "features": feat_hits}


def describe_position(feature_map, pos):
    """把 locate_feature 的结果拼成一句人类可读的说明，供报告直接引用。"""
    hit = locate_feature(feature_map, pos)
    bits = []
    if hit["region"]:
        bits.append(hit["region"])
    if hit["att_scar"]:
        bits.append(f"att scar {hit['att_scar']}")
    if hit["features"]:
        bits.append("in " + ", ".join(hit["features"]))
    return "; ".join(bits) if bits else "unannotated region"


# ======================================================================
# 输入文件的智能启发式匹配（方案 B）
# ======================================================================
def _score_role(fname, role):
    """给文件名对某个角色打分：命中关键字越多、越靠前，分越高。"""
    low = fname.lower()
    score = 0
    for i, kw in enumerate(ROLE_KEYWORDS[role]):
        if kw in low:
            score += 100 - i  # 靠前关键字权重更高
    return score


def auto_assign_roles(folder):
    """扫描 folder 下的 .dna/.gb/.gbk/.fasta，按文件名关键字分配 4 个角色。

    返回 {"p5e":path, "pme":path, "p3e":path, "pdest":path}，无法唯一确定时抛错。
    采用贪心：为得分矩阵里最高的 (文件,角色) 逐一指派，直到 4 个角色都到位。
    """
    exts = ("*.dna", "*.gb", "*.gbk", "*.genbank", "*.fasta", "*.fa")
    files = sorted({p for e in exts for p in glob.glob(os.path.join(folder, e))})
    if not files:
        raise FileNotFoundError(f"目录下未找到任何 .dna/.gb/.fasta 文件：{folder}")

    # 打分矩阵
    scored = []
    for path in files:
        fname = os.path.basename(path)
        for role in ROLE_KEYWORDS:
            s = _score_role(fname, role)
            if s > 0:
                scored.append((s, role, path))
    scored.sort(reverse=True)

    assign = {}
    used_files = set()
    for s, role, path in scored:
        if role in assign or path in used_files:
            continue
        assign[role] = path
        used_files.add(path)

    missing = [r for r in ("p5e", "pme", "p3e", "pdest") if r not in assign]
    if missing:
        listing = "\n".join(f"    - {os.path.basename(p)}" for p in files)
        raise ValueError(
            f"无法自动分配角色：缺少 {missing}。\n  目录中的文件：\n{listing}\n"
            f"  请改用命令行显式指定：--p5e/--pme/--p3e/--pdest")
    return assign


# ======================================================================
# 输出
# ======================================================================
def write_outputs(record, out_dir, basename="Final_Ref", verbose=True):
    """写出 Final_Ref.fasta、Final_Ref.gb、feature_map.json，返回三者路径。"""
    fasta_path = os.path.join(out_dir, f"{basename}.fasta")
    gb_path = os.path.join(out_dir, f"{basename}.gb")
    json_path = os.path.join(out_dir, "feature_map.json")

    # FASTA：直接作为 batch_align.py 的参考序列
    with open(fasta_path, "w", encoding="utf-8") as fh:
        seq = str(record.seq)
        fh.write(f">{record.id} {record.description}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")

    # GenBank：带元件注释，可导入 SnapGene 人眼核对
    try:
        rec_for_gb = record[:]  # 浅拷贝（携带 features/annotations）
        rec_for_gb.id = record.id
        rec_for_gb.name = (record.name or record.id)[:16]  # GenBank LOCUS 名限长
        rec_for_gb.description = record.description
        rec_for_gb.annotations = dict(record.annotations)
        rec_for_gb.annotations.setdefault("molecule_type", "ds-DNA")
        rec_for_gb.annotations["topology"] = record.annotations.get("topology", "circular")
        # feature_map 是自定义字段，写 GenBank 前移除，避免序列化报错
        rec_for_gb.annotations.pop("feature_map", None)
        # 清洗非 ASCII 字符（如 mTurquoise2 的 ™），GenBank 只接受 ASCII
        for f in rec_for_gb.features:
            for k, vals in list(f.qualifiers.items()):
                f.qualifiers[k] = [str(v).encode("ascii", "ignore").decode("ascii")
                                   for v in vals]
        # 显式用 utf-8 句柄，避开 Windows 默认 gbk 编码
        with open(gb_path, "w", encoding="utf-8") as gh:
            SeqIO.write(rec_for_gb, gh, "genbank")
    except Exception as e:
        gb_path = None
        if verbose:
            print(f"[warn] 写 GenBank 失败（不影响主流程）：{e}")

    # Feature Map JSON
    fmap = record.annotations.get("feature_map") or build_feature_map(record)
    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(fmap, fh, ensure_ascii=False, indent=2)

    if verbose:
        print("\nOutputs written:")
        print(f"  [FASTA] {fasta_path}")
        if gb_path:
            print(f"  [GenBank] {gb_path}")
        print(f"  [FeatureMap] {json_path}")
    return fasta_path, gb_path, json_path


def validate_against(record, ref_path, verbose=True):
    """把组装结果与一条已知参考做【环状】一致性校验（旋转/反向互补不敏感）。"""
    ref = str(load_record(ref_path).seq).upper()
    seq = str(record.seq).upper()
    if len(seq) != len(ref):
        print(f"[VALIDATE] 长度不同：组装 {len(seq)} bp vs 参考 {len(ref)} bp  -> 不一致")
        return False
    dbl = seq + seq
    rc = str(Seq(seq).reverse_complement())
    dbl_rc = rc + rc
    ok = ref in dbl or ref in dbl_rc
    if verbose:
        if ok:
            where = "forward" if ref in dbl else "reverse-complement"
            print(f"[VALIDATE] 组装序列与参考【100% 一致】（环状对齐，{where}）。")
        else:
            print(f"[VALIDATE] 长度相同但序列不一致，请人工核对 att 位点方向/取材。")
    return ok


# ======================================================================
# 命令行入口
# ======================================================================
def main():
    parser = argparse.ArgumentParser(
        description="基于 att 位点精准切割的 MultiSite Gateway LR 克隆模拟器")
    parser.add_argument("--p5e", help="5' Entry clone (p5E) 文件路径")
    parser.add_argument("--pme", help="Middle Entry clone (pME) 文件路径")
    parser.add_argument("--p3e", help="3' Entry clone (p3E) 文件路径")
    parser.add_argument("--pdest", help="Destination vector (pDest) 文件路径")
    parser.add_argument("-i", "--input-dir", default=None,
                        help="自动扫描该目录并按文件名启发式分配 4 个角色（默认: ./input 或 ./inputs）")
    parser.add_argument("-o", "--out-dir", default=".", help="输出目录（默认: 当前目录）")
    parser.add_argument("-n", "--name", default="Final_Ref", help="最终质粒名称/文件前缀")
    parser.add_argument("--match-reference", default=None,
                        help="把最终质粒旋转/翻转到与该参考文件相同的起点朝向（无缝替换旧参考）")
    parser.add_argument("--validate", default=None,
                        help="与已知参考做环状一致性校验（如 standard.fasta）")
    parser.add_argument("-q", "--quiet", action="store_true", help="减少日志输出")
    args = parser.parse_args()

    verbose = not args.quiet

    # 决定 4 个输入文件：优先显式参数；否则自动扫描目录（方案 B）
    explicit = [args.p5e, args.pme, args.p3e, args.pdest]
    if all(explicit):
        roles = {"p5e": args.p5e, "pme": args.pme, "p3e": args.p3e, "pdest": args.pdest}
    elif any(explicit):
        sys.exit("[Error] --p5e/--pme/--p3e/--pdest 要么全部指定，要么全部省略（改用自动扫描）。")
    else:
        folder = args.input_dir
        if folder is None:
            for cand in ("input", "inputs"):
                if os.path.isdir(cand):
                    folder = cand
                    break
        if folder is None or not os.path.isdir(folder):
            sys.exit("[Error] 未指定输入，且未找到 ./input 或 ./inputs 目录。\n"
                     "        请用 -i 指定目录，或用 --p5e/--pme/--p3e/--pdest 显式传入。")
        if verbose:
            print(f"Auto-scanning folder: {os.path.abspath(folder)}")
        roles = auto_assign_roles(folder)
        if verbose:
            print("Heuristic role assignment:")
            for r in ("p5e", "pme", "p3e", "pdest"):
                print(f"  {r:6s} -> {os.path.basename(roles[r])}")

    record = generate_gateway_reference(
        roles["p5e"], roles["pme"], roles["p3e"], roles["pdest"],
        name=args.name, match_reference=args.match_reference, verbose=verbose)

    os.makedirs(args.out_dir, exist_ok=True)
    write_outputs(record, args.out_dir, basename=args.name, verbose=verbose)

    if args.validate:
        validate_against(record, args.validate, verbose=verbose)


if __name__ == "__main__":
    main()
