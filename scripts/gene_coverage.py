#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# gene_coverage.py — 重点基因覆盖度统计（v8.8）
#
# 基于「变异检测前」的去重 BAM（dedup.bam），对 gene.list 中的基因做分区覆盖度统计。
# 这是模块 6「重点基因展示」的数据生产端，每样本跑一次，产出单样本 TSV，
# 再由 make_report.py 聚合出 heatmap / Excel sheet / HTML 模块 6。
#
# 分区 feature（与 GTF 注释 + 基因结构对应，6 类）：
#   gene_body  = 该基因所有转录本（transcript 行）在每个染色体上的最小-最大跨度并集
#                （即"总体"覆盖度口径：整个基因区间，含 intron）
#   cds        = feature == "CDS" 的区间并集（编码区）
#   5utr       = feature == "5UTR" 的区间并集
#   3utr       = feature == "3UTR" 的区间并集
#   non-coding = 非编码转录本（transcript_id 以 "NR_" 开头）的 exon 并集
#                （lncRNA / 假基因等非编码 RNA 的外显子区域）
#   intron     = gene_body - 所有 exon 的并集（内含子）
#
# 有效覆盖率定义（"有效" = 该碱基被覆盖深度超过阈值）：
#   pct_gt0  = 深度 > 0  的碱基数 / 区域总碱基数 × 100%   （"大于 0" 阈值）
#   pct_gt20 = 深度 > 20 的碱基数 / 区域总碱基数 × 100%   （"大于 20" 阈值）
#   两个阈值都输出；下游 heatmap 分别用 pct_gt0 / pct_gt20 画图，
#   Excel sheet 各 feature 统一用 >0（CDS 额外多一张 >20），与需求一一对应。
#
# 依赖：pysam / numpy（镜像已内置）。
# 输出：{sample}.gene_coverage.tsv，列：
#   gene  feature  total_bases  bases_gt0  bases_gt20  pct_gt0  pct_gt20

import argparse
import gzip
import sys

# 注意: numpy / pysam 延迟到用到的函数内再 import，便于本地单独测试 GTF 解析逻辑
# （镜像已内置两者，运行不受影响）

FEATURES = ["gene_body", "cds", "intron", "5utr", "3utr", "non-coding"]

# 只统计主染色体（BAM 只会比对到这些；alt/random/decoy contig 如 chr5_KI270897v1_alt
# 不会命中任何 read，混入会稀释覆盖度）。支持 chr 前缀有无两种命名。
_PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y", "M", "MT"}


def _is_primary(chrom):
    c = chrom[3:] if chrom.startswith("chr") else chrom
    return c in _PRIMARY


def parse_gene_list(path):
    """读取 gene.list（每行一个基因名），去重保序"""
    genes, seen = [], set()
    with open(path, encoding="utf-8") as f:
        for line in f:
            g = line.strip()
            if g and g not in seen:
                seen.add(g)
                genes.append(g)
    return genes


def _parse_attrs(s):
    # 注意: refGene GTF 的 transcript 行里 transcript_id 与 gene_name 之间是两个空格,
    # 不能用 split("; ")（会把前导空格留进 token 导致 key 解析失败）, 故按 ";" 分割后再 strip
    d = {}
    for tok in s.strip().rstrip(";").split(";"):
        tok = tok.strip()
        if not tok:
            continue
        k, _, v = tok.partition(" ")
        d[k.strip()] = v.strip().strip('"')
    return d


def load_regions(gtf_path, gene_set):
    """从 GTF 提取目标基因的 feature 区间（1-based 闭合坐标）。
    返回 {gene: {feature: [(chrom, start, end), ...]}}"""
    exons, cds, utr5, utr3, nc, tx_span = {}, {}, {}, {}, {}, {}

    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            chrom, _, feat, start, end = cols[0], cols[1], cols[2], cols[3], cols[4]
            if not _is_primary(chrom):
                continue
            a = _parse_attrs(cols[8])
            gname = a.get("gene_name", "")
            if gname not in gene_set:
                continue
            try:
                start, end = int(start), int(end)
            except ValueError:
                continue
            txid = a.get("transcript_id", "")
            if feat == "exon":
                exons.setdefault(gname, []).append((chrom, start, end))
                if txid.startswith("NR_"):
                    nc.setdefault(gname, []).append((chrom, start, end))
            elif feat == "CDS":
                cds.setdefault(gname, []).append((chrom, start, end))
            elif feat == "5UTR":
                utr5.setdefault(gname, []).append((chrom, start, end))
            elif feat == "3UTR":
                utr3.setdefault(gname, []).append((chrom, start, end))
            elif feat == "transcript":
                tx_span.setdefault(gname, []).append((chrom, start, end))

    result = {}
    for gene in gene_set:
        regions = {f: [] for f in FEATURES}
        # gene_body = 所有转录本跨度的并集（区间合并，保留不连续的多 locus 注释，
        # 如 SMN1 在 chr5 上有两段分离的重复拷贝，不取 min-max 大跨度）
        regions["gene_body"] = _merge(tx_span.get(gene, []))
        regions["cds"] = _merge(cds.get(gene, []))
        regions["5utr"] = _merge(utr5.get(gene, []))
        regions["3utr"] = _merge(utr3.get(gene, []))
        regions["non-coding"] = _merge(nc.get(gene, []))
        ex = _merge(exons.get(gene, []))
        regions["intron"] = _subtract(regions["gene_body"], ex)
        result[gene] = regions
    return result


def _merge(regions):
    """合并重叠/相邻区间（1-based 闭合），按 (chrom, start) 排序"""
    if not regions:
        return []
    by_chrom = {}
    for chrom, s, e in regions:
        by_chrom.setdefault(chrom, []).append((s, e))
    out = []
    for chrom, lst in by_chrom.items():
        lst.sort()
        cur_s, cur_e = lst[0]
        for s, e in lst[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                out.append((chrom, cur_s, cur_e))
                cur_s, cur_e = s, e
        out.append((chrom, cur_s, cur_e))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def _subtract(body, exons):
    """body - exons（两者均为已合并的 (chrom, s, e) 列表）"""
    body_by_chrom, ex_by_chrom = {}, {}
    for chrom, s, e in body:
        body_by_chrom.setdefault(chrom, []).append((s, e))
    for chrom, s, e in exons:
        ex_by_chrom.setdefault(chrom, []).append((s, e))
    out = []
    for chrom, blist in body_by_chrom.items():
        elist = sorted(ex_by_chrom.get(chrom, []))
        for bs, be in blist:
            cur = bs
            for es, ee in elist:
                if ee < cur:
                    continue
                if es > be:
                    break
                if es > cur:
                    out.append((chrom, cur, es - 1))
                cur = max(cur, ee + 1)
                if cur > be:
                    break
            if cur <= be:
                out.append((chrom, cur, be))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def region_depth(bam, chrom, start, end):
    """统计区间内 (total_bases, bases_gt0, bases_gt20)。start/end 为 1-based 闭合"""
    import numpy as np
    s0, e0 = start - 1, end  # pysam 0-based 半开 [s0, e0)
    a, c, g, t = bam.count_coverage(chrom, s0, e0, quality_threshold=0)
    a = np.asarray(a, dtype=np.int64)
    c = np.asarray(c, dtype=np.int64)
    g = np.asarray(g, dtype=np.int64)
    t = np.asarray(t, dtype=np.int64)
    d = a + c + g + t
    total = int(d.size)
    gt0 = int((d > 0).sum())
    gt20 = int((d > 20).sum())
    return total, gt0, gt20


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--gene-list", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    genes = parse_gene_list(args.gene_list)
    regions = load_regions(args.gtf, set(genes))

    import pysam
    bam = pysam.AlignmentFile(args.bam, "rb")
    try:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write("gene\tfeature\ttotal_bases\tbases_gt0\tbases_gt20\tpct_gt0\tpct_gt20\n")
            for gene in genes:
                r = regions.get(gene)
                if not r or not r.get("gene_body"):
                    sys.stderr.write(
                        f"[gene_coverage] WARNING: gene {gene} 在 GTF 中无主染色体注释，已跳过\n")
                    continue
                for feat in FEATURES:
                    t = g0 = g20 = 0
                    for chrom, s, e in r[feat]:
                        try:
                            tt, gg0, gg20 = region_depth(bam, chrom, s, e)
                        except Exception as ex:
                            sys.stderr.write(
                                f"[gene_coverage] WARNING: {gene}/{feat} "
                                f"{chrom}:{s}-{e} 统计失败已跳过: {ex}\n")
                            continue
                        t += tt
                        g0 += gg0
                        g20 += gg20
                    p0 = round(g0 / t * 100, 4) if t else 0.0
                    p20 = round(g20 / t * 100, 4) if t else 0.0
                    f.write(f"{gene}\t{feat}\t{t}\t{g0}\t{g20}\t{p0}\t{p20}\n")
    finally:
        bam.close()
    print(f"[gene_coverage] {args.out} done ({len(genes)} genes)")


if __name__ == "__main__":
    main()
