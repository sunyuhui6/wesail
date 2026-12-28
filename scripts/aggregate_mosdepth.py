# -*- coding: utf-8 -*-
# aggregate_mosdepth.py — 从 mosdepth per-base 输出聚合 tarCov 区间的深度/覆盖度/均一性
#
# 方法:
#   1) 读取 tarCov.bed，按染色体合并重叠区间（并集），写临时合并 bed；
#   2) tabix 按合并 bed 抽取 per-base.bed.gz 的区间段（chr start end depth）;
#      注意: tabix -R 不做边界裁剪，返回的是整条 mosdepth run 记录，且同一条
#      run 横跨多个区间时会被重复返回（相邻）——必须裁剪 + 相邻去重，否则横跨
#      靶区间的 0 深度 run 会整条计入分母，导致深度/覆盖度严重偏低（v7.0 bug）;
#   3) 两遍流式聚合（每段只统计与 bed 并集重叠的部分）:
#      pass1: 累计总深度/总碱基 -> 平均深度 mean_depth;
#      pass2: 按阈值统计覆盖广度(>=1/4/10/20/30/100X)与均一性
#             Uniformity(>0.2t) = 深度 >= 0.2*mean_depth 的靶区碱基占比;
#   4) 同时输出 0..500X 深度直方图（供 HTML 报告绘制深度分布曲线）。
#
# 输出:
#   {prefix}.coverage.summary.tsv : sample, mean_depth, cov_1X, cov_4X, cov_10X,
#                                   cov_20X, cov_30X, cov_100X, uniformity_0.2t
#   {prefix}.depth_hist.tsv       : depth(0..500+), bases
#
# Usage:
#   python aggregate_mosdepth.py --per-base sample.per-base.bed.gz \
#       --bed tarCov.bed --sample S1 --prefix S1 [--thresholds 1,4,10,20,30,100]

import argparse
import os
import subprocess
import sys
import tempfile
from bisect import bisect_right
from collections import defaultdict

HIST_MAX = 500


def load_merged_bed(bed_path):
    """读取 bed（3 列及以上），按染色体排序并合并重叠区间。

    返回 {chrom: (starts, ends)}，starts/ends 升序、互不重叠。
    """
    raw = defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                raw[p[0]].append((int(p[1]), int(p[2])))
            except ValueError:
                continue
    merged = {}
    for chrom, ivs in raw.items():
        ivs.sort()
        starts, ends = [], []
        for s, e in ivs:
            if ends and s <= ends[-1]:
                if e > ends[-1]:
                    ends[-1] = e
            else:
                starts.append(s)
                ends.append(e)
        merged[chrom] = (starts, ends)
    return merged


def make_clipper(merged):
    """返回 clip(chrom, s, e) -> 区间 [s,e) 与 bed 并集的重叠总长度。"""
    def clip(chrom, s, e):
        iv = merged.get(chrom)
        if iv is None:
            return 0
        starts, ends = iv
        j = bisect_right(ends, s)          # 第一个 end > s 的区间
        total = 0
        n = len(starts)
        while j < n and starts[j] < e:
            total += min(ends[j], e) - max(starts[j], s)
            j += 1
        return total
    return clip


def stream_segments(per_base_gz, bed):
    """tabix -R 抽取与 bed 重叠的 per-base 记录（整条 run，未裁剪）。

    同一条 run 横跨多个 bed 区间时 tabix 会重复返回（相邻出现），此处做相邻去重。
    """
    p = subprocess.Popen(["tabix", per_base_gz, "-R", bed],
                         stdout=subprocess.PIPE, text=True)
    prev = None
    for line in p.stdout:
        c, s, e, d = line.rstrip("\n").split("\t")[:4]
        rec = (c, int(s), int(e), int(d))
        if rec == prev:
            continue
        prev = rec
        yield rec
    p.wait()
    if p.returncode != 0:
        sys.exit(f"[error] tabix 抽取失败: {per_base_gz} (需要 .tbi 索引)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-base", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--thresholds", default="1,4,10,20,30,100")
    args = ap.parse_args()
    thresholds = sorted(int(t) for t in args.thresholds.split(","))

    merged = load_merged_bed(args.bed)
    clip = make_clipper(merged)

    # 合并后的 bed 供 tabix -R 使用：区间互不重叠，可减少同一 run 的重复返回
    tmp = tempfile.NamedTemporaryFile("w", suffix=".bed",
                                      prefix="agg_mosdepth_", delete=False)
    try:
        with tmp:
            for chrom in merged:
                starts, ends = merged[chrom]
                for s, e in zip(starts, ends):
                    tmp.write(f"{chrom}\t{s}\t{e}\n")

        # ---- pass 1: mean depth + total target bases（只统计 bed 内部分）----
        total_bases = 0
        total_depth = 0
        for c, s, e, d in stream_segments(args.per_base, tmp.name):
            n = clip(c, s, e)
            if n == 0:
                continue
            total_bases += n
            total_depth += d * n
        if total_bases == 0:
            sys.exit("[error] 靶区内没有任何碱基，请检查 bed 与 per-base 文件")
        mean_depth = total_depth / total_bases

        # ---- pass 2: breadth + uniformity + histogram ----
        breadth = {t: 0 for t in thresholds}
        uni_cut = 0.2 * mean_depth
        uni_bases = 0
        hist = defaultdict(int)
        for c, s, e, d in stream_segments(args.per_base, tmp.name):
            n = clip(c, s, e)
            if n == 0:
                continue
            for t in thresholds:
                if d >= t:
                    breadth[t] += n
            if d >= uni_cut:
                uni_bases += n
            hist[min(d, HIST_MAX)] += n
    finally:
        os.unlink(tmp.name)

    with open(f"{args.prefix}.coverage.summary.tsv", "w") as f:
        cols = ["sample", "mean_depth"] + [f"cov_{t}X" for t in thresholds] + ["uniformity_0.2t"]
        f.write("\t".join(cols) + "\n")
        vals = [args.sample, f"{mean_depth:.4f}"] + \
               [f"{breadth[t] / total_bases:.6f}" for t in thresholds] + \
               [f"{uni_bases / total_bases:.6f}"]
        f.write("\t".join(vals) + "\n")

    with open(f"{args.prefix}.depth_hist.tsv", "w") as f:
        f.write("depth\tbases\n")
        for d in range(HIST_MAX + 1):
            f.write(f"{d}\t{hist.get(d, 0)}\n")

    print(f"[aggregate_mosdepth] {args.sample}: mean={mean_depth:.2f}X, "
          f"cov20X={breadth.get(20, 0) / total_bases:.4f}, uni0.2t={uni_bases / total_bases:.4f}")


if __name__ == "__main__":
    main()
