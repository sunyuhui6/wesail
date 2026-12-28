# -*- coding: utf-8 -*-
# bed_merged_size.py — 计算 bed 文件合并区间总大小（重叠区域只算一次）
#
# v8.1 下采样深度定义的基准量：
#   目标碱基数 = bed_merged_size(proCov_bed) × downsample_depth
#
# 与 aggregate_mosdepth.py 同一套合并语义：按 chrom 排序后扫描合并
# 重叠/相接（bed 半开区间 [start,end)：next.start <= cur.end 即合并）。
#
# Usage: python bed_merged_size.py proCov.bed
# 输出: 单行整数（合并后总碱基数）

import sys


def merged_bed_size(path):
    ivs = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            if e > s:
                ivs.setdefault(p[0], []).append((s, e))
    total = 0
    for chrom, segs in ivs.items():
        segs.sort()
        cs, ce = segs[0]
        for s, e in segs[1:]:
            if s <= ce:                  # 重叠或相接（半开区间）-> 合并
                ce = max(ce, e)
            else:
                total += ce - cs
                cs, ce = s, e
        total += ce - cs
    return total


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python bed_merged_size.py <in.bed>")
    print(merged_bed_size(sys.argv[1]))
