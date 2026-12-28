# -*- coding: utf-8 -*-
# downsample_plan.py — 计算 WES 下采样条数（v8.12: 新增非随机 head 模式）
#
# 定义（与 README / 网页报告一致）:
#   目标碱基数 target_bases = proCov_bed 合并区间总大小（重叠只算一次）× downsample_depth
#
# 两种模式:
#   1) random（默认, v8.4 固定条数）:
#       各文库按自身原始总碱基折算抽样 read 对数:
#         n_pairs = round(target_bases / raw_bases × raw_pairs)
#       读长均一的文库间, 下采样后的 reads 数严格一致, 碱基数也随之严格一致
#       （消除按比例伯努利抽样的随机涨落）。判定:
#         raw_bases <= target_bases -> n_pairs=raw_pairs, low_data（原始数据不足, 保留全部）
#         否则                       -> n_pairs<raw_pairs, downsampled
#   2) head（v8.12 新增, 非随机「取前 N 条」, 配合 random_downsample=false）:
#       无需原始计数, 直接按读长折算:
#         n_pairs = round(target_bases / (2 × read_length))
#       flag=head_truncated, raw_* 三列为空（未统计）。用于大幅提速的预览/调试场景,
#       受测序排序影响、非无偏抽样, 不建议正式评估使用。
#   est_depth_used = 实际使用碱基量的等效深度（与目标深度同口径）:
#     random: min(raw_bases, target_bases) / bed_bases
#     head  : (n_pairs × 2 × read_length) / bed_bases
#
# 输入/输出:
#   --out-npairs : 单行文本, 抽样 read 对数（整数; random 模式下 >=raw_pairs 时 task 内直接软链）
#   --out-stats  : {sample}.ds_stats.tsv, 单行 TSV（ds_pairs/ds_reads/ds_bases
#                  三列由 DownsampleFq task 在实际抽样后回填）
#
# Usage:
#   # 随机模式
#   python downsample_plan.py --sample S1 --raw-pairs 90000000 \
#       --raw-bases 27000000000 --bed-bases 30000000 --target-depth 100 \
#       --out-npairs npairs.txt --out-stats S1.ds_stats.tsv
#   # 非随机 head 模式
#   python downsample_plan.py --sample S1 --mode head --read-length 150 \
#       --bed-bases 30000000 --target-depth 100 \
#       --out-npairs npairs.txt --out-stats S1.ds_stats.tsv

import argparse
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--mode", default="random", choices=["random", "head"],
                    help="random=按原始总碱基等比例折算固定条数(默认); "
                         "head=按读长直接算条数(非随机取前N对, 跳过原始计数)")
    ap.add_argument("--raw-pairs", type=int, default=0,
                    help="原始 R1+R2 总对数（random 模式必需, 精确统计）")
    ap.add_argument("--raw-bases", type=int, default=0,
                    help="原始 R1+R2 总碱基数（random 模式必需, 精确统计）")
    ap.add_argument("--read-length", type=int, default=0,
                    help="单端读长（head 模式必需, DownsampleFq 取首条 read 序列长获得）")
    ap.add_argument("--bed-bases", type=int, required=True,
                    help="proCov_bed 合并区间总大小（重叠只算一次）")
    ap.add_argument("--target-depth", type=float, required=True,
                    help="目标碱基深度（downsample_depth）")
    ap.add_argument("--out-npairs", required=True)
    ap.add_argument("--out-stats", required=True)
    args = ap.parse_args()

    if args.bed_bases <= 0:
        sys.exit("[downsample_plan] bed_bases 必须 > 0（proCov_bed 合并区间大小异常）")

    target_bases = int(round(args.bed_bases * args.target_depth))

    if args.mode == "head":
        # ---- 非随机「取前 N 条」模式: 跳过原始计数, 直接按读长折算 ----
        if args.read_length <= 0:
            sys.exit("[downsample_plan] head 模式 read_length 必须 > 0")
        # 目标碱基 ÷ 每条配对(2×读长) = 配对条数, 至少 1 对
        n_pairs = max(1, int(round(target_bases / (2.0 * args.read_length))))
        flag = "head_truncated"
        # 未做原始统计, raw 三列留空（报告对应列显示为空）
        raw_pairs = raw_reads = raw_bases = ""
        est_depth_used = (n_pairs * 2 * args.read_length) / args.bed_bases
    else:
        # ---- 随机模式（默认）: 需要精确原始统计 ----
        if args.raw_pairs <= 0 or args.raw_bases <= 0:
            sys.exit("[downsample_plan] random 模式 raw_pairs/raw_bases 必须 > 0"
                     "（原始 fastq 统计失败？）")
        if args.raw_bases <= target_bases:
            n_pairs = args.raw_pairs
            flag = "low_data"          # 原始总碱基不足目标碱基量, 保留全部数据
        else:
            # 固定条数: 目标碱基占比 × 原始对数, 四舍五入到整数对
            n_pairs = int(round(target_bases / args.raw_bases * args.raw_pairs))
            n_pairs = max(1, min(n_pairs, args.raw_pairs))
            flag = "downsampled"
        raw_pairs = args.raw_pairs
        raw_reads = 2 * args.raw_pairs
        raw_bases = args.raw_bases
        est_depth_used = min(args.raw_bases, target_bases) / args.bed_bases

    with open(args.out_npairs, "w") as f:
        f.write(f"{n_pairs}\n")

    cols = ["sample", "raw_pairs", "raw_reads", "raw_bases", "bed_bases",
            "target_depth", "target_bases", "n_pairs", "flag", "est_depth_used"]
    vals = [args.sample, str(raw_pairs), str(raw_reads), str(raw_bases),
            str(args.bed_bases), f"{args.target_depth:g}",
            str(target_bases), str(n_pairs), flag, f"{est_depth_used:.2f}"]
    with open(args.out_stats, "w") as f:
        f.write("\t".join(cols) + "\n")
        f.write("\t".join(vals) + "\n")

    print(f"[downsample_plan] {args.sample}: mode={args.mode}, "
          f"bed_bases={args.bed_bases}, target={args.target_depth:g}X "
          f"({target_bases} bases) -> n_pairs={n_pairs} ({flag}), "
          f"est_depth_used={est_depth_used:.1f}X")


if __name__ == "__main__":
    main()
