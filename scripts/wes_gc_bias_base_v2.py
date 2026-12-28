# -*- coding: utf-8 -*-
import pysam
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
import sys
import os

class BaseCoverageGcBiasCalculator:
    def __init__(self, bam_path, fasta_path, bed_path, window_size=100, keep_duplicates=False):
        """
        初始化计算器
        :param bam_path: BAM 文件路径
        :param fasta_path: 参考基因组 FASTA 文件路径
        :param bed_path: 目标区域 BED 文件路径
        :param window_size: 滑动窗口大小 (默认 100bp)
        :param keep_duplicates: 是否保留重复 reads (默认 False，即去重)
        """
        self.bam_path = bam_path
        self.fasta_path = fasta_path
        self.bed_path = bed_path
        self.window_size = window_size
        self.keep_duplicates = keep_duplicates
        
        # --- 核心统计数组 ---
        self.windows_by_gc = np.zeros(101, dtype=np.int64)
        # v8.4: 覆盖碱基按 read1/read2 分别统计（MegaBOLT Separation 口径:
        # AT_1/AT_2 = R1/R2 低 GC(GC<40%) dropout, GC_1/GC_2 = R1/R2 高 GC(GC>50%) dropout）;
        # bases_covered_by_gc 为两者合计（AT/GC_Dropout 二分与归一化曲线沿用）
        self.bases_covered_by_gc = np.zeros(101, dtype=np.int64)
        self.bases_r1_by_gc = np.zeros(101, dtype=np.int64)
        self.bases_r2_by_gc = np.zeros(101, dtype=np.int64)
        
        # --- 缓存与索引 ---
        self.target_intervals = defaultdict(list)
        self.gc_cache = {}
        self.valid_windows_map = defaultdict(list)

    def load_bed(self):
        """解析 BED 文件，加载目标区域区间，并自动合并重叠部分"""
        print(f"[1/6] Loading BED file: {self.bed_path}")
        try:
            df = pd.read_csv(self.bed_path, sep='\t', header=None, usecols=[0, 1, 2], 
                         names=['chrom', 'start', 'end'], dtype={'chrom': str})
        
            self.target_intervals.clear()
        
            for chrom, group in df.groupby('chrom'):
                sorted_intervals = sorted(zip(group['start'], group['end']))
                merged = []
                for start, end in sorted_intervals:
                    if not merged or merged[-1][1] < start:
                        merged.append((start, end))
                    else:
                        merged[-1] = (merged[-1][0], max(merged[-1][1], end))
                self.target_intervals[chrom] = merged
            
            print(f" Loaded and merged intervals for {len(self.target_intervals)} chromosomes.")
        
        except Exception as e:
            print(f" Error loading BED: {e}")
            sys.exit(1)

    def compute_gc_array(self, chrom, seq):
        """
        计算指定染色体序列的 GC 含量数组和 N 碱基计数数组
        :return: (gc_array, n_count_array)
        """
        if chrom in self.gc_cache:
            return self.gc_cache[chrom]
            
        seq_len = len(seq)
        gc_array = np.full(seq_len, -1, dtype=np.int8)
        n_count_array = np.zeros(seq_len, dtype=np.int8)
        
        if seq_len < self.window_size:
            self.gc_cache[chrom] = (gc_array, n_count_array)
            return gc_array, n_count_array

        seq_upper = seq.upper()
        is_gc = np.fromiter((1 if b in 'GC' else 0 for b in seq_upper), dtype=np.int8, count=seq_len)
        is_n = np.fromiter((1 if b == 'N' else 0 for b in seq_upper), dtype=np.int8, count=seq_len)
        
        cumsum_gc = np.concatenate([[0], np.cumsum(is_gc)])
        cumsum_n = np.concatenate([[0], np.cumsum(is_n)])
        
        window_sums_gc = cumsum_gc[self.window_size:] - cumsum_gc[:-self.window_size]
        window_sums_n = cumsum_n[self.window_size:] - cumsum_n[:-self.window_size]
        
        gc_percentages = np.round((window_sums_gc / self.window_size) * 100).astype(np.int8)
        
        valid_len = len(gc_percentages)
        gc_array[:valid_len] = gc_percentages
        n_count_array[:valid_len] = window_sums_n
        
        self.gc_cache[chrom] = (gc_array, n_count_array)
        return gc_array, n_count_array

    def build_valid_windows(self):
        """构建有效窗口映射表（过滤 N > 4）"""
        print(f"[2/6] Building valid windows map (Filtering N > 4)...")
        fasta = pysam.FastaFile(self.fasta_path)
        total_windows = 0
        
        for chrom in list(self.target_intervals.keys()):
            try:
                seq = fasta.fetch(chrom)
            except KeyError:
                continue
                
            gc_array, n_count_array = self.compute_gc_array(chrom, seq)
            
            if len(gc_array) == 0:
                continue
                
            chrom_windows = []
            for start, end in self.target_intervals[chrom]:
                min_i = max(0, start)
                max_i = min(end - self.window_size, len(gc_array) - 1)
                if min_i > max_i:
                    continue
                    
                for i in range(min_i, max_i + 1):
                    gc_val = gc_array[i]
                    n_count = n_count_array[i]
                    if gc_val >= 0 and n_count <= 4:
                        chrom_windows.append((i, gc_val))
                        self.windows_by_gc[gc_val] += 1
                        total_windows += 1

            if chrom_windows:
                chrom_windows.sort(key=lambda x: x[0])
                self.valid_windows_map[chrom] = chrom_windows
                
        fasta.close()
        print(f" Total valid windows (after N-filter): {total_windows}")
        
        if total_windows == 0:
            print(" Error: No valid windows found after filtering.")
            sys.exit(1)

    def process_bam(self):
        """
        处理 BAM 文件，统计覆盖碱基数。
        如果 keep_duplicates = False（默认），则跳过标记为重复的 reads。
        如果 keep_duplicates = True，则保留重复 reads。
        """
        print(f"[3/6] Counting covered bases... (keep_duplicates={self.keep_duplicates})")
        bam = pysam.AlignmentFile(self.bam_path, "rb")
        total_bases_counted = 0

        chromosomes_to_process = set(self.valid_windows_map.keys()) & set(bam.references)

        for chrom in chromosomes_to_process:
            windows = self.valid_windows_map[chrom]
            win_positions = np.array([w[0] for w in windows])
            win_gcs = np.array([w[1] for w in windows])

            try:
                reads = bam.fetch(chrom)
            except ValueError:
                continue

            for read in reads:
                # 基本过滤：未比对、次要比对、补充比对始终跳过
                if read.is_unmapped or read.is_secondary or read.is_supplementary:
                    continue
                
                # 重复过滤：仅当 keep_duplicates = False 时跳过重复 reads
                if not self.keep_duplicates and read.is_duplicate:
                    continue
                
                r_start = read.reference_start
                r_end = read.reference_end

                search_min = r_start - self.window_size + 1
                search_max = r_end - 1
                if search_max < search_min:
                    continue
                
                idx_start = bisect_left(win_positions, search_min)
                idx_end = bisect_right(win_positions, search_max)
                if idx_start >= idx_end:
                    continue
                
                subset_pos = win_positions[idx_start:idx_end]
                subset_gc = win_gcs[idx_start:idx_end]
                
                overlap_starts = np.maximum(subset_pos, r_start)
                overlap_ends = np.minimum(subset_pos + self.window_size, r_end)
                lengths = np.maximum(0, overlap_ends - overlap_starts)

                np.add.at(self.bases_covered_by_gc, subset_gc, lengths)
                # v8.4: 按 read1/read2 分别累计（PE 数据; 非 read1 一律归 read2,
                # WES 场景均为成对 reads, 影响可忽略）
                np.add.at(self.bases_r1_by_gc if read.is_read1 else self.bases_r2_by_gc,
                          subset_gc, lengths)
                total_bases_counted += np.sum(lengths)

        bam.close()
        print(f" Total covered bases counted: {total_bases_counted}")
        
        if total_bases_counted == 0:
            print(" Error: No covered bases counted.")
            sys.exit(1)

    def calculate_and_plot(self, output_prefix="gc_bias_base_mode"):
        """计算归一化覆盖度及 Dropout 指标，绘图并输出 CSV"""
        print(f"[4/6] Calculating Metrics (Base Mode & Dropout)...")

        total_potential_bases = self.windows_by_gc * self.window_size
        total_covered_bases = np.sum(self.bases_covered_by_gc)
        total_windows_count = np.sum(self.windows_by_gc)

        if total_covered_bases == 0 or total_windows_count == 0:
            print(" Error: No data to calculate metrics.")
            return

        depth_gc = np.zeros(101)
        mask = total_potential_bases > 0
        depth_gc[mask] = self.bases_covered_by_gc[mask] / total_potential_bases[mask]
        
        global_mean_depth = total_covered_bases / np.sum(total_potential_bases)
        norm_cov = np.zeros(101)
        norm_cov[mask] = depth_gc[mask] / global_mean_depth

        # Dropout 计算
        at_dropout_sum = 0.0
        gc_dropout_sum = 0.0

        for gc_val in range(101):
            win_count = self.windows_by_gc[gc_val]
            base_count = self.bases_covered_by_gc[gc_val]
            if win_count == 0:
                continue
            relative_windows = win_count / total_windows_count
            relative_bases = base_count / total_covered_bases
            dropout_val = (relative_windows - relative_bases) * 100
            if dropout_val > 0:
                if gc_val <= 50:
                    at_dropout_sum += dropout_val
                else:
                    gc_dropout_sum += dropout_val

        # [v8.4] Separation 新口径（MegaBOLT 定义）:
        #   AT_1/AT_2_Separation = read1/read2 在低 GC 窗口（GC<40%, 即 0-39）的 dropout
        #   GC_1/GC_2_Separation = read1/read2 在高 GC 窗口（GC>50%, 即 51-100）的 dropout
        #   dropout = 桶内逐 GC 值 (窗口占比 - 覆盖碱基占比)×100 的正值累计,
        #   碱基占比的分母为该端（R1 或 R2）自身的总覆盖碱基
        def separation(cov_by_gc, gc_lo, gc_hi):
            total_b = np.sum(cov_by_gc)
            if total_b == 0:
                return 0.0
            s = 0.0
            for g in range(gc_lo, gc_hi + 1):
                w = self.windows_by_gc[g]
                if w == 0:
                    continue
                d = (w / total_windows_count - cov_by_gc[g] / total_b) * 100
                if d > 0:
                    s += d
            return s

        sep_at1 = separation(self.bases_r1_by_gc, 0, 39)
        sep_at2 = separation(self.bases_r2_by_gc, 0, 39)
        sep_gc1 = separation(self.bases_r1_by_gc, 51, 100)
        sep_gc2 = separation(self.bases_r2_by_gc, 51, 100)

        print("="*60)
        print("GC BIAS METRICS SUMMARY (Base Mode)")
        print("="*60)
        print(f"Total Valid Windows: {total_windows_count}")
        print(f"Total Covered Bases: {total_covered_bases}")
        print(f"Keep Duplicates: {self.keep_duplicates}")
        print("-" * 60)
        print(f"AT Dropout (GC <= 50%): {at_dropout_sum:.4f}")
        print(f"GC Dropout (GC > 50%):  {gc_dropout_sum:.4f}")
        print(f"AT_1_Separation (read1, GC<40%):  {sep_at1:.4f}")
        print(f"AT_2_Separation (read2, GC<40%):  {sep_at2:.4f}")
        print(f"GC_1_Separation (read1, GC>50%):  {sep_gc1:.4f}")
        print(f"GC_2_Separation (read2, GC>50%):  {sep_gc2:.4f}")
        print("-" * 60)

        # 保存 CSV
        gc_levels = np.arange(101)
        df = pd.DataFrame({
            'GC_Content': gc_levels,
            'Windows_Count': self.windows_by_gc,
            'Covered_Bases': self.bases_covered_by_gc,
            'Avg_Depth': depth_gc,
            'Normalized_Coverage': norm_cov
        })

        csv_file = f"{output_prefix}.csv"
        header_lines = [
            f"Metric,Value",
            f"AT_Dropout_BaseMode,{at_dropout_sum:.6f}",
            f"GC_Dropout_BaseMode,{gc_dropout_sum:.6f}",
            f"AT_1_Separation,{sep_at1:.6f}",
            f"AT_2_Separation,{sep_at2:.6f}",
            f"GC_1_Separation,{sep_gc1:.6f}",
            f"GC_2_Separation,{sep_gc2:.6f}",
            f"Total_Windows,{total_windows_count}",
            f"Total_Covered_Bases,{total_covered_bases}",
            f"Keep_Duplicates,{self.keep_duplicates}",
            "",
            "GC_Content,Windows_Count,Covered_Bases,Avg_Depth,Normalized_Coverage"
        ]
        
        with open(csv_file, 'w') as f:
            for line in header_lines:
                f.write(line + "\n")
            valid_df = df[df['Windows_Count'] > 0]
            valid_df.to_csv(f, index=False, header=False, lineterminator='\n')
            
        print(f" Saved detailed metrics to {csv_file}")

        # 绘图
        plot_df = df[df['Windows_Count'] > 0]
        if plot_df.empty:
            print(" No data to plot.")
            return

        fig, ax1 = plt.subplots(figsize=(12, 7))
        color_line = '#2E86AB'
        ax1.set_xlabel('GC Content (%)', fontsize=12)
        ax1.set_ylabel('Normalized Coverage', color=color_line, fontsize=12)
        ax1.plot(plot_df['GC_Content'], plot_df['Normalized_Coverage'], 
                marker='o', linestyle='-', color=color_line, 
                markersize=5, label='Normalized Coverage', linewidth=2, zorder=3)
        y_max_cov = plot_df['Normalized_Coverage'].max()
        ax1.set_ylim(0, max(1.5, y_max_cov * 1.1))
        ax1.tick_params(axis='y', labelcolor=color_line)
        ax1.grid(True, axis='y', linestyle=':', alpha=0.3, zorder=0)

        ax2 = ax1.twinx()
        color_bar = '#A63446'
        ax2.set_ylabel('Count of Windows', color=color_bar, fontsize=12)
        ax2.bar(plot_df['GC_Content'], plot_df['Windows_Count'], 
                width=0.8, color=color_bar, alpha=0.3, 
                label='Window Distribution', zorder=1)
        ax2.tick_params(axis='y', labelcolor=color_bar)

        lines_1, labels_1 = ax1.get_legend_handles_labels()
        lines_2, labels_2 = ax2.get_legend_handles_labels()
        ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc='upper right')

        plt.title(f'GC Bias Metrics (AT_Dropout: {at_dropout_sum:.2f}, GC_Dropout: {gc_dropout_sum:.2f})', fontsize=14)
        plt.xlim(0, 100)

        pdf_file = f"{output_prefix}.pdf"
        plt.savefig(pdf_file, bbox_inches='tight')
        print(f" Saved plot to {pdf_file}")
        plt.show()

def main():
    parser = argparse.ArgumentParser(description="GC Bias Calculator (Base Coverage Mode) with Dropout")
    parser.add_argument("-b", "--bam", required=True, help="Input BAM")
    parser.add_argument("-f", "--fasta", required=True, help="Reference FASTA")
    parser.add_argument("-r", "--bed", required=True, help="Target BED")
    parser.add_argument("-w", "--window", type=int, default=100, help="Window size")
    parser.add_argument("-o", "--output", default="gc_bias_result", help="Output prefix")
    parser.add_argument("--keep-duplicates", action="store_true", 
                        help="Keep duplicate reads (by default duplicates are skipped)")
    args = parser.parse_args()

    if not os.path.exists(args.bam):
        print(f"Error: BAM file not found: {args.bam}")
        sys.exit(1)
    if not os.path.exists(args.fasta):
        print(f"Error: FASTA file not found: {args.fasta}")
        sys.exit(1)
    if not os.path.exists(args.bed):
        print(f"Error: BED file not found: {args.bed}")
        sys.exit(1)

    calc = BaseCoverageGcBiasCalculator(args.bam, args.fasta, args.bed, args.window, args.keep_duplicates)
    calc.load_bed()
    calc.build_valid_windows()
    calc.process_bam()
    calc.calculate_and_plot(args.output)

if __name__ == "__main__":
    main()
