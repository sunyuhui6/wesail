# -*- coding: utf-8 -*-
# parse_sample_list.py — 解析 sample.list 为 WDL 可用的 samples.json
#
# sample.list 格式（v6 起）: 纯数据行 TSV，无表头、无 key 注解行，每行 4 列:
#   sampleId    sampleName    Read1 file    Read2 file
# 示例:
#   0901_42_200_UDB137    0901_42_200_UDB137    /path/xxx_1.fq.gz    /path/xxx_2.fq.gz
#
# 说明:
#   - 空行、# 开头行自动跳过; 对旧版带表头/key 注解的文件也兼容（自动跳过）;
#   - sampleId 中可能含 "/" 等字符（如 0901_42_500_1/2pcr_UDB141），
#     输出文件名用的 sample_id 会清洗为安全字符（非 [A-Za-z0-9._-] 一律替换为 _），
#     sample_name 保留原值用于报告展示;
#   - Read1 file / Read2 file 为 fastq 全路径（.fq.gz / .fq）。
#
# Usage: python parse_sample_list.py sample.list samples.json

import csv
import json
import re
import sys


def sanitize(s):
    return re.sub(r"[^A-Za-z0-9._-]", "_", s)


def main():
    list_path, out_path = sys.argv[1], sys.argv[2]
    samples = []
    with open(list_path, newline="") as f:
        reader = csv.reader(f, delimiter="\t", quotechar='"')
        for row in reader:
            if not row or not row[0].strip():
                continue
            c0 = row[0].strip()
            if c0.startswith("#") or c0 == "sampleId" or c0.startswith("key:"):
                continue
            if len(row) < 4:
                # 兜底: 分隔符误用空格（把整行按任意空白重切，fastq 路径/样本名不含空格）
                ws = "\t".join(row).split()
                if len(ws) >= 4:
                    print(f"[info] 检测到非 Tab 分隔，已按空白自动切分: {ws[0]}", file=sys.stderr)
                    row = ws
            if len(row) < 4:
                print(f"[warn] 列数不足，跳过（需 4 列）: {row}", file=sys.stderr)
                continue
            sample_id_raw, sample_name, fq1, fq2 = row[0].strip(), row[1].strip(), row[2].strip(), row[3].strip()
            sample_name = sample_name or sample_id_raw
            samples.append({
                "sample_id": sanitize(sample_id_raw),
                "sample_name": sample_name,
                "fq1": fq1,
                "fq2": fq2,
            })
    if not samples:
        sys.exit("[error] sample.list 中没有可用样本行（要求: 纯数据行 TSV, 每行 4 列: "
                 "sampleId / sampleName / Read1 file / Read2 file, Tab 分隔）")
    with open(out_path, "w") as f:
        json.dump(samples, f, indent=2, ensure_ascii=False)
    print(f"[parse_sample_list] {len(samples)} samples -> {out_path}")


if __name__ == "__main__":
    main()
