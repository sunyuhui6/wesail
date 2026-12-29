#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# prepare_reference.py — WeSail 参考数据库准备器
#
# 作用：给定参考基因组 fasta 与一个「数据库目录」，一键产出运行 WeSail 所需的
#       .fai / .dict / bwa-mem2 index，并把参考基因组软链（或复制）进数据库目录，
#       最后自动生成填好参考路径的 parameter.json —— 作为 run_wesail.py 的前置步骤。
#
# 用法：
#   # docker 后端（客户有 docker 权限）
#   python prepare_reference.py /path/to/hg38.fa /path/to/database
#
#   # singularity 后端（客户无 docker 权限，只有 .sif）
#   python prepare_reference.py /path/to/hg38.fa /path/to/database --sif wesail_1.0.sif
#
#   # 复制参考基因组而非软链接（默认软链接，省磁盘）
#   python prepare_reference.py /path/to/hg38.fa /path/to/database --copy
#
# 说明：
#   - 索引工具（samtools / gatk / bwa-mem2）来自 wesail 镜像，宿主机无需安装；
#   - 默认把参考基因组「软链接」进数据库目录（参考可能几 GB，复制浪费磁盘），
#     索引文件（.fai/.dict/.0123…）真实生成到数据库目录；
#   - 生成的 parameter.json 已填好参考相关字段；proCov_bed / tarCov_bed（探针区）
#     脚本无法自动生成，需客户按试剂盒自行填写。

import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys

DEFAULT_IMAGE = "wesail:1.0"
# bwa-mem2 index 产物（与 parameter.template.json 一致）
BWA_IDX_SUFFIXES = [".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"]


def die(msg):
    sys.exit(f"[prepare_reference] {msg}")


def which(name):
    return shutil.which(name)


def build_cmd(args, ref_abs, db_abs, ref_base, dict_base, container_ref):
    """构造容器命令：挂载参考目录与数据库目录，跑 samtools/gatk/bwa-mem2。"""
    ref_dir = os.path.dirname(ref_abs)
    # 用 bash -c（非登录 shell）并显式补 /opt/conda/bin：
    # 镜像基于 micromamba/Debian，bash -lc 会加载 /etc/profile 把 PATH 重置为
    # 系统默认路径，丢掉镜像 ENV 中的 /opt/conda/bin，导致 samtools/gatk/bwa-mem2 找不到。
    container_script = (
        "export PATH=/opt/conda/bin:$PATH; set -e; cd /db; "
        f"samtools faidx {container_ref} -o /db/{ref_base}.fai && "
        "gatk --java-options '-Xmx6g' CreateSequenceDictionary "
        f"-R {container_ref} -O /db/{dict_base}.dict && "
        f"bwa-mem2 index -p {ref_base} {container_ref}"
    )
    if args.sif:
        sing = which("singularity") or which("apptainer")
        if not sing:
            die("未找到 singularity / apptainer。请安装，或 module load 对应模块。")
        return ([sing, "exec",
                 "-B", f"{ref_dir}:/ref:ro",
                 "-B", f"{db_abs}:/db",
                 args.sif, "bash", "-c", container_script])
    if not which("docker"):
        die("未找到 docker。请先安装 docker，或用 --sif 走 singularity 后端。")
    return (["docker", "run", "--rm",
             "-v", f"{ref_dir}:/ref:ro",
             "-v", f"{db_abs}:/db",
             args.image, "bash", "-c", container_script])


def write_parameter_json(db_abs, ref_base, dict_base, out_path):
    """生成 parameter.json：参考字段填好，探针 bed 留占位，可选注释/真值集留空。"""
    base = os.path.join(db_abs, ref_base)
    params = {
        "wesail.proCov_bed": "CHANGE_ME_proCov.bed",
        "wesail.tarCov_bed": "CHANGE_ME_tarCov.bed",
        "wesail.reference_fasta": base,
        "wesail.reference_fai": base + ".fai",
        "wesail.reference_dict": os.path.join(db_abs, dict_base + ".dict"),
        "wesail.bwa_mem2_index": [base + s for s in BWA_IDX_SUFFIXES],
        "wesail.wes_call_var": True,
        "wesail.somatic_mutation": "no",
        "wesail.bwa_mem2_extra_params": "",
        "wesail.threads": 16,
        "wesail.hc_threads": 8,
        "wesail.downsample_depth": 100,
        "wesail.random_downsample": True,
        "wesail.ds_seed": 42,
        "wesail.downsample_cpu": 1,
        "wesail.max_concurrent_samples": 16,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(params, f, indent=2, ensure_ascii=False)


def main():
    ap = argparse.ArgumentParser(
        description="WeSail 参考数据库准备器：生成 .fai/.dict/bwa-mem2 index + parameter.json")
    ap.add_argument("reference", help="参考基因组 fasta（未压缩，如 hg38.fa / T2T-YAO.fa）")
    ap.add_argument("db_dir", help="数据库输出目录（索引与参考软链/副本都放这里）")
    ap.add_argument("--sif", default=None,
                    help="本地 sif 镜像路径；提供则走 singularity，否则走 docker")
    ap.add_argument("--image", default=DEFAULT_IMAGE,
                    help=f"docker 镜像名（默认 {DEFAULT_IMAGE}）")
    ap.add_argument("--copy", action="store_true",
                    help="复制参考基因组到数据库目录（默认软链接，省磁盘）")
    ap.add_argument("--threads", type=int, default=8,
                    help="保留参数（bwa-mem2 index 不支持 -t，建索引固定单线程；"
                         "流程比对线程在 parameter.json 的 wesail.threads 中设置）")
    ap.add_argument("--out-json", default=None,
                    help="parameter.json 输出路径（默认 <db_dir>/parameter.json）")
    ap.add_argument("--dry-run", action="store_true", help="只打印命令，不执行")
    args = ap.parse_args()

    ref_abs = os.path.abspath(args.reference)
    if not os.path.isfile(ref_abs):
        die(f"参考基因组不存在: {ref_abs}")
    if ref_abs.endswith(".gz"):
        die("参考基因组为 .gz 压缩格式，请先解压（gzip -d <file>）后再运行本脚本")

    ref_base = os.path.basename(ref_abs)
    dict_base = ref_base
    for suf in (".fasta", ".fa"):
        if dict_base.endswith(suf):
            dict_base = dict_base[:-len(suf)]
            break

    db_abs = os.path.abspath(args.db_dir)
    os.makedirs(db_abs, exist_ok=True)

    # 参考基因组放/软链到数据库目录（parameter.json 里统一引用数据库目录路径）
    dst_ref = os.path.join(db_abs, ref_base)
    if os.path.islink(dst_ref) or os.path.isfile(dst_ref):
        print(f"[prepare_reference] 数据库目录已存在参考文件，跳过放置: {dst_ref}")
    else:
        if args.copy:
            print(f"[prepare_reference] 复制参考基因组: {ref_abs} -> {dst_ref}")
            shutil.copy2(ref_abs, dst_ref)
        else:
            print(f"[prepare_reference] 软链接参考基因组: {ref_abs} -> {dst_ref}")
            os.symlink(ref_abs, dst_ref)
    # 容器内统一从 /ref 读取参考：宿主机绝对软链在容器挂载命名空间里无法解析，
    # 且重复运行时也需保证 container_ref 已赋值（避免 UnboundLocalError）。
    container_ref = f"/db/{ref_base}" if args.copy else f"/ref/{ref_base}"

    cmd = build_cmd(args, ref_abs, db_abs, ref_base, dict_base, container_ref)
    print("[prepare_reference] 执行命令: " + " ".join(
        shlex.quote(c) if (" " in c or ";" in c) else c for c in cmd))
    if args.dry_run:
        print("[prepare_reference] dry-run，未执行")
        return
    subprocess.check_call(cmd)

    # 校验产物齐全
    expected = [os.path.join(db_abs, ref_base + ".fai"),
                os.path.join(db_abs, dict_base + ".dict")]
    expected += [os.path.join(db_abs, ref_base + s) for s in BWA_IDX_SUFFIXES]
    missing = [p for p in expected if not os.path.isfile(p)]
    if missing:
        die("以下产物缺失，索引生成可能失败：\n  " + "\n  ".join(missing))

    out_path = args.out_json or os.path.join(db_abs, "parameter.json")
    write_parameter_json(db_abs, ref_base, dict_base, out_path)

    print("[prepare_reference] 参考数据库就绪：")
    for p in expected:
        print("   " + p)
    print(f"[prepare_reference] parameter.json 已生成: {out_path}")
    print("[prepare_reference] 下一步：")
    print("   1. 编辑 parameter.json，填 proCov_bed / tarCov_bed（探针区）"
          "及可选的 dbsnp/真值集；")
    print("   2. 准备 sample.list；")
    print("   3. 运行流程：")
    if args.sif:
        print(f"      python run_wesail.py sample.list {out_path} /path/to/output_dir "
              f"--sif {args.sif}")
    else:
        print(f"      python run_wesail.py sample.list {out_path} /path/to/output_dir")


if __name__ == "__main__":
    main()
