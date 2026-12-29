#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# prepare_reference.py — WeSail 参考数据库准备器
#
# 作用：给定参考基因组 fasta 与一个「数据库目录」，一键产出运行 WeSail 所需的
#       .fai / .dict / bwa-mem2 index / rtg SDF，并生成包含全部字段的
#       parameter.json —— 作为 run_wesail.py 的前置步骤。
#
# 用法：
#   # docker 后端（客户有 docker 权限）
#   python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database
#
#   # singularity 后端（客户无 docker 权限，只有 .sif）
#   python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database --sif wesail_1.0.sif
#
# 说明：
#   - 索引工具（samtools / gatk / bwa-mem2 / rtg）来自 wesail 镜像，宿主机无需安装；
#   - 参考基因组默认「复制」为数据库目录中的真实文件（不建绝对软链）：miniwdl 只挂载
#     输入文件所在目录，容器内绝对软链会指向未挂载路径而断链；
#   - 可选资源字段（探针 bed / dbSNP / known indels / 真值集 / 重点基因）全部保留在
#     parameter.json 中，默认留空，用户按需填写；run_wesail.py 会把空值归一化为"关闭"；
#   - wesail.ref_sdf_files 默认填入本次生成的 SDF 目录内全部文件；只有启用 hap.py 变异
#     评估（truth_vcf/truth_bed 非空）时才被实际使用。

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


def build_cmd(args, db_abs, ref_base, dict_base):
    """构造容器命令：挂载数据库目录，跑 samtools/gatk/bwa-mem2/rtg。"""
    container_ref = f"/db/{ref_base}"
    container_sdf = f"/db/{dict_base}.sdf"
    # 用 bash -c（非登录 shell）并显式补 /opt/conda/bin：
    # 镜像基于 micromamba/Debian，bash -lc 会加载 /etc/profile 把 PATH 重置为
    # 系统默认路径，丢掉镜像 ENV 中的 /opt/conda/bin，导致工具找不到。
    container_script = (
        "export PATH=/opt/conda/bin:$PATH; set -e; cd /db; "
        f"samtools faidx {container_ref} -o /db/{ref_base}.fai && "
        "gatk --java-options '-Xmx6g' CreateSequenceDictionary "
        f"-R {container_ref} -O /db/{dict_base}.dict && "
        f"bwa-mem2 index -p {ref_base} {container_ref}"
    )
    if not args.skip_sdf:
        container_script += f" && rtg format -o {container_sdf} {container_ref}"
    if args.sif:
        sing = which("singularity") or which("apptainer")
        if not sing:
            die("未找到 singularity / apptainer。请安装，或 module load 对应模块。")
        return ([sing, "exec",
                 "-B", f"{db_abs}:/db",
                 args.sif, "bash", "-c", container_script])
    if not which("docker"):
        die("未找到 docker。请先安装 docker，或用 --sif 走 singularity 后端。")
    return (["docker", "run", "--rm",
             "-v", f"{db_abs}:/db",
             args.image, "bash", "-c", container_script])


def collect_sdf_files(sdf_dir):
    """列出 SDF 目录内全部文件的宿主机绝对路径（供 wesail.ref_sdf_files 使用）。"""
    if not os.path.isdir(sdf_dir):
        return []
    paths = []
    for root, _dirs, files in os.walk(sdf_dir):
        for fn in files:
            paths.append(os.path.join(root, fn))
    return sorted(paths)


def write_parameter_json(db_abs, ref_base, dict_base, out_path, sdf_files):
    """生成 parameter.json：包含全部字段，参考与 SDF 已填好，其余可选留空。"""
    base = os.path.join(db_abs, ref_base)
    params = {
        "wesail.proCov_bed": "CHANGE_ME_proCov.bed",
        "wesail.tarCov_bed": "CHANGE_ME_tarCov.bed",

        "wesail.reference_fasta": base,
        "wesail.reference_fai": base + ".fai",
        "wesail.reference_dict": os.path.join(db_abs, dict_base + ".dict"),
        "wesail.bwa_mem2_index": [base + s for s in BWA_IDX_SUFFIXES],

        "wesail.wes_call_var": True,

        "wesail.dbsnp_vcf": "",
        "wesail.dbsnp_vcf_idx": "",
        "wesail.known_indels_vcf": "",
        "wesail.known_indels_vcf_idx": "",

        "wesail.truth_vcf": "",
        "wesail.truth_vcf_idx": "",
        "wesail.truth_bed": "",
        "wesail.ref_sdf_files": sdf_files,

        "wesail.gene_gtf": "",
        "wesail.gene_list": "",

        "wesail.somatic_mutation": "false",

        "wesail.bwa_mem2_extra_params": "",

        "wesail.threads": 16,
        "wesail.hc_threads": 16,

        "wesail.downsample_depth": 230,
        "wesail.random_downsample": True,
        "wesail.ds_seed": 42,
        "wesail.downsample_cpu": 8,

        "wesail.max_concurrent_tasks": 48,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(params, f, indent=2, ensure_ascii=False)


def main():
    ap = argparse.ArgumentParser(
        description="WeSail 参考数据库准备器：生成 .fai/.dict/bwa-mem2 index/rtg SDF + parameter.json")
    ap.add_argument("reference", help="参考基因组 fasta（未压缩，如 GRCh38_no_alt.fa）")
    ap.add_argument("db_dir", help="数据库输出目录（参考副本、索引与 SDF 都放这里）")
    ap.add_argument("--sif", default=None,
                    help="本地 sif 镜像路径；提供则走 singularity，否则走 docker")
    ap.add_argument("--image", default=DEFAULT_IMAGE,
                    help=f"docker 镜像名（默认 {DEFAULT_IMAGE}）")
    ap.add_argument("--skip-sdf", action="store_true",
                    help="跳过 rtg SDF 生成（默认生成；仅在启用 hap.py 变异评估时需要）")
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

    # 参考基因组复制为数据库目录中的真实文件（避免容器内绝对软链断链）
    dst_ref = os.path.join(db_abs, ref_base)
    if os.path.islink(dst_ref):
        print(f"[prepare_reference] 移除旧软链: {dst_ref}")
        os.unlink(dst_ref)
    if os.path.isfile(dst_ref):
        print(f"[prepare_reference] 数据库目录已存在参考文件，跳过复制: {dst_ref}")
    else:
        try:
            src_size = os.path.getsize(ref_abs)
            free = shutil.disk_usage(db_abs).free
            if free < src_size + 1024 ** 3:
                die(f"数据库分区剩余空间不足：复制参考需约 {src_size / 1024**3:.1f} GiB，"
                    f"当前仅剩 {free / 1024**3:.1f} GiB。")
        except OSError:
            pass
        print(f"[prepare_reference] 复制参考基因组: {ref_abs} -> {dst_ref}")
        shutil.copy2(ref_abs, dst_ref)

    cmd = build_cmd(args, db_abs, ref_base, dict_base)
    print("[prepare_reference] 执行命令: " + " ".join(
        shlex.quote(c) if (" " in c or ";" in c) else c for c in cmd))
    if args.dry_run:
        print("[prepare_reference] dry-run，未执行")
        return

    sdf_dir = os.path.join(db_abs, dict_base + ".sdf")
    if not args.skip_sdf and os.path.isdir(sdf_dir):
        print(f"[prepare_reference] 清理旧 SDF 目录: {sdf_dir}")
        shutil.rmtree(sdf_dir)
    subprocess.check_call(cmd)

    # 校验产物齐全
    expected = [os.path.join(db_abs, ref_base + ".fai"),
                os.path.join(db_abs, dict_base + ".dict")]
    expected += [os.path.join(db_abs, ref_base + s) for s in BWA_IDX_SUFFIXES]
    missing = [p for p in expected if not os.path.isfile(p)]
    if missing:
        die("以下产物缺失，索引生成可能失败：\n  " + "\n  ".join(missing))

    sdf_files = []
    if not args.skip_sdf:
        sdf_files = collect_sdf_files(sdf_dir)
        if not sdf_files:
            die(f"SDF 目录为空或未生成: {sdf_dir}")

    out_path = args.out_json or os.path.join(db_abs, "parameter.json")
    write_parameter_json(db_abs, ref_base, dict_base, out_path, sdf_files)

    print("[prepare_reference] 参考数据库就绪：")
    for p in expected:
        print("   " + p)
    if sdf_files:
        print(f"   {sdf_dir}/  ({len(sdf_files)} 个 SDF 文件，已写入 wesail.ref_sdf_files)")
    print(f"[prepare_reference] parameter.json 已生成: {out_path}")
    print("[prepare_reference] 下一步：")
    print("   1. 编辑 parameter.json，填 proCov_bed / tarCov_bed（探针区）"
          "及按需填写 dbSNP / known indels / 真值集 / 重点基因；")
    print("   2. 准备 sample.list；")
    print("   3. 运行流程：")
    if args.sif:
        print(f"      python run_wesail.py sample.list {out_path} /path/to/output_dir "
              f"--sif {args.sif}")
    else:
        print(f"      python run_wesail.py sample.list {out_path} /path/to/output_dir")


if __name__ == "__main__":
    main()
