# -*- coding: utf-8 -*-
# run_wesail.py — wesail WDL 流程启动器（v6）
#
# 三个平级命令行参数（按变化频率排序，越靠前变得越频繁）：
#   1. sample.list     —— 样本表（纯数据行 4 列 TSV，无表头），几乎每次都换
#   2. parameter.json  —— 稳定参数（bed/参考基因组/真值集/线程/并行上限），配好不动
#   3. output_dir      —— 本次运行的结果交付目录
#
# 作用：
#   1) 将 sample.list 与 output_dir 注入引擎 inputs（wesail.sample_list /
#      wesail.output_dir），parameter.json 本身不含这两项；
#   2) 消费 parameter.json 中的 wesail.max_concurrent_tasks（默认 48；旧名
#      wesail.max_concurrent_samples 仍兼容），生成 miniwdl 的并发上限配置
#      （WDL 1.0 语义无法限制 scatter 并发，须引擎层实现）：
#        - miniwdl : [scheduler] task_concurrency = N
#      该值**只由 parameter.json 提供**（无命令行覆盖，保证配置单一来源、可复现）。
#      注意: 对 miniwdl 而言这是"并发 task 上限"，不是"并发样本上限"。BamQC 之后
#      每个样本有 CaptureRate / GCBias / HsMetrics / MosdepthCov / VariantCall 等
#      多条分支可同时跑，因此 task 上限应 ≈ 样本数 × 3~4 才能真正喂饱流水线。
#      实测（4 样本 / 384 核主机）：上限 4 时 VariantCall 平均排队 42 min、
#      墙钟 205 min；上限 16 基本消除排队。
#
# 用法：
#   python run_wesail.py sample.list parameter.json /path/to/output_dir
#   python run_wesail.py sample.list parameter.json /path/to/output_dir --dry-run
#
#   集群无 docker / 离线场景，用 singularity 后端 + 本地 sif（一步到位，无需 registry）：
#   python run_wesail.py sample.list parameter.json /path/to/output_dir \
#       --sif /path/to/wesail_1.0.sif
#   （--sif 会自动切换到 singularity 后端，并把镜像按 miniwdl 的 image_cache 命名规则
#     放进缓存目录写入配置；wesail.docker 无需填写，默认取 WDL 里的 wesail:1.0）

import argparse
import datetime
import glob
import json
import os
import re
import shutil
import subprocess
import sys

CONCURRENCY_KEY = "wesail.max_concurrent_tasks"
LEGACY_CONCURRENCY_KEY = "wesail.max_concurrent_samples"
SAMPLE_LIST_KEY = "wesail.sample_list"
OUTPUT_DIR_KEY = "wesail.output_dir"
# miniwdl 的 task_concurrency 限制的是"并发 task 数"：BamQC 之后每个样本有多条分支
# 可并行，4 会让大部分任务排队（实测 VariantCall 平均排队 42 min）；默认 48。
# 正式配置请写在 parameter.json 里，本常量只是兜底。
DEFAULT_CONCURRENCY = 48
# WDL 里 memory_gb 的默认值（parameter.json 通常不写这一项）
DEFAULT_MEMORY_GB = 32
# WDL 里 docker 的默认值（仅当 --sif 且 WDL 解析失败时兜底；正常会从 WDL 实时读取）
DEFAULT_DOCKER_IMAGE = "wesail:1.0"
# 复制 sif 进镜像缓存前，要求目标分区剩余空间至少 = sif 大小 + 该缓冲（字节）。
# 1 GiB 缓冲，避免磁盘刚好卡在临界点导致复制到一半失败。
SPACE_MARGIN_BYTES = 1 << 30


def host_resources():
    """返回 (cpu 核数, 内存 GiB)；取不到时返回 (0, 0)"""
    try:
        ncpu = os.cpu_count() or 0
        mem = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / (1024 ** 3)
        return ncpu, mem
    except Exception:
        return 0, 0.0


def _wdl_default_docker(wdl_path):
    """从 WDL 源码读 workflow input 的 String docker 默认值；失败返回 None。"""
    try:
        with open(wdl_path, encoding="utf-8") as f:
            txt = f.read()
    except OSError:
        return None
    m = re.search(r'\bString\s+docker\s*=\s*"([^"]+)"', txt)
    return m.group(1) if m else None


def _sif_cache_name(image):
    """按 miniwdl singularity 后端源码规则，由镜像名生成缓存 sif 文件名。"""
    return ("docker://" + image).replace("/", "_").replace(":", "_") + ".sif"


# 需要交付到 output_dir 的报告文件（按优先级尝试定位）
DELIVERABLES = ["report.CN.html", "report.EN.html", "merge_result.xlsx", "all.metrics.tsv"]


def deliver(search_root, out_dir):
    """把报告三件套从引擎运行目录复制到用户 output_dir；返回复制成功的文件数。

    WDL 的 DeliverResults 只把文件投递到容器工作目录（宿主机上的 output_dir 对容器
    通常不可写），因此真正的"落地到用户目录"由本函数在宿主机侧完成。
    """
    os.makedirs(out_dir, exist_ok=True)
    found = {}
    for name in DELIVERABLES:
        # 1) miniwdl: call-DeliverResults/out/deliver/ （最规范的路径）
        # 2) miniwdl: call-MakeReport/out/
        # 3) 兜底: 递归搜索
        pats = [
            os.path.join(search_root, "call-DeliverResults", "out", "deliver", name),
            os.path.join(search_root, "call-DeliverResults", "out", "deliver", "*", name),
            os.path.join(search_root, "call-MakeReport", "out", name),
            os.path.join(search_root, "out", name),
        ]
        hit = None
        for p in pats:
            g = glob.glob(p)
            if g:
                hit = g[0]
                break
        if not hit:
            # 兜底递归搜索；排除 out_dir 根下已存在的同名文件（避免把上一次交付的
            # 旧文件当成本次结果）
            g = [x for x in glob.glob(os.path.join(search_root, "**", name), recursive=True)
                 if os.path.dirname(os.path.abspath(x)) != os.path.abspath(out_dir)]
            if g:
                hit = sorted(g, key=len)[0]
        if hit:
            found[name] = hit

    n = 0
    for name, src in found.items():
        dst = os.path.join(out_dir, name)
        shutil.copy2(src, dst)
        print(f"   -> {name}  ({os.path.getsize(dst) / 1024:.0f} KB)")
        n += 1
    return n


def main():
    ap = argparse.ArgumentParser(
        description="wesail WDL 启动器（sample.list / parameter.json / output_dir 平级输入）")
    ap.add_argument("sample_list", help="样本表（纯数据行 4 列 TSV，无表头）")
    ap.add_argument("parameter_json", help="稳定参数 JSON（bed/参考基因组/真值集/线程/并行上限）")
    ap.add_argument("output_dir", help="本次运行的结果交付目录（报告三件套复制到这里）")
    ap.add_argument("--wdl", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                  "wesail.wdl"))
    ap.add_argument("--as-me", action=argparse.BooleanOptionalAction, default=True,
                    help="miniwdl 让容器以当前用户 uid:gid 运行，输出目录不出现 root 属主文件（默认开，--no-as-me 关闭；--sif 模式下自动忽略）")
    ap.add_argument("--sif", default=None,
                    help="本地 sif 镜像路径。提供即走 singularity + 本地镜像缓存（完全离线、无需 registry）；"
                         "不提供则默认 docker 后端")
    ap.add_argument("--singularity-image-cache", default=None,
                    help="singularity 镜像缓存目录（配合 --sif 或手动放置 sif；默认 ~/images_cache）")
    ap.add_argument("--dry-run", action="store_true", help="只生成配置文件，打印命令后退出")
    args = ap.parse_args()

    if not os.path.isfile(args.sample_list):
        sys.exit(f"[run_wesail] sample.list 不存在: {args.sample_list}")

    with open(args.parameter_json, encoding="utf-8") as f:
        params = json.load(f)

    # ---- v8.7: 可选文件参数归一化 ----
    # 换全新参考基因组（如 T2T-YAO / HJ 标准品）时, dbSNP / known-indels / 真值集 /
    # 基因注释常没有对应文件。用户可在 parameter.json 里写 "false" / "none" / "" / null
    # 或直接删键。这里统一把"空/假"值移除, 使 WDL 侧可选输入落到 None -> 关闭对应环节
    # （跳过 BQSR / 关闭 hap.py 变异评估 / 关闭模块6）; 变异检测本身仍由 wes_call_var 决定。
    _EMPTY_VALUES = {"", "none", "null", "na", "n/a", "/dev/null", "undefined", "false"}
    _OPTIONAL_FILE_KEYS = [
        "wesail.dbsnp_vcf", "wesail.dbsnp_vcf_idx",
        "wesail.known_indels_vcf", "wesail.known_indels_vcf_idx",
        "wesail.truth_vcf", "wesail.truth_vcf_idx", "wesail.truth_bed",
        # v8.8: 重点基因覆盖度（模块 6），可选；两者齐备才启用
        "wesail.gene_gtf", "wesail.gene_list",
    ]

    def _is_empty(v):
        if v is None:
            return True
        if isinstance(v, str):
            return v.strip().lower() in _EMPTY_VALUES
        return False

    for k in _OPTIONAL_FILE_KEYS:
        if k in params and _is_empty(params[k]):
            params.pop(k)

    # ref_sdf_files 整列为空 / 全为 "none" 时也移除（hap.py 关闭时用不到）
    if "wesail.ref_sdf_files" in params:
        rf = params["wesail.ref_sdf_files"]
        if _is_empty(rf) or (isinstance(rf, list) and (not rf or all(_is_empty(x) for x in rf))):
            params.pop("wesail.ref_sdf_files")

    # bwa-mem2 自定义参数串（String, 非文件）——兼容旧键 bwa_mem2_extra_params:
    # 空值归一化（留空 / "none" / "false" / null）时移除，让 WDL 落到默认 ""
    # （= bwa-mem2 默认参数）；非空则以所填完整参数串为准透传给 bwa-mem2 mem。
    LEGACY_BWA_KEY = "wesail.bwa_mem2_extra_params"
    BWA_PARAMS_KEY = "wesail.bwa_mem2_params"
    if LEGACY_BWA_KEY in params:
        legacy_val = params.pop(LEGACY_BWA_KEY)
        if BWA_PARAMS_KEY not in params:
            params[BWA_PARAMS_KEY] = legacy_val
            print(f"[run_wesail] 提示: {LEGACY_BWA_KEY} 已改名为 {BWA_PARAMS_KEY}"
                  f"（填写后以所填参数为准，替代 bwa-mem2 默认参数），本次仍按旧键取值")
        else:
            print(f"[run_wesail] 警告: 同时存在 {LEGACY_BWA_KEY} 与 {BWA_PARAMS_KEY}，"
                  f"以 {BWA_PARAMS_KEY} 为准")
    if BWA_PARAMS_KEY in params and _is_empty(params[BWA_PARAMS_KEY]):
        params.pop(BWA_PARAMS_KEY)

    # wes_call_var 归一化为布尔: false / "false" / "0" / "" / null 等 -> False, 其余 -> True
    CALL_VAR_KEY = "wesail.wes_call_var"
    if CALL_VAR_KEY in params:
        v = params[CALL_VAR_KEY]
        if isinstance(v, bool):
            params[CALL_VAR_KEY] = v
        elif isinstance(v, (int, float)):
            params[CALL_VAR_KEY] = bool(v)
        else:
            params[CALL_VAR_KEY] = not (
                _is_empty(v) or str(v).strip().lower() in
                ("false", "0", "no", "off", "disable", "disabled"))

    # random_downsample 归一化为布尔（v8.12）: 与 wes_call_var 同规则, 默认 true
    RANDOM_DS_KEY = "wesail.random_downsample"
    if RANDOM_DS_KEY in params:
        v = params[RANDOM_DS_KEY]
        if isinstance(v, bool):
            params[RANDOM_DS_KEY] = v
        elif isinstance(v, (int, float)):
            params[RANDOM_DS_KEY] = bool(v)
        else:
            params[RANDOM_DS_KEY] = not (
                _is_empty(v) or str(v).strip().lower() in
                ("false", "0", "no", "off", "disable", "disabled"))

    # somatic_mutation 归一化为 "true" / "false" 字符串（WDL 侧据此控制模块 7）:
    # 兼容旧版 "yes"/"no" 写法，以及 JSON 布尔 true/false。
    SOMATIC_KEY = "wesail.somatic_mutation"
    if SOMATIC_KEY in params:
        v = params[SOMATIC_KEY]
        if isinstance(v, bool):
            on = v
        elif isinstance(v, (int, float)):
            on = bool(v)
        else:
            on = str(v).strip().lower() in ("true", "yes", "y", "1", "on", "enable", "enabled")
        params[SOMATIC_KEY] = "true" if on else "false"

    for key, val in ((SAMPLE_LIST_KEY, args.sample_list), (OUTPUT_DIR_KEY, args.output_dir)):
        if key in params:
            print(f"[run_wesail] 警告: parameter.json 中的 {key} 已废弃，"
                  f"以命令行为准（{val}）")
            params.pop(key)

    # 并发上限只认 parameter.json（无命令行覆盖，保证单一配置来源）
    # 兼容旧键名 wesail.max_concurrent_samples：新键优先，旧键仍生效并提示改名。
    if LEGACY_CONCURRENCY_KEY in params:
        legacy_val = params.pop(LEGACY_CONCURRENCY_KEY)
        if CONCURRENCY_KEY not in params:
            params[CONCURRENCY_KEY] = legacy_val
            print(f"[run_wesail] 提示: {LEGACY_CONCURRENCY_KEY} 已改名为 "
                  f"{CONCURRENCY_KEY}（实际含义为并发任务数上限），本次仍按旧键取值")
        else:
            print(f"[run_wesail] 警告: 同时存在 {LEGACY_CONCURRENCY_KEY} 与 "
                  f"{CONCURRENCY_KEY}，以 {CONCURRENCY_KEY} 为准")
    if CONCURRENCY_KEY in params:
        max_conc = int(params.pop(CONCURRENCY_KEY))
        src = "parameter.json"
    else:
        max_conc = DEFAULT_CONCURRENCY
        src = f"启动器默认值（parameter.json 未写 {CONCURRENCY_KEY}）"
    if max_conc < 1:
        sys.exit(f"[run_wesail] {CONCURRENCY_KEY} 必须 >= 1，当前值: {max_conc}")

    # sample.list / output_dir 由命令行注入引擎 inputs
    out_abs = os.path.abspath(args.output_dir)
    os.makedirs(out_abs, exist_ok=True)
    params[SAMPLE_LIST_KEY] = os.path.abspath(args.sample_list)
    params[OUTPUT_DIR_KEY] = out_abs

    # ---- 配置文件目录：固定写到本次 output_dir 下的 run_config/ 子目录 ----
    # 不再提供 --run-dir，也不再写到 parameter.json 同目录。原因：parameter.json 是
    # 「配好不动」的稳定配置，多个任务会共用同一目录，而 inputs.json 内容随任务不同
    # （sample_list / output_dir 各异），并发投递时会在参数目录互相覆盖，导致任务 B
    # 读到任务 A 的 inputs.json —— 串样本。output_dir 每次运行唯一，把配置落到其下
    # 可天然隔离，且让每个 output_dir 自包含（报告 + 配置 + 引擎目录）。
    # 注意子目录名不能以 _wesail 结尾，否则会被下方 deliver 的 glob("*_wesail")
    # 误当成引擎运行目录。
    run_dir = os.path.join(out_abs, "run_config")
    os.makedirs(run_dir, exist_ok=True)

    inputs_path = os.path.join(run_dir, "wesail.engine.inputs.json")
    with open(inputs_path, "w", encoding="utf-8") as f:
        json.dump(params, f, indent=2, ensure_ascii=False)

    threads = int(params.get("wesail.threads", 16))
    mem_gb = int(params.get("wesail.memory_gb", DEFAULT_MEMORY_GB))
    ds_cpu = int(params.get("wesail.downsample_cpu", 8))
    ncpu, host_mem = host_resources()

    print(f"[run_wesail] sample.list = {os.path.abspath(args.sample_list)}")
    print(f"[run_wesail] output_dir  = {os.path.abspath(args.output_dir)}")
    print(f"[run_wesail] 并发 task 上限 = {max_conc}（来源: {src}；miniwdl 为 "
          f"task_concurrency，按 task 计数而非样本数；如需调整请改 parameter.json 的 "
          f"{CONCURRENCY_KEY}）")
    print(f"[run_wesail] 每样本 threads = {threads}，单 task memory_gb = {mem_gb}")
    print(f"[run_wesail] DownsampleFq 限流核数 downsample_cpu = {ds_cpu}"
          f"（默认 8；机械盘 I/O 打满时可设 总核数÷目标并发，如 384÷4=96）")
    if ncpu:
        print(f"[run_wesail] 宿主机资源: {ncpu} 核 / {host_mem:.0f} GiB 内存")
        print(f"[run_wesail] 理论峰值占用: CPU ≤ {max_conc * threads} 核，"
              f"内存 ≤ {max_conc * mem_gb} GiB")
        if max_conc * threads > ncpu * 0.9:
            suggest = max(1, ncpu // threads)
            print(f"[run_wesail] 警告: 并发上限 × threads = {max_conc * threads} 核 已超过"
                  f"宿主机 {ncpu} 核的 90%，建议把 parameter.json 的 {CONCURRENCY_KEY} "
                  f"降到 {suggest}")
        if host_mem and max_conc * mem_gb > host_mem * 0.8:
            print(f"[run_wesail] 警告: 理论峰值内存 {max_conc * mem_gb} GiB 超过宿主机"
                  f" {host_mem:.0f} GiB 的 80%，请下调 {CONCURRENCY_KEY} 或 memory_gb")
    else:
        print(f"[run_wesail] 预计峰值 CPU 占用约 {max_conc * threads} 核，"
              f"内存约 {max_conc * mem_gb} GiB（无法读取宿主机资源，请自行确认）")
    print(f"[run_wesail] 引擎 inputs 已写出: {inputs_path}")

    # ---- 引擎运行目录（各 task 明细 / BAM、VCF 等中间产物）----
    # 直接放在 output_dir 下: miniwdl 的 --dir 是"父目录", 它会自己建
    #   <output_dir>/<时间戳>_wesail/
    # 因此不要自己再加目录层（曾出现 _wesail_run/<ts>_wesail/<ts>_wesail 双嵌套）。
    run_root = out_abs
    print(f"[run_wesail] 引擎运行目录 = {run_root}/<时间戳>_wesail")

    # ---- singularity 本地 sif 缓存集成（离线场景，一步到位）----
    # 后端由 --sif 隐式决定：提供 --sif 即走 singularity + 本地镜像缓存（离线），
    # 未提供则默认 docker（联网）。miniwdl 的 singularity 后端只认 registry（docker://），
    # 不认本地 sif；但它内置 [singularity] image_cache 机制：启动时在缓存目录按固定
    # 规则找 sif 文件，命中即直接用、完全跳过联网 pull。文件名规则（与 miniwdl 源码一致）:
    #   ("docker://" + image).replace("/", "_").replace(":", "_") + ".sif"
    # 这里把 sif 复制进缓存目录并重命名为上述文件名，再写进 miniwdl.cfg，
    # 实现"本地 sif 离线跑、无需 registry"。
    sif_cache_dir = None
    if args.sif:
        if not os.path.isfile(args.sif):
            sys.exit(f"[run_wesail] --sif 指定的文件不存在: {args.sif}")
        # image 值 = parameter.json 显式写的 wesail.docker，否则 WDL 默认值
        image = params.get("wesail.docker") or _wdl_default_docker(args.wdl) \
            or DEFAULT_DOCKER_IMAGE
        cache_name = _sif_cache_name(image)
        # normpath 折叠开头的 "//" 等多余斜杠；miniwdl 的 os.path.abspath 在 POSIX 下会保留 "//"
        sif_cache_dir = os.path.normpath(os.path.abspath(
            args.singularity_image_cache or
            os.path.join(os.path.expanduser("~"), "images_cache")))
        # miniwdl 的 MINIWDL__SINGULARITY__IMAGE_CACHE 环境变量优先级高于 --cfg，
        # 若指向别处会令本脚本复制进去的 sif 完全不被使用、退化为联网 pull。
        # 启动 miniwdl 子进程时会把它强制覆盖为本次缓存目录（见下方 subprocess.call），
        # 因此这里只提示、不中断，保证 --singularity-image-cache 始终说了算。
        env_cache = os.environ.get("MINIWDL__SINGULARITY__IMAGE_CACHE", "").strip()
        if env_cache:
            env_cache_norm = os.path.normpath(
                os.path.abspath(os.path.expandvars(os.path.expanduser(env_cache))))
            if env_cache_norm != sif_cache_dir:
                print(f"[run_wesail] 提示: 环境变量 MINIWDL__SINGULARITY__IMAGE_CACHE="
                      f"{env_cache} 与本次镜像缓存目录 {sif_cache_dir} 不一致，"
                      f"将在启动 miniwdl 时覆盖为 {sif_cache_dir}。")
        os.makedirs(sif_cache_dir, exist_ok=True)
        dst = os.path.join(sif_cache_dir, cache_name)
        if os.path.abspath(args.sif) == os.path.abspath(dst):
            print(f"[run_wesail] sif 已在镜像缓存目录且命名正确: {dst}")
        elif os.path.exists(dst):
            print(f"[run_wesail] 镜像缓存已存在，跳过复制: {dst}")
        else:
            # 复制前检查目标分区剩余空间，不足则直接报错退出并给出指引，
            # 避免 5GB 大文件复制到一半因磁盘满而失败。
            try:
                src_size = os.path.getsize(args.sif)
                free = shutil.disk_usage(sif_cache_dir).free
                if free < src_size + SPACE_MARGIN_BYTES:
                    sys.exit(
                        f"[run_wesail] 镜像缓存分区剩余空间不足：需约 "
                        f"{(src_size + SPACE_MARGIN_BYTES) / 1024**3:.1f} GiB，当前仅剩 "
                        f"{free / 1024**3:.1f} GiB。请用 --singularity-image-cache 指向"
                        f"剩余空间更大的分区，或清理磁盘后重试。")
            except OSError:
                # 部分网络/特殊文件系统不支持 disk_usage，降级为直接复制
                pass
            shutil.copy2(args.sif, dst)
            print(f"[run_wesail] 已复制 sif 到镜像缓存: {dst}")
        print(f"[run_wesail] 镜像名 image = {image}"
              f"（wesail.docker 未填写时自动取 WDL 默认值）")
    elif args.singularity_image_cache:
        print("[run_wesail] 提示: --singularity-image-cache 仅在提供 --sif 时生效，已忽略")

    cfg_path = os.path.join(run_dir, "miniwdl.cfg")
    backend_line = ""
    if args.sif:
        backend_line = 'container_backend = "singularity"\n'
    with open(cfg_path, "w", encoding="utf-8") as f:
        # container_backend: 容器后端（默认 docker；提供 --sif 时用 singularity）
        # task_concurrency: 并发 task 上限;
        # allow_any_input: fastq 路径由 samples.json 经 read_json 转为 File,
        #   非 workflow 显式输入, miniwdl 默认拒绝, 需显式放开;
        # call_cache: 记录并复用已成功 task 的结果（miniwdl 默认关闭!）,
        #   重投时输入未变的 task 秒级跳过, 修改过的 task 及其下游自动重算
        f.write("[scheduler]\n" + backend_line +
                "task_concurrency = %d\n"
                "scatter_tag_max = 64\n"
                "[file_io]\nallow_any_input = true\n"
                "[call_cache]\nput = true\nget = true\n" % max_conc)
        # image_cache: singularity 后端本地 sif 缓存目录（--sif 时写入；命中即离线、不联网）
        if sif_cache_dir:
            f.write("[singularity]\nimage_cache = %s\n" % sif_cache_dir)
    cmd = ["miniwdl", "run", args.wdl, "-i", inputs_path, "--cfg", cfg_path,
           "--dir", run_root]
    if args.as_me and not args.sif:
        cmd.append("--as-me")
    if args.sif:
        print("[run_wesail] 容器后端: singularity（以当前用户运行，忽略 --as-me）")
    else:
        print("[run_wesail] 容器后端: docker")
    print(f"[run_wesail] miniwdl 并发配置: {cfg_path} (task_concurrency={max_conc})")

    print("[run_wesail] 执行命令: " + " ".join(cmd))
    if args.dry_run:
        print("[run_wesail] dry-run，未启动流程")
        return

    # 注意: miniwdl 会自行安装 SIGHUP/SIGTERM 处理器（覆盖 nohup 设的忽略），
    # 所以终端断开（关窗口 / SSH 掉线）会让它 aborting :: signal: 1。
    if sys.stdin.isatty() and not os.environ.get("TMUX") and not os.environ.get("STY"):
        print("[run_wesail] 提示: 当前在交互式终端里直接运行, 终端断开会给 miniwdl 发 "
              "SIGHUP 导致流程中止（nohup 挡不住）。请用 "
              "setsid nohup ... & 或在 tmux/screen 会话里跑。")

    # 让 --singularity-image-cache 始终说了算：miniwdl 的 MINIWDL__* 环境变量
    # 优先级高于 --cfg，父进程残留的旧缓存目录（如 wes_eval_image_cache）会让
    # 离线 sif 命中失败、退化成联网 pull。这里在子进程里覆盖为本脚本本次计算的
    # 缓存目录（而非仅仅 unset，顺带屏蔽 ~/.config/miniwdl.cfg 的旧值）。
    child_env = os.environ.copy()
    if sif_cache_dir:
        child_env["MINIWDL__SINGULARITY__IMAGE_CACHE"] = sif_cache_dir
    ret = subprocess.call(cmd, env=child_env)
    if ret != 0:
        sys.exit(ret)

    # ---- 交付: 把报告三件套从引擎目录复制到用户指定的 output_dir ----
    # 说明: WDL 里的 DeliverResults 只在容器工作目录内投递（容器内的 output_dir 通常
    #       不可写, 直接 cp 不会落到宿主机), 真正的"落地到 output_dir"在这步完成。
    # miniwdl 会在 --dir 下自建 <时间戳>_wesail, 取最新那个
    cands = sorted(glob.glob(os.path.join(run_root, "*_wesail")),
                   key=os.path.getmtime)
    search_root = cands[-1] if cands else run_root
    print(f"[run_wesail] 引擎实际运行目录 = {search_root}")
    n = deliver(search_root, out_abs)
    if n == 0:
        print(f"[run_wesail] 警告: 未能定位报告文件, 请到引擎运行目录查找: {search_root}")
    else:
        print(f"[run_wesail] 已交付 {n} 个文件到: {out_abs}")


if __name__ == "__main__":
    main()
