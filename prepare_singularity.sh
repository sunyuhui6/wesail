#!/usr/bin/env bash
# prepare_singularity.sh — 在集群上准备 WeSail 的 singularity 运行环境（单机/登录节点直接跑）
#
# 作用：检查 singularity/apptainer 与 miniwdl、设置镜像缓存目录、把 WeSail 镜像
#       转成 .sif 文件并验证镜像结构。跑完后用 run_wesail.py 的 --sif 指定 sif 路径即可
#       （会自动切到 singularity 后端并离线运行，无需改 parameter.json、无需 registry）。
#
# 用法（来源二选一，脚本自动判断；--sif-dir 可指定 sif 输出目录）：
#   bash prepare_singularity.sh /path/to/wesail-1.0.tar
#   bash prepare_singularity.sh /path/to/wesail-1.0.tar --sif-dir /data/wesail_images
#   bash prepare_singularity.sh ghcr.io/sunyuhui6/wesail:1.0       # 从镜像仓库拉取转
#   不带来源参数时默认尝试拉取 ghcr.io/sunyuhui6/wesail:1.0（离线/内网请用 tar）
#   sif 输出目录优先级：--sif-dir > 环境变量 SIF_DIR > $HOME/wesail_images
#
# 前提：
#   - tar 方式：先在有 docker 的机器上 docker save -o wesail-1.0.tar wesail:1.0
#   - registry 方式：镜像在该仓库可见；私有仓库需先配 SINGULARITY_DOCKER_USERNAME/PASSWORD
#
# 说明：旧版 singularity 直接转 docker-daemon:// 会报 "client version 1.22 too old"，
#       本脚本主推 tar 归档（docker-archive://）——不经过 docker daemon API，规避该问题。

set -euo pipefail

# ---- 参数解析：支持 --sif-dir <dir> / --sif-dir=<dir> 与位置参数 <source> ----
SRC=""
OPT_SIF_DIR=""
while [ $# -gt 0 ]; do
    case "$1" in
        --sif-dir)
            if [ $# -lt 2 ] || [ -z "${2:-}" ]; then
                echo "错误: --sif-dir 需要一个目录参数" >&2
                exit 1
            fi
            OPT_SIF_DIR="$2"
            shift 2
            ;;
        --sif-dir=*)
            OPT_SIF_DIR="${1#--sif-dir=}"
            if [ -z "$OPT_SIF_DIR" ]; then
                echo "错误: --sif-dir 需要一个目录参数" >&2
                exit 1
            fi
            shift
            ;;
        -h|--help)
            echo "用法: bash prepare_singularity.sh [SOURCE] [--sif-dir DIR]"
            echo "  SOURCE       本地 wesail-1.0.tar 路径，或镜像仓库名（默认 ghcr.io/sunyuhui6/wesail:1.0）"
            echo "  --sif-dir    sif 输出目录（默认 \$SIF_DIR，否则 \$HOME/wesail_images）"
            exit 0
            ;;
        -*)
            echo "错误: 未知参数 $1（用 --help 查看用法）" >&2
            exit 1
            ;;
        *)
            if [ -n "$SRC" ]; then
                echo "错误: 只能指定一个镜像来源（当前: $SRC 与 $1）" >&2
                exit 1
            fi
            SRC="$1"
            shift
            ;;
    esac
done

SIF_NAME="wesail_1.0.sif"
SIF_DIR="${OPT_SIF_DIR:-${SIF_DIR:-$HOME/wesail_images}}"
# sif 大小约 5GB，转换前要求目标分区至少剩余这么多（含缓冲）
MIN_FREE_GB=6

echo "==> [1/5] 检查容器工具"
SING=""
if command -v singularity >/dev/null 2>&1; then
    SING="singularity"
elif command -v apptainer >/dev/null 2>&1; then
    SING="apptainer"
fi
if [ -z "$SING" ]; then
    echo "    错误: 未找到 singularity / apptainer。请先安装，或 module load 对应模块。"
    exit 1
fi
echo "    使用: $SING"
# miniwdl 的 singularity 后端固定调用 `singularity` 命令；若集群只装了 apptainer
# 且没有 singularity 软链，给出提示（apptainer 安装通常自带 singularity 兼容链接）。
if [ "$SING" = "apptainer" ] && ! command -v singularity >/dev/null 2>&1; then
    echo "    提示: 只找到 apptainer、没有 singularity 命令。miniwdl 需要 singularity 可执行。"
    echo "          可自建软链: mkdir -p ~/bin && ln -s \"$(command -v apptainer)\" ~/bin/singularity"
    echo "          并确保 ~/bin 在 PATH 中（export PATH=\$HOME/bin:\$PATH）。"
fi

echo "==> [2/5] 检查 miniwdl"
if ! command -v miniwdl >/dev/null 2>&1; then
    echo "    错误: 未找到 miniwdl。请先安装: pip install 'miniwdl>=1.15'"
    exit 1
fi
echo "    miniwdl 已就绪"

echo "==> [3/5] 设置 singularity 转换缓存目录（避免临时 blob 撑爆 \$HOME）"
CACHE_DIR="${SINGULARITY_CACHEDIR:-$HOME/.singularity_cache}"
mkdir -p "$CACHE_DIR"
export SINGULARITY_CACHEDIR="$CACHE_DIR"
export APPTAINER_CACHEDIR="$CACHE_DIR"
echo "    缓存目录: $CACHE_DIR"
echo "    建议写进 ~/.bashrc 长期生效:"
echo "      export SINGULARITY_CACHEDIR=$CACHE_DIR"
echo "      export APPTAINER_CACHEDIR=$CACHE_DIR"

echo "==> [4/5] 确定镜像来源"
echo "    sif 输出目录: $SIF_DIR"
if [ -z "$SRC" ]; then
    echo "    未提供来源，默认按 registry 拉取 ghcr.io/sunyuhui6/wesail:1.0（离线/内网建议用 tar）"
    SRC="ghcr.io/sunyuhui6/wesail:1.0"
fi

mkdir -p "$SIF_DIR"

# sif 输出分区空间检查（sif 约 5GB）
FREE_GB=$(df -BG --output=avail "$SIF_DIR" 2>/dev/null | tail -1 | tr -dc '0-9')
if [ -n "$FREE_GB" ] && [ "$FREE_GB" -lt "$MIN_FREE_GB" ]; then
    echo "    错误: sif 输出目录 $SIF_DIR 所在分区仅剩 ${FREE_GB}GB，"
    echo "          生成 sif 约需 ${MIN_FREE_GB}GB。请用 --sif-dir 指向更大分区后重试："
    echo "            bash prepare_singularity.sh $SRC --sif-dir /data/wesail_images"
    exit 1
fi

SIF_PATH="$SIF_DIR/$SIF_NAME"

if [ -f "$SIF_PATH" ]; then
    echo "    sif 已存在，跳过转换: $SIF_PATH"
else
    if [ -f "$SRC" ]; then
        # docker save 导出的 tar 归档
        echo "    检测到 tar 归档: $SRC"
        echo "    转换 docker-archive -> sif（约 5GB，请耐心等待）"
        "$SING" build --force "$SIF_PATH" "docker-archive://$SRC"
    else
        # registry 镜像名
        echo "    按镜像仓库拉取: $SRC"
        echo "    拉取 docker://$SRC -> sif（约 5GB，请耐心等待）"
        "$SING" pull --force "$SIF_PATH" "docker://$SRC"
    fi
fi
ls -lh "$SIF_PATH"

echo "==> [5/5] 验证镜像结构"
if "$SING" exec "$SIF_PATH" ls /opt/wesail/scripts/make_report.py >/dev/null 2>&1; then
    echo "    镜像结构正常（/opt/wesail/scripts/make_report.py 存在）"
else
    echo "    警告: 未在镜像中找到 /opt/wesail/scripts/make_report.py，请核对镜像是否为 wesail"
fi

echo ""
echo "=============================================================="
echo "准备完成。接下来用 --sif 指定 sif 路径跑流程（自动切 singularity 后端、"
echo "复制进本地镜像缓存后离线运行，无需 registry、无需改 parameter.json）："
echo ""
echo "    python run_wesail.py sample.list parameter.json /path/to/output_dir \\"
echo "        --sif $SIF_PATH"
echo ""
echo "可选：自定义 singularity 镜像缓存目录（默认 ~/images_cache，会再占用约 5GB，"
echo "若 \$HOME 空间紧张请指向大分区）："
echo "    python run_wesail.py sample.list parameter.json /path/to/output_dir \\"
echo "        --sif $SIF_PATH --singularity-image-cache /data/images_cache"
echo "=============================================================="
