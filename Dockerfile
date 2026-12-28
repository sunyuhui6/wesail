#===============================================================================
# wesail:1.0 Docker 镜像
#   bwa-mem2 / samtools / bcftools / varscan / htslib(tabix) / gatk4 / picard / fastp
#   fastqc / mosdepth / seqtk / rtg-tools / hap.py(独立 env, py2.7) / perl(核心模块)
#   / python3(pandas, numpy, matplotlib, openpyxl, pysam) / fonts-noto-cjk
#   构建: docker build -t wesail:1.0 .
FROM mambaorg/micromamba:1.5.10

USER root

# 国内服务器加速: conda 包走清华 TUNA 镜像。境外 anaconda.org 直连在国内极慢,
# 且 micromamba 在 docker build 的非 TTY 环境下不显示 solve/下载进度条,
# 表现为 Step 3 长时间"卡住不动"（实为慢, 并非死锁）; 海外网络可删除此行。
RUN printf 'channels:\n  - conda-forge\n  - bioconda\nchannel_alias: https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud\n' \
        > /root/.mambarc

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        bwa-mem2=2.2.1 \
        samtools=1.21 \
        bcftools=1.21 \
        varscan=2.4.6 \
        htslib=1.21 \
        gatk4=4.6.1.0 \
        picard=3.3.0 \
        fastp=0.24.0 \
        fastqc=0.12.1 \
        mosdepth=0.3.10 \
        seqtk=1.4 \
        rtg-tools=3.12.1 \
        perl=5.32 \
        python=3.10 \
        pandas \
        numpy \
        matplotlib \
        openpyxl \
        pysam \
    && micromamba clean -a -y

# ---- hap.py 独立环境（bioconda 的 hap.py 0.3.15 仅有 py2.7 构建, 与 base 的
#      py3.10 冲突, 必须单独建 env; 且其脚本 shebang 未被 conda 改写,
#      直接执行会误用 base 的 python3, 故 wrapper 显式指定 happy 环境的
#      python2 解释器; hap.py 运行时从 PATH 调用 base 环境的
#      samtools/bcftools/rtg vcfeval, 互不影响）----
RUN micromamba create -y -n happy -c conda-forge -c bioconda \
        hap.py=0.3.15 \
    && micromamba clean -a -y \
    && printf '#!/bin/bash\nexec /opt/conda/envs/happy/bin/python /opt/conda/envs/happy/bin/hap.py "$@"\n' \
        > /opt/conda/bin/hap.py \
    && chmod +x /opt/conda/bin/hap.py

# ---- CJK 字体（报告图表中文显示, 防方块字）----
RUN apt-get update && apt-get install -y --no-install-recommends fonts-noto-cjk \
    && rm -rf /var/lib/apt/lists/*

# ---- 流程脚本（4 个自有 python + 1 个兜底 perl）----
COPY scripts/ /opt/wesail/scripts/
RUN chmod +x /opt/wesail/scripts/*.py /opt/wesail/scripts/*.pl 2>/dev/null || true

# autoeval 遗留 perl 脚本通过环境变量 $SAMTOOLS 定位 samtools
ENV SAMTOOLS=/opt/conda/bin/samtools
ENV MPLBACKEND=Agg
ENV PATH=/opt/conda/bin:${PATH}

WORKDIR /data
CMD ["/bin/bash"]
