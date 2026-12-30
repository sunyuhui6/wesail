# WeSail

**WeSail** 是一款全外显子组测序（WES）分析流程，基于 [WDL](https://openwdl.org/) 1.0 编写，由 [miniwdl](https://github.com/chanzuckerberg/miniwdl) 调度，在 Docker 或 Singularity 容器中运行。

---

## ✨ 特性

- **完整 WES 分析**：数据质控（fastp）→ 可选下采样（seqtk）→ 比对（bwa-mem2）→ BAM 质控（MarkDuplicates / AlignmentSummary / InsertSize / 唯一比对率）→ 上靶率（PE/SE）→ 深度与覆盖度（mosdepth）→ HsMetrics → GC bias → 变异检测与评估（GATK + hap.py）→ 可选 Somatic Mutation（VarScan2）。
- **精简报告**：只保留核心结果图表与表格，不含各模块的「指标说明」、「总结」与「联系人」模块。
- **双语报告**：一次运行同时产出 `report.CN.html`（中文）与 `report.EN.html`（英文），共享同一份 `merge_result.xlsx` 与 `all.metrics.tsv`。
- **报告三件套**：网页报告（中/英）＋ Excel 大表＋ TSV 明细。

---

## 📁 目录结构

```
wesail/
├── wesail.wdl                # WDL 1.0 主流程
├── run_wesail.py             # 启动器（sample.list + parameter.json + output_dir）
├── prepare_reference.py      # 参考数据库准备器（生成索引 + parameter.json 半成品）
├── parameter.template.json   # parameter.json 可基于该模板填写，也可基于上述 prepare_reference.py 的半成品填写
├── sample.template.list      # 样本清单模板
├── gene.list                 # 重点基因清单（模块 6 可选）
├── scripts/                  # 流程内脚本（make_report.py / map_readcount.pl 等）
└── README.CN.md / README.EN.md
```

---

## 🚀 快速开始

### 1. 获取分析环境（二选一）

WeSail 的分析镜像名为 `wesail:1.0`。根据目标服务器是否有 Docker 权限，选择下面两种获取方式之一：

> 获取渠道：`wesail-1.0.tar`（离线 tar 包）与 `wesail_1.0.sif`（离线 sif 文件）由 **MGI 试剂盒售后团队**提供，如需获取请联系 MGI 试剂盒的售后团队。

#### 方式 A：Docker —— 离线 tar 包

适用：服务器有 Docker 权限。由发布方 `docker save` 导出后交付，接收方本地导入：

```bash
docker load -i wesail-1.0.tar
docker images | grep wesail   # 应看到 wesail:1.0
```

> 导入后镜像名即为 `wesail:1.0`，与 WDL 内置镜像名一致，无需额外配置。运行见第 3 步（不加 `--sif`）。

#### 方式 B：Singularity —— 离线 sif 文件

适用：服务器无 Docker（如集群 / HPC 节点）。直接使用发布方提供的 `wesail_1.0.sif`（约 5GB，已由发布方从镜像预转好），无需联网、无需任何转换：

```bash
ls -lh wesail_1.0.sif   # 确认拿到 sif 文件
```

> 运行见第 3 步，加 `--sif /path/to/wesail_1.0.sif` 即可，无需改 `parameter.json`。

> 镜像已内置 bwa-mem2 / samtools / bcftools / GATK4 / Picard / fastp / mosdepth / seqtk / hap.py / rtg-tools / VarScan2 以及 python3(pandas/numpy/matplotlib/openpyxl) 等全部依赖。

### 2. 准备输入

- **sample.list**：4 列，制表符分隔 —— `sampleId  sampleName  fq1  fq2`（fq1/fq2 为测序 reads 的 R1/R2，支持 `.fq.gz`）。

  ```
  0901_42_200_UDB137	0901_42_200_UDB137	/path/xxx_1.fq.gz	/path/xxx_2.fq.gz
  ```

- **parameter.json**：复制 `parameter.template.json` 填写（见下文「输入文件说明」）。

### 3. 运行

```bash
# 方式 A（Docker）
python run_wesail.py sample.list parameter.json /path/to/output_dir

# 方式 B（Singularity）
python run_wesail.py sample.list parameter.json /path/to/output_dir --sif /path/to/wesail_1.0.sif

# 后台稳定运行（服务器 / SSH 断连不中断，以方式 A 为例）
setsid nohup python run_wesail.py sample.list parameter.json /path/to/output_dir > run.log 2>&1 &
```

> `setsid` 让进程脱离当前终端会话，即使 SSH 断开，分析也会在后台继续运行、不中断。

### 4. 查看结果

输出目录（`output_dir`）下直接得到 4 个交付文件：

| 文件 | 说明 |
|---|---|
| `report.CN.html` | 中文网页报告（精简，核心结果） |
| `report.EN.html` | 英文网页报告（精简，核心结果） |
| `merge_result.xlsx` | 全指标大表 + 明细 sheet |
| `all.metrics.tsv` | 全指标 TSV |

各步骤的中间文件（BAM / VCF / FASTQ 等）位于 `output_dir/<时间戳>_wesail/`（miniwdl 引擎运行目录）下，按 `call-<任务名>-<序号>-<样本>*/out/` 组织；`<id>` 即 `sample.list` 中的 `sample_id`，`<序号>` 为样本在 `sample.list` 中的顺序（从 0 开始）：

| 想找的结果 | 所在目录与文件 | 说明 |
|---|---|---|
| 比对结果（原始排序 BAM） | `call-Align-*/out/<id>.sort.bam`（`.sort.bam.bai`、`<id>.name.sort.bam`） | bwa-mem2 比对后 samtools 排序 |
| **比对结果（去重后 BAM，推荐）** | `call-BamQC-*/out/<id>.dedup.bam`（`.bai`） | MarkDuplicates 去重；捕获率、覆盖度、HsMetrics、重点基因覆盖等统计均基于该 BAM |
| BQSR 后 BAM | `call-VariantCall-*/out/<id>.bqsr.bam`（`.bai`） | 提供 `dbsnp_vcf` / `known_indels_vcf` 时生成；缺失时等同 `dedup.bam` |
| **胚系变异 VCF（PASS 过滤，推荐）** | `call-VariantCall-*/out/<id>.pass.vcf.gz`（`.tbi`） | 硬过滤后 PASS 变异；同目录另有 `<id>.vcf.gz`、`<id>.filtered.vcf.gz`、`<id>.g.vcf.gz` |
| 体细胞突变结果（可选） | `call-SomaticVarscan-*/out/<id>.varscan.vcf` | `somatic_mutation="true"` 时生成；同目录另有 `<id>.somatic.bam` |
| 下采样 / 质控 FASTQ | `call-DownsampleFq-*/out/<id>.ds_1.fq.gz`、`<id>.ds_2.fq.gz`；`call-FastpQC-*/out/<id>.clean_1.fq.gz`、`<id>.clean_2.fq.gz` | 下采样及 fastp 质控后的 reads |
| 覆盖度 / 捕获率 / GC / 变异评估 | `call-MosdepthCov-*/out/`、`call-CaptureRate-*/out/`、`call-HsMetrics-*/out/`、`call-GCBias-*/out/`、`call-HappyEval-*/out/`、`call-GeneCoverage-*/out/` | 各模块统计表与绘图数据 |

> 本次运行的完整输入、输出清单与日志见 `output_dir/<时间戳>_wesail/inputs.json`、`outputs.json`、`workflow.log`；运行配置见 `output_dir/run_config/`。

---

## 📝 输入文件说明

### 1. sample.list

四列、制表符分隔：

1. `sample_id`：样本唯一 ID（用于引擎内部定位）；
2. `sample_name`：报告展示用样本名；
3. `fq1`：read1 的 FASTQ（`.fq` / `.fq.gz`）；
4. `fq2`：read2 的 FASTQ。

> `sample_id` 与 `sample_name` 可以一致（只需保证各样本唯一即可）。

### 2. 准备参考数据库（首次使用，跑一次即可）

**首次使用 WeSail 时，建议先运行一次 `prepare_reference.py`**——它会一步生成运行所需的全部数据库文件（`.fai` / `.dict` / bwa-mem2 index / rtg SDF），并生成一个包含全部字段的 `parameter.json` 半成品。

先下载参考基因组（**推荐 `GRCh38_no_alt.fa`**，也可跳过下载步骤，直接用本地已有的参考基因组）：

```bash
# GRCh38_no_alt_analysis_set（GCA_000001405.15，不含 ALT contigs / decoys）-> GRCh38_no_alt.fa
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
gzip -d GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
mv GCA_000001405.15_GRCh38_no_alt_analysis_set.fna GRCh38_no_alt.fa
```

然后一步生成数据库文件与 `parameter.json` 半成品：

```bash
# 有 docker
python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database --threads 4 --out-json parameter.json

# 无 docker（singularity）
python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database --sif wesail_1.0.sif --threads 4 --out-json parameter.json
```

脚本会把参考基因组复制为 `/path/to/database` 下的真实文件，并在该目录产出 `.fai`、`.dict`、bwa-mem2 index、`<参考名>.sdf` 目录，同时在当前目录生成 `parameter.json`。

> 该 `parameter.json` 是**半成品**：参考相关字段已自动填好，`wesail.proCov_bed` / `wesail.tarCov_bed` 为占位符，需你补充填写探针/靶区 bed，以及可选的 dbSNP / known indels / 真值集等。填完整后，**只要不更换参考基因组，这个参数文件就无需再改**，后续每次运行只需更新 `sample.list` 即可。

> 若使用 dbSNP / known indels（`.vcf.gz`），需先建立 tabix 索引：`tabix -p vcf xxx.vcf.gz`。

### 3. parameter.json 关键字段

| 字段 | 说明 |
|---|---|
| `wesail.proCov_bed` | 探针覆盖区（上靶率统计用） |
| `wesail.tarCov_bed` | 靶区（覆盖度/均一性/变异检测区间） |
| `wesail.reference_fasta` / `.fai` / `.dict` | 参考基因组及索引/字典（由 `prepare_reference.py` 自动生成） |
| `wesail.bwa_mem2_index` | bwa-mem2 索引文件数组（由 `prepare_reference.py` 自动生成） |
| `wesail.wes_call_var` | 变异检测总开关（true/false） |
| `wesail.dbsnp_vcf` | dbSNP 变异注释位点 VCF（可选，需配套 `.tbi`）。以 hg38 为例：[Homo_sapiens_assembly38.dbsnp138.vcf.gz](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz)（dbSNP b138） |
| `wesail.known_indels_vcf` | BQSR 已知 Indel 位点 VCF（可选，需配套 `.tbi`）。以 hg38 为例：[Mills_and_1000G_gold_standard.indels.hg38.vcf.gz](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz)（Mills & 1000G 金标准） |
| `wesail.truth_vcf` | 变异真值集 VCF（hap.py 评估用，可选，需配套 `.tbi`）；填写后则开启变异评估功能（需同时填写 `wesail.truth_vcf_idx` 与 `wesail.truth_bed`）。以 hg38 为例：[HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz)（GIAB **NIST v4.2.1** 的 **HG001 / NA12878 样本变异标准集**，在 `GRCh38_no_alt_analysis_set` 参考坐标系下生成） |
| `wesail.truth_vcf_idx` | `wesail.truth_vcf` 的 tabix 索引（`.tbi`）。以 hg38 为例：[HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi) |
| `wesail.truth_bed` | 真值集高置信区间 BED（high-confidence benchmark BED，hap.py 评估用，可选）。以 hg38 为例：[HG001_GRCh38_1_22_v4.2.1_benchmark.bed](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.bed)（同属上述 GIAB NIST v4.2.1 HG001 / NA12878 标准集，`GRCh38_no_alt_analysis_set` 坐标系） |
| `wesail.ref_sdf_files` | hap.py（rtg vcfeval）所需的参考 SDF 目录内全部文件（由 `prepare_reference.py` 自动生成并填入；仅在启用真值集变异评估时生效） |
| `wesail.gene_gtf` | 基因结构注释 GTF（重点基因覆盖度，模块 6，可选，需与 `wesail.gene_list` 同时提供）。以 hg38 为例：[hg38.refGene.gtf.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.refGene.gtf.gz) |
| `wesail.gene_list` | 重点基因清单（每行一个基因名，模块 6，可选，需与 `wesail.gene_gtf` 同时提供；无通用下载地址，按试剂盒/项目需求自行整理） |
| `wesail.somatic_mutation` | 体细胞突变检测总开关（true/false，默认 false；`"true"` 开启模块 7） |
| `wesail.bwa_mem2_params` | bwa-mem2 mem 自定义参数串（留空 = 使用 bwa-mem2 默认参数；填写后以所填参数为准，替代默认参数，例如 `"-k 31 -B 15 -K 100000000 -Y"`） |
| `wesail.threads` | 每样本比对线程数（默认 16） |
| `wesail.hc_threads` | HaplotypeCaller 每样本线程数（默认 16） |
| `wesail.downsample_depth` | 目标下采样深度（默认 230；0 = 关闭） |
| `wesail.downsample_cpu` | DownsampleFq 的 CPU 预留 / I/O 限流值（默认 8） |
| `wesail.max_concurrent_tasks` | 并发任务数上限（默认 48，对应 miniwdl `task_concurrency`，按 task 计数而非样本数） |

> 上述每个 `.vcf.gz` 还需配套的 tabix 索引（`.tbi`，同目录下载，或用 `tabix -p vcf xxx.vcf.gz` 生成）。

> **注意参考基因组子版本。** "hg38 / GRCh38" 包含多个子版本（如 `GRCh38.p13` / `GRCh38.p14`、UCSC `hg38`、`GRCh38_full_analysis_set`、`GRCh38_no_alt_analysis_set`）。上表 GIAB NIST v4.2.1 HG001 标准集是在 **`GRCh38_no_alt_analysis_set`**（`GCA_000001405.15`，不含 ALT contigs 与 decoys）坐标系下生成的，请使用 **`GRCh38_no_alt.fa`** 作为 `wesail.reference_fasta` 与这些资源配套；若混用其他 GRCh38 子版本（如含 ALT contigs 的 UCSC `hg38.fa`），会导致序列字典/坐标不一致，进而在 BQSR 与 hap.py 评估中产生严重错误。参考基因组、探针 BED、dbSNP、known indels 及真值集必须全部使用同一版本。参考基因组由用户自行下载，索引与 `parameter.json` 由 `prepare_reference.py` 一次生成（见「准备参考数据库」）。

---

## 📊 报告内容（精简后）

报告按模块展示核心结果，中文 `report.CN.html` 与英文 `report.EN.html` 内容一致、仅语言不同：

1. **数据质控与下采样**（fastp / seqtk）：Read/Q20/Q30/GC、下采样前/后碱基量；
2. **比对与捕获**：比对率 / 唯一比对率 / 重复率 / 上靶率 / 靶中靶；
3. **覆盖度与均一性**：平均深度 / ≥1X…100X 覆盖 / Uniformity / Fold80；
4. **GC bias**：AT/GC 分离度、Dropout、归一化覆盖曲线、碱基组成；
5. **变异检测与评估**（可选）：SNP/InDel 计数、dbSNP 率、TiTv、Precision/Sensitivity/F-measure；
6. **重点基因覆盖度**（可选）：基因 CDS 覆盖 heatmap；
7. **Somatic Mutation 检测**（可选）：VarScan2 检出的 SNP/InDel 数。

---

## ❓ 常见问题

- **换参考基因组**（如 T2T-YAO）：缺少 dbSNP / known-indels / 真值集时，在 `parameter.json` 中留空或删除对应字段即可——流程会自动跳过 BQSR / VariantMetrics / hap.py 评估，仅比对、覆盖度等核心分析不受影响。
- **报错 `Sequence dictionaries are not the same size`**：dbSNP 与参考基因组的字典不一致，需用 GATK `UpdateVcfSequenceDictionary` 重建并重新 tabix。
- **并发任务相互覆盖配置**：多个任务需用不同的 `output_dir` 隔离。

---

## 📦 依赖

- Python 3.7+（启动器 `run_wesail.py` 宿主机侧运行，无需 pandas/matplotlib）；
- miniwdl + Docker（或 Singularity / Apptainer + `.sif`）；
- 分析容器镜像 `wesail:1.0`（Docker 路线：离线 tar 包导入；Singularity 路线：发布方提供的 `.sif` 文件）。

---

## 📄 License

本项目采用 [MIT License](LICENSE)。
