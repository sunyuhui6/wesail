<p align="center">
  <img src="assets/banner.png" alt="WeSail">
</p>

<div align="center">

[中文文档](README.CN.md) · **English**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

</div>

---

# WeSail

**WeSail** is a whole-exome sequencing (WES) analysis pipeline. It is written in [WDL](https://openwdl.org/) 1.0, orchestrated by [miniwdl](https://github.com/chanzuckerberg/miniwdl), and runs inside Docker or Singularity containers.

---

## ✨ Features

- **Complete WES analysis**: data QC (fastp) → optional downsampling (seqtk) → alignment (bwa-mem2) → BAM QC (MarkDuplicates / AlignmentSummary / InsertSize / unique-mapping rate) → on-target rate (PE/SE) → depth & coverage (mosdepth) → HsMetrics → GC bias → variant calling & evaluation (GATK + hap.py) → optional somatic mutation detection (VarScan2).
- **Slim report**: keeps only the core result tables and charts, without the per-module "metric documentation", the "Summary" module or the "Contact" module.
- **Bilingual reports**: one run produces both `report.CN.html` (Chinese) and `report.EN.html` (English), sharing a single `merge_result.xlsx` and `all.metrics.tsv`.
- **Report bundle**: web reports (CN/EN) + Excel workbook + TSV.

---

## 📁 Directory layout

```
wesail/
├── wesail.wdl                # WDL 1.0 main workflow
├── run_wesail.py             # launcher (sample.list + parameter.json + output_dir)
├── prepare_reference.py      # reference-database builder (indexes + parameter.json skeleton)
├── parameter.template.json   # parameter.json can be filled from this template, or from the skeleton produced by prepare_reference.py
├── sample.template.list      # sample-list template
├── gene.list                 # key-gene list (module 6, optional)
├── scripts/                  # in-pipeline scripts (make_report.py, map_readcount.pl, ...)
└── README.CN.md / README.EN.md
```

---

## 🚀 Quick start

### 1. Get the analysis environment (choose one)

The WeSail analysis image is named `wesail:1.0`. Pick one of the two ways below, depending on whether the target server has Docker.

> How to obtain the files: the `wesail-1.0.tar` (offline tarball) and `wesail_1.0.sif` (offline sif file) are provided by the **MGI reagent-kit after-sales team** — contact the MGI reagent-kit after-sales team to obtain them.

#### Option A: Docker — offline tarball

For servers with Docker. The distributor exports the image and hands over the file; the recipient imports it locally:

```bash
docker load -i wesail-1.0.tar
docker images | grep wesail   # should show wesail:1.0
```

> After import, the image name is exactly `wesail:1.0`, matching the name baked into the WDL — no further configuration needed. See step 3 to run (no `--sif`).

#### Option B: Singularity — offline sif file

For servers without Docker (e.g. cluster / HPC nodes). Use the `wesail_1.0.sif` provided by the distributor (~5GB, pre-converted from the image) — no network, no conversion needed:

```bash
ls -lh wesail_1.0.sif   # confirm you have the sif file
```

> See step 3 to run — add `--sif /path/to/wesail_1.0.sif`, no `parameter.json` changes needed.

> The image bundles bwa-mem2 / samtools / bcftools / GATK4 / Picard / fastp / mosdepth / seqtk / hap.py / rtg-tools / VarScan2 plus python3 (pandas/numpy/matplotlib/openpyxl) and all other dependencies.

### 2. Prepare inputs

- **sample.list**: 4 tab-separated columns — `sampleId  sampleName  fq1  fq2` (fq1/fq2 are R1/R2 FASTQ, `.fq.gz` supported).

  ```
  0901_42_200_UDB137	0901_42_200_UDB137	/path/xxx_1.fq.gz	/path/xxx_2.fq.gz
  ```

- **parameter.json**: copy `parameter.template.json` and fill it in (see "Input files" below).

### 3. Run

```bash
# Option A (Docker)
python run_wesail.py sample.list parameter.json /path/to/output_dir

# Option B (Singularity)
python run_wesail.py sample.list parameter.json /path/to/output_dir --sif /path/to/wesail_1.0.sif

# stable background run (survives SSH disconnect; Option A shown)
setsid nohup python run_wesail.py sample.list parameter.json /path/to/output_dir > run.log 2>&1 &
```

> `setsid` detaches the process from the current terminal session, so the analysis keeps running in the background even if the SSH connection drops.

### 4. Inspect results

The output directory (`output_dir`) directly contains 4 deliverables:

| File                | Description                             |
| ------------------- | --------------------------------------- |
| `report.CN.html`    | Chinese web report (slim, core results) |
| `report.EN.html`    | English web report (slim, core results) |
| `merge_result.xlsx` | full-metric workbook + detail sheets    |
| `all.metrics.tsv`   | full-metric TSV                         |

Intermediate files (BAM / VCF / FASTQ) are under `output_dir/<timestamp>_wesail/` (the miniwdl engine run directory), organized as `call-<task>-<index>-<sample>*/out/`; `<id>` is the `sample_id` from `sample.list`, and `<index>` is the 0-based sample order.

| Result you want | Location | Description |
| --- | --- | --- |
| Alignment BAM (sorted) | `call-Align-*/out/<id>.sort.bam` (`.sort.bam.bai`, `<id>.name.sort.bam`) | bwa-mem2 alignment + samtools sort |
| **Deduplicated BAM (recommended)** | `call-BamQC-*/out/<id>.dedup.bam` (`.bai`) | MarkDuplicates output; on-target rate, depth/coverage, HsMetrics and gene coverage are all computed from this BAM |
| BQSR BAM | `call-VariantCall-*/out/<id>.bqsr.bam` (`.bai`) | produced when `dbsnp_vcf` / `known_indels_vcf` are provided; otherwise identical to `dedup.bam` |
| **Germline VCF (PASS, recommended)** | `call-VariantCall-*/out/<id>.pass.vcf.gz` (`.tbi`) | hard-filtered PASS variants; same directory also has `<id>.vcf.gz`, `<id>.filtered.vcf.gz`, `<id>.g.vcf.gz` |
| Somatic mutation results (optional) | `call-SomaticVarscan-*/out/<id>.varscan.vcf` | generated when `somatic_mutation="true"`; `<id>.somatic.bam` is in the same directory |
| Downsampled / cleaned FASTQ | `call-DownsampleFq-*/out/<id>.ds_1.fq.gz`, `<id>.ds_2.fq.gz`; `call-FastpQC-*/out/<id>.clean_1.fq.gz`, `<id>.clean_2.fq.gz` | reads after downsampling and fastp QC |
| Coverage / on-target / GC / evaluation | `call-MosdepthCov-*/out/`, `call-CaptureRate-*/out/`, `call-HsMetrics-*/out/`, `call-GCBias-*/out/`, `call-HappyEval-*/out/`, `call-GeneCoverage-*/out/` | per-module statistics and plotting data |

> The full run inputs, outputs manifest and log are in `output_dir/<timestamp>_wesail/inputs.json`, `outputs.json` and `workflow.log`; run configuration is in `output_dir/run_config/`.

---

## 📝 Input files

### 1. sample.list

Four tab-separated columns:

1. `sample_id` — unique sample ID (used internally by the engine);
2. `sample_name` — display name used in the report;
3. `fq1` — read1 FASTQ (`.fq` / `.fq.gz`);
4. `fq2` — read2 FASTQ.

> `sample_id` and `sample_name` may be identical (just keep each sample unique).

### 2. Prepare the reference database (first-time, run once)

**On first use of WeSail, run `prepare_reference.py` once** — it generates all the database files needed (`.fai` / `.dict` / bwa-mem2 index / rtg SDF) and a `parameter.json` skeleton with all fields in a single step.

First download the reference genome (**`GRCh38_no_alt.fa`** is recommended; you may also skip the download and use a local reference genome you already have):

```bash
# GRCh38_no_alt_analysis_set (GCA_000001405.15, no ALT contigs / decoys) -> GRCh38_no_alt.fa
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
gzip -d GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
mv GCA_000001405.15_GRCh38_no_alt_analysis_set.fna GRCh38_no_alt.fa
```

Then generate the database files and the `parameter.json` skeleton in one step:

```bash
# with docker
python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database --threads 4 --out-json parameter.json

# without docker (singularity)
python prepare_reference.py /path/to/GRCh38_no_alt.fa /path/to/database --sif wesail_1.0.sif --threads 4 --out-json parameter.json
```

The script copies the reference genome as a real file into `/path/to/database` and writes `.fai`, `.dict`, the bwa-mem2 index and the `<reference>.sdf` directory there, along with `parameter.json` in the current directory.

> This `parameter.json` is a **skeleton**: the reference-related fields are already filled in, while `wesail.proCov_bed` / `wesail.tarCov_bed` are placeholders for you to fill in, together with optional dbSNP / known indels / truth set. Once filled, **as long as you keep the same reference genome, this parameter file needs no further changes** — for every later run you only update `sample.list`.

> If you use dbSNP / known indels (`.vcf.gz`), index them first: `tabix -p vcf xxx.vcf.gz`.

### 3. parameter.json (key fields)

| Field                                       | Description                                                  |
| ------------------------------------------- | ------------------------------------------------------------ |
| `wesail.proCov_bed`                         | probe coverage region (on-target rate)                       |
| `wesail.tarCov_bed`                         | target region (coverage/uniformity/variant-calling interval) |
| `wesail.reference_fasta` / `.fai` / `.dict` | reference genome, index and dictionary (generated by `prepare_reference.py`) |
| `wesail.bwa_mem2_index`                     | bwa-mem2 index file array (generated by `prepare_reference.py`) |
| `wesail.wes_call_var`                       | variant-calling master switch (true/false)                   |
| `wesail.dbsnp_vcf`                          | dbSNP variant-annotation VCF (optional; requires `.tbi`). For hg38: [Homo_sapiens_assembly38.dbsnp138.vcf.gz](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz) (dbSNP b138) |
| `wesail.known_indels_vcf`                   | known-indel VCF for BQSR (optional; requires `.tbi`). For hg38: [Mills_and_1000G_gold_standard.indels.hg38.vcf.gz](https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz) (Mills & 1000G gold standard) |
| `wesail.truth_vcf`                          | truth-set VCF for hap.py evaluation (optional; requires `.tbi`). Setting this enables variant truth-set evaluation (together with `wesail.truth_vcf_idx` and `wesail.truth_bed`). For hg38: [HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz) — GIAB **NIST v4.2.1** small-variant truth set for **HG001 (NA12878)**, generated on the `GRCh38_no_alt_analysis_set` coordinate system |
| `wesail.truth_vcf_idx`                      | tabix index (`.tbi`) of `wesail.truth_vcf`. For hg38: [HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi) |
| `wesail.truth_bed`                          | high-confidence benchmark BED for hap.py evaluation (optional). For hg38: [HG001_GRCh38_1_22_v4.2.1_benchmark.bed](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.bed) — from the same GIAB NIST v4.2.1 HG001 (NA12878) truth set, `GRCh38_no_alt_analysis_set` coordinates |
| `wesail.ref_sdf_files`                      | all files inside the reference SDF directory for hap.py (rtg vcfeval); generated and filled automatically by `prepare_reference.py`, only used when truth-set evaluation is enabled |
| `wesail.gene_gtf`                           | gene annotation GTF for key-gene coverage (module 6, optional; requires `wesail.gene_list`). For hg38: [hg38.refGene.gtf.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.refGene.gtf.gz) |
| `wesail.gene_list`                          | list of key genes, one gene per line (module 6, optional; requires `wesail.gene_gtf`; no standard download — prepare according to your kit/project) |
| `wesail.somatic_mutation`                   | somatic mutation master switch (true/false; default false, `"true"` enables module 7) |
| `wesail.bwa_mem2_params`                    | custom `bwa-mem2 mem` parameter string (empty = bwa-mem2 defaults; when set, the provided string replaces the defaults, e.g. `"-k 31 -B 15 -K 100000000 -Y"`) |
| `wesail.threads`                            | alignment threads per sample (default 16)                    |
| `wesail.hc_threads`                         | HaplotypeCaller threads per sample (default 16)              |
| `wesail.downsample_depth`                   | target downsampling depth (default 230; 0 = off)             |
| `wesail.downsample_cpu`                     | CPU reservation / I/O throttle for DownsampleFq (default 8)  |
| `wesail.max_concurrent_tasks`               | concurrent task limit (default 48; miniwdl `task_concurrency`, counted by task rather than sample) |

> Each `.vcf.gz` above also needs its tabix index (`.tbi`, available in the same directory, or generate with `tabix -p vcf xxx.vcf.gz`).

> **Genome build matters.** "hg38 / GRCh38" has multiple sub-releases (e.g. `GRCh38.p13` / `GRCh38.p14`, UCSC `hg38`, `GRCh38_full_analysis_set`, `GRCh38_no_alt_analysis_set`). The GIAB NIST v4.2.1 HG001 truth set above was generated on **`GRCh38_no_alt_analysis_set`** (`GCA_000001405.15`, no ALT contigs and no decoys). Use **`GRCh38_no_alt.fa`** as `wesail.reference_fasta` together with these resources; mixing in another GRCh38 sub-release (such as UCSC `hg38.fa` with ALT contigs) causes sequence-dictionary / coordinate mismatches and serious errors in BQSR and hap.py evaluation. The reference genome, probe BEDs, dbSNP, known indels and truth set must all use the same build. The reference genome is downloaded by the user; the indexes and `parameter.json` are generated once by `prepare_reference.py` (see "Prepare the reference database").

---

## 📊 Report content (slim)

The report shows core results module by module; `report.CN.html` and `report.EN.html` are identical except for language:

1. **Data QC & downsampling** (fastp / seqtk): Read/Q20/Q30/GC, bases before/after downsampling;
2. **Alignment & capture**: mapping rate / unique-mapping rate / duplication rate / on-target rate / target-in-bait;
3. **Coverage & uniformity**: mean depth / ≥1X…100X coverage / Uniformity / Fold80;
4. **GC bias**: AT/GC separation, dropout, normalized coverage curve, base composition;
5. **Variant calling & evaluation** (optional): SNP/InDel counts, dbSNP rate, TiTv, Precision/Sensitivity/F-measure;
6. **Key-gene coverage** (optional): per-gene CDS coverage heatmap;
7. **Somatic mutation detection** (optional): VarScan2 SNP/InDel counts.

---

## ❓ FAQ

- **Switching reference genomes** (e.g. T2T-YAO): if dbSNP / known-indels / truth set are unavailable, leave the corresponding fields empty or delete them in `parameter.json` — the pipeline will automatically skip BQSR / VariantMetrics / hap.py while alignment and coverage analyses remain unaffected.
- **`Sequence dictionaries are not the same size`**: the dbSNP and reference dictionaries disagree; rebuild with GATK `UpdateVcfSequenceDictionary` and re-index with tabix.
- **Concurrent tasks overwriting config**: use a distinct `output_dir` per task.

---

## 📦 Dependencies

- Python 3.7+ (the `run_wesail.py` launcher runs on the host and does not need pandas/matplotlib);
- miniwdl + Docker (or Singularity / Apptainer with a `.sif`);
- analysis image `wesail:1.0` (Docker route: import an offline tarball; Singularity route: the `.sif` provided by the distributor).

---

## 📄 License

This project is licensed under the [MIT License](LICENSE).
