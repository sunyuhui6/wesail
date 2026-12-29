version 1.0

#===============================================================================
# wesail.wdl (v8.7) — WES 探针捕获评价 + 变异检测完整流程
#
# 变更历史:
#   v8.7 (相对 v8.6, 支持全新参考基因组 / 无变异资源):
#   1. 新增变异检测总开关 wes_call_var（默认 true）: false / 空 => 彻底关闭变异检测
#      （VariantCall/VariantMetrics/HappyEval 全部跳过），优先级高于下方任何变异参数;
#   2. dbsnp_vcf / dbsnp_vcf_idx / known_indels_vcf / known_indels_vcf_idx /
#      truth_vcf / truth_vcf_idx / truth_bed / ref_sdf_files 全部改为可选:
#        * dbsnp/known 缺失 -> VariantCall 跳过 BQSR（do_bqsr=false, 直接 HaplotypeCaller），
#          VariantMetrics（依赖 dbSNP）一并跳过;
#        * truth 缺失    -> 关闭 hap.py 变异评估（比对/覆盖度/GC 等评估不受影响）;
#      parameter.json 里写 "none"/留空/删键 均可, run_wesail.py 会统一归一化;
#   3. make_report.py: --variant-metrics/--bcfstats/--happy-csvs 改为可选, 关闭变异时
#      报告跳过模块 5（变异）而不报错。
#   v8.6 (相对 v8.5):
#   1. FastpQC 去掉 fastp --dedup: clean 步骤只做接头/质量/长度过滤, 去重统一由
#      下游 BamQC 的 GATK MarkDuplicates 负责。目的 = Rate_clean 口径对齐
#      MegaBOLT（MB 的 clean 不含去重, 重复单独报 Duplication_Rate）;
#      实测去掉后 Rate_clean 由 ~97% 回到 ~99%, 且不再有"重复去重"的浪费。
#   2. VariantFiltration 硬过滤参数更新（在多文库上梯度扫描实测选定）:
#      SNP   QD<5.0 || QUAL<100.0 || MQ<50.0 || FS>40.0 || SOR>2.5 ||
#            MQRankSum<-12.5 || ReadPosRankSum<-8.0     (Precision ~98.1% -> ~99.2%)
#      InDel QD<6.0 || QUAL<300.0 || FS>25.0 || SOR>3.0 || MQ<50.0 ||
#            ReadPosRankSum<-10.0                        (Precision ~90% -> ~93.9%)
#      （4 文库 ×10 组梯度扫描, SNP 与 InDel 过滤作用在不相交的变异集上, 可独立选优）
#   3. DownsampleFq 保留全量分支不再用软链（v8.6 修复）: 原 `ln -sf 原始fastq`
#      使声明的 output 成为指向工作目录之外的软链, miniwdl（swarm 模式）收集输出
#      时断链 -> OutputError "path not found in task output ds_fq1"（任务 exit 0,
#      报错发生在交付阶段, 极难一眼看穿）。改为优先硬链 `ln -f`、失败退回 `cp -L`;
#      并新增产物自检（缺失/空文件直接 exit 1 并给出原因）。
#   v8.5 (相对 v8.4):
#   1. Capture_Rate_on_Bases 改 ON_BAIT 口径（与 MegaBOLT 可比）, 原 ON_TARGET
#      口径改为 Target_in_Bait（靶中靶）;
#   2. AT/GC Separation 重定义为 read 碱基分离度（MegaBOLT 口径, fastp
#      content_curves; v8.4 的 GC 窗口 dropout 口径作废）, 模块 4 新增
#      read1/read2 per-position 碱基组成曲线;
#   3. 模块 1 新增 Read_length 指标（如 150:150）;
#   （区间分配确认不变: 上靶率 reads 统计=proCov; 均一性/覆盖度/变异检测=tarCov）
#   v8.4 (相对 v8.3):
#   1. GC bias 口径对齐 MegaBOLT: AT_1/AT_2_Separation = read1/read2 在低 GC
#      窗口（GC<40%）的 dropout, GC_1/GC_2_Separation = read1/read2 在高 GC
#      窗口（GC>50%）的 dropout（wes_gc_bias_base_v2.py 按 is_read1 分端统计;
#      原 GC 四分位推定口径废弃; AT/GC_Dropout 二分与归一化曲线保留）;
#   2. 下采样改固定条数模式: seqtk sample 整数 N 对（downsample_plan 输出
#      n_pairs）, 读长均一的文库间 Read_raw_downsample 严格一致（原按比例
#      伯努利抽样存在随机涨落）;
#   3. 报告图中文字体修复: NotoSansCJK ttc face0 为 JP 命名, 字体链补充
#      "Noto Sans CJK JP" 并显式 addfont（旧链只写 SC 致中文全方框）;
#   4. Summary 表改为 优势文库/优势幅度/劣势文库/劣势幅度 四列（以全体均值
#      为基准, ±5% 阈值, 不显著侧填 /）;
#   v8.3 (相对 v8.2, 报告样式修订):
#   1. 导航栏每行背景白->浅蓝;
#   2. 图版面规则: 显示高度统一（190px, 以模块 2 为基准）+ 宽度按内容宽高比
#      自适应（曲线图自然更宽, 每行图数自动排布）;
#   v8.2 (相对 v8.1, 报告样式修订):
#   1. 比例类指标列名统一加（%）后缀（HTML 模块表/Summary 表/xlsx/TSV）;
#   2. 图 legend 统一移至图形右侧、元素纵向排列, 彻底不遮柱子/曲线;
#   3. 左侧导航栏去括号说明文字、每行加白色背景;
#   v8.1 (相对 v8):
#   1. 下采样定义简化并明确化（用户口径）: 目标碱基数 = proCov_bed 合并区间总大小
#      （重叠只算一次, PrepareIntervals 输出 procov_merged_bases）× downsample_depth;
#      各文库按原始总碱基等比例抽样 → 所有文库用于后续分析的碱基量一致, 横向比较
#      公平; 原始碱基不足目标值的文库保留全部数据（low_data）;
#      v8 的探针抽样 + ELC 复杂度模型反解整体移除, ds_probe_reads 参数删除;
#      模块 1 新增 Base_raw / Base_raw_downsample 列;
#   2. report.html 图幅修正: 「缩小一倍」指版面占用（CSS 显示宽度约为 v7 一半,
#      每行 2 图）; 物理像素反而提高（figsize 恢复 v7 + dpi 200）保证清晰;
#   v8 (相对 v7):
#   1. 新增随机下采样: parameter.json 加 downsample_depth（默认 100, 0=关闭）,
#      DownsampleFq task 在 fastp 之前对原始 fastq 执行 seqtk 同种子双端抽样;
#      Read_raw=下采样前精确计数, Read_raw_downsample（新指标）/Read_clean 及下游
#      全部指标均基于下采样后数据; 实际使用等效深度 Est_depth_used 显示在模块 1;
#   2. report.html legend 限制在画布内且不遮挡柱形/曲线（柱图加大 y 轴余量+顶部居中,
#      单系列柱图不画 legend, 曲线图 loc=best 自动避让）;
#   3. v7.1 修复并入: aggregate_mosdepth.py 按 tarCov 并集逐段裁剪（此前 tabix -R
#      不裁剪边界, 0 深度 run 虚增分母致深度/覆盖度全面偏低）;
#      make_report.py 修复 Insert_size 解析（Picard 表头以 MEDIAN_INSERT_SIZE 开头）。
#   v3 (相对 v2):
#   1. Unique_Mapped_Rate 改为独立统计: samtools view -q 1（MAPQ>0）计数,
#      与 Duplication_Rate 无计算关系（v2 为 1-dup 推算, 口径不严谨）;
#   2. 脱靶分析模块（OffTarget + BuildProbeRef）整体删除:
#      原 autoeval Tm>=70 探针归属口径依赖 BGI 内部探针热力学参数表, 无法获取,
#      而 v2 的重构口径（proCov±500bp）缺乏官方依据, 经评估决定移除该模块;
#   3. 并行上限: 由 parameter.json 的 max_concurrent_tasks 控制（初版默认 4,
#      v8.6 起 16, 现默认 48; 该值只从 parameter.json 读取, 无命令行覆盖）,
#      经 run_wesail.py 启动器转化为引擎并发配置（WDL 语义本身不限流）。
#      注意 miniwdl 的 task_concurrency 按 task 计数, 应按 "样本数 × 3~4" 设置,
#      否则 BamQC 之后的分支任务会大量排队。
#   v4 (相对 v3):
#   4. 输入规则调整: sample.list 从 parameter.json 移出, 两个输入文件平级命令行传入
#      （python run_wesail.py sample.list parameter.json）, 按变化频率分离。
#   v5 (相对 v4):
#   5. Docker 构建修复: hap.py 0.3.15 在 bioconda 仅有 py2.7 构建, 与 base 环境
#      py3.10 冲突（v4 构建会报 libmamba solve 错误）, 改为独立 conda env（happy）,
#      WDL 任务调用方式不变（hap.py 命令经 wrapper 暴露在 PATH）。
#   5b. ref_sdf 输入修正: rtg SDF 为目录, Directory 类型属 WDL 1.2 实验特性,
#      改为 WDL 1.0 兼容的 ref_sdf_files（Array[File]）, task 内软链重建目录。
#   v6 (相对 v5):
#   6. sample.list 格式简化: 去掉表头行与 key 注解行, 纯数据行 4 列 TSV;
#   7. output_dir 从 parameter.json 移出, 成为启动器第三个命令行参数:
#      python run_wesail.py sample.list parameter.json /path/to/output_dir
#   v7 (相对 v6, 仅报告层改动, WDL 流程不变; 镜像需重建因 make_report.py 烤入):
#   8. AT/GC Dropout 弃用 Picard 口径（全基因组窗口+read starts, WES 场景混入
#      捕获特异性效应）, 改用 wes_gc_bias_base_v2.py 的 AT/GC_Dropout_BaseMode
#      （tarCov 限定+碱基覆盖）; Average_depth(mrdup) 更正为 (rmdup);
#   9. report.html 改版: 左侧导航/页眉三要素+MGI 徽标/Summary 文库优劣总结/
#      联系人模块/图表字体放大 3 倍一行两图/主区加宽。
#
# 设计原则:
#   结果导向: 由输出指标反推工具链, 优先第三方可引用工具, 自有脚本仅兜底;
#   本地运行: 无 qsub/SGE; Docker 封装;
#   输入为三个平级参数（按变化频率排序）:
#     1. sample.list (纯数据行 4 列 TSV, 无表头) —— 几乎每次都换;
#     2. parameter.json (本 WDL inputs + max_concurrent_tasks) —— 基本不动,
#        其中 max_concurrent_tasks 由 run_wesail.py 启动器消费, 不传入引擎;
#     3. output_dir —— 本次运行交付目录, 命令行传入。
#
# 指标 -> 工具 映射:
#   数据质控 Read/Q20/Q30/GC          -> fastp (json)
#   Mapping/PE_Mapping/Mismatch/Chimerical -> Picard CollectAlignmentSummaryMetrics
#   Unique_Mapped_Rate (MAPQ>0)       -> samtools view -q 1 计数（独立指标）
#   Duplication                       -> Picard MarkDuplicates
#   Insert_size                       -> Picard CollectInsertSizeMetrics
#   capture rate by PE/SE reads       -> map_readcount.pl (PhysicalCover/SingleRead, proCov)
#   Capture_Rate_on_Bases / Fold80    -> Picard CollectHsMetrics
#                                        (BAIT=proCov, TARGET=tarCov 常染色体, 不去异常值)
#   Average_depth/Coverage>=NX/Uniformity -> mosdepth per-base (dedup.bam, tarCov)
#   AT/GC Separation (四分位 dropout) -> wes_gc_bias_base_v2.py (+ Picard CollectGcBiasMetrics)
#   Total_SNP/dbSNP_Rate/Novel/TiTv/InDel -> GATK 变异检测 + Picard CollectVariantCallingMetrics
#   SNP/InDel Precision/Sensitivity/F1    -> hap.py (vcfeval, vs 真值集)
#
# 输出: merge_result.xlsx (全指标大表 + 明细) + report.html (5 模块图/表/指标说明)
#===============================================================================

struct SampleInfo {
    String sample_id
    String sample_name
    File fq1
    File fq2
}

workflow wesail {
    input {
        # ---- 输入文件 1: sample.list (sampleId/sampleName/Read1 file/Read2 file) ----
        File sample_list

        # ---- 输入文件 2: parameter.json 字段 ----
        String output_dir
        File proCov_bed                 # 探针覆盖区 -> 上靶率统计
        File tarCov_bed                 # 均一性/覆盖度统计 + 变异检测区间
        File reference_fasta
        File reference_fai
        File reference_dict
        Array[File] bwa_mem2_index

        # ---- 变异检测总开关（v8.7 新增, 优先级最高）----
        # true(默认) 开启变异检测; false / 空 / none => 彻底关闭（VariantCall/VariantMetrics/
        # HappyEval 全部跳过）, 即便下方给了 dbsnp/known/truth 也不会开启。
        # 由 run_wesail.py 把 parameter.json 里的 "true"/"false"/""/true/false 归一化为布尔。
        Boolean wes_call_var = true

        # ---- 变异检测/评估资源（v8.7 起全部可选）----
        # 换全新参考基因组（如 T2T-YAO）时常没有 dbSNP/known-indels/真值集:
        #   * dbsnp / known_indels 缺失 -> VariantCall 跳过 BQSR, 直接 HaplotypeCaller;
        #     VariantMetrics(依赖 dbSNP) 一并跳过;
        #   * truth_vcf/truth_bed 缺失 -> 关闭 hap.py 变异评估（比对/覆盖度评估不受影响）;
        #   * 在 parameter.json 里写 "false" / "none" / 留空 / 直接删掉该键 均可
        #     （launcher 会归一化为"缺省"）。
        File? dbsnp_vcf
        File? dbsnp_vcf_idx
        File? known_indels_vcf
        File? known_indels_vcf_idx
        File? truth_vcf
        File? truth_vcf_idx
        File? truth_bed
        Array[File] ref_sdf_files = []

        # ---- 重点基因覆盖度（模块 6，v8.8 新增，可选）----
        # 提供 gtf 注释 + gene.list 基因清单时，额外对每个样本的 dedup.bam 做分区
        # 覆盖度统计（gene_body/cds/intron/5utr/3utr/non-coding），并在报告中追加
        # 模块 6「重点基因展示」；两者缺一即关闭该模块（不产出相关图表与 sheet）。
        File? gene_gtf
        File? gene_list

        # ---- somatic mutation 检测（模块 7，v8.10 新增，可选）----
        # 与 germline 变异检测（wes_call_var）完全解耦：值为 "true"/"TRUE"/"True" 时，
        # 额外用 bwa-mem2「默认参数」单独比对（绝不与 germline BAM 混用）+ varscan 做
        # somatic mutation 检测；默认 "false"（关闭）。run_wesail.py 会把 JSON
        # 布尔或 "true" 的大小写写法归一化为 "true"/"false"；
        # germline 是否做仍只看 wes_call_var。
        String somatic_mutation = "false"

        # ---- bwa-mem2 比对参数（可选调优, 默认走 bwa-mem2 自身默认参数）----
        # 默认空字符串 = 完全用 bwa-mem2 默认参数（-k19/-B4/-O6/-E4 等, 自适应读长）。
        # 旧版在此写死 "-k31 -B15 -K100000000 -Y"（针对 PE150 调优）: 对 PE100 等短
        #   读长, -k31 种子过长会降低比对敏感性、漏检 read 末端(含变异) -> recall 偏低。
        # 如需自定义, 在 parameter.json 里填完整参数串(单行、空格分隔, 填写即以所填
        #   参数为准、替代 bwa-mem2 默认), 例如:
        #   "wesail.bwa_mem2_params": "-k 31 -B 15 -K 100000000 -Y"
        # 留空 / 删键 = 用默认参数。
        String bwa_mem2_params = ""

        Int threads = 16
        Int hc_threads = 16

        # ---- 下采样（v8.1, fastp 之前, 统一碱基量口径）----
        Float downsample_depth = 230.0   # 目标碱基深度: 目标碱基数 = proCov 合并区间
                                         # 总大小 × 该值; 0 = 关闭下采样
        Int ds_seed = 42                 # seqtk 随机种子（双端相同保配对, 全流程可复现）
        Boolean random_downsample = true # 随机下采样开关（v8.12, 默认 true）: true=seqtk
                                         # 随机抽样（无偏, 但需整份解压、较慢）; false=按
                                         # 深度+读长算出条数后 head 取前 N 对（大幅提速,
                                         # 但受测序排序影响、有系统性偏差, 仅建议快速预览/
                                         # 调试; 报告 Read_raw/Base_raw 两列为空）
        Int downsample_cpu = 8           # DownsampleFq 的 CPU 预留值（I/O 限流旋钮）:
                                         # 调度器按每个 task 的 cpu 预留计算并行数, 报高
                                         # 即可硬限 downsample 并发。默认 8
                                         # （并发由 max_concurrent_tasks 控制）。机械盘
                                         # I/O 打满时可设 cpu = 总核数 ÷ 目标并发。

        # ---- 非 parameter.json 字段（有默认值，一般无需填写）----
        Int memory_gb = 32
        String read_group_pl = "DNBSEQ"
        String docker = "wesail:1.0"

        # ---- 镜像内脚本版本标记（cache 失效旋钮，v8.9）----
        # 报告层脚本 make_report.py / gene_coverage.py 被打进 docker 镜像, 不在
        # miniwdl 的 input 视野内: 改了它们但 WDL 源码/输入不变时, cache 感知不到,
        # 会整体复用旧结果（尤其 workflow 级 cache）。每次改了这两个脚本后, 把
        # 下面的号 +1 再 build 镜像, 即可让 workflow 级 cache 与 GeneCoverage /
        # MakeReport 的 task 级 cache 全部自动失效, 无需再手动 rm ~/.cache/miniwdl/。
        # （不改 WDL 也可: 在 parameter.json 写 "wesail.script_rev": "2" 覆盖即可）
        String script_rev = "1"
    }

    # ---- 资源可用性标志（v8.7）----
    # BQSR 需要 dbSNP + known-indels 两个 --known-sites, 四个文件缺一即视为不可用
    Boolean have_bqsr_resources = defined(dbsnp_vcf) && defined(dbsnp_vcf_idx) &&
                                  defined(known_indels_vcf) && defined(known_indels_vcf_idx)
    # hap.py 评估需要 truth_vcf + truth_vcf_idx + truth_bed
    Boolean have_truth = defined(truth_vcf) && defined(truth_vcf_idx) && defined(truth_bed)
    # 重点基因覆盖度需要 gene_gtf + gene_list 两者齐备
    Boolean have_gene_cov = defined(gene_gtf) && defined(gene_list)
    # somatic mutation 检测（v8.10）：参数值为 true/TRUE/True 时启用（与 wes_call_var 无关）
    Boolean do_somatic = somatic_mutation == "true" || somatic_mutation == "TRUE" || somatic_mutation == "True"

    # ---- 解析 sample.list ----
    call ParseSampleList {
        input: sample_list = sample_list, docker = docker
    }
    Array[SampleInfo] samples = read_json(ParseSampleList.samples_json)

    # ---- 区间准备: Picard interval_list（BAIT=proCov, TARGET=tarCov 常染色体子集）----
    call PrepareIntervals {
        input:
            proCov_bed = proCov_bed,
            tarCov_bed = tarCov_bed,
            ref_dict = reference_dict,
            docker = docker
    }

    scatter (s in samples) {
        String sid = s.sample_id

        # 00.随机下采样 (v8.1): fastp 之前, 统一碱基量口径——目标碱基数 =
        #     proCov 合并区间总大小 × downsample_depth, 各文库按原始总碱基等比例抽样;
        #     原始碱基不足目标值的文库保留全部数据; downsample_depth<=0 时跳过
        if (downsample_depth > 0) {
            call DownsampleFq {
                input:
                    sample_id = s.sample_id,
                    fq1 = s.fq1, fq2 = s.fq2,
                    procov_merged_bases = PrepareIntervals.procov_merged_bases,
                    target_depth = downsample_depth,
                    seed = ds_seed,
                    downsample_cpu = downsample_cpu,
                    random_downsample = random_downsample,
                    docker = docker
            }
        }
        File fq1_use = select_first([DownsampleFq.ds_fq1, s.fq1])
        File fq2_use = select_first([DownsampleFq.ds_fq2, s.fq2])

        # 01.数据质控 fastp
        call FastpQC {
            input:
                sample_id = s.sample_id,
                fq1 = fq1_use, fq2 = fq2_use,
                threads = threads, docker = docker
        }

        # 02.比对 bwa-mem2
        call Align {
            input:
                sample_id = s.sample_id,
                fq1 = FastpQC.clean_fq1, fq2 = FastpQC.clean_fq2,
                reference_fasta = reference_fasta,
                bwa_index = bwa_mem2_index,
                pl = read_group_pl,
                bwa_mem2_params = bwa_mem2_params,
                threads = threads, memory_gb = memory_gb, docker = docker
        }

        # 03.BAM 质控: MarkDuplicates + AlignmentSummary + InsertSize + 唯一比对率(MAPQ>0)
        call BamQC {
            input:
                sample_id = s.sample_id,
                sort_bam = Align.sort_bam, sort_bai = Align.sort_bai,
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                reference_dict = reference_dict,
                threads = threads, memory_gb = memory_gb, docker = docker
        }

        # 03a.重点基因覆盖度（模块 6; 提供 gtf + gene.list 时启用）
        if (have_gene_cov) {
            call GeneCoverage {
                input:
                    sample_id = s.sample_id,
                    bam = BamQC.dedup_bam, bai = BamQC.dedup_bai,
                    gtf = select_first([gene_gtf]),
                    gene_list = select_first([gene_list]),
                    script_rev = script_rev,
                    docker = docker
            }
        }

        # 03b.上靶率 PE/SE (map_readcount.pl, proCov)
        call CaptureRate {
            input:
                sample_id = s.sample_id,
                bam = Align.name_sort_bam,
                bed = proCov_bed,
                docker = docker
        }

        # 04/05.深度与覆盖度 (mosdepth, dedup.bam, tarCov)
        call MosdepthCov {
            input:
                sample_id = s.sample_id,
                bam = BamQC.dedup_bam, bai = BamQC.dedup_bai,
                bed = tarCov_bed,
                docker = docker
        }

        # 05b.HsMetrics: Fold80 + 碱基口径上靶率 (Picard)
        call HsMetrics {
            input:
                sample_id = s.sample_id,
                bam = BamQC.dedup_bam, bai = BamQC.dedup_bai,
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                bait_intervals = PrepareIntervals.proCov_intervals,
                target_intervals = PrepareIntervals.tarCov_auto_intervals,
                docker = docker
        }

        # 06.GC bias (wes_gc_bias_base_v2 + Picard)
        call GCBias {
            input:
                sample_id = s.sample_id,
                bam = Align.sort_bam, bai = Align.sort_bai,
                reference_fasta = reference_fasta,
                reference_fai = reference_fai,
                reference_dict = reference_dict,
                bed = tarCov_bed,
                memory_gb = memory_gb, docker = docker
        }

        # 08.变异检测 (GATK: BQSR(可选) -> HaplotypeCaller -> GenotypeGVCFs -> 硬过滤 -> PASS)
        #     v8.7: dbsnp/known 缺失时跳过 BQSR（do_bqsr=false），直接用 dedup.bam 做 HC，
        #           不因缺少 known-sites 而报错
        if (wes_call_var) {
            call VariantCall {
                input:
                    sample_id = s.sample_id,
                    bam = BamQC.dedup_bam, bai = BamQC.dedup_bai,
                    reference_fasta = reference_fasta,
                    reference_fai = reference_fai,
                    reference_dict = reference_dict,
                    tarCov_bed = tarCov_bed,
                    do_bqsr = have_bqsr_resources,
                    dbsnp_vcf = dbsnp_vcf, dbsnp_vcf_idx = dbsnp_vcf_idx,
                    known_vcf = known_indels_vcf, known_vcf_idx = known_indels_vcf_idx,
                    hc_threads = hc_threads,
                    threads = threads, memory_gb = memory_gb, docker = docker
            }
        }

        # 08b.变异计数指标 (Picard CollectVariantCallingMetrics, 依赖 dbSNP)
        if (wes_call_var && defined(dbsnp_vcf) && defined(dbsnp_vcf_idx)) {
            call VariantMetrics {
                input:
                    sample_id = s.sample_id,
                    vcf = select_first([VariantCall.pass_vcf]),
                    vcf_idx = select_first([VariantCall.pass_vcf_idx]),
                    dbsnp_vcf = select_first([dbsnp_vcf]),
                    dbsnp_vcf_idx = select_first([dbsnp_vcf_idx]),
                    docker = docker
            }
        }

        # 08c.hap.py 变异评估 (vs 真值集; 真值集缺失时关闭)
        if (wes_call_var && have_truth) {
            call HappyEval {
                input:
                    sample_id = s.sample_id,
                    query_vcf = select_first([VariantCall.pass_vcf]),
                    query_vcf_idx = select_first([VariantCall.pass_vcf_idx]),
                    truth_vcf = select_first([truth_vcf]),
                    truth_vcf_idx = select_first([truth_vcf_idx]),
                    truth_bed = select_first([truth_bed]),
                    reference_fasta = reference_fasta,
                    reference_fai = reference_fai,
                    ref_sdf_files = ref_sdf_files,
                    tarCov_bed = tarCov_bed,
                    docker = docker
            }
        }

        # 09.somatic mutation 检测（模块 7; 与 germline 完全解耦，是否做只看 somatic_mutation）
        if (do_somatic) {
            call SomaticVarscan {
                input:
                    sample_id = s.sample_id,
                    fq1 = FastpQC.clean_fq1, fq2 = FastpQC.clean_fq2,
                    reference_fasta = reference_fasta,
                    bwa_index = bwa_mem2_index,
                    bed = tarCov_bed,
                    pl = read_group_pl,
                    threads = threads, memory_gb = memory_gb, docker = docker
            }
        }
    }

    # ---- 报告生成: xlsx 大表 + HTML 网页 ----
    # 下采样统计（未启用下采样时为空数组）
    Array[File] ds_stats_files = select_all(DownsampleFq.stats)
    # v8.7: 变异相关产物在关闭对应环节时为空数组（select_all 会把条件未命中 -> 空）
    Array[File] variant_metrics_files = select_all(VariantMetrics.detail)
    Array[File] bcfstats_files = select_all(VariantCall.bcfstats)
    Array[File] happy_files = select_all(HappyEval.summary_csv)
    # 重点基因覆盖度（未提供 gtf/gene.list 时为空数组 -> 报告不产模块 6）
    Array[File] gene_cov_files = select_all(GeneCoverage.tsv)
    # somatic mutation 检测（v8.10; 未开启 somatic_mutation 时为空数组 -> 报告不产模块 7）
    Array[File] somatic_vcf_files = select_all(SomaticVarscan.varscan_vcf)

    call MakeReport {
        input:
            samples_json = ParseSampleList.samples_json,
            fastp_jsons = FastpQC.fastp_json,
            align_metrics = BamQC.align_summary,
            insert_files = BamQC.insert_metrics,
            dup_metrics = BamQC.dup_metrics,
            uniq_maps = BamQC.uniq_map,
            cap_se = CaptureRate.se_xls,
            cap_pe = CaptureRate.pe_xls,
            cov_summaries = MosdepthCov.summary,
            depth_hists = MosdepthCov.hist,
            hs_metrics = HsMetrics.hs,
            gcbias_csvs = GCBias.csv,
            variant_metrics = variant_metrics_files,
            bcfstats = bcfstats_files,
            happy_csvs = happy_files,
            ds_stats = ds_stats_files,
            gene_cov = gene_cov_files,
            somatic_vcfs = somatic_vcf_files,
            procov_name = basename(proCov_bed),
            tarcov_name = basename(tarCov_bed),
            script_rev = script_rev,
            docker = docker
    }

    # ---- 交付到 output_dir ----
    call DeliverResults {
        input:
            report_cn_html = MakeReport.html_cn,
            report_en_html = MakeReport.html_en,
            report_xlsx = MakeReport.xlsx,
            all_metrics = MakeReport.tsv,
            output_dir = output_dir,
            docker = docker
    }

    output {
        File report_cn_html = MakeReport.html_cn
        File report_en_html = MakeReport.html_en
        File report_xlsx = MakeReport.xlsx
        File all_metrics_tsv = MakeReport.tsv
        Array[File] sort_bams = Align.sort_bam
        Array[File] sort_bais = Align.sort_bai
        Array[File] dedup_bams = BamQC.dedup_bam
        Array[File] pass_vcfs = select_all(VariantCall.pass_vcf)
        Array[File] happy_summaries = select_all(HappyEval.summary_csv)
        Array[File] gcbias_pdfs = GCBias.pdf
    }
}

#===============================================================================
task ParseSampleList {
    input {
        File sample_list
        String docker
    }
    command <<<
        set -euo pipefail
        python /opt/wesail/scripts/parse_sample_list.py ~{sample_list} samples.json
    >>>
    output {
        File samples_json = "samples.json"
    }
    runtime {
        docker: docker
        cpu: 2
        memory: "4 GB"
    }
}

#===============================================================================
task PrepareIntervals {
    input {
        File proCov_bed
        File tarCov_bed
        File ref_dict
        String docker
    }
    command <<<
        set -euo pipefail

        # ---- v8.6 加固 ----
        # 原来直接把 bed 交给 picard BedToIntervalList, 只要 bed 与参考 .dict 的
        # contig 命名/集合不一致（换 panel 版本、换参考、Windows 导出带 CRLF、
        # 带表头注释行）, 就会以 exit 1 秒退, 报错藏在 stderr.txt 里很难查。
        # 现在先规范化 bed, 再按参考字典过滤 contig, 并给出可读的报错。
        #
        # 1) 参考字典里的 contig 列表（.dict 格式: @SQ  SN:chr1  LN:... ）
        cut -f2 ~{ref_dict} | sed 's/^SN://' | sort -u > dict.contigs

        # 2) BED 规范化 + 按字典过滤:
        #      去 CR / 跳注释与 track·browser 行 / 取前 3 列 /
        #      **逐字段去首尾空白**（Agilent 一类 bed 常见 "chr1 \t 65467 \t 65587" 这种
        #      tab 两侧带空格的写法; 不去空白的话 contig 会是 "chr1 "、坐标是 " 65467",
        #      与字典和正则都对不上, 会被整份过滤掉 -> 任务 exit 1）
        #      / 兼容纯空白分隔（tab 分隔失败时退回按空白切分）
        #    最后只保留字典里存在的 contig
        norm_bed () {
            local in=$1 out=$2
            awk 'BEGIN{OFS="\t"}
                { sub(/\r$/, "")
                  line=$0
                  if (line ~ /^[[:space:]]*$/ || line ~ /^#/ || line ~ /^track/ || line ~ /^browser/) next
                  n = split(line, a, "\t")
                  if (n < 3) n = split(line, a, /[ \t]+/)
                  if (n < 3) next
                  for (i = 1; i <= 3; i++) {
                      gsub(/^[[:space:]]+|[[:space:]]+$/, "", a[i])
                  }
                  if (a[1] != "" && a[2] ~ /^[0-9]+$/ && a[3] ~ /^[0-9]+$/) print a[1], a[2], a[3]
                }
            ' "$in" > "$out.raw"
            awk -F'\t' 'BEGIN{OFS="\t"} NR==FNR { d[$1]=1; next } ($1 in d) { print }' \
                dict.contigs "$out.raw" > "$out"
            local nraw nout
            nraw=$(wc -l < "$out.raw"); nout=$(wc -l < "$out")
            echo "[PrepareIntervals] $(basename "$in"): 有效区间 $nraw 行, 与参考字典匹配 $nout 行（丢弃 $((nraw - nout)) 行）"
            if [ "$nout" -eq 0 ]; then
                echo "[PrepareIntervals] ERROR: $in 与参考序列字典 ~{ref_dict} 无任何匹配 contig" >&2
                echo "  BED   contig 示例: $(cut -f1 "$out.raw" | sort -u | head -5 | tr '\n' ' ')" >&2
                echo "  参考  contig 示例: $(head -5 dict.contigs | tr '\n' ' ')" >&2
                exit 1
            fi
        }
        norm_bed ~{proCov_bed} proCov.norm.bed
        norm_bed ~{tarCov_bed} tarCov.norm.bed

        # 3) tarCov 常染色体子集（Fold80 口径: 仅 chr1-22）
        awk -F'\t' 'BEGIN{OFS="\t"} {
            c=$1; sub(/^[cC][hH][rR]/,"",c);
            if (c ~ /^[0-9]+$/ && c+0>=1 && c+0<=22) print
        }' tarCov.norm.bed > tarCov.autosome.bed
        if [ ! -s tarCov.autosome.bed ]; then
            echo "[PrepareIntervals] ERROR: tarCov 过滤后没有任何 chr1-22 区间" >&2
            echo "  tarCov contig 示例: $(cut -f1 tarCov.norm.bed | sort -u | head -5 | tr '\n' ' ')" >&2
            exit 1
        fi

        picard BedToIntervalList I=proCov.norm.bed O=proCov.interval_list SD=~{ref_dict}
        picard BedToIntervalList I=tarCov.autosome.bed O=tarCov.auto.interval_list SD=~{ref_dict}

        # v8.1: proCov 合并区间总大小（重叠只算一次）——下采样深度定义的基准量,
        # 目标碱基数 = 该值 × downsample_depth
        python /opt/wesail/scripts/bed_merged_size.py proCov.norm.bed > procov_merged.bases
    >>>
    output {
        File proCov_intervals = "proCov.interval_list"
        File tarCov_auto_intervals = "tarCov.auto.interval_list"
        Int procov_merged_bases = read_int("procov_merged.bases")
    }
    runtime {
        docker: docker
        cpu: 2
        memory: "8 GB"
    }
}

#===============================================================================
# DownsampleFq — 随机下采样（v8.1, fastp 之前, 统一碱基量口径）
#   定义: 目标碱基数 = proCov_bed 合并区间总大小（重叠只算一次）× downsample_depth;
#         各文库按自身原始总碱基等比例抽样 → 所有文库用于后续分析的碱基量一致,
#         横向比较公平; 原始碱基不足目标值的文库保留全部数据（low_data）。
#   步骤: 一次解压同时统计 reads 数与总碱基（双端并行）->
#         downsample_plan.py 计算抽样比例 -> seqtk 同种子双端抽样;
#         frac>=0.995 视为保留全量, 直接软链原始 fastq 省一次解压。
#   注: 双端共用同一种子, 配对不会被打散; 全流程种子固定, 结果可复现。
#===============================================================================
task DownsampleFq {
    input {
        String sample_id
        File fq1
        File fq2
        Int procov_merged_bases
        Float target_depth
        Int seed
        Int downsample_cpu
        Boolean random_downsample
        String docker
    }
    command <<<
        set -euo pipefail

        # 0) 解压读取统一用 gzip -dcf: -f(force) 使其对未压缩 .fq 直接原样输出,
        #    对 .fq.gz 正常解压——同时兼容两种输入, 无需预扫描判断

        if [ "~{random_downsample}" = "false" ]; then
            # ============ 非随机「取前 N 条」模式（v8.12）============
            # 跳过全量计数, 按 目标碱基数=bed×depth 与读长直接算条数, head 取前 N 对;
            # head 提前关闭管道让上游 gzip 触发 SIGPIPE 即停 → 只解压文件前段, 大幅提速。
            # 代价: ① 无法判 low_data（库不足时 head 只吐全量、不报错）; ② 报告
            #    Read_raw/Base_raw 两列为空; ③ 受测序排序影响（前几个 tile）、非无偏抽样,
            #    仅建议快速预览/调试用。
            # 提前终止触发上游 gzip SIGPIPE(141) 属预期, head 模式全程豁免 pipefail
            set +o pipefail
            # 1) 廉价取读长: 只解压 R1 第一条 read 的序列行（单行 FASTQ）
            L=$(gzip -dcf ~{fq1} 2>/dev/null | head -n 2 | tail -n 1 | tr -d '\r\n' | wc -c)
            if [ -z "$L" ] || [ "$L" -le 0 ]; then
                echo "[DownsampleFq] ERROR: 读长获取失败（输入解压异常或文件为空）" >&2
                exit 1
            fi
            echo "[DownsampleFq] ~{sample_id}: read_length=$L bed_bases=~{procov_merged_bases} target=~{target_depth}X (head 非随机模式)"
            # 2) 算条数: n_pairs = round(bed×depth / (2×读长))
            python /opt/wesail/scripts/downsample_plan.py \
                --sample ~{sample_id} --mode head --read-length "$L" \
                --bed-bases ~{procov_merged_bases} --target-depth ~{target_depth} \
                --out-npairs npairs.txt --out-stats ~{sample_id}.ds_stats.tsv
            NPAIRS=$(cat npairs.txt)
            echo "[DownsampleFq] ~{sample_id}: n_pairs=$NPAIRS (head 非随机模式)"
            # 3) head 取前 NPAIRS 对（4 行 = 1 read）
            gzip -dcf ~{fq1} 2>/dev/null | head -n $((4 * NPAIRS)) | gzip -1 > ~{sample_id}.ds_1.fq.gz
            gzip -dcf ~{fq2} 2>/dev/null | head -n $((4 * NPAIRS)) | gzip -1 > ~{sample_id}.ds_2.fq.gz
            # 4) 实际产物统计（产物小, 廉价; 库不足时以实测为准而非声明的 NPAIRS）
            gzip -dc ~{sample_id}.ds_1.fq.gz | awk 'NR%4==2{b+=length($0)} END{printf "%d\t%.0f\n", NR/4, b}' > ds1.stat &
            gzip -dc ~{sample_id}.ds_2.fq.gz | awk 'NR%4==2{b+=length($0)} END{printf "%d\t%.0f\n", NR/4, b}' > ds2.stat &
            wait
            if [ ! -s ds1.stat ] || [ ! -s ds2.stat ]; then
                echo "[DownsampleFq] ERROR: head 模式产物统计失败" >&2
                exit 1
            fi
            DS_PAIRS=$(cut -f1 ds1.stat)
            DS_BASES=$(( $(cut -f2 ds1.stat) + $(cut -f2 ds2.stat) ))
            echo "[DownsampleFq] ~{sample_id}: ds_pairs=$DS_PAIRS ds_bases=$DS_BASES (head 非随机模式)"
            set -o pipefail
        else
            # ============ 随机下采样（默认, v8.4 固定条数）============
        # 1) 原始数据统计（双端并行: awk 一次扫描同时累计 reads 数与碱基数）
        #    注意必须用 printf "%.0f" 显式输出整数: 镜像内 awk 为 mawk 时,
        #    print 对 >=2^31 的整数会按 %.6g 输出科学计数法（如 2.7e+10）,
        #    导致后续 bash $(()) 算术语法错误（exit 1）
        gzip -dcf ~{fq1} 2>/dev/null | awk 'NR%4==2{b+=length($0)} END{printf "%d\t%.0f\n", NR/4, b}' > raw1.stat &
        gzip -dcf ~{fq2} 2>/dev/null | awk 'NR%4==2{b+=length($0)} END{printf "%d\t%.0f\n", NR/4, b}' > raw2.stat &
        wait
        if [ ! -s raw1.stat ] || [ ! -s raw2.stat ]; then
            echo "[DownsampleFq] ERROR: fastq 统计失败（输入解压异常或文件为空）" >&2
            exit 1
        fi
        RAW_PAIRS=$(cut -f1 raw1.stat)
        RAW_BASES=$(( $(cut -f2 raw1.stat) + $(cut -f2 raw2.stat) ))
        echo "[DownsampleFq] ~{sample_id}: raw_pairs=$RAW_PAIRS raw_bases=$RAW_BASES bed_bases=~{procov_merged_bases} target=~{target_depth}X"

        # 2) 计算抽样条数（统一碱基量口径, v8.4 固定条数模式）
        python /opt/wesail/scripts/downsample_plan.py \
            --sample ~{sample_id} --raw-pairs $RAW_PAIRS --raw-bases $RAW_BASES \
            --bed-bases ~{procov_merged_bases} --target-depth ~{target_depth} \
            --out-npairs npairs.txt --out-stats ~{sample_id}.ds_stats.tsv
        NPAIRS=$(cat npairs.txt)
        echo "[DownsampleFq] ~{sample_id}: n_pairs=$NPAIRS"

        # 3) 正式下采样（双端同种子, seqtk 整数模式=固定条数精确抽取 N 对,
        #    读长均一的文库间 ds reads 数严格一致）;
        #    NPAIRS>=RAW_PAIRS 时保留全量
        #
        #    v8.6 修复: 这里**原来用 ln -sf 软链**到原始 fastq, 会踩两个坑:
        #      a) miniwdl（尤其 swarm 模式）收集输出时只搬运任务工作目录, 指向
        #         工作目录之外输入文件的软链在收集侧变成断链 ->
        #         "OutputError: File/Directory path not found in task output ds_fq1"
        #         （任务本身 exit 0, 报错发生在输出交付阶段, 极难一眼看穿）
        #      b) 软链在后续 task 里被拷贝/归档时行为不一致。
        #    改为: 优先硬链（同一文件系统下零成本、不占额外空间）; 跨文件系统或
        #    输入本身是软链导致硬链失败时, 退回 cp -L 真正复制一份。
        if [ "$NPAIRS" -ge "$RAW_PAIRS" ]; then
            if ! ln -f ~{fq1} ~{sample_id}.ds_1.fq.gz 2>/dev/null; then
                cp -L ~{fq1} ~{sample_id}.ds_1.fq.gz
            fi
            if ! ln -f ~{fq2} ~{sample_id}.ds_2.fq.gz 2>/dev/null; then
                cp -L ~{fq2} ~{sample_id}.ds_2.fq.gz
            fi
            DS_PAIRS=$RAW_PAIRS
            DS_BASES=$RAW_BASES
        else
            seqtk sample -s~{seed} ~{fq1} $NPAIRS | gzip -1 > ~{sample_id}.ds_1.fq.gz
            seqtk sample -s~{seed} ~{fq2} $NPAIRS | gzip -1 > ~{sample_id}.ds_2.fq.gz
            DS_PAIRS=$NPAIRS
            gzip -dc ~{sample_id}.ds_1.fq.gz | \
                awk 'NR%4==2{b+=length($0)} END{printf "%.0f\n", b}' > ds1.bases &
            gzip -dc ~{sample_id}.ds_2.fq.gz | \
                awk 'NR%4==2{b+=length($0)} END{printf "%.0f\n", b}' > ds2.bases &
            wait
            if [ ! -s ds1.bases ] || [ ! -s ds2.bases ]; then
                echo "[DownsampleFq] ERROR: 下采样产物碱基统计失败" >&2
                exit 1
            fi
            DS_BASES=$(( $(cat ds1.bases) + $(cat ds2.bases) ))
        fi
        echo "[DownsampleFq] ~{sample_id}: ds_pairs=$DS_PAIRS ds_bases=$DS_BASES"
        fi

        # 3b) 产物自检: 声明的 output 必须是真实存在的常规文件（非断链、非空）。
        #     软链/空文件会让 miniwdl 在输出交付阶段报 OutputError, 且任务 exit 0,
        #     排查成本很高——这里提前 fail 并给出明确原因。
        for f in ~{sample_id}.ds_1.fq.gz ~{sample_id}.ds_2.fq.gz; do
            if [ ! -e "$f" ]; then
                echo "[DownsampleFq] ERROR: 产物缺失（断链或未生成）: $f" >&2; exit 1
            fi
            if [ ! -s "$f" ]; then
                echo "[DownsampleFq] ERROR: 产物为空: $f" >&2; exit 1
            fi
        done

        # 4) 回填 ds_pairs/ds_reads/ds_bases 三列（同样用 %.0f 防 mawk 科学计数法）
        awk -v p="$DS_PAIRS" -v b="$DS_BASES" 'BEGIN{OFS="\t"}
            NR==1{print $0"\tds_pairs\tds_reads\tds_bases"}
            NR>1 {printf "%s\t%.0f\t%.0f\t%.0f\n", $0, p, 2*p, b}' \
            ~{sample_id}.ds_stats.tsv > ds_stats.tmp && mv ds_stats.tmp ~{sample_id}.ds_stats.tsv
    >>>
    output {
        File ds_fq1 = "~{sample_id}.ds_1.fq.gz"
        File ds_fq2 = "~{sample_id}.ds_2.fq.gz"
        File stats = "~{sample_id}.ds_stats.tsv"
    }
    runtime {
        docker: docker
        # I/O 限流旋钮（downsample_cpu，默认 8，来自 parameter.json 的
        #   wesail.downsample_cpu）：downsample 是单线程 gzip、I/O 密集，实际几乎不吃 CPU；
        #   这里把它当「限流阀」用——调度器按每个 task 的 cpu 预留值算并行数，cpu 报高即可
        #   硬限 downsample 并发（如 384 核机器设 96 → 最多 4 个同时跑），避免 24 路并发
        #   解压把机械盘 I/O 打满。默认 8（整体并发交给 max_concurrent_tasks）。
        #   换机器/想改并发：cpu = 总核数 ÷ 目标并发（如 384÷4=96）。
        cpu: downsample_cpu
        memory: "8 GB"
    }
}

#===============================================================================
task FastpQC {
    input {
        String sample_id
        File fq1
        File fq2
        Int threads
        String docker
    }
    command <<<
        set -euo pipefail
        # 注意（v8.6）: 这里**不再加 --dedup**。
        #   1) Rate_clean 口径要对齐 MegaBOLT: MB 的 clean 只做接头/质量/长度过滤,
        #      重复读段保留并单独报 Duplication_Rate; 若在 fastp 阶段 --dedup,
        #      Rate_clean 会被重复率吃掉 2~4 个百分点（实测 97% vs MB 99%）。
        #   2) 去重本就在下游 BamQC 由 GATK MarkDuplicates 完成（深度/覆盖度走
        #      dedup.bam）, fastp 这层去重属于重复劳动。
        fastp -i ~{fq1} -I ~{fq2} \
            -o ~{sample_id}.clean_1.fq.gz -O ~{sample_id}.clean_2.fq.gz \
            --detect_adapter_for_pe --correction \
            --thread ~{threads} \
            --html ~{sample_id}.report.html --json ~{sample_id}.report.json
        fastqc --outdir . --extract --format fastq -t 2 \
            ~{sample_id}.clean_1.fq.gz ~{sample_id}.clean_2.fq.gz
    >>>
    output {
        File clean_fq1 = "~{sample_id}.clean_1.fq.gz"
        File clean_fq2 = "~{sample_id}.clean_2.fq.gz"
        File fastp_json = "~{sample_id}.report.json"
        File fastp_html = "~{sample_id}.report.html"
    }
    runtime {
        docker: docker
        cpu: threads
        memory: "8 GB"
    }
}

#===============================================================================
task Align {
    input {
        String sample_id
        File fq1
        File fq2
        File reference_fasta
        Array[File] bwa_index
        String pl
        String bwa_mem2_params
        Int threads
        Int memory_gb
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        for idx in ~{sep=" " bwa_index}; do ln -sf $idx .; done

        bwa-mem2 mem -t ~{threads} ~{bwa_mem2_params} \
            -R "@RG\tID:~{sample_id}\tSM:~{sample_id}\tLB:lib1\tPL:~{pl}" \
            ./$REFBASE ~{fq1} ~{fq2} \
        | samtools fixmate -@ 4 -m - - \
        | samtools sort -@ 4 -m 2G -o ~{sample_id}.sort.bam -
        samtools index -@ 4 ~{sample_id}.sort.bam
        samtools sort -n -@ 4 -m 2G ~{sample_id}.sort.bam -o ~{sample_id}.name.sort.bam
    >>>
    output {
        File sort_bam = "~{sample_id}.sort.bam"
        File sort_bai = "~{sample_id}.sort.bam.bai"
        File name_sort_bam = "~{sample_id}.name.sort.bam"
    }
    runtime {
        docker: docker
        cpu: threads
        memory: "~{memory_gb} GB"
    }
}

#===============================================================================
# BamQC — MarkDuplicates + CollectAlignmentSummaryMetrics + CollectInsertSizeMetrics
#         + Unique_Mapped_Rate (samtools view -q 1, MAPQ>0; 与 Duplication_Rate 独立)
#===============================================================================
task BamQC {
    input {
        String sample_id
        File sort_bam
        File sort_bai
        File reference_fasta
        File reference_fai
        File reference_dict
        Int threads
        Int memory_gb
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        ln -sf ~{reference_fai} ./$REFBASE.fai
        ln -sf ~{reference_dict} ./$(basename ~{reference_dict})

        gatk --java-options "-Xmx~{memory_gb}g" MarkDuplicates \
            -I ~{sort_bam} \
            -O ~{sample_id}.dedup.bam \
            -M ~{sample_id}.dup_metrics.txt \
            --CREATE_INDEX true --VALIDATION_STRINGENCY SILENT \
            --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500

        picard CollectAlignmentSummaryMetrics \
            I=~{sort_bam} O=~{sample_id}.align_summary.txt R=./$REFBASE

        picard CollectInsertSizeMetrics \
            I=~{sort_bam} O=~{sample_id}.insert_metrics.txt \
            H=~{sample_id}.insert_hist.pdf R=./$REFBASE

        # Unique_Mapped_Rate: MAPQ>0（-q 1）的唯一比对 reads / 总比对 reads
        MAPPED=$(samtools view -@ 4 -c -F 4 ~{sort_bam})
        UNIQ=$(samtools view -@ 4 -c -F 4 -q 1 ~{sort_bam})
        RATE=$(awk -v u="$UNIQ" -v m="$MAPPED" 'BEGIN{printf "%.4f", (m>0)? u/m*100 : 0}')
        echo -e "sample\ttotal_mapped_reads\tunique_mapped_reads_mapq_gt0\tunique_mapped_rate" \
            > ~{sample_id}.uniq_map.tsv
        echo -e "~{sample_id}\t$MAPPED\t$UNIQ\t$RATE" >> ~{sample_id}.uniq_map.tsv
    >>>
    output {
        File dedup_bam = "~{sample_id}.dedup.bam"
        File dedup_bai = "~{sample_id}.dedup.bai"
        File dup_metrics = "~{sample_id}.dup_metrics.txt"
        File align_summary = "~{sample_id}.align_summary.txt"
        File insert_metrics = "~{sample_id}.insert_metrics.txt"
        File insert_hist_pdf = "~{sample_id}.insert_hist.pdf"
        File uniq_map = "~{sample_id}.uniq_map.tsv"
    }
    runtime {
        docker: docker
        cpu: threads
        memory: "~{memory_gb} GB"
    }
}

#===============================================================================
# CaptureRate — map_readcount.pl (proCov): SingleRead=SE / PhysicalCover=PE
#===============================================================================
task CaptureRate {
    input {
        String sample_id
        File bam            # name-sorted bam
        File bed            # proCov
        String docker
    }
    command <<<
        set -euo pipefail
        export SAMTOOLS=$(which samtools)
        perl /opt/wesail/scripts/map_readcount.pl \
            -bedfile ~{bed} -bamfile ~{bam} \
            -method SingleRead -prefix ~{sample_id}.probeCov -outdir .
        perl /opt/wesail/scripts/map_readcount.pl \
            -bedfile ~{bed} -bamfile ~{bam} \
            -method PhysicalCover -prefix ~{sample_id}.probeCov -outdir .
    >>>
    output {
        File se_xls = "~{sample_id}.probeCov.SingleRead.readCount.xls"
        File pe_xls = "~{sample_id}.probeCov.PhysicalCover.readCount.xls"
    }
    runtime {
        docker: docker
        cpu: 2
        memory: "16 GB"
    }
}

#===============================================================================
# MosdepthCov — mosdepth per-base (dedup.bam) + 聚合 (tarCov)
#   注: 碱基覆盖深度口径（read 实际覆盖该碱基才计数, pair 插入片段缺口不计）
#===============================================================================
task MosdepthCov {
    input {
        String sample_id
        File bam
        File bai
        File bed            # tarCov
        String docker
    }
    command <<<
        set -euo pipefail
        mosdepth -t 4 ~{sample_id} ~{bam}
        python /opt/wesail/scripts/aggregate_mosdepth.py \
            --per-base ~{sample_id}.per-base.bed.gz \
            --bed ~{bed} \
            --sample ~{sample_id} --prefix ~{sample_id} \
            --thresholds 1,4,10,20,30,100
    >>>
    output {
        File per_base = "~{sample_id}.per-base.bed.gz"
        File summary = "~{sample_id}.coverage.summary.tsv"
        File hist = "~{sample_id}.depth_hist.tsv"
        File global_dist = "~{sample_id}.mosdepth.global.dist.txt"
    }
    runtime {
        docker: docker
        cpu: 4
        memory: "8 GB"
    }
}

#===============================================================================
# HsMetrics — Picard CollectHsMetrics (BAIT=proCov, TARGET=tarCov 常染色体)
#   -> Fold80 (不去异常值) + Capture_Rate_on_Bases
#===============================================================================
task HsMetrics {
    input {
        String sample_id
        File bam
        File bai
        File reference_fasta
        File reference_fai
        File bait_intervals
        File target_intervals
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        ln -sf ~{reference_fai} ./$REFBASE.fai
        picard CollectHsMetrics \
            I=~{bam} O=~{sample_id}.hs_metrics.txt \
            BAIT_INTERVALS=~{bait_intervals} \
            TARGET_INTERVALS=~{target_intervals} \
            R=./$REFBASE
    >>>
    output {
        File hs = "~{sample_id}.hs_metrics.txt"
    }
    runtime {
        docker: docker
        cpu: 2
        memory: "16 GB"
    }
}

#===============================================================================
# GCBias — wes_gc_bias_base_v2.py (四分位 dropout) + Picard CollectGcBiasMetrics
#===============================================================================
task GCBias {
    input {
        String sample_id
        File bam
        File bai
        File reference_fasta
        File reference_fai
        File reference_dict
        File bed            # tarCov
        Int memory_gb
        String docker
    }
    command <<<
        set -euo pipefail
        export MPLBACKEND=Agg
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        ln -sf ~{reference_fai} ./$REFBASE.fai
        ln -sf ~{reference_dict} ./$(basename ~{reference_dict})

        python /opt/wesail/scripts/wes_gc_bias_base_v2.py \
            -b ~{bam} -f ./$REFBASE -r ~{bed} \
            -o ~{sample_id}.GCbias

        picard CollectGcBiasMetrics \
            I=~{bam} O=~{sample_id}.picard.gcbias.metrics.txt \
            CHART=~{sample_id}.picard.gcbias.pdf \
            S=~{sample_id}.picard.gcbias.summary.txt \
            R=./$REFBASE
    >>>
    output {
        File csv = "~{sample_id}.GCbias.csv"
        File pdf = "~{sample_id}.GCbias.pdf"
        File picard_metrics = "~{sample_id}.picard.gcbias.metrics.txt"
        File picard_chart = "~{sample_id}.picard.gcbias.pdf"
        File picard_summary = "~{sample_id}.picard.gcbias.summary.txt"
    }
    runtime {
        docker: docker
        cpu: 1
        memory: "~{memory_gb} GB"
    }
}

#===============================================================================
# VariantCall — GATK BQSR -> HaplotypeCaller -> GenotypeGVCFs -> 硬过滤 -> PASS
#   参数沿用 wes_pipeline.sh
#===============================================================================
task VariantCall {
    input {
        String sample_id
        File bam
        File bai
        File reference_fasta
        File reference_fai
        File reference_dict
        File tarCov_bed
        Boolean do_bqsr      # v8.7: false 时跳过 BQSR（缺 dbSNP/known-indels）
        File? dbsnp_vcf
        File? dbsnp_vcf_idx
        File? known_vcf
        File? known_vcf_idx
        Int hc_threads
        Int threads
        Int memory_gb
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        ln -sf ~{reference_fai} ./$REFBASE.fai
        ln -sf ~{reference_dict} ./$(basename ~{reference_dict})

        if [ "~{do_bqsr}" = "true" ]; then
            DBSNPBASE=$(basename ~{dbsnp_vcf})
            KNOWNBASE=$(basename ~{known_vcf})
            ln -sf ~{dbsnp_vcf} ./$DBSNPBASE
            ln -sf ~{dbsnp_vcf_idx} ./$DBSNPBASE.tbi
            ln -sf ~{known_vcf} ./$KNOWNBASE
            ln -sf ~{known_vcf_idx} ./$KNOWNBASE.tbi

            gatk --java-options "-Xmx~{memory_gb}g" BaseRecalibrator \
                -R ./$REFBASE -I ~{bam} \
                --known-sites ./$DBSNPBASE --known-sites ./$KNOWNBASE \
                -L ~{tarCov_bed} --interval-padding 100 \
                -O ~{sample_id}.recal.table
            gatk --java-options "-Xmx~{memory_gb}g" ApplyBQSR \
                -R ./$REFBASE -I ~{bam} \
                --bqsr-recal-file ~{sample_id}.recal.table \
                -O ~{sample_id}.bqsr.bam
            samtools index -@ ~{threads} ~{sample_id}.bqsr.bam
        else
            # v8.7: 无 dbSNP/known-indels -> 跳过 BQSR, bqsr.bam 直接复刻去重后的 bam。
            # 用硬链（同一文件系统零成本），失败退回 cp -L（参照 DownsampleFq v8.6 的
            # 软链断链修复：软链到工作目录之外的输入文件会导致 miniwdl 输出收集断链）。
            if ! ln -f ~{bam} ~{sample_id}.bqsr.bam 2>/dev/null; then
                cp -L ~{bam} ~{sample_id}.bqsr.bam
            fi
            if ! ln -f ~{bai} ~{sample_id}.bqsr.bam.bai 2>/dev/null; then
                cp -L ~{bai} ~{sample_id}.bqsr.bam.bai
            fi
        fi

        gatk --java-options "-Xmx~{memory_gb}g" HaplotypeCaller \
            -R ./$REFBASE -I ~{sample_id}.bqsr.bam \
            -L ~{tarCov_bed} --interval-padding 100 \
            -ERC GVCF \
            --native-pair-hmm-threads ~{hc_threads} \
            -G StandardAnnotation -G AS_StandardAnnotation -G StandardHCAnnotation \
            -O ~{sample_id}.g.vcf.gz

        gatk --java-options "-Xmx~{memory_gb}g" GenotypeGVCFs \
            -R ./$REFBASE -V ~{sample_id}.g.vcf.gz \
            -L ~{tarCov_bed} --interval-padding 100 \
            -O ~{sample_id}.vcf.gz
        tabix -f -p vcf ~{sample_id}.vcf.gz

        # 硬过滤参数（在多文库上梯度扫描实测选定）:
        #   SNP  : QD<5.0 || QUAL<100.0 || MQ<50.0 || FS>40.0 || SOR>2.5 || MQRankSum<-12.5 || ReadPosRankSum<-8.0
        #          （原生产参数 QD<2/QUAL<30/MQ<40 下 SNP_Precision ~98.1%, 本组 ~99.2%, Sensitivity 96.1%）
        #   InDel: QD<6.0 || QUAL<300.0 || FS>25.0 || SOR>3.0 || MQ<50.0 || ReadPosRankSum<-10.0
        #          （原 ~90%, 本组 InDel_Precision ~93.9%, Sensitivity ~92.0%）
        #   注意: 所有阈值必须写成浮点字面量（100.0 而非 100）——commons-jexl2 在整型
        #   字面量时会把 INFO 字段字符串 toLong(), 遇到 FS=0.000 抛 NumberFormatException。
        gatk --java-options "-Xmx~{memory_gb}g" VariantFiltration \
            -R ./$REFBASE -V ~{sample_id}.vcf.gz \
            -O ~{sample_id}.filtered.vcf.gz \
            --filter-expression "vc.isSNP() && (QD < 5.0 || QUAL < 100.0 || MQ < 50.0 || FS > 40.0 || SOR > 2.5 || MQRankSum < -12.5 || ReadPosRankSum < -8.0)" \
            --filter-name "SNP_HARD_FILTER" \
            --filter-expression "vc.isIndel() && (QD < 6.0 || QUAL < 300.0 || FS > 25.0 || SOR > 3.0 || MQ < 50.0 || ReadPosRankSum < -10.0)" \
            --filter-name "INDEL_HARD_FILTER"
        tabix -f -p vcf ~{sample_id}.filtered.vcf.gz

        bcftools view -f PASS -Oz \
            -o ~{sample_id}.pass.vcf.gz \
            ~{sample_id}.filtered.vcf.gz
        tabix -f -p vcf ~{sample_id}.pass.vcf.gz
        bcftools stats ~{sample_id}.pass.vcf.gz > ~{sample_id}.bcfstats.txt
    >>>
    output {
        File bqsr_bam = "~{sample_id}.bqsr.bam"
        File bqsr_bai = "~{sample_id}.bqsr.bam.bai"
        File gvcf = "~{sample_id}.g.vcf.gz"
        File vcf = "~{sample_id}.vcf.gz"
        File filtered_vcf = "~{sample_id}.filtered.vcf.gz"
        File pass_vcf = "~{sample_id}.pass.vcf.gz"
        File pass_vcf_idx = "~{sample_id}.pass.vcf.gz.tbi"
        File bcfstats = "~{sample_id}.bcfstats.txt"
    }
    runtime {
        docker: docker
        cpu: threads
        memory: "~{memory_gb} GB"
    }
}

#===============================================================================
# VariantMetrics — Picard CollectVariantCallingMetrics (dbSNP 注释计数)
#===============================================================================
task VariantMetrics {
    input {
        String sample_id
        File vcf
        File vcf_idx
        File dbsnp_vcf
        File dbsnp_vcf_idx
        String docker
    }
    command <<<
        set -euo pipefail
        DBSNPBASE=$(basename ~{dbsnp_vcf})
        ln -sf ~{dbsnp_vcf} ./$DBSNPBASE
        ln -sf ~{dbsnp_vcf_idx} ./$DBSNPBASE.tbi
        # DBSNP= 会把整个 dbSNP（dbsnp138 ~35M rsID）载入内存, 需大堆, 显式 -Xmx
        picard -Xmx28g CollectVariantCallingMetrics \
            I=~{vcf} O=~{sample_id}.vcmetrics \
            DBSNP=./$DBSNPBASE
    >>>
    output {
        File detail = "~{sample_id}.vcmetrics.variant_calling_detail_metrics"
        File summary = "~{sample_id}.vcmetrics.variant_calling_summary_metrics"
    }
    runtime {
        docker: docker
        cpu: 2
        memory: "32 GB"
    }
}

#===============================================================================
# HappyEval — hap.py (vcfeval, --pass-only, vs 真值集)
#===============================================================================
task HappyEval {
    input {
        String sample_id
        File query_vcf
        File query_vcf_idx
        File truth_vcf
        File truth_vcf_idx
        File truth_bed
        File reference_fasta
        File reference_fai
        Array[File] ref_sdf_files
        File tarCov_bed
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        ln -sf ~{reference_fai} ./$REFBASE.fai
        TRUTHBASE=$(basename ~{truth_vcf})
        ln -sf ~{truth_vcf} ./$TRUTHBASE
        ln -sf ~{truth_vcf_idx} ./$TRUTHBASE.tbi

        # rtg SDF 为目录: 由 ref_sdf_files（目录内全部文件）软链重建
        mkdir -p ref.sdf
        for f in ~{sep=" " ref_sdf_files}; do ln -sf $f ref.sdf/; done

        hap.py ./$TRUTHBASE ~{query_vcf} \
            -f ~{truth_bed} \
            -r ./$REFBASE \
            -T ~{tarCov_bed} \
            -o ~{sample_id}.happy \
            --engine=vcfeval \
            --engine-vcfeval-template ref.sdf \
            --pass-only \
            --threads 4
    >>>
    output {
        File summary_csv = "~{sample_id}.happy.summary.csv"
        Array[File] all_outputs = glob("~{sample_id}.happy*")
    }
    runtime {
        docker: docker
        cpu: 4
        memory: "16 GB"
    }
}

#===============================================================================
# GeneCoverage — 重点基因分区覆盖度（模块 6, v8.8）
#   基于去重后的 dedup.bam，对 gene.list 中基因的 gene_body/cds/intron/5utr/3utr/
#   non-coding 各区域统计有效覆盖率（>0 与 >20 两阈值），产出单样本 TSV，
#   由 MakeReport 聚合出 heatmap / Excel sheet / HTML 模块 6。
#===============================================================================
task GeneCoverage {
    input {
        String sample_id
        File bam
        File bai
        File gtf
        File gene_list
        String script_rev
        String docker
    }
    command <<<
        set -euo pipefail
        echo "gene_coverage script_rev=~{script_rev}"
        python /opt/wesail/scripts/gene_coverage.py \
            --bam ~{bam} \
            --gtf ~{gtf} \
            --gene-list ~{gene_list} \
            --sample ~{sample_id} \
            --out ~{sample_id}.gene_coverage.tsv
    >>>
    output {
        File tsv = "~{sample_id}.gene_coverage.tsv"
    }
    runtime {
        docker: docker
        cpu: 4
        memory: "16 GB"
    }
}

#===============================================================================
# SomaticVarscan — somatic mutation 检测（模块 7, v8.10）
#   与 germline（VariantCall/HaplotypeCaller）完全解耦：用 bwa-mem2「默认参数」
#   独立比对（germline 用的是 -k31 -B15 -K100000000 -Y，二者绝不混用），再用
#   samtools mpileup + varscan mpileup2cns 检测 somatic 变异。是否执行由参数
#   somatic_mutation（true/TRUE/True）控制，与 wes_call_var 无关。
#===============================================================================
task SomaticVarscan {
    input {
        String sample_id
        File fq1
        File fq2
        File reference_fasta
        Array[File] bwa_index
        File bed            # tarCov_bed（变异检测区间）
        String pl
        Int threads
        Int memory_gb
        String docker
    }
    command <<<
        set -euo pipefail
        REFBASE=$(basename ~{reference_fasta})
        ln -sf ~{reference_fasta} ./$REFBASE
        for idx in ~{sep=" " bwa_index}; do ln -sf $idx .; done

        # 1. bwa-mem2 默认参数比对（somatic 专用 BAM；不沿用 germline 的 -k31 -B15 -K -Y）
        bwa-mem2 mem -t ~{threads} \
            -R "@RG\tID:~{sample_id}\tSM:~{sample_id}\tLB:lib1\tPL:~{pl}" \
            ./$REFBASE ~{fq1} ~{fq2} \
        | samtools sort -@ 4 -m 2G -o ~{sample_id}.somatic.bam -
        samtools index -@ 4 ~{sample_id}.somatic.bam

        # 2. samtools mpileup + varscan mpileup2cns
        samtools mpileup -l ~{bed} -A -Q 10 -d 100000 -f ./$REFBASE ~{sample_id}.somatic.bam \
            > ~{sample_id}.mpileup.txt
        varscan mpileup2cns ~{sample_id}.mpileup.txt \
            --min-coverage 10 --min-reads2 1 --min-avg-qual 10 --min-var-freq 0.001 \
            --p-value 0.99 --strand-filter 0 --output-vcf 1 --variants 1 \
            --vcf-sample-list ~{sample_id} \
            > ~{sample_id}.varscan.vcf
    >>>
    output {
        File somatic_bam = "~{sample_id}.somatic.bam"
        File somatic_bai = "~{sample_id}.somatic.bam.bai"
        File varscan_vcf = "~{sample_id}.varscan.vcf"
    }
    runtime {
        docker: docker
        cpu: threads
        memory: "~{memory_gb} GB"
    }
}

#===============================================================================
# MakeReport — 聚合全部指标 -> merge_result.xlsx + report.CN.html + report.EN.html + all.metrics.tsv
#   WeSail 精简报告: --minimal 去掉各模块指标说明 / Summary / 联系人;
#   中英文各产出一份 HTML（report.CN.html / report.EN.html），共享同一份 xlsx/tsv。
#===============================================================================
task MakeReport {
    input {
        File samples_json
        Array[File] fastp_jsons
        Array[File] align_metrics
        Array[File] insert_files
        Array[File] dup_metrics
        Array[File] uniq_maps
        Array[File] cap_se
        Array[File] cap_pe
        Array[File] cov_summaries
        Array[File] depth_hists
        Array[File] hs_metrics
        Array[File] gcbias_csvs
        Array[File] variant_metrics
        Array[File] bcfstats
        Array[File] happy_csvs
        Array[File] ds_stats = []   # 下采样统计（v8; 未启用时为空）
        Array[File] gene_cov = []   # 重点基因覆盖度（v8.8; 未提供 gtf/gene.list 时为空）
        Array[File] somatic_vcfs = []  # somatic mutation VCF（v8.10; 未开启 somatic_mutation 时为空）
        String procov_name
        String tarcov_name
        String script_rev
        String docker
    }
    command <<<
        set -euo pipefail
        echo "make_report script_rev=~{script_rev}"
        for PAIR in "CN:cn" "EN:en"; do
            U="${PAIR%%:*}"; L="${PAIR##*:}"
            python /opt/wesail/scripts/make_report.py \
                --samples-json ~{samples_json} \
                --fastp-jsons ~{sep=" " fastp_jsons} \
                --align-metrics ~{sep=" " align_metrics} \
                --insert-files ~{sep=" " insert_files} \
                --dup-metrics ~{sep=" " dup_metrics} \
                --uniq-maps ~{sep=" " uniq_maps} \
                --cap-se ~{sep=" " cap_se} \
                --cap-pe ~{sep=" " cap_pe} \
                --cov-summaries ~{sep=" " cov_summaries} \
                --depth-hists ~{sep=" " depth_hists} \
                --hs-metrics ~{sep=" " hs_metrics} \
                --gcbias-csvs ~{sep=" " gcbias_csvs} \
                --variant-metrics ~{sep=" " variant_metrics} \
                --bcfstats ~{sep=" " bcfstats} \
                --happy-csvs ~{sep=" " happy_csvs} \
                ~{if length(ds_stats) > 0 then "--ds-stats " + sep(" ", ds_stats) else ""} \
                ~{if length(gene_cov) > 0 then "--gene-cov " + sep(" ", gene_cov) else ""} \
                ~{if length(somatic_vcfs) > 0 then "--somatic-vcfs " + sep(" ", somatic_vcfs) else ""} \
                --procov-name "~{procov_name}" --tarcov-name "~{tarcov_name}" \
                --out-xlsx merge_result.xlsx --out-html report.${U}.html --out-tsv all.metrics.tsv \
                --lang ${L} --minimal
        done
    >>>
    output {
        File xlsx = "merge_result.xlsx"
        File html_cn = "report.CN.html"
        File html_en = "report.EN.html"
        File tsv = "all.metrics.tsv"
    }
    runtime {
        docker: docker
        cpu: 4
        memory: "16 GB"
    }
}

#===============================================================================
# DeliverResults — 汇总报告三件套到工作目录的 deliver/
#
#   v8.6 说明（重要）: 这里**不再直接 cp 到 ~{output_dir}**。
#     原因: 任务在容器内执行, miniwdl（尤其 swarm 模式）只挂载输入文件目录与任务
#     工作目录（docker volume）；用户给的 output_dir 在容器内要么不存在、要么写进
#     容器自己的临时文件系统, 容器退出即丢失 —— 表现为"明明指定了 output_dir,
#     结果却只出现在 miniwdl 自建的 <时间戳>_wesail 目录里"。
#     现在: 文件投递到工作目录下的 deliver/ 并作为 output 声明（miniwdl 会把它
#     拷回宿主机引擎目录）, 再由 run_wesail.py 在宿主机侧复制到 output_dir。
#===============================================================================
task DeliverResults {
    input {
        File report_cn_html
        File report_en_html
        File report_xlsx
        File all_metrics
        String output_dir
        String docker
    }
    command <<<
        set -euo pipefail
        mkdir -p deliver
        cp ~{report_cn_html} ~{report_en_html} ~{report_xlsx} ~{all_metrics} deliver/
        echo "delivered to deliver/ (host output_dir: ~{output_dir})" > deliver.done
    >>>
    output {
        File done = "deliver.done"
        Array[File] delivered = glob("deliver/*")
    }
    runtime {
        docker: docker
        cpu: 1
        memory: "2 GB"
    }
}
