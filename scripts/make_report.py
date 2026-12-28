# -*- coding: utf-8 -*-
# make_report.py — WES 捕获评价报告生成器（结果导向, v8.5）
#
# 聚合各样本的全部中间结果，输出:
#   1) merge_result.xlsx  —— 汇总比较结果（全指标大表）+ 明细 sheet
#   2) all.metrics.tsv    —— 同内容 TSV
#   3) report.html        —— 自包含网页报告: 左侧导航 + 页眉(时间/工具/样本数/MGI 徽标)
#                            + Summary(文库优劣自动总结) + 5 模块 + 联系人
#
# v8.5 变更（相对 v8.4）:
#   1) Capture_Rate_on_Bases 改用 ON_BAIT 口径（ON_BAIT_BASES/PF_UQ_BASES_ALIGNED,
#      与 MegaBOLT 可比）; 原 ON_TARGET 口径改为新指标 Target_in_Bait（靶中靶）;
#   2) AT_1/AT_2/GC_1/GC_2_Separation 重定义为 read 碱基分离度（MegaBOLT 口径,
#      纯 read 统计: read1 A%−T% = AT_1, read1 G%−C% = GC_1, read2 对应 AT_2/GC_2,
#      数据源 fastp content_curves; v8.4 的 GC 窗口 dropout 口径作废）;
#      模块 4 新增 read1/read2 per-position 碱基组成曲线（SOAPnuke 同款）;
#   3) 模块 1 新增 Read_length 指标（如 150:150, fastp 平均读长）;
# v8.4 变更（相对 v8.3）:
#   1) 图中文字体修复: 显式 addfont 系统 NotoSansCJK ttc + 字体链补 "Noto Sans CJK JP"
#      （ttc face0 为 JP 命名, 旧链只写 SC 匹配失败致中文全方框）;
#   2) Summary 表改为 优势文库/优势幅度/劣势文库/劣势幅度 四列（全体均值基准, ±5%）;
#   3) 模块 4 指标文档更新（v8.4 GC bias 新口径: R1/R2 × GC<40/>50, 见
#      wes_gc_bias_base_v2.py; 下采样改固定条数, 见 downsample_plan.py / wesail.wdl）;
# v8.3 变更（相对 v8.2, 报告样式修订）:
#   1) 导航栏每行背景由白色改为浅蓝（#E6F1FB）, 与整体配色协调;
#   2) 图版面规则改为「显示高度统一 + 宽度按内容自适应」: CSS height:190px
#      （以模块 2 柱图观感为基准）, width:auto——各模块图幅高度一致;
#      曲线类图（x 轴信息量大、legend 为样本名）自然更宽, 单系列柱图较窄,
#      每行图数由 flex 自动排布（问题 2/3 一并解决）;
#      物理仍 dpi200 + tight（不裁任何元素, 最窄图也有 ~3x 超采样）;
# v8.2 变更（相对 v8.1, 报告样式修订）:
#   1) 比例类指标（Mapping_Rate / Coverage(>=NX) / SNP_Precision 等 43 项）在输出表格
#      （HTML 模块表/Summary 表/xlsx/TSV）的列名统一加（%）后缀; 内部计算与图表 legend
#      仍用原列名;
#   2) 图 legend 统一移至图形右侧（center left + bbox_to_anchor）、元素纵向排列
#      （ncols=1）, 彻底不遮柱子/曲线（柱图不再需要 y 轴加高余量）;
#   3) 左侧导航栏: 标签去掉括号及括号内工具说明（h2 标题保留全名）, 每行加白色背景;
# v8.1 变更（相对 v8）:
#   1) 下采样定义简化并明确化: 目标碱基数 = proCov_bed 合并区间总大小（重叠只算一次）
#      × downsample_depth；各文库按自身原始总碱基等比例抽样 → 所有文库用于后续
#      分析的碱基量一致, 横向比较公平（v8 的探针+ELC 反解整体移除）;
#      模块 1 新增 Base_raw / Base_raw_downsample 列, 对比图改为碱基量口径;
#   2) 图幅修正: 「缩小一倍」指版面占用——CSS 显示宽度约为 v7 一半（每行 2 图）;
#      物理像素反而提高（figsize 恢复 v7 的 5.2x3.6 + dpi 200, 大图小显示）保证清晰;
# v8 变更:
#   1) 接入下采样: --ds-stats 传入 DownsampleFq 统计; 模块 1 新增 Read_raw_downsample /
#      Est_depth_used / Downsample_flag 列, Read_raw 改为下采样前精确计数;
#   2) legend 限画布内且避让数据（柱图: y 轴加高 40% + 顶部居中, 单系列不画 legend;
#      曲线图: loc=best）;
#   3) v7.1 修复并入: parse_insert_file 表头按列名匹配（Picard 表头以
#      MEDIAN_INSERT_SIZE 开头, 旧逻辑恒匹配失败致 Insert_size=0）。
# 指标 -> 工具 映射（详见 README）:
#   fastp json            -> Read/Q20/Q30/GC(raw,clean,overall/R1/R2)
#   Picard AlignmentSummary -> Mapping_Rate / PE_Mapping_Rate / Mismatch / Chimerical
#   samtools view -q 1      -> Unique_Mapped_Rate (MAPQ>0, 与 Duplication_Rate 独立)
#   Picard MarkDuplicates   -> Duplication_Rate
#   Picard InsertSize       -> Insert_size
#   map_readcount.pl        -> capture rate by PE reads (PhysicalCover) / by SE reads (SingleRead)
#   Picard HsMetrics        -> Capture_Rate_on_Bases, Fold80 (常染色体, 不去异常值)
#   mosdepth+aggregate      -> Average_depth(rmdup), Coverage>=NX, Uniformity(>0.2t)
#   wes_gc_bias_base_v2     -> AT_1/AT_2/GC_1/GC_2_Separation + AT/GC_Dropout (+归一化覆盖曲线)
#                              (v7 起 AT/GC_DROPOUT 弃用 Picard 口径: 其窗口为全基因组、
#                               计数为 read starts, WES 场景混入捕获特异性效应;
#                               脚本口径为 tarCov 限定 + 碱基覆盖, 更贴合捕获评价)
#   Picard VariantCallingMetrics + bcftools -> SNP/InDel 计数、dbSNP 率、TiTv
#   hap.py                  -> SNP/InDel Precision/Sensitivity/F-measure
# (v3 起脱靶分析模块已整体删除, 见 README)

import argparse
import base64
import datetime
import io
import json
import os
import re
import numbers

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
# 中文字体（v8.4 修复方框）: Debian fonts-noto-cjk 只提供 .ttc,
# 且 NotoSansCJK-Regular.ttc 的 face 0 family 为 "Noto Sans CJK JP"——
# 旧字体链只写 "Noto Sans CJK SC" 匹配失败, 回退 DejaVu 致中文全方框。
# 显式 addfont 注册系统 ttc（幂等, 失败静默）, 字体链同时覆盖 SC/JP 命名。
for _fp in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc",
            "/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc"]:
    if os.path.exists(_fp):
        try:
            fm.fontManager.addfont(_fp)
        except Exception:
            pass
matplotlib.rcParams["font.sans-serif"] = [
    "Noto Sans CJK SC", "Noto Sans CJK JP", "Microsoft YaHei", "SimHei",
    "WenQuanYi Zen Hei", "WenQuanYi Micro Hei", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
# 图表字体（v8.1: 恢复 v7 大字号——物理图按 v7 尺寸 + dpi 200 高清渲染,
# CSS 显示宽度减半后整体等比缩小, 字体比例与图一致; legend 见 bar/line_chart 内策略）
matplotlib.rcParams.update({
    "font.size": 20, "axes.titlesize": 26, "axes.labelsize": 23,
    "xtick.labelsize": 19, "ytick.labelsize": 19, "legend.fontsize": 17,
})
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


# ----------------------------------------------------------------------
# 解析器
# ----------------------------------------------------------------------
def read_picard_metrics(path, category=None):
    """解析 picard 风格 metrics 文件 -> dict（首行数据或指定 CATEGORY 行）"""
    with open(path) as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    if len(lines) < 2:
        return {}
    header = lines[0].rstrip("\n").split("\t")
    rows = {}
    for line in lines[1:]:
        vals = line.rstrip("\n").split("\t")
        d = dict(zip(header, vals))
        if category and d.get("CATEGORY") != category:
            continue
        return d
    return rows


def read_markdup(path):
    with open(path) as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    header = lines[0].rstrip("\n").split("\t")
    data = lines[1].rstrip("\n").split("\t")
    return dict(zip(header, data))


def read_fastp_json(path):
    with open(path) as f:
        return json.load(f)


def _rate(obj, key_num, key_den="total_bases", key_rate=None):
    if key_rate and key_rate in obj:
        try:
            return float(obj[key_rate]) * 100
        except Exception:
            pass
    try:
        return float(obj.get(key_num, 0)) / float(obj.get(key_den, 1)) * 100
    except Exception:
        return None


def parse_fastp(d):
    bf, af = d["summary"]["before_filtering"], d["summary"]["after_filtering"]
    r1b = d.get("read1_before_filtering", {})
    r2b = d.get("read2_before_filtering", {})
    r1a = d.get("read1_after_filtering", {})
    r2a = d.get("read2_after_filtering", {})
    m = {
        "Read_raw": bf.get("total_reads"),
        "Base_raw": bf.get("total_bases"),   # v8.1: 无 ds 时兜底; ds 模式下被精确统计覆盖
        "Read_clean": af.get("total_reads"),
        "Rate_clean": round(af.get("total_reads", 0) / max(bf.get("total_reads", 1), 1) * 100, 2),
        "Q20_raw": round(bf.get("q20_rate", 0) * 100, 2),
        "Q30_raw": round(bf.get("q30_rate", 0) * 100, 2),
        "GC_raw": round(bf.get("gc_content", 0) * 100, 2),
        "Q20_clean": round(af.get("q20_rate", 0) * 100, 2),
        "Q30_clean": round(af.get("q30_rate", 0) * 100, 2),
        "GC_clean": round(af.get("gc_content", 0) * 100, 2),
        "Q20_1_raw": _r2(_rate(r1b, "q20_bases", "total_bases", "q20_rate")),
        "Q20_2_raw": _r2(_rate(r2b, "q20_bases", "total_bases", "q20_rate")),
        "Q30_1_raw": _r2(_rate(r1b, "q30_bases", "total_bases", "q30_rate")),
        "Q30_2_raw": _r2(_rate(r2b, "q30_bases", "total_bases", "q30_rate")),
        "Q20_1_clean": _r2(_rate(r1a, "q20_bases", "total_bases", "q20_rate")),
        "Q20_2_clean": _r2(_rate(r2a, "q20_bases", "total_bases", "q20_rate")),
        "Q30_1_clean": _r2(_rate(r1a, "q30_bases", "total_bases", "q30_rate")),
        "Q30_2_clean": _r2(_rate(r2a, "q30_bases", "total_bases", "q30_rate")),
    }
    # v8.5: Read_length（PE150 -> "150:150"; 平均长度, 1 位小数去尾零）
    def _rlen(rb):
        try:
            v = rb["total_bases"] / max(rb["total_reads"], 1)
            return f"{v:.1f}".rstrip("0").rstrip(".")
        except Exception:
            return ""
    rl1, rl2 = _rlen(r1b), _rlen(r2b)
    m["Read_length"] = f"{rl1}:{rl2}" if rl1 and rl2 else ""
    # v8.5: AT/GC Separation 重定义（MegaBOLT 口径, 纯 read 统计, 不涉及比对）:
    #   AT_1 = read1 的 A 总比例 - T 总比例; GC_1 = read1 的 G 总比例 - C 总比例;
    #   AT_2/GC_2 同理取 read2。数据源: fastp content_curves（沿 read 位置的碱基占比）
    def _sep(rb, b1, b2):
        try:
            cc = rb["content_curves"]
            return round((sum(cc[b1]) / len(cc[b1]) - sum(cc[b2]) / len(cc[b2])) * 100, 4)
        except Exception:
            return ""
    m["AT_1_Separation"] = _sep(r1b, "A", "T")
    m["GC_1_Separation"] = _sep(r1b, "G", "C")
    m["AT_2_Separation"] = _sep(r2b, "A", "T")
    m["GC_2_Separation"] = _sep(r2b, "G", "C")
    return m


def _r2(x):
    return round(x, 2) if x is not None else ""


def parse_map_readcount(path):
    df = pd.read_csv(path, sep="\t")
    return float(df.iloc[0]["proportion"]) * 100


def parse_cov_summary(path):
    df = pd.read_csv(path, sep="\t")
    r = df.iloc[0]
    return {c: (float(r[c]) * 100 if c != "mean_depth" else round(float(r[c]), 2))
            for c in df.columns if c != "sample"}


def parse_hs_metrics(path):
    d = read_picard_metrics(path)
    m = {}
    try:
        m["Fold80"] = round(float(d.get("FOLD_80_BASE_PENALTY", "")), 4)
    except Exception:
        m["Fold80"] = ""
    # v8.5: Capture_Rate_on_Bases 改用 ON_BAIT 口径（探针区捕获率,
    # 与 MegaBOLT 同名指标可比）; 原 ON_TARGET 口径改为 Target_in_Bait（靶中靶）
    try:
        m["Capture_Rate_on_Bases"] = round(
            float(d["ON_BAIT_BASES"]) / float(d["PF_UQ_BASES_ALIGNED"]) * 100, 2)
    except Exception:
        m["Capture_Rate_on_Bases"] = ""
    try:
        m["Target_in_Bait"] = round(
            float(d["ON_TARGET_BASES"]) / float(d["ON_BAIT_BASES"]) * 100, 2)
    except Exception:
        m["Target_in_Bait"] = ""
    return m


def parse_gcbias_csv(path):
    """返回 (metrics dict, curve dataframe)
    metrics 为脚本口径 AT/GC_Dropout（v7 起替代 Picard 口径）;
    v8.5 起 AT_1/AT_2/GC_1/GC_2_Separation 改由 fastp content_curves 计算
    （MegaBOLT 碱基分离度口径）, 不再从此 CSV 读取"""
    metrics, rows, in_table = {}, [], False
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                in_table = "header_next"
                continue
            if in_table == "header_next":
                in_table = True
                continue
            if in_table is True:
                parts = line.split(",")
                rows.append((int(parts[0]), float(parts[4])))
            else:
                if "," in line:
                    k, v = line.split(",", 1)
                    metrics[k] = v
    curve = pd.DataFrame(rows, columns=["GC", "NormCov"]) if rows else pd.DataFrame()

    def num(k):
        try:
            return round(float(metrics.get(k, "")), 4) if metrics.get(k) else ""
        except Exception:
            return ""

    q = {"AT_Dropout": num("AT_Dropout_BaseMode"),
         "GC_Dropout": num("GC_Dropout_BaseMode")}
    return q, curve


def parse_variant_metrics(path):
    d = read_picard_metrics(path)
    m = {}
    def num(k):
        try:
            return int(float(d.get(k, "")))
        except Exception:
            return ""
    m["Total_SNP"] = num("TOTAL_SNPS")
    m["Novel_SNP"] = num("NOVEL_SNPS")
    try:
        m["dbSNP_Rate"] = round(float(d.get("PCT_DBSNP", 0)) * 100, 2)
    except Exception:
        m["dbSNP_Rate"] = ""
    try:
        m["Novel_SNP_Rate"] = round(m["Novel_SNP"] / m["Total_SNP"] * 100, 2)
    except Exception:
        m["Novel_SNP_Rate"] = ""
    m["Total_InDel"] = num("TOTAL_INDELS")
    try:
        m["dbInDel_Rate"] = round(float(d.get("PCT_DBSNP_INDELS", 0)) * 100, 2)
    except Exception:
        m["dbInDel_Rate"] = ""
    return m


def parse_bcfstats(path):
    m = {}
    with open(path) as f:
        for line in f:
            if line.startswith("TSTV"):
                m["TiTv"] = line.rstrip("\n").split("\t")[4]
    return m


def parse_happy(path):
    import csv as csvmod
    m = {}
    if not os.path.exists(path):
        return m
    with open(path) as f:
        for row in csvmod.DictReader(f):
            if row.get("Filter") != "ALL" or row.get("Type") not in ("SNP", "INDEL"):
                continue
            p = "SNP" if row["Type"] == "SNP" else "InDel"
            try:
                m[f"{p}_Precision"] = round(float(row["METRIC.Precision"]) * 100, 2)
                m[f"{p}_Sensitivity"] = round(float(row["METRIC.Recall"]) * 100, 2)
                m[f"{p}_F-measure"] = round(float(row["METRIC.F1_Score"]) * 100, 2)
            except Exception:
                pass
    return m


def parse_varscan_vcf(path):
    """解析 varscan mpileup2cns 输出的 VCF，统计 somatic 变异数（总/SNP/InDel）。
    返回 {"total": int, "snp": int, "indel": int}；REF 与 ALT 等长算 SNP，否则 InDel。"""
    total = snp = indel = 0
    if not os.path.exists(path):
        return {"total": total, "snp": snp, "indel": indel}
    try:
        with open(path) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    continue
                ref, alt = fields[3], fields[4]
                total += 1
                if "," not in alt and len(ref) == len(alt):
                    snp += 1
                else:
                    indel += 1
    except Exception as e:
        print(f"[warn] varscan VCF 解析失败 {path}: {e}")
    return {"total": total, "snp": snp, "indel": indel}


def parse_insert_file(path):
    """Picard CollectInsertSizeMetrics 输出（metrics + histogram 合并文件）"""
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f if not l.startswith("#") and l.strip()]
    metrics = {}
    hrows = []
    try:
        # Picard 表头行以 MEDIAN_INSERT_SIZE 开头，MEAN_INSERT_SIZE 只是其中一列，
        # 不能用 startswith("MEAN_INSERT_SIZE") 匹配（恒失败 -> Insert_size 恒为 0）
        midx = next(i for i, l in enumerate(lines)
                    if "MEAN_INSERT_SIZE" in l.split("\t"))
        metrics = dict(zip(lines[midx].split("\t"), lines[midx + 1].split("\t")))
    except StopIteration:
        pass
    try:
        hidx = next(i for i, l in enumerate(lines) if l.startswith("insert_size"))
        hh = lines[hidx].split("\t")
        cnt_col = next((j for j, c in enumerate(hh) if c.endswith(".fr_count")), 1)
        for line in lines[hidx + 1:]:
            v = line.split("\t")
            try:
                hrows.append((int(v[0]), int(v[cnt_col])))
            except Exception:
                pass
    except StopIteration:
        pass
    return metrics, hrows


# ----------------------------------------------------------------------
# HTML 报告构建
# ----------------------------------------------------------------------
def fig_to_b64(fig):
    buf = io.BytesIO()
    # dpi 200 + tight: 物理高清且任何元素（legend/长标签）不被裁剪;
    # 显示端由 CSS 统一高度（v8.3）, 宽度按各图宽高比自然伸缩
    fig.savefig(buf, format="png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def df_to_html_table(df, max_rows=None):
    if max_rows:
        df = df.head(max_rows)
    # v8.11: 整数加千分位（如 10194179100 -> 10,194,179,100）；
    # float 保留 2 位、缺失留空、其余转字符串（formatter 全覆盖，不依赖 float_format）
    def _fmt(x):
        if pd.isna(x):
            return ""
        if isinstance(x, numbers.Integral) and not isinstance(x, bool):
            return f"{x:,}"
        if isinstance(x, float):
            return f"{x:.2f}"
        return str(x)
    return df.to_html(index=False, border=0, classes="tbl",
                      formatters=[_fmt] * len(df.columns))


def _text_wh(s, fontsize):
    """返回文本 s 在指定 fontsize 下的 (宽, 高)，单位英寸。"""
    _t = plt.figure()
    _r = _t.canvas.get_renderer()
    _bb = _t.text(0, 0, s, fontsize=fontsize).get_window_extent(renderer=_r)
    _dpi = _t.dpi
    plt.close(_t)
    return _bb.width / _dpi, _bb.height / _dpi


def gene_cov_heatmap(pivot, title, cbar_label="有效覆盖率 (%)"):
    """重点基因覆盖度 heatmap。
    pivot: DataFrame，index=基因（竖向）、columns=样本（横向）、值为有效覆盖率(%)。
    颜色 RdYlGn（红=低覆盖，黄=中，绿=高覆盖），范围固定 0~100。
    v8.16: 标题/坐标轴字号与模块5(柱形图)在浏览器里的「显示」字号一致。模块5 用
    全局字号 标题26pt/刻度19pt，但其图被 CSS 压到 190px 高显示（自然高度约1130px，
    缩放比 ≈0.168），实际观感 标题≈12px、刻度≈9px。heatmap 走自然尺寸显示（不缩放），
    故把字号按同一缩放比缩小，保证两者观感一致。单元格边长仍 = tick 文字高度 × 1.2
    （略高于基因名、贴合），边距按实际文字宽度动态计算，避免留白过大或裁剪。"""
    n_gene, n_samp = pivot.shape
    # 模块5 显示缩放比：CSS height:190px / 自然渲染高度约1130px
    _scale = 190.0 / 1130.0
    title_fs = 26.0 * _scale          # ≈4.4pt → 浏览器 ≈12px
    tick_fs = 19.0 * _scale           # ≈3.2pt → 浏览器 ≈9px
    cbar_fs = 23.0 * _scale           # colorbar 标签 ≈3.9pt → 浏览器 ≈11px

    # 单元格边长 = tick 文字高度 × 1.2（略高于基因名、贴合）
    _, _th = _text_wh("Ag", tick_fs)
    cell_h = _th * 1.2
    cell_w = cell_h * 2               # 每个样本列宽 = 行高 × 2（横向更宽，便于观察颜色）
    ax_w = n_samp * cell_w
    ax_h = n_gene * cell_h

    # 边距（英寸）：按实际文字尺寸动态计算
    _gmax = max((_text_wh(str(g), tick_fs)[0] for g in pivot.index), default=0.0)
    left_m = _gmax + 0.15            # y 轴基因名（水平）
    _xw = max((_text_wh(str(s), tick_fs)[0] for s in pivot.columns), default=0.0)
    _xh = max((_text_wh(str(s), tick_fs)[1] for s in pivot.columns), default=0.0)
    bottom_m = 0.72 * (_xw + _xh) + 0.3   # x 轴样本名 45° 旋转的纵向投影 + 余量
    top_m = _text_wh(title, title_fs)[1] + 0.25
    cbar_w = 0.10
    cbar_gap = 0.12
    right_m = 0.15

    fig_w = left_m + ax_w + cbar_gap + cbar_w + right_m
    fig_h = top_m + ax_h + bottom_m
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([left_m / fig_w, bottom_m / fig_h, ax_w / fig_w, ax_h / fig_h])
    im = ax.imshow(pivot.fillna(0.0).values, aspect="auto", cmap="RdYlGn", vmin=0, vmax=100)
    ax.set_xticks(range(n_samp))
    ax.set_xticklabels(pivot.columns, rotation=45, ha="right")
    ax.set_yticks(range(n_gene))
    ax.set_yticklabels(pivot.index)
    ax.tick_params(axis="both", labelsize=tick_fs)
    # 方块分隔线：浅白色实线 + 半透明（所有方块都有分界，不要太突出）
    ax.set_xticks([i - 0.5 for i in range(n_samp + 1)], minor=True)
    ax.set_yticks([i - 0.5 for i in range(n_gene + 1)], minor=True)
    ax.grid(which="minor", color="white", alpha=0.55, linewidth=0.9)
    ax.tick_params(which="minor", length=0)
    # colorbar：固定高度短条带、垂直居中，不撑满画布
    cbar_h = min(ax_h, 1.0)
    cbar_y = bottom_m + (ax_h - cbar_h) / 2
    cbar_ax = fig.add_axes([(left_m + ax_w + cbar_gap) / fig_w, cbar_y / fig_h,
                            cbar_w / fig_w, cbar_h / fig_h])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label(cbar_label, fontsize=cbar_fs)
    cbar.ax.tick_params(labelsize=tick_fs)
    ax.set_title(title, fontsize=title_fs)
    return fig_to_b64(fig)


METRIC_DOCS = {
    "m1": [
        ("Read_raw / Read_raw_downsample", "下采样前原始 reads 数 / 下采样后 reads 数（即进入 fastp 的数据量；未启用下采样时两者相等）", "DownsampleFq task 精确计数（gzip 解压计行）", "seqtk sample（双端同种子）"),
        ("Base_raw / Base_raw_downsample", "下采样前原始总碱基 / 下采样后总碱基。**下采样深度定义：目标碱基数 = proCov_bed 合并区间总大小（重叠区域只算一次）× downsample_depth**；各文库按自身原始总碱基等比例抽样，使所有文库用于后续分析的碱基量一致（横向比较公平）；原始碱基不足目标值的文库保留全部数据", "DownsampleFq task 精确统计（解压 awk 累计序列长度）", "seqtk sample（双端同种子）"),
        ("Est_depth_used", "本次实际用于分析的碱基量的等效深度 = Base_raw_downsample / proCov 合并区间总大小（碱基深度口径，与目标深度定义一致；low_data 文库该值即全量数据的等效深度）", "downsample_plan.py", "downsample_plan.py"),
        ("Downsample_flag", "下采样判定：downsampled=按比例抽样至统一碱基量；low_data=原始总碱基不足目标碱基量, 保留全部数据", "downsample_plan.py", "downsample_plan.py"),
        ("Read_clean / Rate_clean", "下采样后数据经 fastp 过滤的 reads 数及保留率 = Read_clean / Read_raw_downsample。**v8.6 起 clean 步骤不再去重**（fastp 去掉 --dedup，仅做接头/质量/长度过滤；去重统一由下游 Picard MarkDuplicates 完成并单独报 Duplication_Rate），故该比率与 MegaBOLT 的 Rate_clean 同口径（v8.5 及之前含 fastq 层去重，数值比 MegaBOLT 低 2~4 个百分点）", "fastp summary.after_filtering.total_reads", "fastp"),
        ("Read_length", "read1 / read2 平均读长（如 PE150 显示 150:150）", "fastp read1/2 total_bases / total_reads", "fastp"),
        ("Q20/Q30 (raw, clean)", "碱基质量 ≥Q20/Q30 比例（overall 及 R1/R2 分列；raw 行为下采样后数据的统计, 随机抽样不影响其无偏性）", "fastp q20/q30_rate（按 read1/read2 分文件统计）", "fastp"),
        ("GC (raw, clean)", "GC 含量", "fastp gc_content ×100%", "fastp"),
    ],
    "m2": [
        ("Mapping_Rate", "比对率 = 比对上基因组的 reads / 总 reads", "Picard PCT_PF_READS_ALIGNED ×100%", "Picard CollectAlignmentSummaryMetrics"),
        ("PE_Mapping_Rate", "成对比对率", "Picard PCT_READS_ALIGNED_IN_PAIRS ×100%", "Picard CollectAlignmentSummaryMetrics"),
        ("Unique_Mapped_Rate", "唯一比对率 = MAPQ>0 的比对 reads / 总比对 reads（与重复率无关的独立指标）", "samtools view -c -F 4 -q 1 / samtools view -c -F 4 ×100%", "samtools"),
        ("Duplication_Rate", "PCR/光学重复率", "MarkDuplicates PERCENT_DUPLICATION ×100%", "Picard MarkDuplicates"),
        ("Mismatch_Rate", "错配率", "Picard PF_MISMATCH_RATE ×100%", "Picard CollectAlignmentSummaryMetrics"),
        ("Chimerical_Rate", "嵌合 reads 比例", "Picard PCT_CHIMERAS ×100%", "Picard CollectAlignmentSummaryMetrics"),
        ("Insert_size", "平均插入片段长度", "Picard MEAN_INSERT_SIZE", "Picard CollectInsertSizeMetrics"),
        ("capture rate by PE reads", "PE 口径上靶率：pair 物理跨度命中 proCov 探针区则该对两条 reads 均计上靶", "map_readcount.pl -method PhysicalCover 的 proportion", "map_readcount.pl（自有脚本，第三方无等效）"),
        ("capture rate by SE reads", "SE 口径上靶率：逐 read 判定 start/end/mid 是否命中 proCov", "map_readcount.pl -method SingleRead 的 proportion", "map_readcount.pl"),
        ("Capture_Rate_on_Bases", "碱基口径捕获率 = ON_BAIT_BASES / PF_UQ_BASES_ALIGNED（v8.5 起改用 ON_BAIT 口径，与 MegaBOLT 同名指标可比；v8.4 及之前为 ON_TARGET 口径）", "Picard CollectHsMetrics", "Picard CollectHsMetrics"),
        ("Target_in_Bait", "靶中靶 = ON_TARGET_BASES / ON_BAIT_BASES。注意这不是纯粹的区间差：Picard 对 bait 与 target 用两套不同口径计数——分子(ON_TARGET)只算去重/MAPQ/Q20 过滤之后的高质量碱基，分母(ON_BAIT)算过滤之前所有命中探针的碱基（重复reads、低MAPQ、低质量碱基、PE 重叠区双算都进分母），因此即使 proCov_bed 与 tarCov_bed 填同一个文件也不可能到 100%；再叠加 tarCov 被限定为 chr1-22 与片段长度决定的 PE 重叠比例，同一 bed 的实测值通常在 70~85%", "Picard CollectHsMetrics", "Picard CollectHsMetrics"),
    ],
    "m3": [
        ("Average_depth(rmdup)", "去重后（rmdup = remove duplicates）靶区平均深度", "mosdepth per-base（dedup.bam）按 tarCov 区间聚合：Σdepth/靶区碱基数", "mosdepth"),
        ("Coverage(>=NX)", "深度 ≥N X 的靶区碱基比例", "mosdepth per-base 逐碱基统计", "mosdepth"),
        ("Uniformity(>0.2t)", "深度 ≥0.2×平均深度 的靶区碱基比例（均一性）", "mosdepth per-base 逐碱基统计", "mosdepth"),
        ("Fold80", "Fold-80 base penalty：使 80% 靶区碱基达到平均深度所需的过覆盖倍数，越接近 1 均一性越好。仅常染色体、不去除异常值", "Picard CollectHsMetrics FOLD_80_BASE_PENALTY（TARGET=tarCov 常染色体子集）", "Picard CollectHsMetrics"),
    ],
    "m4": [
        ("AT_1/AT_2_Separation", "**read1 / read2 的碱基分离度（A−T）**：read 上各位置 A 平均比例 − T 平均比例（纯 read 统计，不涉及比对与覆盖度；理想状态 A≈T 值近 0，偏离说明测序/文库碱基失衡）。v8.5 起为 MegaBOLT 口径，v8.4 的 GC 窗口 dropout 口径作废", "fastp content_curves（read1/read2 before_filtering）", "fastp（SOAPnuke 同类统计）"),
        ("GC_1/GC_2_Separation", "**read1 / read2 的碱基分离度（G−C）**：read 上各位置 G 平均比例 − C 平均比例（理想状态 G≈C 值近 0）", "同上", "fastp"),
        ("AT_Dropout / GC_Dropout", "GC≤50 / >50 二分区间的覆盖 dropout 累计（tarCov 窗口 + 碱基覆盖口径；v7 起弃用 Picard 全基因组窗口 + read starts 口径）", "wes_gc_bias_base_v2.py AT_Dropout_BaseMode / GC_Dropout_BaseMode", "wes_gc_bias_base_v2.py"),
        ("Normalized Coverage 曲线", "各 GC 档窗口的归一化覆盖度（1 为全局均值）", "wes_gc_bias_base_v2.py 输出 CSV", "wes_gc_bias_base_v2.py"),
        ("Read 碱基组成曲线", "read1 / read2 上各位置的 A/T/G/C 含量（多文库时为均值曲线；SOAPnuke 同款图）", "fastp content_curves", "fastp"),
    ],
    "m5": [
        ("Total_SNP / Total_InDel", "PASS 变异总数", "Picard CollectVariantCallingMetrics", "GATK + Picard"),
        ("dbSNP_Rate / dbInDel_Rate", "已知变异（dbSNP 收录）比例", "Picard PCT_DBSNP / PCT_DBSNP_INDELS", "Picard CollectVariantCallingMetrics"),
        ("Novel_SNP(_Rate)", "新发现 SNP 数及占比", "Picard NOVEL_SNPS；占比=Novel/Total", "Picard"),
        ("TiTv", "转换/颠换比", "bcftools stats TSTV 行", "bcftools"),
        ("硬过滤参数", "GATK VariantFiltration 判定 PASS 变异的阈值（在多文库上梯度扫描实测选定；SNP 与 InDel 过滤作用在不相交的变异集上，互不干扰，可独立选优后组合）", "SNP：QD<5.0 ‖ QUAL<100.0 ‖ MQ<50.0 ‖ FS>40.0 ‖ SOR>2.5 ‖ MQRankSum<-12.5 ‖ ReadPosRankSum<-8.0 ； InDel：QD<6.0 ‖ QUAL<300.0 ‖ FS>25.0 ‖ SOR>3.0 ‖ MQ<50.0 ‖ ReadPosRankSum<-10.0", "GATK VariantFiltration"),
        ("SNP/InDel_Precision", "精确度 = TP/(TP+FP)", "hap.py METRIC.Precision（vcfeval 引擎, vs 真值集）", "hap.py"),
        ("SNP/InDel_Sensitivity", "灵敏度/召回 = TP/(TP+FN)", "hap.py METRIC.Recall", "hap.py"),
        ("SNP/InDel_F-measure", "F1 = 2PR/(P+R)", "hap.py METRIC.F1_Score", "hap.py"),
    ],
    "m7": [
        ("Somatic_Total", "varscan mpileup2cns 检出的 somatic 变异位点总数（tarCov 区间内）", "varscan VCF 非注释行计数", "VarScan2 mpileup2cns"),
        ("Somatic_SNP", "SNP 型变异数（REF 与 ALT 等长）", "按 REF/ALT 长度判断", "VarScan2"),
        ("Somatic_InDel", "InDel 型变异数（REF 与 ALT 不等长）", "按 REF/ALT 长度判断", "VarScan2"),
    ],
}

MODULE_TITLES = {
    "m1": "模块 1 · 数据质控与下采样（fastp / seqtk）",
    "m2": "模块 2 · 比对与捕获（Picard / samtools / map_readcount）",
    "m3": "模块 3 · 覆盖度与均一性（mosdepth / Picard HsMetrics）",
    "m4": "模块 4 · GC bias（wes_gc_bias_base_v2）",
    "m5": "模块 5 · 变异检测与评估（GATK / hap.py）",
    "m6": "模块 6 · 重点基因展示（Gene Coverage）",
    "m7": "模块 7 · Somatic Mutation 检测（VarScan2）",
}

MODULE_TITLES_EN = {
    "m1": "1 · Data QC & Downsampling (fastp / seqtk)",
    "m2": "2 · Alignment & Capture (Picard / samtools / map_readcount)",
    "m3": "3 · Coverage & Uniformity (mosdepth / Picard HsMetrics)",
    "m4": "4 · GC Bias (wes_gc_bias_base_v2)",
    "m5": "5 · Variant Calling & Evaluation (GATK / hap.py)",
    "m6": "6 · Key Gene Coverage (Gene Coverage)",
    "m7": "7 · Somatic Mutation Detection (VarScan2)",
}

MODULE_COLS = {
    "m1": ["sample", "Read_raw", "Base_raw", "Read_length", "Read_raw_downsample", "Base_raw_downsample",
           "Read_clean", "Rate_clean",
           "Est_depth_used", "Downsample_flag", "Q20_raw", "Q20_1_raw", "Q20_2_raw",
           "Q30_raw", "Q30_1_raw", "Q30_2_raw", "GC_raw", "Q20_clean", "Q20_1_clean", "Q20_2_clean",
           "Q30_clean", "Q30_1_clean", "Q30_2_clean", "GC_clean"],
    "m2": ["sample", "Mapping_Rate", "PE_Mapping_Rate", "Unique_Mapped_Rate", "Duplication_Rate",
           "Mismatch_Rate", "Chimerical_Rate", "Insert_size",
           "capture rate by PE reads", "capture rate by SE reads", "Capture_Rate_on_Bases",
           "Target_in_Bait"],
    "m3": ["sample", "Average_depth(rmdup)", "Coverage(>=1X)", "Coverage(>=4X)", "Coverage(>=10X)",
           "Coverage(>=20X)", "Coverage(>=30X)", "Coverage(>=100X)", "Uniformity(>0.2t)", "Fold80"],
    "m4": ["sample", "AT_1_Separation", "AT_2_Separation", "GC_1_Separation", "GC_2_Separation",
           "AT_Dropout", "GC_Dropout"],
    "m5": ["sample", "Total_SNP", "dbSNP_Rate", "Novel_SNP", "Novel_SNP_Rate", "TiTv",
           "Total_InDel", "dbInDel_Rate", "SNP_Precision", "SNP_Sensitivity", "SNP_F-measure",
           "InDel_Precision", "InDel_Sensitivity", "InDel_F-measure"],
    "m7": ["sample", "Somatic_Total", "Somatic_SNP", "Somatic_InDel"],
}

ALL_COLS = (MODULE_COLS["m1"] + MODULE_COLS["m2"][1:] + MODULE_COLS["m3"][1:] +
            MODULE_COLS["m4"][1:] + MODULE_COLS["m5"][1:] + MODULE_COLS["m7"][1:])

# Summary 模块: 指标方向（higher=越大越好, lower=越小越好）
METRIC_DIRECTION = {
    "Read_raw": None, "Base_raw": None, "Read_length": None,
    "Read_raw_downsample": None, "Base_raw_downsample": None,
    "Read_clean": None, "Rate_clean": "higher",
    "Est_depth_used": None, "Downsample_flag": None,
    "Q20_raw": "higher", "Q30_raw": "higher", "GC_raw": None,
    "Q20_clean": "higher", "Q30_clean": "higher", "GC_clean": None,
    "Q20_1_raw": None, "Q20_2_raw": None, "Q30_1_raw": None, "Q30_2_raw": None,
    "Q20_1_clean": None, "Q20_2_clean": None, "Q30_1_clean": None, "Q30_2_clean": None,
    "Mapping_Rate": "higher", "PE_Mapping_Rate": "higher", "Unique_Mapped_Rate": "higher",
    "Duplication_Rate": "lower", "Mismatch_Rate": "lower", "Chimerical_Rate": "lower",
    "Insert_size": None,
    "capture rate by PE reads": "higher", "capture rate by SE reads": "higher",
    "Capture_Rate_on_Bases": "higher", "Target_in_Bait": "higher",
    "Average_depth(rmdup)": "higher", "Coverage(>=1X)": "higher", "Coverage(>=4X)": "higher",
    "Coverage(>=10X)": "higher", "Coverage(>=20X)": "higher", "Coverage(>=30X)": "higher",
    "Coverage(>=100X)": "higher", "Uniformity(>0.2t)": "higher", "Fold80": "lower",
    "AT_1_Separation": "lower", "AT_2_Separation": "lower",
    "GC_1_Separation": "lower", "GC_2_Separation": "lower",
    "AT_Dropout": "lower", "GC_Dropout": "lower",
    "Total_SNP": None, "dbSNP_Rate": "higher", "Novel_SNP": None, "Novel_SNP_Rate": None,
    "TiTv": None, "Total_InDel": None, "dbInDel_Rate": "higher",
    "SNP_Precision": "higher", "SNP_Sensitivity": "higher", "SNP_F-measure": "higher",
    "InDel_Precision": "higher", "InDel_Sensitivity": "higher", "InDel_F-measure": "higher",
    "Somatic_Total": None, "Somatic_SNP": None, "Somatic_InDel": None,
}

# ----------------------------------------------------------------------
# 比例类指标（v8.2）: 输出表格（HTML/xlsx/TSV/Summary）列名统一加（%）后缀,
# 让 99.23 这类数值明确代表百分比; 内部计算与图表 legend 仍用原列名
# ----------------------------------------------------------------------
PCT_METRICS = {
    # m1
    "Rate_clean", "GC_raw", "GC_clean",
    "Q20_raw", "Q20_1_raw", "Q20_2_raw", "Q30_raw", "Q30_1_raw", "Q30_2_raw",
    "Q20_clean", "Q20_1_clean", "Q20_2_clean", "Q30_clean", "Q30_1_clean", "Q30_2_clean",
    # m2
    "Mapping_Rate", "PE_Mapping_Rate", "Unique_Mapped_Rate", "Duplication_Rate",
    "Mismatch_Rate", "Chimerical_Rate",
    "capture rate by PE reads", "capture rate by SE reads", "Capture_Rate_on_Bases",
    "Target_in_Bait",
    # m3（Average_depth/Fold80 非比例, 不加）
    "Coverage(>=1X)", "Coverage(>=4X)", "Coverage(>=10X)", "Coverage(>=20X)",
    "Coverage(>=30X)", "Coverage(>=100X)", "Uniformity(>0.2t)",
    # m4（dropout 为 ×100 百分数口径）
    "AT_1_Separation", "AT_2_Separation", "GC_1_Separation", "GC_2_Separation",
    "AT_Dropout", "GC_Dropout",
    # m5
    "dbSNP_Rate", "Novel_SNP_Rate", "dbInDel_Rate",
    "SNP_Precision", "SNP_Sensitivity", "SNP_F-measure",
    "InDel_Precision", "InDel_Sensitivity", "InDel_F-measure",
}
PCT_RENAME = {c: f"{c}（%）" for c in PCT_METRICS}


def pct_rename(df, lang="cn"):
    """把 DataFrame 中比例类指标的列名加上（%）/(%) 后缀（仅输出展示用）"""
    suffix = "（%）" if lang == "cn" else "(%)"
    return df.rename(columns={c: f"{c}{suffix}" for c in df.columns if c in PCT_METRICS})

# MGI 官方 logo（scripts/mgi_logo.png, 随镜像 COPY 进 /opt/wesail/scripts/）
# 若图片缺失则回退为 CSS 文字徽标
def _logo_html(lang="cn"):
    logo_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mgi_logo.png")
    alt = "MGI 华大智造" if lang == "cn" else "MGI Tech"
    if os.path.isfile(logo_path):
        with open(logo_path, "rb") as f:
            b64 = base64.b64encode(f.read()).decode()
        return (f'<div class="mgi-logo"><img src="data:image/png;base64,{b64}" '
                f'alt="{alt}" style="height:50px;width:auto"/></div>')
    return ('<div class="mgi-logo"><span class="mgi-badge">MGI</span>'
            f'<span class="mgi-text">{alt}</span></div>')


def bar_chart(df, cols, title, ylabel="%", figsize=(5.2, 3.6), rotation=30):
    fig, ax = plt.subplots(figsize=figsize)
    x = range(len(df))
    n = len(cols)
    w = 0.8 / max(n, 1)
    for i, c in enumerate(cols):
        vals = pd.to_numeric(df[c], errors="coerce").fillna(0)
        ax.bar([xi + i * w for xi in x], vals, width=w, label=c)
    ax.set_xticks([xi + 0.4 - w / 2 for xi in x])
    ax.set_xticklabels(df["sample"], rotation=rotation, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    # legend 策略（v8.3）: 单系列不画（标题已说明）; 多系列时统一放图形右侧、
    # 元素纵向排列（ncols=1）, 完全不遮柱子; tight 布局自动将其包入画布
    if n > 1:
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), ncols=1,
                  framealpha=0.9, edgecolor="none", markerscale=0.7, borderpad=0.3,
                  handlelength=1.2, labelspacing=0.3)
    ax.grid(axis="y", linestyle=":", alpha=0.4)
    return fig_to_b64(fig)


def line_chart(series_map, title, xlabel, ylabel, xlog=False, figsize=(5.2, 3.6)):
    fig, ax = plt.subplots(figsize=figsize)
    for name, (xs, ys) in series_map.items():
        ax.plot(xs, ys, marker="o", markersize=4, linewidth=1.6, label=name)
    if xlog:
        ax.set_xscale("symlog")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    # legend 策略（v8.3）: 统一放图形右侧、元素纵向排列, 完全不遮曲线;
    # tight 布局自动将其包入画布
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), ncols=1,
              framealpha=0.9, edgecolor="none", markerscale=0.7, borderpad=0.3,
              handlelength=1.4, labelspacing=0.3)
    ax.grid(linestyle=":", alpha=0.4)
    return fig_to_b64(fig)


def doc_table(docs):
    df = pd.DataFrame(docs, columns=["指标", "含义", "计算方法", "工具"])
    # v8.11: 指标说明表用 doc-tbl 类——左对齐、固定列宽、超长换行（不无限拉宽）
    return df.to_html(index=False, border=0, classes="tbl doc-tbl")


def build_summary_table(metrics_df):
    """规则法自动总结（v8.11）: 按「样本」比较各指标（不再按文库分组——
    样本名中的片段可能代表同一份样本的不同文库，强行分组易混淆）。
    以全体样本均值为基准, 阈值 ±5%:
      优势样本 = 显著优于全体均值的样本（越高越好指标取 >+5%, 越低越好指标取 <-5%）
      劣势样本 = 显著劣于全体均值的样本
      仅一侧显著时另一侧填 "/"; 两侧均不显著则该指标不列出"""
    df = metrics_df.copy()
    samples = sorted(df["sample"].unique())
    if len(samples) < 2:
        return None, samples
    rows = []
    for col in ALL_COLS[1:]:
        direction = METRIC_DIRECTION.get(col)
        if direction is None:
            continue
        vals = pd.to_numeric(df[col], errors="coerce")
        if vals.isna().all():
            continue
        mean_all = vals.mean()
        if mean_all == 0:
            continue
        # 相对偏差（%）；越高越好指标直接比，越低越好指标取反后比
        dev = (vals - mean_all) / abs(mean_all) * 100 * (1 if direction == "higher" else -1)
        adv = [str(s) for s, d in zip(df["sample"], dev) if pd.notna(d) and d >= 5]
        dis = [str(s) for s, d in zip(df["sample"], dev) if pd.notna(d) and d <= -5]
        if not adv and not dis:
            continue
        rows.append({"指标": col, "方向": "越高越好" if direction == "higher" else "越低越好",
                     "全体样本均值": f"{mean_all:.2f}",
                     "优势样本": "、".join(adv) if adv else "/",
                     "劣势样本": "、".join(dis) if dis else "/"})
    if not rows:
        return None, samples
    return pd.DataFrame(rows), samples


def build_html(metrics_df, curves_gc, depth_hists, insert_hists, out_html, procov_name, tarcov_name,
               pos_curves_r1=None, pos_curves_r2=None, has_variant=True, gene_cov_df=None,
               has_somatic=False, lang="cn", minimal=False):
    charts = {}
    df = metrics_df
    # 双语辅助: t(cn, en) 按 lang 返回对应文案
    t = (lambda cn, en: en) if lang == "en" else (lambda cn, en: cn)

    # M1
    charts["m1a"] = bar_chart(df, ["Q30_raw", "Q30_clean"],
                              t("Q30 碱基比例（过滤前/后）", "Q30 base ratio (before / after filtering)"))
    charts["m1b"] = bar_chart(df, ["GC_raw", "GC_clean"],
                              t("GC 含量（过滤前/后）", "GC content (before / after filtering)"))
    # 启用下采样时: 追加 下采样前/后 碱基量对比图（v8.1 统一碱基量口径, 单位: Gb）
    ds_vals = pd.to_numeric(df["Base_raw_downsample"], errors="coerce")
    if ds_vals.notna().any():
        df_ds = df.assign(**{
            "Base_raw(Gb)": pd.to_numeric(df["Base_raw"], errors="coerce") / 1e9,
            "Base_raw_downsample(Gb)": ds_vals / 1e9})
        charts["m1c"] = bar_chart(df_ds, ["Base_raw(Gb)", "Base_raw_downsample(Gb)"],
                                  t("下采样前/后 碱基量（统一碱基量口径）",
                                    "Bases before / after downsampling (uniform bases)"),
                                  ylabel="bases (Gb)")
    # M2
    charts["m2a"] = bar_chart(df, ["Mapping_Rate", "PE_Mapping_Rate", "Unique_Mapped_Rate", "Duplication_Rate"],
                              t("比对/唯一比对/重复率", "Mapping / unique / duplication rate"))
    charts["m2b"] = bar_chart(df, ["capture rate by PE reads", "capture rate by SE reads",
                                   "Capture_Rate_on_Bases", "Target_in_Bait"],
                              t("上靶率（PE/SE reads + 碱基捕获率/靶中靶）",
                                "On-target rate (PE/SE reads + base capture / target-in-bait)"))
    if insert_hists:
        charts["m2c"] = line_chart({s: (h["insert_size"], h["count"]) for s, h in insert_hists.items()},
                                   t("插入片段长度分布", "Insert size distribution"),
                                   "insert size (bp)", "count")
    # M3
    cov_cols = ["Coverage(>=1X)", "Coverage(>=4X)", "Coverage(>=10X)", "Coverage(>=20X)",
                "Coverage(>=30X)", "Coverage(>=100X)"]
    thr_x = [1, 4, 10, 20, 30, 100]
    charts["m3a"] = line_chart(
        {r["sample"]: (thr_x, [float(r[c]) for c in cov_cols]) for _, r in df.iterrows()},
        t("靶区覆盖广度（≥N X 碱基比例）", "Target coverage breadth (fraction ≥N X)"),
        "depth threshold (X)", "breadth (%)", xlog=True)
    charts["m3b"] = bar_chart(df, ["Average_depth(rmdup)"],
                              t("靶区平均深度（去重后）", "Average target depth (rmdup)"),
                              ylabel="depth (X)")
    charts["m3c"] = bar_chart(df, ["Uniformity(>0.2t)", ],
                              t("均一性 Uniformity(>0.2t)", "Uniformity (>0.2×mean)"))
    charts["m3d"] = bar_chart(df, ["Fold80"],
                              t("Fold80（常染色体, 不去异常值, Picard）", "Fold80 (autosomes, Picard)"),
                              ylabel="fold")
    if depth_hists:
        charts["m3e"] = line_chart(
            {s: (h["depth"], h["frac"]) for s, h in depth_hists.items()},
            t("深度分布（靶区碱基占比）", "Depth distribution (fraction of target bases)"),
            "depth (X)", "fraction of target bases")
    # M4
    if curves_gc:
        charts["m4a"] = line_chart({s: (c["GC"], c["NormCov"]) for s, c in curves_gc.items()},
                                   t("GC 归一化覆盖曲线", "GC normalized coverage"),
                                   "GC content (%)", "normalized coverage")
    charts["m4b"] = bar_chart(df, ["AT_1_Separation", "AT_2_Separation",
                                   "GC_1_Separation", "GC_2_Separation"],
                              t("AT/GC Separation（read 碱基分离度 A−T / G−C）",
                                "AT/GC separation (A−T / G−C per read)"))
    charts["m4c"] = bar_chart(df, ["AT_Dropout", "GC_Dropout"],
                              t("AT/GC Dropout（覆盖二分, 脚本口径）", "AT/GC dropout"))
    # v8.5: read1/read2 per-position 碱基组成曲线（SOAPnuke 同款, 多文库取均值）
    def _pos_chart(curves_map, title):
        if not curves_map:
            return None
        bases = [("A", "#3F9E4D"), ("T", "#D84C4C"), ("G", "#E8A33D"), ("C", "#3D7BD8")]
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        for b, color in bases:
            arr = [c[b] for c in curves_map.values() if isinstance(c, dict) and b in c and c[b]]
            if not arr:
                continue
            n = min(len(a) for a in arr)
            y = [sum(a[i] for a in arr) / len(arr) * 100 for i in range(n)]
            ax.plot(range(1, n + 1), y, label=b, color=color, linewidth=1.8)
        ax.set_xlabel("position on read (bp)")
        ax.set_ylabel("base content (%)")
        ax.set_title(title)
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), ncols=1,
                  framealpha=0.9, edgecolor="none", markerscale=0.7, borderpad=0.3,
                  handlelength=1.4, labelspacing=0.3)
        ax.grid(linestyle=":", alpha=0.4)
        return fig_to_b64(fig)

    _c = _pos_chart(pos_curves_r1 or {},
                    t("read1 碱基组成（沿 read 位置, 多文库均值）",
                      "read1 base composition (along read, mean across libraries)"))
    if _c:
        charts["m4d"] = _c
    _c = _pos_chart(pos_curves_r2 or {},
                    t("read2 碱基组成（沿 read 位置, 多文库均值）",
                      "read2 base composition (along read, mean across libraries)"))
    if _c:
        charts["m4e"] = _c
    # M5（v8.7: 无变异数据时跳过）
    if has_variant:
        charts["m5a"] = bar_chart(df, ["SNP_Precision", "SNP_Sensitivity", "SNP_F-measure"],
                                  t("SNP 评估（hap.py）", "SNP evaluation (hap.py)"))
        charts["m5b"] = bar_chart(df, ["InDel_Precision", "InDel_Sensitivity", "InDel_F-measure"],
                                  t("InDel 评估（hap.py）", "InDel evaluation (hap.py)"))
        charts["m5c"] = bar_chart(df, ["dbSNP_Rate", "Novel_SNP_Rate"],
                                  t("SNP 已知/新发现比例", "SNP known / novel ratio"))

    # M6 重点基因覆盖度（v8.8: 仅在提供 gtf + gene.list 时有数据）
    has_gene_cov = gene_cov_df is not None and not gene_cov_df.empty
    gene_cov_tables = {}
    if has_gene_cov:
        def _pivot(feature, value_col):
            sub = gene_cov_df[gene_cov_df["feature"] == feature]
            if sub.empty:
                return None
            return sub.pivot(index="gene", columns="sample", values=value_col)

        cds_gt0 = _pivot("cds", "pct_gt0")
        cds_gt20 = _pivot("cds", "pct_gt20")
        if cds_gt0 is not None:
            charts["m6a"] = gene_cov_heatmap(
                cds_gt0, t("各基因 CDS 有效覆盖率（阈值 >0）", "Per-gene CDS coverage (threshold >0)"),
                cbar_label=t("有效覆盖率 (%)", "Effective coverage (%)"))
            gene_cov_tables["gt0"] = cds_gt0
        if cds_gt20 is not None:
            charts["m6b"] = gene_cov_heatmap(
                cds_gt20, t("各基因 CDS 有效覆盖率（阈值 >20）", "Per-gene CDS coverage (threshold >20)"),
                cbar_label=t("有效覆盖率 (%)", "Effective coverage (%)"))
            gene_cov_tables["gt20"] = cds_gt20

    gen_time = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    n_samples = len(df)

    css = """
    *{box-sizing:border-box}
    body{font-family:'Segoe UI','Microsoft YaHei',sans-serif;margin:0;background:#f6f7f9;color:#222}
    header{position:fixed;top:0;left:0;right:0;z-index:100;height:86px;
           background:#185FA5;color:#fff;padding:14px 32px;display:flex;align-items:center;
           justify-content:space-between;box-shadow:0 2px 6px rgba(0,0,0,.2)}
    header h1{margin:0;font-size:22px}
    header p{margin:6px 0 0;font-size:13px;opacity:.9}
    .mgi-logo{display:flex;align-items:center;gap:10px;flex-shrink:0;background:#fff;
              padding:6px 14px;border-radius:8px}
    .mgi-badge{background:#fff;color:#185FA5;font-weight:700;font-size:18px;
               padding:5px 13px;border-radius:8px;letter-spacing:1px}
    .mgi-text{font-size:16px;font-weight:600;letter-spacing:2px}
    nav{position:fixed;left:0;top:86px;bottom:0;width:210px;background:#0C447C;
        padding:18px 0 20px;overflow-y:auto;z-index:90}
    nav a{display:block;background:#E6F1FB;color:#0C447C;text-decoration:none;
          padding:9px 16px;font-size:14px;border-radius:5px;margin:5px 12px}
    nav a:hover{background:#fff;color:#0C447C}
    main{margin:102px 0 0 230px;max-width:1680px;padding:16px 28px}
    section{background:#fff;border-radius:10px;padding:20px 24px;margin:16px 0;
            box-shadow:0 1px 3px rgba(0,0,0,.08);scroll-margin-top:100px}
    h2{font-size:17px;color:#185FA5;border-left:4px solid #185FA5;padding-left:10px}
    h3{font-size:14px;color:#444;margin:18px 0 6px}
    .tblwrap{overflow-x:auto}
    .tbl{border-collapse:collapse;width:100%;font-size:13px}
    .tbl th{background:#E6F1FB;color:#0C447C;padding:6px 8px;border:1px solid #d5e3f0;
            text-align:center;white-space:nowrap}
    .tbl td{padding:5px 8px;border:1px solid #e6e6e6;text-align:center;white-space:nowrap}
    .tbl tr:nth-child(even){background:#fafbfc}
    .tbl.doc-tbl{table-layout:fixed;width:100%}
    .tbl.doc-tbl th,.tbl.doc-tbl td{text-align:left;white-space:normal;
        word-wrap:break-word;overflow-wrap:break-word;vertical-align:top}
    .tbl.doc-tbl th:nth-child(1){width:16%}
    .tbl.doc-tbl th:nth-child(2){width:42%}
    .tbl.doc-tbl th:nth-child(3){width:22%}
    .tbl.doc-tbl th:nth-child(4){width:20%}
    .tbl.gene-tbl{table-layout:fixed;width:auto}
    .tbl.gene-tbl th,.tbl.gene-tbl td{white-space:normal;word-wrap:break-word;
        overflow-wrap:break-word;vertical-align:middle}
    .chart-row{display:flex;flex-wrap:wrap;gap:18px 24px;margin-top:6px;align-items:flex-end}
    .chart-row img{height:190px;width:auto;max-width:100%;
                   border:1px solid #eee;border-radius:6px;margin:4px 0}
    .gene-grid{display:flex;flex-wrap:wrap;gap:20px 28px;align-items:flex-start}
    .gene-fig{flex:0 1 auto;min-width:0;max-width:100%;margin:0}
    .gene-fig img{height:auto;width:auto;max-width:100%;
                  border:1px solid #eee;border-radius:6px}
    .gene-tbl-row{display:flex;flex-wrap:wrap;gap:20px 28px;align-items:flex-start}
    .gene-tbl-cell{flex:0 1 auto;min-width:0;max-width:100%}
    .gene-tbl-cell h3{margin-top:0}
    .note{font-size:13px;color:#777;margin-top:8px}
    .contact p{font-size:14px;margin:6px 0}
    @media (max-width:1100px){nav{display:none}main{margin:102px 0 0 0}}
    """

    # v8.2: 导航栏标签去掉括号及括号内的工具说明（h2 标题保留全名）
    def _nav_label(x):
        return re.sub(r"（[^）]*）", "", x).strip()

    _titles = MODULE_TITLES_EN if lang == "en" else MODULE_TITLES

    _mod_keys = ["m1", "m2", "m3", "m4"]
    if has_variant:
        _mod_keys.append("m5")
    if has_gene_cov:
        _mod_keys.append("m6")
    if has_somatic:
        _mod_keys.append("m7")
    nav_items = ([] if minimal else [("summary", t("总结 Summary", "Summary"))]) + \
                [(k, _titles[k]) for k in _mod_keys] + \
                ([] if minimal else [("contact", t("联系人", "Contact"))])
    nav_html = "<nav>" + "".join(
        f'<a href="#{aid}">{_nav_label(label)}</a>' for aid, label in nav_items) + "</nav>"

    report_title = t("全外显子测序分析报告", "Whole Exome Sequencing Analysis Report")
    gen_line = t(
        f"报告生成时间：{gen_time}；生信工具：WeSail；分析文库数: {n_samples}",
        f"Generated: {gen_time}; Bioinformatics tool: WeSail; Libraries: {n_samples}",
    )
    parts = [f"<html><head><meta charset='utf-8'><title>{report_title}</title>",
             f"<style>{css}</style></head><body>",
             f"<header><div><h1>{report_title}</h1>",
             f"<p>{gen_line}</p></div>",
             _logo_html(lang), "</header>", nav_html, "<main>"]

    # ---- Summary 模块（精简模式下去掉）----
    if not minimal:
        summary_df, _ = build_summary_table(df)
        parts.append('<section id="summary"><h2>总结 · Summary（不同样本优劣对比）</h2>')
        if summary_df is not None:
            parts.append("<p class='note'>以全体样本均值为基准，对每个指标标注显著偏离的样本："
                         "显著更优（≥+5%）列入优势样本、显著更劣（≥+5%）列入劣势样本，"
                         "仅一侧显著时另一侧填 /；按此规则自动生成，仅供参考。</p>")
            # v8.2: 比例类指标名加（%）后缀
            summary_df = summary_df.assign(
                指标=summary_df["指标"].map(lambda c: PCT_RENAME.get(c, c)))
            parts.append('<div class="tblwrap">' + df_to_html_table(summary_df) + "</div>")
        else:
            parts.append("<p class='note'>样本间各指标差异均 <5%，未发现显著优劣差异。</p>")
        parts.append("</section>")

    def module(key, chart_keys, table_df):
        parts.append(f'<section id="{key}"><h2>{_titles[key]}</h2>')
        if not minimal:
            parts.append("<h3>" + t("指标说明", "Metric documentation") + "</h3>"
                         "<div class='tblwrap'>" + doc_table(METRIC_DOCS[key]) + "</div>")
        parts.append("<h3>" + t("结果", "Results") + "</h3><div class='tblwrap'>"
                     + df_to_html_table(pct_rename(table_df, lang)) + "</div>")
        imgs = [f"<img src='data:image/png;base64,{charts[ck]}'/>" for ck in chart_keys if ck in charts]
        if imgs:
            parts.append('<div class="chart-row">' + "".join(imgs) + "</div>")
        parts.append("</section>")

    module("m1", ["m1a", "m1b", "m1c"], df[MODULE_COLS["m1"]])
    module("m2", ["m2a", "m2b", "m2c"], df[MODULE_COLS["m2"]])
    module("m3", ["m3a", "m3b", "m3c", "m3d", "m3e"], df[MODULE_COLS["m3"]])
    module("m4", ["m4a", "m4b", "m4c", "m4d", "m4e"], df[MODULE_COLS["m4"]])
    if has_variant:
        module("m5", ["m5a", "m5b", "m5c"], df[MODULE_COLS["m5"]])

    # ---- 模块 6 · 重点基因展示（v8.8, 提供 gtf + gene.list 时才输出）----
    if has_gene_cov:
        parts.append(f'<section id="m6"><h2>{_titles["m6"]}</h2>')
        parts.append(
            t("<p class='note'>基于变异检测前的去重 BAM（dedup.bam），对 gene.list 中基因的 "
              "CDS 区域统计有效覆盖率。有效覆盖率 = 覆盖深度超过阈值的碱基数 / CDS 区域总碱基数 "
              "× 100%。下方两张 heatmap 分别采用「深度 &gt;0」与「深度 &gt;20」两种阈值"
              "（基因竖向、样本横向，颜色越绿覆盖越高、越红覆盖越低）。其余分区"
              "（gene_body / intron / 5'UTR / 3'UTR / non-coding）的覆盖度见 Excel 对应 sheet。</p>",
              "<p class='note'>Effective CDS coverage for genes in gene.list is computed from the "
              "deduplicated BAM (dedup.bam). Effective coverage = bases with depth above the "
              "threshold / total CDS bases × 100%. The two heatmaps below use the 'depth &gt;0' and "
              "'depth &gt;20' thresholds (genes in rows, samples in columns; greener = higher "
              "coverage, redder = lower). Coverage of other partitions (gene_body / intron / "
              "5'UTR / 3'UTR / non-coding) is in the corresponding Excel sheets.</p>"))
        _m6_titles = [("m6a", t("CDS 有效覆盖率 heatmap（阈值 >0）", "CDS effective coverage heatmap (threshold >0)")),
                      ("m6b", t("CDS 有效覆盖率 heatmap（阈值 >20）", "CDS effective coverage heatmap (threshold >20)"))]
        _m6_figs = []
        # v8.14: heatmap 单元格尺寸恒定，PNG 按自然尺寸显示（不设 height/width），
        # 总高随基因数、总宽随样本数线性增长
        for ck, h3t in _m6_titles:
            if ck in charts:
                _m6_figs.append(
                    f'<figure class="gene-fig">'
                    f'<img src="data:image/png;base64,{charts[ck]}" alt="{h3t}"/></figure>')
        if _m6_figs:
            parts.append('<div class="gene-grid">' + "".join(_m6_figs) + "</div>")

        def _gene_cov_html(pivot_df):
            # 行=基因、列=样本、1 位小数、缺失留空（与 Excel sheet 同口径；
            # v8.11: 删除 pivot 遗留的空 "sample" 表头列，小数位 4 -> 1）
            tdf = pivot_df.reset_index().rename(columns={"gene": t("基因", "Gene")})
            tdf.columns.name = None
            for c in tdf.columns[1:]:
                tdf[c] = tdf[c].map(lambda v: "" if pd.isna(v) else f"{v:.1f}")
            # v8.14: 每列定宽（gene 列 90px、样本列 120px），总宽 = 各列之和、
            # 随样本数线性增长（不随容器 100% 拉伸）；显式 table width 兜底，
            # 防止 width:auto 被撑满；超长 gene id 在定宽列内换行，不撑宽第一列
            n_cols = len(tdf.columns)
            gene_col_w = 90
            samp_col_w = 120
            total_w = gene_col_w + samp_col_w * (n_cols - 1)
            colgroup = ("<colgroup>" + f'<col style="width:{gene_col_w}px"/>' +
                        f'<col style="width:{samp_col_w}px"/>' * (n_cols - 1) + "</colgroup>")
            body = tdf.to_html(index=False, border=0, classes="tbl gene-tbl")
            body = body.replace("<thead>", colgroup + "<thead>", 1)
            return body.replace("<table", f'<table style="width:{total_w}px"', 1)

        # v8.15: 两个覆盖度表放进 flex 容器——样本少时左右排布，样本多/空间不足时
        # 由 flex-wrap 自动换行上下排布（不强制左右）
        _tbl_cells = []
        for _key, _h3 in (("gt0", t("CDS 有效覆盖率（%，阈值 >0）", "CDS effective coverage (%, threshold >0)")),
                          ("gt20", t("CDS 有效覆盖率（%，阈值 >20）", "CDS effective coverage (%, threshold >20)"))):
            if _key in gene_cov_tables:
                _tbl_cells.append(
                    f'<div class="gene-tbl-cell"><h3>{_h3}</h3>'
                    f'<div class="tblwrap">' + _gene_cov_html(gene_cov_tables[_key]) + "</div></div>")
        if _tbl_cells:
            parts.append('<div class="gene-tbl-row">' + "".join(_tbl_cells) + "</div>")
        parts.append("</section>")

    # ---- 模块 7 · Somatic Mutation 检测（v8.10, 开启 somatic_mutation 时输出）----
    if has_somatic:
        module("m7", [], df[MODULE_COLS["m7"]])

    # ---- 全局脚注（仅质控模式保留；精简模式去除）----
    if not minimal:
        parts.append("<section><p class='note'>注 1：Unique_Mapped_Rate 为唯一比对率（MAPQ&gt;0 的比对 reads / 总比对 reads），"
                     "与 Duplication_Rate 相互独立，两者之和无约束关系。注 2：AT/GC Separation 为 dropout 按 GC 四分位"
                     "（0-25/26-50/51-75/76-100）拆分，与 MegaBOLT 报表口径的对齐待确认。注 3：AT/GC Dropout 采用 "
                     "wes_gc_bias_base_v2.py 口径（tarCov 限定 + 碱基覆盖）；v7 起弃用 Picard 口径（全基因组窗口 + read "
                     "starts，WES 场景混入捕获特异性效应）。注 4：脱靶分析模块已删除（原 autoeval Tm≥70 口径依赖 BGI "
                     "内部探针热力学参数表，无法获取；重构口径缺乏官方依据）。注 5：启用下采样时（downsample_depth&gt;0），"
                     "目标碱基数 = proCov_bed 合并区间总大小（重叠只算一次）× downsample_depth，各文库按原始总碱基"
                     "等比例抽样，使所有文库用于分析的碱基量一致；Read_raw/Base_raw 为下采样前精确统计，"
                     "Read_raw_downsample/Base_raw_downsample/Read_clean 及下游全部指标（比对/捕获/覆盖度/变异）"
                     "均基于下采样后数据；原始碱基不足目标值的文库保留全部数据（Downsample_flag=low_data），"
                     "其 Est_depth_used 为全量数据的等效深度。</p></section>")

    # ---- 联系人模块（精简模式下去掉）----
    if not minimal:
        parts.append('<section id="contact" class="contact"><h2>' + t("联系人", "Contact") + '</h2>'
                     "<p><b>孙宇辉 Yuhui SUN</b></p>"
                     "<p>" + t("邮箱：", "Email: ") + "<a href='mailto:sunyuhui@genomics.cn'>sunyuhui@genomics.cn</a></p>"
                     "<p class='note'>" + t("如对报告内容、指标口径或流程使用有任何疑问，欢迎联系。",
                                            "For any questions about the report or the pipeline, please get in touch.")
                     + "</p></section>")

    parts.append("</main></body></html>")

    with open(out_html, "w", encoding="utf-8") as f:
        f.write("".join(parts))


# ----------------------------------------------------------------------
def write_xlsx(metrics_df, detail_sheets, out_xlsx):
    wb = Workbook()
    wb.remove(wb.active)
    bold = Font(bold=True, size=10)
    fill = PatternFill(fill_type="solid", fgColor="FCE4D6")
    align = Alignment(horizontal="center", vertical="center")

    def add_sheet(title, df):
        ws = wb.create_sheet(title=title)
        ws.append([str(c) for c in df.columns])
        for _, row in df.iterrows():
            ws.append([("" if pd.isna(c) else c) for c in row])
        for cell in ws[1]:
            cell.fill = fill
            cell.font = bold
            cell.alignment = align
            cell.border = Border(bottom=Side(style="thin"))
        for i, col in enumerate(df.columns, 1):
            width = max(len(str(col)) + 2, 12)
            ws.column_dimensions[get_column_letter(i)].width = min(width, 30)
            # v8.11: 整数列加千分位（如 10194179100 -> 10,194,179,100）
            if pd.api.types.is_integer_dtype(df[col]):
                for cell in ws[get_column_letter(i)][1:]:
                    cell.number_format = "#,##0"
        return ws

    ws_main = add_sheet("汇总比较结果", metrics_df)
    _apply_score_colors(ws_main, metrics_df)
    for title, df in detail_sheets.items():
        add_sheet(title, df)
    wb.save(out_xlsx)


def _grad_color(t):
    """t∈[0,1]: 0=最差(红) 0.5=中(黄) 1=最优(绿), 返回 hex 'RRGGBB'"""
    stops = [(0.0, (244, 132, 122)), (0.5, (255, 238, 170)), (1.0, (140, 205, 145))]
    for (t0, c0), (t1, c1) in zip(stops, stops[1:]):
        if t <= t1:
            f = (t - t0) / (t1 - t0) if t1 > t0 else 0
            rgb = tuple(round(c0[i] + (c1[i] - c0[i]) * f) for i in range(3))
            return "%02X%02X%02X" % rgb
    return "%02X%02X%02X" % stops[-1][1]


def _apply_score_colors(ws, metrics_df):
    """对汇总大表的重点指标按列做红-黄-绿渐变标记（考虑指标方向:
    越大越好 -> 值越大越绿; 越小越好 -> 值越小越绿; 无方向/常数列/计数列不着色）"""
    n_rows = len(metrics_df)
    for j, col in enumerate(metrics_df.columns, start=1):
        if col == "sample":
            continue
        direction = METRIC_DIRECTION.get(col)
        if direction is None:
            continue
        vals = pd.to_numeric(metrics_df[col], errors="coerce")
        if vals.notna().sum() < 2 or vals.max() == vals.min():
            continue
        vmin, vmax = vals.min(), vals.max()
        for i in range(n_rows):
            v = vals.iloc[i]
            if pd.isna(v):
                continue
            t = (v - vmin) / (vmax - vmin)
            if direction == "lower":
                t = 1 - t
            ws.cell(row=i + 2, column=j).fill = PatternFill(
                fill_type="solid", fgColor=_grad_color(t))


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples-json", required=True,
                    help="parse_sample_list.py 生成的 samples.json（样本顺序即各数组顺序）")
    ap.add_argument("--fastp-jsons", nargs="+", required=True)
    ap.add_argument("--align-metrics", nargs="+", required=True)
    ap.add_argument("--insert-files", nargs="+", required=True,
                    help="Picard CollectInsertSizeMetrics 输出（metrics+histogram 合并文件）")
    ap.add_argument("--dup-metrics", nargs="+", required=True)
    ap.add_argument("--uniq-maps", nargs="+", required=True,
                    help="BamQC 产出的 {sample}.uniq_map.tsv（MAPQ>0 唯一比对统计）")
    ap.add_argument("--cap-se", nargs="+", required=True)
    ap.add_argument("--cap-pe", nargs="+", required=True)
    ap.add_argument("--cov-summaries", nargs="+", required=True)
    ap.add_argument("--depth-hists", nargs="+", required=True)
    ap.add_argument("--hs-metrics", nargs="+", required=True)
    ap.add_argument("--gcbias-csvs", nargs="+", required=True)
    ap.add_argument("--variant-metrics", nargs="*", default=[],
                    help="Picard CollectVariantCallingMetrics 明细；wes_call_var=false 或 dbSNP 缺失时为空")
    ap.add_argument("--bcfstats", nargs="*", default=[],
                    help="bcftools stats 输出；wes_call_var=false 时为空")
    ap.add_argument("--happy-csvs", nargs="*", default=[],
                    help="hap.py summary.csv；真值集缺失或 wes_call_var=false 时为空")
    ap.add_argument("--ds-stats", nargs="*", default=[],
                    help="DownsampleFq 产出的 {sample}.ds_stats.tsv（v8；未启用下采样时为空）")
    ap.add_argument("--gene-cov", nargs="*", default=[],
                    help="GeneCoverage 产出的 {sample}.gene_coverage.tsv（v8.8；未提供 gtf/gene.list 时为空）")
    ap.add_argument("--somatic-vcfs", nargs="*", default=[],
                    help="SomaticVarscan 产出的 {sample}.varscan.vcf（v8.10；未开启 somatic_mutation 时为空）")
    ap.add_argument("--procov-name", default="proCov.bed")
    ap.add_argument("--tarcov-name", default="tarCov.bed")
    ap.add_argument("--out-xlsx", default="merge_result.xlsx")
    ap.add_argument("--out-html", default="report.html")
    ap.add_argument("--out-tsv", default="all.metrics.tsv")
    ap.add_argument("--lang", choices=["cn", "en"], default="cn",
                    help="报告语言：cn=中文（默认），en=纯英文")
    ap.add_argument("--minimal", action="store_true", default=False,
                    help="精简模式：去掉各模块「指标说明」、去掉「总结 Summary」与「联系人」模块")
    args = ap.parse_args()

    # v8.7: 是否产出变异相关指标（wes_call_var=false / dbSNP 缺失时为空 -> 跳过模块 5）
    # v8.16: 模块 5 由三个独立来源拼成——variant_metrics（Picard, 依赖 dbSNP）、
    #   bcfstats/TiTv（依赖 VariantCall）、happy（Precision/Sensitivity/F-measure, 依赖 truth）。
    #   此前只看 variant_metrics，导致 dbsnp_vcf=false（VariantMetrics 不跑、variant_metrics 为空）
    #   时整个模块 5 被跳过，连 happy 评估与 TiTv 也一并吞掉。现改为任一来源有产出即显示模块 5。
    has_variant = bool(args.variant_metrics) or bool(args.bcfstats) or bool(args.happy_csvs)
    # v8.10: 是否产出 somatic mutation 检测（somatic_mutation 未开启时为空 -> 跳过模块 7）
    has_somatic = bool(args.somatic_vcfs)

    with open(args.samples_json) as f:
        samples_info = json.load(f)
    S = [s["sample_id"] for s in samples_info]
    name_map = {s["sample_id"]: s.get("sample_name", s["sample_id"]) for s in samples_info}

    # ---- 下采样统计（v8）：sample_id -> 单行记录 ----
    ds_map = {}
    for p in (args.ds_stats or []):
        try:
            ds_map[str(pd.read_csv(p, sep="\t").iloc[0]["sample"])] = \
                pd.read_csv(p, sep="\t").iloc[0].to_dict()
        except Exception as e:
            print(f"[warn] ds_stats 解析失败，跳过 {p}: {e}")

    rows = []
    curves_gc, depth_hists, insert_hists = {}, {}, {}
    pos_curves_r1, pos_curves_r2 = {}, {}   # v8.5: fastp content_curves（read 碱基组成图）

    for i, s in enumerate(S):
        m = {"sample": name_map[s]}
        fj = read_fastp_json(args.fastp_jsons[i])
        m.update(parse_fastp(fj))
        try:
            pos_curves_r1[name_map[s]] = fj["read1_before_filtering"]["content_curves"]
            pos_curves_r2[name_map[s]] = fj["read2_before_filtering"]["content_curves"]
        except KeyError:
            pass

        # 下采样覆盖（v8.1 统一碱基量口径）: Read_raw/Base_raw 为下采样前精确统计
        # （fastp 看到的是下采样后数据）; Read_raw_downsample/Base_raw_downsample/
        # Est_depth_used/Downsample_flag 为模块 1 下采样列
        if s in ds_map:
            r = ds_map[s]
            try:
                m["Read_raw"] = int(float(r.get("raw_reads")))
            except Exception:
                pass
            try:
                m["Base_raw"] = int(float(r.get("raw_bases")))
            except Exception:
                pass
            for col, key in [("Read_raw_downsample", "ds_reads"),
                             ("Base_raw_downsample", "ds_bases")]:
                try:
                    v = r.get(key)
                    m[col] = "" if v is None or (isinstance(v, float) and pd.isna(v)) \
                        else int(float(v))
                except Exception:
                    m[col] = ""
            try:
                m["Est_depth_used"] = round(float(r.get("est_depth_used")), 1)
            except Exception:
                m["Est_depth_used"] = ""
            m["Downsample_flag"] = str(r.get("flag", ""))
        else:
            m["Read_raw_downsample"] = ""
            m["Base_raw_downsample"] = ""
            m["Est_depth_used"] = ""
            m["Downsample_flag"] = ""

        a = read_picard_metrics(args.align_metrics[i], category="PAIR")
        m["Mapping_Rate"] = round(float(a.get("PCT_PF_READS_ALIGNED", 0)) * 100, 2)
        m["PE_Mapping_Rate"] = round(float(a.get("PCT_READS_ALIGNED_IN_PAIRS", 0)) * 100, 2)
        m["Mismatch_Rate"] = round(float(a.get("PF_MISMATCH_RATE", 0)) * 100, 3)
        m["Chimerical_Rate"] = round(float(a.get("PCT_CHIMERAS", 0)) * 100, 3)

        dup = read_markdup(args.dup_metrics[i])
        m["Duplication_Rate"] = round(float(dup.get("PERCENT_DUPLICATION", 0)) * 100, 2)

        uq = pd.read_csv(args.uniq_maps[i], sep="\t").iloc[0]
        m["Unique_Mapped_Rate"] = round(float(uq["unique_mapped_rate"]), 2)

        ins, hrows = parse_insert_file(args.insert_files[i])
        try:
            m["Insert_size"] = round(float(ins.get("MEAN_INSERT_SIZE", 0)), 1)
        except Exception:
            m["Insert_size"] = ""
        if hrows:
            hdf = pd.DataFrame(hrows, columns=["insert_size", "count"])
            insert_hists[name_map[s]] = hdf[(hdf["insert_size"] > 0) &
                                            (hdf["insert_size"] < hdf["insert_size"].quantile(0.999))]

        m["capture rate by SE reads"] = round(parse_map_readcount(args.cap_se[i]), 2)
        m["capture rate by PE reads"] = round(parse_map_readcount(args.cap_pe[i]), 2)

        cov = parse_cov_summary(args.cov_summaries[i])
        m["Average_depth(rmdup)"] = cov.get("mean_depth", "")
        for t in ["1", "4", "10", "20", "30", "100"]:
            m[f"Coverage(>={t}X)"] = round(cov.get(f"cov_{t}X", 0), 2)
        m["Uniformity(>0.2t)"] = round(cov.get("uniformity_0.2t", 0), 2)

        hdf2 = pd.read_csv(args.depth_hists[i], sep="\t")
        tot = hdf2["bases"].sum()
        depth_hists[name_map[s]] = pd.DataFrame(
            {"depth": hdf2["depth"], "frac": hdf2["bases"] / max(tot, 1)})

        m.update(parse_hs_metrics(args.hs_metrics[i]))

        q, curve = parse_gcbias_csv(args.gcbias_csvs[i])
        m.update(q)
        if not curve.empty:
            curves_gc[name_map[s]] = curve

        if args.variant_metrics:
            m.update(parse_variant_metrics(args.variant_metrics[i]))
        if args.bcfstats:
            m.update(parse_bcfstats(args.bcfstats[i]))
        if args.happy_csvs:
            m.update(parse_happy(args.happy_csvs[i]))
        if args.somatic_vcfs:
            sv = parse_varscan_vcf(args.somatic_vcfs[i])
            m["Somatic_Total"] = sv["total"]
            m["Somatic_SNP"] = sv["snp"]
            m["Somatic_InDel"] = sv["indel"]
        rows.append(m)

    metrics_df = pd.DataFrame(rows)
    for c in ALL_COLS:
        if c not in metrics_df.columns:
            metrics_df[c] = ""
    metrics_df = metrics_df[ALL_COLS]

    # ---- 重点基因覆盖度解析（v8.8; 未提供 gtf/gene.list 时 args.gene_cov 为空）----
    gene_cov_df = None
    if args.gene_cov:
        gdfs = []
        for i, p in enumerate(args.gene_cov):
            try:
                g = pd.read_csv(p, sep="\t")
            except Exception as e:
                print(f"[warn] gene_coverage 解析失败，跳过 {p}: {e}")
                continue
            # gene_cov 数组顺序与样本顺序一致（scatter 语义），用 name_map 映射为展示样本名
            sid = S[i] if i < len(S) else os.path.basename(p)
            g["sample"] = name_map.get(sid, sid)
            gdfs.append(g)
        if gdfs:
            gene_cov_df = pd.concat(gdfs, ignore_index=True)

    # ---- 明细表 ----
    detail = {}
    # coverage detail
    detail["Coverage_Detail"] = metrics_df[["sample", "Average_depth(rmdup)"] +
        [c for c in metrics_df.columns if c.startswith("Coverage")] + ["Uniformity(>0.2t)", "Fold80"]]
    # variant eval（wes_call_var=false / 真值集缺失时无此 sheet）
    if has_variant:
        ve_cols = ["sample", "SNP_Precision", "SNP_Sensitivity", "SNP_F-measure",
                   "InDel_Precision", "InDel_Sensitivity", "InDel_F-measure"]
        detail["Variant_Eval"] = metrics_df[ve_cols]
    # 重点基因覆盖度 sheet（各 feature 一 sheet，阈值统一 >0；CDS 额外一张 >20）
    if gene_cov_df is not None and not gene_cov_df.empty:
        for sheet_name, feat, vcol in [
                ("GeneCov_gene_body", "gene_body", "pct_gt0"),
                ("GeneCov_cds_gt0", "cds", "pct_gt0"),
                ("GeneCov_cds_gt20", "cds", "pct_gt20"),
                ("GeneCov_intron", "intron", "pct_gt0"),
                ("GeneCov_5utr", "5utr", "pct_gt0"),
                ("GeneCov_3utr", "3utr", "pct_gt0"),
                ("GeneCov_noncoding", "non-coding", "pct_gt0")]:
            sub = gene_cov_df[gene_cov_df["feature"] == feat]
            if sub.empty:
                continue
            piv = sub.pivot(index="gene", columns="sample", values=vcol).reset_index()
            piv.columns.name = None
            detail[sheet_name] = piv.rename(columns={"gene": "基因"})

    # v8.2: 输出表格的比例类指标列名统一加（%）后缀（内部与图表仍用原列名）
    pct_rename(metrics_df, args.lang).to_csv(args.out_tsv, sep="\t", index=False)
    write_xlsx(pct_rename(metrics_df, args.lang),
               {k: pct_rename(v, args.lang) for k, v in detail.items()}, args.out_xlsx)
    build_html(metrics_df, curves_gc, depth_hists, insert_hists,
               args.out_html, args.procov_name, args.tarcov_name,
               pos_curves_r1, pos_curves_r2, has_variant=has_variant,
               gene_cov_df=gene_cov_df, has_somatic=has_somatic,
               lang=args.lang, minimal=args.minimal)
    print(f"[make_report] {args.out_xlsx} / {args.out_html} / {args.out_tsv} done "
          f"({len(metrics_df)} samples, {len(metrics_df.columns)} metrics)")


if __name__ == "__main__":
    main()
