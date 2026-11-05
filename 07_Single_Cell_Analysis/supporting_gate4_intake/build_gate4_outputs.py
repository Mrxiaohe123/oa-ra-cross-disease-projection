#!/usr/bin/env python3
"""Assemble Gate 4 intake/pilot outputs from already executed local files.

This script does not download data or run a new biological analysis.  It only
merges the two executed pilot tables and writes provenance/method-readout
files into the Gate 4 output directory.
"""

from pathlib import Path
import csv
import hashlib
from collections import defaultdict


ROOT = Path("ANALYSIS_GATE4_SC_INTAKE_PILOT_2026-10-30")
RESULTS = ROOT / "结果"
LOGS = ROOT / "日志"


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_dataset_table(stem, table_suffix):
    rows = read_tsv(RESULTS / f"{stem}_{table_suffix}.tsv")
    for row in rows:
        row["dataset"] = stem.upper()
    return rows


def fmt(value, digits=4):
    return f"{float(value):.{digits}f}"


def main():
    datasets = ["gse283080", "gse248453"]

    qc = []
    celltype = []
    donor = []
    for stem in datasets:
        qc.extend(load_dataset_table(stem, "qc_and_coverage"))
        celltype.extend(load_dataset_table(stem, "celltype_programme_pilot"))
        donor.extend(load_dataset_table(stem, "donor_pseudobulk_summary"))

    qc_fields = ["dataset"] + [k for k in qc[0] if k != "dataset"]
    write_tsv(ROOT / "03_SC_DATA_QC_AND_COVERAGE.tsv", qc, qc_fields)

    celltype_fields = ["dataset"] + [k for k in celltype[0] if k != "dataset"]
    write_tsv(ROOT / "04_CELL_TYPE_RA_PROGRAMME_PILOT.tsv", celltype, celltype_fields)

    donor_fields = ["dataset"] + [k for k in donor[0] if k != "dataset"]
    donor_rows = []
    for row in donor:
        row["pseudobulk_type"] = "donor_mean_of_cell_scores; not_gene_count_pseudobulk"
        row["validation_note"] = "No RA comparator in these two OA-only pilots"
        donor_rows.append(row)
    donor_fields = ["dataset"] + [k for k in donor_rows[0] if k != "dataset"]
    write_tsv(ROOT / "05_PSEUDOBULK_AND_VALIDATION.tsv", donor_rows, donor_fields)

    provenance = [
        {
            "dataset": "GSE283080", "access_status": "CONFIRMED_PUBLIC_PROCESSED_COUNTS_ACQUIRED",
            "disease": "OA", "tissue": "knee synovium", "technology": "10x single-cell processed MTX/TSV; GPL24676/NovaSeq study metadata",
            "donor_count": "4", "sample_count": "4", "gsm_or_accession": "GSM8655601-8655604",
            "processed_counts": "YES", "metadata_status": "Public sample labels; donor identity beyond GSM not independently closed",
            "annotation_status": "No author cell labels in downloaded matrices; exploratory marker-max only",
            "study_relationship": "Same original study as GSE283079", "role": "OA discovery/localization",
            "independent_unit": "GSM/sample used as donor proxy; patient-level identity not verified",
            "actual_use": "QC + frozen RA rank-proxy scores + exploratory marker localization",
            "risk": "Not independent external validation; n=4; author annotations unavailable",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283080",
        },
        {
            "dataset": "GSE248453", "access_status": "CONFIRMED_PUBLIC_PROCESSED_COUNTS_ACQUIRED",
            "disease": "OA", "tissue": "knee synovium", "technology": "10x Chromium 5-prime v1.1; processed MTX/TSV; Cell Ranger 6.1.1/GRCh38.p13",
            "donor_count": "8", "sample_count": "8", "gsm_or_accession": "GSM7914562-7914569",
            "processed_counts": "YES", "metadata_status": "Public high/low pain labels; no patient key beyond GSM in downloaded files",
            "annotation_status": "No author cell labels in downloaded matrices; exploratory marker-max only",
            "study_relationship": "Separate GEO accession/study from GSE283080 and GSE283079",
            "role": "Independent OA context/localization check",
            "independent_unit": "GSM/sample used as donor proxy; patient-level identity not independently closed",
            "actual_use": "QC + frozen RA rank-proxy scores + exploratory marker localization",
            "risk": "OA-only; pain groups are observational and not randomized; author annotations unavailable",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248453",
        },
        {
            "dataset": "GSE216651", "access_status": "PUBLIC_ENTRY_NOT_DOWNLOADED_IN_THIS_PILOT",
            "disease": "Healthy + OA", "tissue": "Mixed synovium and infrapatellar fat pad; scRNA/scN", "technology": "Single-cell/single-nucleus mixed design",
            "donor_count": "9", "sample_count": "9", "gsm_or_accession": "GSE216651",
            "processed_counts": "NOT_VERIFIED", "metadata_status": "Needs sample-level tissue/technology audit",
            "annotation_status": "NOT_ASSESSED", "study_relationship": "Separate accession",
            "role": "Conditional supplemental comparator", "independent_unit": "Not assessed",
            "actual_use": "Not run", "risk": "Cannot pool tissue or sc/sn modalities without sample filtering",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216651",
        },
        {
            "dataset": "GSE200815", "access_status": "PUBLIC_ENTRY_NOT_DOWNLOADED_IN_THIS_PILOT",
            "disease": "RA + PsA", "tissue": "Synovium", "technology": "Public processed single-cell resource; exact files not downloaded",
            "donor_count": "9", "sample_count": "9", "gsm_or_accession": "GSE200815",
            "processed_counts": "NOT_VERIFIED", "metadata_status": "Public sample inventory reported; donor-level files not audited here",
            "annotation_status": "NOT_ASSESSED", "study_relationship": "Separate accession",
            "role": "Conditional non-RA inflammatory challenge", "independent_unit": "Not assessed",
            "actual_use": "Not run", "risk": "Processed archive is large; disease and sample-level metadata must be checked before use",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200815",
        },
        {
            "dataset": "AMP-RA_2023", "access_status": "SYNAPSE_ACCESS_NOT_VERIFIED_OR_DOWNLOADED",
            "disease": "RA + OA", "tissue": "Synovium", "technology": "Large single-cell/CITE-seq atlas; >314k cells",
            "donor_count": "79", "sample_count": "79", "gsm_or_accession": "Synapse syn52297840 / AMP-RA ARK",
            "processed_counts": "NOT_VERIFIED", "metadata_status": "Study-level donor counts from paper; file-level access not tested",
            "annotation_status": "NOT_ASSESSED", "study_relationship": "Independent atlas; same broad disease context, not GSE283079",
            "role": "Priority external RA/OA reference", "independent_unit": "Donor-level comparison required; not yet available locally",
            "actual_use": "Not run", "risk": "Synapse/ARK permissions and data object structure may constrain access; treatment/technical balance requires audit",
            "source_url": "https://www.nature.com/articles/s41586-023-06708-y",
        },
    ]
    prov_fields = list(provenance[0])
    write_tsv(ROOT / "01_DATASET_PROVENANCE_AND_ACCESS.tsv", provenance, prov_fields)

    sample_rows = []
    for row in [
        ("GSE283080", "GSM8655601", "Infla1", "inflammatory"),
        ("GSE283080", "GSM8655602", "Infla2", "inflammatory"),
        ("GSE283080", "GSM8655603", "Fibro1", "fibrotic"),
        ("GSE283080", "GSM8655604", "Fibro2", "fibrotic"),
    ]:
        sample_rows.append({
            "dataset": row[0], "gsm": row[1], "srr": "NOT_REPORTED_IN_PROCESSED_FILE",
            "biosample": "NOT_EXTRACTED_IN_PILOT", "sample_label": row[2], "donor_id": "NOT_PROVIDED",
            "donor_unit": row[1], "patient_id": "NA_NOT_SUPPLIED", "disease": "OA",
            "tissue": "knee synovium", "technology": "10x processed MTX/TSV", "context": row[3],
            "cell_annotation": "No author labels; marker-max exploratory", "independence_status": "Sample-as-donor proxy only",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283080",
        })
    labels = ["DK1_low", "DK2_high", "DK3_low", "DK4_low", "DK5_high", "DK6_high", "DK7_high", "DK8_low"]
    for i, label in enumerate(labels, start=7914562):
        sample_rows.append({
            "dataset": "GSE248453", "gsm": f"GSM{i}", "srr": "NOT_REPORTED_IN_PROCESSED_FILE",
            "biosample": "NOT_EXTRACTED_IN_PILOT", "sample_label": label, "donor_id": "NOT_PROVIDED",
            "donor_unit": f"GSM{i}", "patient_id": "NA_NOT_SUPPLIED", "disease": "OA",
            "tissue": "knee synovium", "technology": "10x 5-prime v1.1 processed MTX/TSV",
            "context": "high_pain" if "high" in label else "low_pain",
            "cell_annotation": "No author labels; marker-max exploratory", "independence_status": "Sample-as-donor proxy only",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248453",
        })
    write_tsv(ROOT / "02_SAMPLE_DONOR_TISSUE_MAP.tsv", sample_rows, list(sample_rows[0]))

    # Candidate cell-type summary: counts are descriptive only and retain the
    # explicit marker-label uncertainty.
    candidate = defaultdict(lambda: {"datasets": set(), "donors_ge50": set(), "cells": 0})
    for row in celltype:
        key = row["cell_type"]
        candidate[key]["datasets"].add(row["dataset"])
        candidate[key]["cells"] += int(row["n_cells"])
        if int(row["n_cells"]) >= 50:
            candidate[key]["donors_ge50"].add((row["dataset"], row["donor_unit"]))
    candidate_lines = []
    for key, value in sorted(candidate.items(), key=lambda kv: -kv[1]["cells"]):
        candidate_lines.append(
            f"- `{key}`: {len(value['datasets'])} dataset(s), {len(value['donors_ge50'])} donor-sample(s) with >=50 cells, {value['cells']} assigned cells. "
            "This is an exploratory marker-max label, not a validated cell annotation."
        )

    score_by_dataset_type = []
    for stem in datasets:
        rows = [row for row in celltype if row["dataset"] == stem.upper()]
        for key in ["b_cell", "t_cell", "fibroblast", "dendritic"]:
            selected = [row for row in rows if row["cell_type"] == key]
            if not selected:
                continue
            score_by_dataset_type.append(
                f"- {stem.upper()} `{key}`: marker-labeled donor-sample means, RA-up {sum(float(r['ra_up_mean']) for r in selected) / len(selected):.5f}, "
                f"RA-down {sum(float(r['ra_down_mean']) for r in selected) / len(selected):.5f}, composite {sum(float(r['ra_composite_mean']) for r in selected) / len(selected):.5f}; "
                f"{sum(int(r['n_cells']) >= 50 for r in selected)}/{len(selected)} sample rows had >=50 cells."
            )

    qc_status = all(row["qc_status"] == "PASS_FOR_PILOT" for row in qc)
    score_lines = []
    for row in donor_rows:
        score_lines.append(
            f"- {row['dataset']} {row['gsm']} ({row['oa_context']}): composite mean {fmt(row['ra_composite_score_mean'], 5)}, "
            f"median {fmt(row['ra_composite_score_median'], 5)}, kept cells {row['n_cells']}."
        )

    write_text(ROOT / "00_README_AND_EXECUTION_LOG.md", f"""# Gate 4 单细胞数据整合与初步定位：执行记录

## 范围

本目录只包含 Gate 4 的新数据 intake、固定规则 QC、冻结 150 RA-up/150 RA-down 的探索性单细胞定位和供者/样本级分数摘要。未修改旧稿件、Figure、冻结 300 基因列表、既有结果或源数据；未运行组成反事实、scTenifoldKnk、药物预测或新 Figure。

## 已实际完成

1. 读取并执行了 `run_gse283080_pilot.R`，分别处理 GSE283080 和 GSE248453 的公开 processed 10X MTX/TSV。
2. 对 GSE283080 4 个样本、GSE248453 8 个样本完成固定 QC、基因覆盖和稀疏矩阵 rank-score 计算。
3. 生成了细胞级结果、样本/供者级分数摘要和探索性 marker-max 细胞类别汇总。
4. 下载文件经过 `gzip -t` 验证，下载来源和 SHA-256 记录在 `日志/download.log` 与 `日志/download.sha256`。

## 固定方法

- QC 在查看任何疾病/疼痛方向前固定为：detected genes 200–10000、total counts >=500、线粒体比例 <=20%。
- 分数是稀疏矩阵 top-1500 rank proxy：分别计算 up/down，再以 up-down 作为辅助 composite；这不是将 bulk z-score 直接移植到单细胞，也不是严格 UCell。
- 细胞类别仅用预先写入脚本的 marker-max 粗定位。下载矩阵中没有作者级细胞注释，因此类别结论必须标为探索性。
- 所谓 `pseudobulk` 文件在本轮是 donor/sample 的细胞分数均值摘要，不是基因计数求和后的正式 gene-level pseudobulk。

## 未执行/未完成

- AMP-RA 2023 Synapse 数据未取得，尚未进行 RA/OA 同研究供者级比较。
- GSE216651 未下载；其滑膜/IPFP 与 sc/sn 混合结构尚未分层。
- GSE200815 未下载；未进行 RA/PsA 非 RA 炎症压力测试。
- GSE283080/GSE248453 均没有在本次下载文件中闭合的患者 ID 或作者细胞标签。
- `family.soft.gz` 入口返回 404，GEO HTML 直接命令行访问还遇到 reCAPTCHA；因此不把未提取的元数据字段补成已知事实。

## 执行日志

- `Rscript run_gse283080_pilot.R`：GSE283080，退出码 0。
- `Rscript run_gse283080_pilot.R GSE248453`：GSE248453，退出码 0。
- R stderr 只有 Matrix 的弃用警告；没有数据维度或矩阵读取错误。
- QC 总体状态：{"PASS_FOR_PILOT" if qc_status else "NOT_ALL_PASS"}。
""")

    write_text(ROOT / "06_DECONVOLUTION_READINESS.md", f"""# 组成解释与反事实准备度

## 当前判断：NOT_READY_FOR_FORMAL_COUNTERFACTUAL

已取得 12 个 OA 处理后单细胞样本（GSE283080 4、GSE248453 8），固定 QC 后均有细胞保留。这个事实只说明数据可用于初步定位，不足以支持正式 bulk 反卷积或组成反事实。

主要缺口：

1. 没有闭合的患者键/独立供者核验；当前以 GSM 作为样本级代理。
2. 没有作者提供的可靠细胞注释；marker-max 结果含大量 `unassigned_low_confidence`，无法当作稳定参考矩阵。
3. 两个队列均为 OA；尚无同流程、同研究内 RA/OA 供者级单细胞参照。
4. 尚未证明单细胞参考对 65 例/36 例 bulk 的 RNA 贡献可解释，也没有 leave-donor-out 的重构验证。
5. 组成与细胞内状态在 bulk 中不可仅凭相关性辨识。

## 后续进入条件

- 取得带 donor、组织、技术和作者注释的 RA/OA 参考；
- 每个主要细胞类型至少多个独立供者且跨队列可复核；
- 预先定义 marker/状态模块、参考过滤和 leave-donor-out 评估；
- 在正式反事实前，证明 donor-level pseudobulk 重构可解释 bulk 评分变化。
""")

    write_text(ROOT / "07_KO_AND_DRUG_READINESS.md", """# 虚拟 KO 与药理方向准备度

## 当前判断：NOT_READY；本轮未运行

本轮没有运行 scTenifoldKnk、虚拟 KO、靶点筛选或药物预测。当前数据只能支持候选条件登记，不能支持因果节点或治疗靶点结论。

## 候选细胞状态条件

只有在以下条件同时满足后，才可登记细胞状态候选：

- 细胞类别由作者注释或多 marker/跨供者证据支持；
- 至少两个以上独立供者可重复；
- RA-up 与 RA-down 的方向分别报告；
- 状态模块与一般炎症、APC/MHC-II 和细胞比例可区分；
- 对供者、技术和组织来源做留出验证。

当前 `fibroblast`、`b_cell`、`t_cell`、`dendritic` 等仅是 marker-max 探索性标签；`unassigned_low_confidence` 占比很高，不能作为 KO 对象。当前也没有任何药物候选。
""")

    write_text(ROOT / "08_RISKS_METHODS_AND_DEVIATIONS.md", f"""# 风险、方法限制与偏差记录

## 已观察到的技术状态

- 两个已处理队列共 12 个样本，固定 QC 均 `PASS_FOR_PILOT`。
- GSE283080 每样本 RA-up 覆盖 140/150、RA-down 135/150；GSE248453 同样为 140/150 与 135/150。这里是矩阵中可匹配的基因数，不等于每个细胞都表达这些基因。
- GSE283080 保留细胞数为 4,325–10,484；GSE248453 为 355–4,978。GSE248453 的 GSM7914563 细胞数较少，任何供者比较应视为不稳定。

## 关键方法限制

1. 评分采用脚本中的 top-1500 sparse rank proxy，而不是正式 UCell；结果只能作为本轮预定位。
2. 细胞类别是 marker-max 粗注释，且作者标签没有从当前 processed 文件中取得；大量细胞被标为低置信度未分配。
3. 当前 donor summary 是每个样本的细胞分数均值，不是基因计数求和后的正式 gene-level pseudobulk；不得把它写成正式供者级差异分析。
4. 两个可运行数据集都只有 OA，没有 RA 对照，因此不能检验疾病特异性，也不能把 OA 内部高分解释成 RA-like 细胞状态。
5. GSE283080 与 GSE283079 同一原始研究，不能称为独立外部验证；GSE248453 是不同 accession，但患者身份仍未从当前文件闭合。
6. 未做多重比较、组间模型或细胞比例反事实；没有查看结果后调 QC、marker 或基因集。

## 访问与来源限制

- GSE283080、GSE248453 processed 文件已实际取得并验证。
- GSE216651、GSE200815 未在本轮下载；AMP-RA Synapse 对象未取得。
- 两个 GEO `family.soft.gz` 预期路径返回 404；NCBI GEO HTML 的直接命令行请求被 reCAPTCHA 拦截。未用这些失败入口推断数据不存在。

## 分数摘要（探索性）

{chr(10).join(score_lines)}
""")

    write_text(ROOT / "09_NEXT_STEP_DECISION.md", f"""# Gate 4 下一步决定

## 阶段结论

`PARTIAL_GATE4_COMPLETE — OA localization pilot only`

GSE283080 和 GSE248453 的 processed counts 已取得，固定 QC 和冻结 RA-up/down 的探索性 rank-score 已真实执行。结果可以支持“在 OA 单细胞数据中进行候选定位”的下一步，但不能支持 RA 特异性、因果机制或稳定细胞亚型结论。

## 当前可报告的候选

{chr(10).join(candidate_lines)}

其中 fibroblast、B-cell、T-cell 和 dendritic 等在两个 OA 数据集中均出现一定数量的 marker-max 标签，但这些标签仍缺少作者注释、RA/OA 同研究比较和状态模块验证；因此只能列为候选定位对象，不能列为已证实承载者。

### 主要候选的探索性分数方向

{chr(10).join(score_by_dataset_type)}

这组数值只用于描述两个 OA 队列中同一粗标记类别的方向性重复；它不是细胞类型之间的正式统计比较，也不证明 RA 特异性。

## 优先顺序

1. 优先申请/取得 AMP-RA 2023 的可用 donor-level metadata、cell annotation 和 counts，先完成 RA/OA 同研究、供者级且技术分层的方向性比较。
2. 取得并分层 GSE216651，仅保留组织、技术和供者定义清楚的滑膜样本；不要混合 IPFP、snRNA 和 scRNA。
3. 视存储和许可条件取得 GSE200815，作为 RA 与 PsA 的非 RA 炎症挑战；先做元数据和供者独立性审计。
4. 在上述输入补齐后，重做正式 donor-level pseudobulk（基因计数求和），再考虑反卷积 readiness；当前不做组成反事实或 scTenifoldKnk。

## 不能写成的结论

- 不能称任何细胞类型为 RA-specific carrier。
- 不能把两个 OA-only 队列的 composite 分数高低解释成 RA-like/non-RA-like 分型。
- 不能把单细胞分数相关性解释为细胞内因果机制。
""")

    # Create a compact checksum log for the new text/tabular outputs.
    checksum_rows = []
    for path in sorted(ROOT.glob("*.tsv")) + sorted(ROOT.glob("*.md")):
        checksum_rows.append(f"{sha256(path)}  {path.name}")
    write_text(ROOT / "输出文件_SHA256.txt", "\n".join(checksum_rows))


if __name__ == "__main__":
    main()
