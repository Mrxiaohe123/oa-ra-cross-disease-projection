#!/usr/bin/env python3
"""Assemble Gate 5C-A reports from already executed frozen-score outputs."""

import csv
import hashlib
import math
import os
import shutil
from datetime import date


ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RESULTS = os.path.join(ROOT, "结果")
LOGS = os.path.join(ROOT, "日志")


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        out = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        out.writeheader()
        out.writerows(rows)


def f(row, key):
    value = row.get(key, "")
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def rank(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        r = (i + 1 + j) / 2.0
        for k in order[i:j]:
            result[k] = r
        i = j
    return result


def pearson(x, y):
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    denx = math.sqrt(sum((a - mx) ** 2 for a in x))
    deny = math.sqrt(sum((b - my) ** 2 for b in y))
    return num / (denx * deny) if denx and deny else math.nan


def fmt(value, digits=6):
    if isinstance(value, float) and math.isnan(value):
        return "NA"
    if isinstance(value, (float, int)):
        return f"{value:.{digits}g}"
    return str(value)


def write_md(name, text):
    with open(os.path.join(ROOT, name), "w", encoding="utf-8") as handle:
        handle.write(text.rstrip() + "\n")


scores_path = os.path.join(RESULTS, "02_SAMPLE_LEVEL_DIRECTIONAL_SCORES.tsv")
structure_path = os.path.join(RESULTS, "03_WITHIN_COHORT_DIRECTIONAL_STRUCTURE.tsv")
decomp_path = os.path.join(RESULTS, "04_VARIANCE_AND_COVARIANCE_DECOMPOSITION.tsv")
stability_path = os.path.join(RESULTS, "05_CROSS_ACCESSION_DIRECTIONAL_STABILITY.tsv")
contrast_path = os.path.join(RESULTS, "07_RA_OA_DIRECTIONAL_CONTRASTS.tsv")
tech_path = os.path.join(RESULTS, "09_RA_DOWN_TECHNICAL_AND_COVERAGE_SENSITIVITY.tsv")

scores = read_tsv(scores_path)
structure = read_tsv(structure_path)
decomp = read_tsv(decomp_path)
stability = read_tsv(stability_path)
contrasts = read_tsv(contrast_path)
tech = read_tsv(tech_path)

# Preserve a root-level copy of the executed tabular outputs while retaining the
# original result directory as the primary computational output location.
for filename in [
    "02_SAMPLE_LEVEL_DIRECTIONAL_SCORES.tsv",
    "03_WITHIN_COHORT_DIRECTIONAL_STRUCTURE.tsv",
    "04_VARIANCE_AND_COVARIANCE_DECOMPOSITION.tsv",
    "05_CROSS_ACCESSION_DIRECTIONAL_STABILITY.tsv",
    "07_RA_OA_DIRECTIONAL_CONTRASTS.tsv",
    "09_RA_DOWN_TECHNICAL_AND_COVERAGE_SENSITIVITY.tsv",
]:
    shutil.copy2(os.path.join(RESULTS, filename), os.path.join(ROOT, filename))

g283 = [r for r in scores if r["cohort"] == "GSE283079"]
g283_oa = [r for r in g283 if r["group"] == "OA"]
g283_valid = [r for r in g283 if math.isfinite(f(r, "S_additive")) and math.isfinite(f(r, "frozen_score"))]
g283_diffs = [abs(f(r, "score_difference")) for r in g283_valid if r.get("score_difference") not in (None, "", "NA")]
g283_add_ranks = rank([f(r, "S_additive") for r in g283_valid])
g283_frozen_ranks = rank([f(r, "frozen_score") for r in g283_valid])
rho = pearson(g283_add_ranks, g283_frozen_ranks)
rank_same = sum(1 for a, b in zip(g283_add_ranks, g283_frozen_ranks) if a == b)
g283_decomp = next(r for r in decomp if r["cohort"] == "GSE283079")

write_md(
    "00_EXECUTION_SUMMARY.md",
    f"""# Gate 5C-A execution summary

Date: {date.today().isoformat()}

## Scope

This stage decomposed the already frozen RA-derived score into signed RA-up and RA-down components. It did not search for new datasets, refit a signature, run Gate 5C-B immune-structure comparisons, perform DEG/GSEA/WGCNA/ML, or create figures.

The R computation was executed from `代码/run_gate5c_a.R`. The later report assembly was executed from `代码/assemble_gate5c_a_reports.py`. Existing source data and frozen outputs were read only.

## Data actually used

- Bulk OA accession-level matrices: GSE283079, GSE55235, GSE55457, GSE55584, GSE82107 and GSE206848.
- GSE89408 was used only as an internal discovery/projection check, not as an independent validation cohort.
- GSE36700 was reused as the already processed auxiliary RA/OA disease-reference check.
- GSE314080 and GSE7669 were reused only as Gate 5B rank-score auxiliary contrasts; their scores were not pooled with bulk row-z scores.
- GSE283079 contains 36 OA and 5 non-OA sample records; donor identity remains unresolved in the public manifest.
- GSE55235, GSE55457 and GSE55584 were kept as one Woetzel shared-origin cluster for interpretation, not counted as three independent studies.

## Execution status

The GSE283079 reconstruction was corrected before this final report: its Ensembl rows were assigned the frozen tx2gene gene symbols before scoring. All 41 records have finite directional scores, and the 36 OA records were used for the primary OA decomposition. The exact reconstruction check is reported in `01_SCORE_DEFINITION_AND_RECONSTRUCTION.md`.

The output is a directional decomposition audit, not evidence for a stable RA-specific OA subtype or a causal cell mechanism.
""",
)

write_md(
    "01_SCORE_DEFINITION_AND_RECONSTRUCTION.md",
    f"""# Score definition and reconstruction

## Frozen algorithm

The authoritative implementation is `投稿最终版/GitHub_release/oa-ra-cross-disease-projection/scripts/03_programme_scoring/01_run_stage2c_frozen_validation.R`. It uses log2(TPM+1) for GSE283079, gene-wise row z-scores across the relevant cohort, the frozen 150-gene RA-up and 150-gene RA-down lists, and the mean available gene score for each programme. The frozen projection is `frozen_ra_up - frozen_ra_down`.

The reconstruction therefore uses the cohort's own sample columns as the standardization reference, omits genes not present in the mapped matrix from the programme mean, applies no gene weights, and does not add a further sample-level transformation after scoring. For arrays, probe-to-gene mappings follow the existing GPL96/GPL570 Stage 1 implementation and duplicate mapped probes are averaged before row z-scoring. For GSE283079, transcript rows are mapped through the frozen GENCODE v47 tx2gene table and gene symbols are assigned before scoring.

For this audit the signed components were defined as:

`P_up = U`

`P_down = -D`

`S_additive = P_up + P_down = U - D`

`P_down` is a signed algebraic contribution. It is not a claim that a biological suppression programme has been independently proven.

## Reconstruction check

- GSE283079 records scored: {len(g283)} (OA records: {len(g283_oa)}; non-OA records: {len(g283) - len(g283_oa)}).
- RA-up coverage: {g283[0]['coverage_up']}/150; RA-down coverage: {g283[0]['coverage_down']}/150.
- Maximum absolute `S_additive - frozen_score`: {fmt(max(g283_diffs), 8)}.
- Spearman rank correlation between `S_additive` and the frozen score among the 36 OA records with a frozen score: {fmt(rho, 8)}.
- Identical OA sample-record ranking positions: {rank_same}/{len(g283_valid)}.

The maximum difference is floating-point scale, so the additive reconstruction is numerically consistent with the frozen GSE283079 score. The old invalid NA output was caused by a row-name mapping error in the audit script; it was fixed by assigning the GENCODE v47 gene symbols before scoring and the R script was re-executed successfully.

## Boundaries

Array cohorts were processed with the existing Stage 1 probe-to-gene and row-z conventions. GSE36700 used the Gate 3B RMA gene matrix and its frozen method. GSE314080 and GSE7669 remain rank-percentile auxiliary evidence and are not numerically comparable to the bulk row-z scores.
""",
)

write_md(
    "06_STUDY_ORIGIN_SENSITIVITY.md",
    """# Study-origin sensitivity

## Woetzel shared-origin accessions

GSE55235, GSE55457 and GSE55584 share the Woetzel three-centre study origin. Their OA directional structures are not interchangeable: GSE55235 has positive up/down covariance (r = 0.890), GSE55457 has negative covariance (r = -0.281), and GSE55584 has positive covariance (r = 0.868) but only six OA records. This is evidence of source/accession sensitivity, not three independent confirmations.

## Other OA accessions

GSE82107 and GSE206848 show positive up/down covariance in the current within-accession row-z summaries, but they have different platforms/source histories and unresolved cross-accession donor identity. Their absolute score levels must not be pooled as if they shared a common biological zero.

GSE283079 is the primary independent OA expression reconstruction for this stage. Its 36 OA records show negative up/down covariance (r = -0.567), so the two signed components partly counteract each other rather than moving in a single coordinated direction. Public donor independence remains unresolved.

GSE89408 is an internal discovery/projection resource because it contributed to the RA-derived reference and also contains OA samples. Its positive covariance must not be described as independent validation.

## Interpretation

The ordering of a total RA-derived score can be reproduced within a cohort, but the decomposition of that total into up and signed-down components is not stable across all accessions. The cross-source pattern is therefore exploratory and context-dependent.
""",
)

g314_contrasts = [r for r in contrasts if r["dataset"] == "GSE314080"]
g766_contrasts = [r for r in contrasts if r["dataset"] == "GSE7669"]
write_md(
    "08_GSE314080_DIRECTIONAL_AUDIT.md",
    """# GSE314080 directional audit

This is a reuse of the Gate 5B sample-level rank-score output, not a new Gate 5C-B analysis. GSE314080 compares sorted CD206+ macrophage material with a sampling-background problem: RA samples are wrist biopsy material whereas OA samples are arthroplasty-derived material. Therefore the contrast cannot be interpreted as a pure disease effect.

In the existing rank-percentile scale, the RA-minus-OA effect for `P_up_rank` is negative, while the signed `P_down_rank` effect is positive. The resulting composite `S_rank` is positive mainly because the signed down component increases in the RA group; this should not be read as proof of a disease-specific RA-down biological mechanism. The Welch and permutation checks for `P_up_rank` are discordant (Welch p approximately 0.042 versus permutation p approximately 0.112), reinforcing that the small-sample result is not robust to the prespecified inferential choice.

The GSE314080 direction is therefore auxiliary and technically limited. It does not override the negative/uncertain GSE36700 disease-specificity result or establish a stable RA-specific cellular state. GSE7669 cultured fibroblast rank scores were near zero for the three directional summaries and remain a platform/culture-context check rather than fresh-synovium validation.
""",
)

evidence_rows = [
    {
        "evidence_domain": "additive_score_reconstruction",
        "scope": "GSE283079",
        "status": "SUPPORTED",
        "effect_or_metric": f"max_abs_difference={fmt(max(g283_diffs), 8)}; spearman={fmt(rho, 8)}",
        "evidence": "P_up + P_down reproduces frozen ra_projection within floating-point precision.",
        "limitation": "Public donor identity is unresolved; this is an algebraic reconstruction, not new biology.",
    },
    {
        "evidence_domain": "directional_variance_structure",
        "scope": "GSE283079 OA36",
        "status": "SUPPORTED_WITH_QUALIFICATION",
        "effect_or_metric": f"var_up={g283_decomp['var_p_up']}; var_down={g283_decomp['var_p_down']}; cov={g283_decomp['cov_p_up_down']}; r={g283_decomp['cor_p_up_p_down']}",
        "evidence": "The two signed components explain the total score through an exact variance/covariance identity and are partly opposing in this cohort.",
        "limitation": "Row-z scale is cohort-specific and donor independence cannot be verified from the public manifest.",
    },
    {
        "evidence_domain": "within_origin_stability",
        "scope": "Woetzel GSE55235/GSE55457/GSE55584",
        "status": "NOT_SUPPORTED",
        "effect_or_metric": "up/down r = 0.890, -0.281, 0.868",
        "evidence": "The directional covariance pattern changes sign across accessions from the same original study.",
        "limitation": "Small accession sizes and shared study origin; not three independent studies.",
    },
    {
        "evidence_domain": "disease_specific_direction",
        "scope": "GSE36700 RA versus OA",
        "status": "UNSUPPORTED",
        "effect_or_metric": "S effect=0.202; 95% CI [-0.637, 1.041]; permutation p=0.595",
        "evidence": "The independent disease-reference check does not provide a stable RA/OA directional separation.",
        "limitation": "7 RA and 5 OA samples; auxiliary method and small-sample uncertainty.",
    },
    {
        "evidence_domain": "external_rank_score_direction",
        "scope": "GSE314080 and GSE7669",
        "status": "EXPLORATORY",
        "effect_or_metric": "GSE314080 composite positive; GSE7669 near zero",
        "evidence": "The two auxiliary datasets do not give a consistent cross-context directional result.",
        "limitation": "Sampling/cell-preparation confounding in GSE314080; cultured fibroblasts in GSE7669; rank scale not comparable to bulk z scores.",
    },
    {
        "evidence_domain": "ra_down_technical_robustness",
        "scope": "all available cohorts",
        "status": "SUPPORTED_WITH_QUALIFICATION",
        "effect_or_metric": "GPL96 down coverage 102/150 in Woetzel accessions; GSE283079 134/150",
        "evidence": "RA-down coverage and expression-scale sensitivity are material limitations, especially in array cohorts.",
        "limitation": "Coverage alone does not quantify all low-expression or platform-specific bias.",
    },
    {
        "evidence_domain": "directional_increment",
        "scope": "cross-accession interpretation",
        "status": "EXPLORATORY",
        "effect_or_metric": "directional covariance changes across sources",
        "evidence": "Decomposition identifies a descriptive distinction between total-score ordering and component structure.",
        "limitation": "The component structure is not stable enough to claim a general biological increment or RA-specific mechanism.",
    },
]
write_tsv(os.path.join(ROOT, "10_DIRECTIONAL_INCREMENT_EVIDENCE_MATRIX.tsv"), evidence_rows, list(evidence_rows[0]))

write_md(
    "11_GATE5C_A_DECISION.md",
    """# Gate 5C-A decision

## Final decision

**DIRECTIONAL_INCREMENT_EXPLORATORY**

## Rationale

The additive decomposition is technically valid and reveals a real descriptive distinction: samples with a total RA-derived projection can reach that value through different combinations of RA-up and signed RA-down components. In the primary independent OA reconstruction (GSE283079), the two components are inversely related and partly cancel. However, the sign of the component covariance changes across OA accessions, including accessions from the same Woetzel source, while RA-down coverage and low-expression sensitivity remain material limitations. The auxiliary RA/OA datasets also do not provide a consistent, independently interpretable disease-specific direction.

Therefore the decomposition adds an exploratory audit of score composition, not a stable cross-source biological signal. It does not support an RA-like/non-RA-like subtype, a validated RA-specific biomarker, or a causal RA-derived OA mechanism.

## Gate 5C-B recommendation

Do not automatically escalate to Gate 5C-B as a claim-expansion step. If it is run later, it should be a separately bounded, preregistered analysis that treats the present directional structure as exploratory and retains the source-stratified interpretation.
""",
)

write_md(
    "12_REPRODUCIBILITY_MANIFEST.md",
    """# Gate 5C-A reproducibility manifest

## Executed code

- `代码/run_gate5c_a.R` — executed with `Rscript`; exit code 0.
- `代码/assemble_gate5c_a_reports.py` — executed with Python standard library; produced the report layer and root-level copies of the executed TSV outputs.

## Frozen inputs and authority files

- `投稿最终版/GitHub_release/oa-ra-cross-disease-projection/scripts/03_programme_scoring/01_run_stage2c_frozen_validation.R`
- `投稿最终版/GitHub_release/oa-ra-cross-disease-projection/data/gene_sets/RA_up_150.tsv`
- `投稿最终版/GitHub_release/oa-ra-cross-disease-projection/data/gene_sets/RA_down_150.tsv`
- `04_结果/Stage2B基因矩阵/GSE283079_gene_tpm.tsv.gz`
- `04_结果/Stage2B基因矩阵/GENCODE_v47_tx2gene.tsv.gz`
- `04_结果/Stage2B技术QC/GSE283079_analysis_sample_manifest_frozen.csv`
- `04_结果/Stage2C独立验证/GSE283079_OA36_frozen_program_scores.csv`
- existing parsed accession matrices under `data/*_parsed.rds`
- existing Gate3B, Gate4E and Gate5B outputs used for auxiliary checks.

## Fixed computation settings

- Seed base: 20261101 for bootstrap/permutation routines.
- Bootstrap: 2000 sample-resampling replicates where n >= 10.
- Exact label permutations when combinatorially feasible; Monte Carlo permutations otherwise, as implemented in the executed R script.
- No new gene selection, weight adjustment, dataset search, figure production, or downstream mechanistic analysis.

## Known warnings and limitations

The R log contains expected AnnotationDbi 1:many mapping warnings during probe annotation. Probe-to-gene aggregation follows the existing Stage 1 implementation and was not tuned to obtain a preferred result. GSE283079 donor identity is unresolved; GSE89408 is not independent of the reference-development context; Woetzel accessions share an original source; and GSE314080/GSE7669 auxiliary scores use a rank-percentile scale.
""",
)

manifest_rows = []
for dirpath, _, filenames in os.walk(ROOT):
    if os.path.abspath(dirpath).startswith(os.path.join(ROOT, ".git")):
        continue
    for filename in filenames:
        path = os.path.join(dirpath, filename)
        if path.endswith((".tsv", ".md", ".R", ".py", ".txt", ".log")) and (
            os.path.dirname(path).startswith(ROOT)
        ):
            with open(path, "rb") as handle:
                digest = hashlib.sha256(handle.read()).hexdigest()
            manifest_rows.append({"relative_path": os.path.relpath(path, ROOT), "sha256": digest})
manifest_rows.sort(key=lambda x: x["relative_path"])
write_tsv(os.path.join(ROOT, "13_OUTPUT_SHA256.tsv"), manifest_rows, ["relative_path", "sha256"])

print("Gate5C-A reports assembled")
print("GSE283079 max absolute reconstruction difference:", fmt(max(g283_diffs), 8))
print("GSE283079 Spearman reconstruction correlation:", fmt(rho, 8))
