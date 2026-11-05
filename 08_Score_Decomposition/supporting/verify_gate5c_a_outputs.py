#!/usr/bin/env python3
"""Independent structural checks for the Gate 5C-A output package."""

import csv
import math
import os
import sys


ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def num(row, key):
    return float(row[key])


required = [
    "00_EXECUTION_SUMMARY.md",
    "01_SCORE_DEFINITION_AND_RECONSTRUCTION.md",
    "02_SAMPLE_LEVEL_DIRECTIONAL_SCORES.tsv",
    "03_WITHIN_COHORT_DIRECTIONAL_STRUCTURE.tsv",
    "04_VARIANCE_AND_COVARIANCE_DECOMPOSITION.tsv",
    "05_CROSS_ACCESSION_DIRECTIONAL_STABILITY.tsv",
    "06_STUDY_ORIGIN_SENSITIVITY.md",
    "07_RA_OA_DIRECTIONAL_CONTRASTS.tsv",
    "08_GSE314080_DIRECTIONAL_AUDIT.md",
    "09_RA_DOWN_TECHNICAL_AND_COVERAGE_SENSITIVITY.tsv",
    "10_DIRECTIONAL_INCREMENT_EVIDENCE_MATRIX.tsv",
    "11_GATE5C_A_DECISION.md",
    "12_REPRODUCIBILITY_MANIFEST.md",
]
missing = [name for name in required if not os.path.exists(os.path.join(ROOT, name))]
if missing:
    raise SystemExit("missing required files: " + ", ".join(missing))

scores = read_tsv(os.path.join(ROOT, "02_SAMPLE_LEVEL_DIRECTIONAL_SCORES.tsv"))
g283 = [r for r in scores if r["cohort"] == "GSE283079" and r["group"] == "OA"]
if len(g283) != 36:
    raise SystemExit(f"expected 36 GSE283079 OA records, found {len(g283)}")
if any(not math.isfinite(num(r, "S_additive")) for r in g283):
    raise SystemExit("non-finite GSE283079 OA additive score")
max_diff = max(abs(num(r, "score_difference")) for r in g283)
if max_diff >= 1e-12:
    raise SystemExit(f"reconstruction difference exceeds tolerance: {max_diff}")

decomp = read_tsv(os.path.join(ROOT, "04_VARIANCE_AND_COVARIANCE_DECOMPOSITION.tsv"))
residuals = [abs(num(r, "cov_sum_minus_var_s")) for r in decomp]
if max(residuals) >= 1e-10:
    raise SystemExit(f"covariance identity failed: max residual {max(residuals)}")

print("PASS")
print(f"required_files={len(required)}")
print(f"gse283079_oa_records={len(g283)}")
print(f"max_abs_reconstruction_difference={max_diff:.8g}")
print(f"max_covariance_identity_residual={max(residuals):.8g}")
