import hashlib
import csv
from pathlib import Path

base = Path("ANALYSIS_GATE3B_RESUME")
paths = [
    base / "run_gate3b_resume.R",
    base / "run_robustness_checks.py",
    base / "independent_check_scores.py",
    base / "02_SAMPLE_AND_GENE_QC.tsv",
    base / "03_RA_SCORE_PER_SAMPLE.tsv",
    base / "04_RA_OA_PRIMARY_RESULT.tsv",
    base / "05_NONRA_DISEASE_COMPARISONS.tsv",
    base / "06_NEGATIVE_CONTROLS.tsv",
    base / "gse36700_rma_gene_expression.tsv.gz",
    base / "gse36700_rma_probe_expression.tsv.gz",
    base / "independent_check_scores_rma.tsv",
    base / "rma_fixed_score_leave_one_out.tsv",
    base / "01_METHODS_AND_DEVIATIONS.md",
    base / "07_ROBUSTNESS_AND_LIMITATIONS.md",
    base / "08_CLAIM_EVIDENCE_ASSESSMENT.md",
    base / "09_GATE3B_SUMMARY.md",
    base / "matched_null_delta.rds",
    base / "matched_null_gene_sets.tsv.gz",
    base / "原始CEL/GSE36700_RAW.tar",
    base / "日志/analysis_sessionInfo.txt",
    base / "日志/rma_main.stdout.log",
    base / "日志/rma_main.stderr.log",
    base / "日志/MATCHED_NULL_IMPLEMENTATION_CORRECTION.md",
]

with (base / "10_REPRODUCIBILITY_MANIFEST.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["path", "exists", "bytes", "sha256"])
    for path in paths:
        if path.exists():
            h = hashlib.sha256()
            with path.open("rb") as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    h.update(block)
            writer.writerow([str(path), "YES", path.stat().st_size, h.hexdigest()])
        else:
            writer.writerow([str(path), "NO", "", ""])

print("manifest_written")
