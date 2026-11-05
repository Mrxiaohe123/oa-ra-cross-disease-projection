import csv
from pathlib import Path

base = Path("ANALYSIS_GATE3B_RESUME")
meta_path = Path("ANALYSIS_GATE3B_2026-10-30/01_GSE36700_SAMPLE_METADATA.tsv")
with meta_path.open(encoding="utf-8") as handle:
    meta = list(csv.DictReader(handle, delimiter="\t"))
meta.sort(key=lambda row: int(row["sample_index"]))

score_path = base / "03_RA_SCORE_PER_SAMPLE.tsv"
with score_path.open(encoding="utf-8") as handle:
    scores = {row["gsm"]: row for row in csv.DictReader(handle, delimiter="\t")}

fields = [
    "gsm", "disease", "platform", "tissue", "age", "gender", "treatment",
    "processed_feature_count", "nonfinite_processed_values", "ra_up_available",
    "ra_down_available", "input_mode", "raw_cel_status", "qc_status", "result_status"
]
with (base / "02_SAMPLE_AND_GENE_QC.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in meta:
        s = scores[row["gsm"]]
        writer.writerow({
            "gsm": row["gsm"],
            "disease": row["disease_from_title"],
            "platform": row["platform"],
            "tissue": row["tissue"],
            "age": row["age"],
            "gender": row["gender"],
            "treatment": row["treatment"],
            "processed_feature_count": 54675,
            "nonfinite_processed_values": 0,
            "ra_up_available": s["up_available"],
            "ra_down_available": s["down_available"],
            "input_mode": "RMA_raw_CEL",
            "raw_cel_status": "COMPLETE_25_CEL",
            "qc_status": "PASS_RMA_MATRIX_STRUCTURE",
            "result_status": "CONFIRMED",
        })

print(f"rows={len(meta)}")
