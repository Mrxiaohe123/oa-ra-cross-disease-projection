import csv
from pathlib import Path

base = Path("ANALYSIS_GATE3B_RESUME")
score_path = base / "03_RA_SCORE_PER_SAMPLE.tsv"
with score_path.open(encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

ra = [row for row in rows if row["disease"] == "RA"]
oa = [row for row in rows if row["disease"] == "OA"]
ra_values = [float(row["primary_score"]) for row in ra]
oa_values = [float(row["primary_score"]) for row in oa]

def mean(values):
    return sum(values) / len(values)

full_delta = mean(ra_values) - mean(oa_values)
out = []
for group_name, group_rows, other_values in [
    ("RA", ra, oa_values),
    ("OA", oa, ra_values),
]:
    for i, row in enumerate(group_rows):
        kept = [float(x["primary_score"]) for j, x in enumerate(group_rows) if j != i]
        delta = mean(kept) - mean(other_values) if group_name == "RA" else mean(other_values) - mean(kept)
        out.append({
            "excluded_group": group_name,
            "excluded_gsm": row["gsm"],
            "delta_ra_minus_oa": f"{delta:.15g}",
            "full_delta_ra_minus_oa": f"{full_delta:.15g}",
            "standardization": "fixed_25_sample_z_scores",
            "status": "EXPLORATORY_NOT_RESTANDARDIZED",
        })

with (base / "rma_fixed_score_leave_one_out.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)

print(f"full_delta={full_delta:.15g}")
print(f"loo_min={min(float(x['delta_ra_minus_oa']) for x in out):.15g}")
print(f"loo_max={max(float(x['delta_ra_minus_oa']) for x in out):.15g}")
