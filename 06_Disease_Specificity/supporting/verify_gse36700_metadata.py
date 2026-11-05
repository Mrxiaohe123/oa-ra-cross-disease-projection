import csv
import gzip
import hashlib
import re
from pathlib import Path

base = Path("ANALYSIS_GATE3B_2026-10-30")
matrix_path = base / "geo_cache" / "GSE36700_series_matrix.txt.gz"
out_path = base / "01_GSE36700_SAMPLE_METADATA.tsv"

rows = {}
sample_order = []
table_header = None

with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as handle:
    for raw in handle:
        if raw.startswith("!Sample_"):
            values = next(csv.reader([raw.rstrip("\n")], delimiter="\t"))
            key = values[0].replace("!", "", 1)
            rows.setdefault(key, []).append(values[1:])
        elif raw.startswith('"ID_REF"'):
            values = next(csv.reader([raw.rstrip("\n")], delimiter="\t"))
            table_header = values[1:]
            sample_order = table_header
            break

def one(key, i):
    vals = rows.get(key, [])
    if not vals:
        return ""
    return vals[0][i] if i < len(vals[0]) else ""

def characteristics(i):
    out = {}
    for vals in rows.get("Sample_characteristics_ch1", []):
        if i >= len(vals):
            continue
        value = vals[i]
        if ":" in value:
            k, v = value.split(":", 1)
            out[k.strip().lower()] = v.strip()
    return out

def classify(title):
    text = title.upper()
    if text.startswith("RA"):
        return "RA"
    if text.startswith("OA"):
        return "OA"
    if text.startswith("SLE"):
        return "SLE"
    if text.startswith("MIC"):
        return "MIC"
    if text.startswith("SA"):
        return "SA"
    return "UNKNOWN"

fields = [
    "sample_index", "gsm", "title", "disease_from_title", "disease_from_characteristics",
    "source_name", "tissue", "age", "gender", "treatment", "platform", "sample_row_count",
    "reanalyzed_gsm", "supplementary_files"
]

with out_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for i, gsm in enumerate(sample_order):
        title = one("Sample_title", i)
        chars = characteristics(i)
        relation = one("Sample_relation", i)
        reanalyzed = re.sub(r"^Reanalyzed by:\s*", "", relation)
        suppl = " | ".join(vals[i] for vals in rows.get("Sample_supplementary_file", []) if i < len(vals))
        writer.writerow({
            "sample_index": i + 1,
            "gsm": gsm,
            "title": title,
            "disease_from_title": classify(title),
            "disease_from_characteristics": chars.get("disease", ""),
            "source_name": one("Sample_source_name_ch1", i),
            "tissue": chars.get("tissue", ""),
            "age": chars.get("age", ""),
            "gender": chars.get("gender", ""),
            "treatment": chars.get("treatment", ""),
            "platform": one("Sample_platform_id", i),
            "sample_row_count": one("Sample_data_row_count", i),
            "reanalyzed_gsm": reanalyzed,
            "supplementary_files": suppl,
        })

sha = hashlib.sha256(matrix_path.read_bytes()).hexdigest()
with (base / "gse36700_metadata_inventory.tsv").open("w", encoding="utf-8") as handle:
    handle.write("item\tvalue\n")
    handle.write(f"matrix_path\t{matrix_path}\n")
    handle.write(f"matrix_sha256\t{sha}\n")
    handle.write(f"sample_count\t{len(sample_order)}\n")
    handle.write("platform\tGPL570\n")
    handle.write("expression_source\tGEO processed series matrix; no raw CEL downloaded\n")

print(f"sample_count={len(sample_order)}")
print(f"matrix_sha256={sha}")
print(f"output={out_path}")
