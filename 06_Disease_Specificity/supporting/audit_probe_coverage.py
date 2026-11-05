import csv
import gzip
from collections import defaultdict
from pathlib import Path

base = Path("ANALYSIS_GATE3B_2026-10-30")
matrix = base / "geo_cache" / "GSE36700_series_matrix.txt.gz"
annot = base / "geo_cache" / "GPL570.annot.gz"
up_file = Path("结果/阶段1/frozen_ra_reference_up_genes.txt")
down_file = Path("结果/阶段1/frozen_ra_reference_down_genes.txt")

feature_ids = set()
with gzip.open(matrix, "rt", encoding="utf-8", errors="replace") as handle:
    in_table = False
    for raw in handle:
        if raw.startswith("!series_matrix_table_begin"):
            in_table = True
            next(handle)
            continue
        if in_table:
            if raw.startswith("!series_matrix_table_end"):
                break
            row = next(csv.reader([raw.rstrip("\n")], delimiter="\t"))
            if row and row[0] != "ID_REF":
                feature_ids.add(row[0])

mapping = defaultdict(list)
with gzip.open(annot, "rt", encoding="utf-8", errors="replace") as handle:
    in_table = False
    for raw in handle:
        if raw.startswith("!platform_table_begin"):
            in_table = True
            header = next(csv.reader([next(handle).rstrip("\n")], delimiter="\t"))
            col = {name: i for i, name in enumerate(header)}
            continue
        if in_table:
            if raw.startswith("!platform_table_end"):
                break
            row = next(csv.reader([raw.rstrip("\n")], delimiter="\t"))
            if len(row) <= max(col.values()):
                continue
            probe = row[col["ID"]]
            symbol = row[col["Gene symbol"]].strip()
            if not symbol or symbol in {"---", "NA"}:
                continue
            for token in symbol.replace("///", "//").split("//"):
                token = token.strip()
                if token and token not in {"---", "NA"}:
                    mapping[token].append(probe)

def read_genes(path):
    return [x.strip() for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]

records = []
for direction, path in (("up", up_file), ("down", down_file)):
    for gene in read_genes(path):
        candidates = sorted(set(mapping.get(gene, [])))
        present = [x for x in candidates if x in feature_ids]
        if not candidates:
            status = "no_gpl570_symbol_match"
        elif not present:
            status = "gpl570_match_but_not_matrix_feature"
        elif len(present) == 1:
            status = "one_probe_candidate"
        else:
            status = "multiple_probe_candidates_rule_not_locked"
        records.append({
            "direction": direction,
            "gene": gene,
            "gpl570_probe_candidates": len(candidates),
            "matrix_probe_candidates": len(present),
            "probe_ids": ";".join(present),
            "mapping_status": status,
        })

with (base / "02_PROBE_GENE_COVERAGE.tsv").open("w", encoding="utf-8", newline="") as handle:
    fields = list(records[0])
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)

print(f"matrix_features={len(feature_ids)}")
for direction in ("up", "down"):
    subset = [r for r in records if r["direction"] == direction]
    usable = sum(r["matrix_probe_candidates"] != 0 for r in subset)
    unique = sum(r["mapping_status"] == "one_probe_candidate" for r in subset)
    print(f"{direction}_genes={len(subset)} usable={usable} unique_probe={unique}")
