import csv
import gzip
import itertools
import math
import sys
from pathlib import Path
from statistics import mean, stdev

base = Path("ANALYSIS_GATE3B_RESUME")
matrix_path = Path(sys.argv[1]) if len(sys.argv) > 1 else base / "gse36700_processed_gene_expression.tsv.gz"
output_path = Path(sys.argv[2]) if len(sys.argv) > 2 else base / "independent_check_scores.tsv"
meta_path = Path("ANALYSIS_GATE3B_2026-10-30/01_GSE36700_SAMPLE_METADATA.tsv")
up = set(Path("结果/阶段1/frozen_ra_reference_up_genes.txt").read_text().split())
down = set(Path("结果/阶段1/frozen_ra_reference_down_genes.txt").read_text().split())

with meta_path.open(encoding="utf-8") as handle:
    meta = list(csv.DictReader(handle, delimiter="\t"))
meta.sort(key=lambda row: int(row["sample_index"]))
labels = [row["disease_from_title"] for row in meta]
ra_idx = [i for i, x in enumerate(labels) if x == "RA"]
oa_idx = [i for i, x in enumerate(labels) if x == "OA"]

up_sum = [0.0] * len(labels)
down_sum = [0.0] * len(labels)
up_n = 0
down_n = 0

with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
    reader = csv.reader(handle, delimiter="\t")
    header = next(reader)
    for row in reader:
        gene = row[0]
        if gene not in up and gene not in down:
            continue
        values = [float(x) for x in row[1:]]
        if len(values) != len(labels):
            raise RuntimeError(f"sample count mismatch for {gene}")
        mu = mean(values)
        sd = stdev(values)
        if not math.isfinite(sd) or sd == 0:
            continue
        z = [(x - mu) / sd for x in values]
        if gene in up:
            up_n += 1
            up_sum = [a + b for a, b in zip(up_sum, z)]
        if gene in down:
            down_n += 1
            down_sum = [a + b for a, b in zip(down_sum, z)]

scores = [(up_sum[i] / up_n) - (down_sum[i] / down_n) for i in range(len(labels))]
ra = [scores[i] for i in ra_idx]
oa = [scores[i] for i in oa_idx]
delta = mean(ra) - mean(oa)
values = ra + oa
perm_deltas = []
for idx in itertools.combinations(range(len(values)), len(ra)):
    chosen = set(idx)
    other = [i for i in range(len(values)) if i not in chosen]
    perm_deltas.append(mean(values[i] for i in idx) - mean(values[i] for i in other))
p_exact = sum(abs(x) >= abs(delta) for x in perm_deltas) / len(perm_deltas)

with output_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["check", "value"])
    writer.writerow(["up_available", up_n])
    writer.writerow(["down_available", down_n])
    writer.writerow(["primary_delta", f"{delta:.15g}"])
    writer.writerow(["primary_p_exact", f"{p_exact:.15g}"])
    writer.writerow(["n_permutations", len(perm_deltas)])
    writer.writerow(["implementation", "Python stdlib; independent from R implementation"])

print(f"up_available={up_n}")
print(f"down_available={down_n}")
print(f"primary_delta={delta:.15g}")
print(f"primary_p_exact={p_exact:.15g}")
print(f"n_permutations={len(perm_deltas)}")
