# OA–RA cross-disease projection

This repository is a traceable code and frozen-input archive for the study
**Study-source-sensitive immune associations of a rheumatoid arthritis–derived
transcriptional score in osteoarthritis synovium**.

## Scope

The archive preserves the analysis scripts, frozen programme definitions,
small derived inputs, figure-generation code, and software records that were
located in the local project at archive time. It does not contain raw GEO/SRA
files, FASTQ files, large expression matrices, controlled-access ImmPort data,
credentials, cookies, or private clinical records.

The RA-up and RA-down lists are external RA-derived reference programmes. This
archive does not support calling them validated RA-specific biomarkers, a
causal mechanism, or a stable OA molecular subtype.

## Repository map

- `01_RA_Reference/` — Stage 0–1 audits, RA reference construction source, and
  provenance records.
- `02_RNAseq_Processing/` — GSE283079 reconstruction and technical QC scripts.
- `03_Programme_Scoring/` — frozen Stage 2C scoring and validation.
- `04_Cross_Cohort_Analysis/` — cross-cohort analysis assets, where present.
- `05_Meta_Analysis/` — source-aware and sensitivity scripts.
- `06_Disease_Specificity/` — GSE36700 disease-specificity scripts.
- `07_Single_Cell_Analysis/` — only publicly archivable single-cell support
  code; restricted/local-path Gate 4D/4E scripts are explicitly excluded.
- `08_Score_Decomposition/` — directional decomposition source.
- `09_Figure_Generation/` — main, supplementary, and graphical-abstract
  display-generation code and plot-ready inputs.
- `10_Supplementary_Analyses/` — frozen supplementary source tables and
  bounded validation support.
- `config/`, `reference_gene_lists/`, `example_inputs/`, `environments/` —
  small inputs, frozen lists, configuration, and version records.

## Reproducibility status

This is a **traceable release archive**, not a claim of one-command,
end-to-end reproduction on an external machine. The complete 41-run RNA-seq
reconstruction requires public raw data, the GENCODE v47/Salmon reference,
local tools, and path-specific metadata that are intentionally not bundled.
Some historical Gate 3–5 scripts remain conditional on the original project
layout and are not independently re-executed here. See
`documentation/REPRODUCIBILITY_STATUS.md` and
`documentation/DATA_REQUIREMENTS.md`.

## Reproduction principle

Use the supplied frozen lists and small source tables as read-only references.
Obtain public raw data from the original repositories, verify accession and
sample mapping, and record tool versions before running any script. Do not
commit raw data, restricted data, API keys, local absolute paths, or generated
private clinical files.

## Citation and licence

Citation metadata are provided in `CITATION.cff`. The licence is intentionally
left for author confirmation in `LICENSE_REVIEW_REQUIRED.md`; no licence is
asserted by this archive.

## Static checks

The archive was assembled without running the biological analyses. Static
syntax and security checks are recorded in `documentation/SECURITY_CHECK.md`.
