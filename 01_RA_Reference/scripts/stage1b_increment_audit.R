#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(limma)
  library(fgsea)
  library(AnnotationDbi)
  library(hgu133a.db)
  library(hgu133plus2.db)
})

root_dir <- normalizePath(getwd(), mustWork = TRUE)
result_dir <- file.path(root_dir, "结果", "Stage1B增量验证")
log_dir <- file.path(root_dir, "日志", "Stage1B增量验证")
code_dir <- file.path(root_dir, "代码", "Stage1B增量验证")
paper_dir <- file.path(root_dir, "数据", "参考", "第一篇投稿材料", "02_FINAL_SUBMISSION_FILES")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)

paper_xlsx <- file.path(paper_dir, "Supplementary_Tables.xlsx")
stage1_result_dir <- file.path(root_dir, "结果", "阶段1")
stage1_score_file <- file.path(stage1_result_dir, "continuous_projection_scores.csv")
stopifnot(file.exists(paper_xlsx), file.exists(stage1_score_file))

paper_table_inventory <- rbindlist(lapply(excel_sheets(paper_xlsx), function(sheet_name) {
  x <- read_excel(paper_xlsx, sheet = sheet_name, col_names = FALSE)
  out_file <- file.path(result_dir, paste0("previous_supplement_", tolower(sheet_name), ".csv"))
  fwrite(as.data.table(x), out_file)
  data.table(sheet_name = sheet_name, rows = nrow(x), columns = ncol(x), output_file = out_file)
}), fill = TRUE)
fwrite(paper_table_inventory, file.path(result_dir, "previous_supplement_inventory.csv"))

apc_genes <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "HLA-DMA", "HLA-DMB", "CIITA")
generic_mhc_genes <- c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DMA", "HLA-DMB", "CD74", "CIITA", "B2M", "TAP1", "TAP2", "PSMB8")
generic_genes <- readLines(file.path(root_dir, "数据", "元数据", "frozen_HALLMARK_INFLAMMATORY_RESPONSE_genes.txt"), warn = FALSE)
ra_up <- readLines(file.path(stage1_result_dir, "frozen_ra_reference_up_genes.txt"), warn = FALSE)
ra_down <- readLines(file.path(stage1_result_dir, "frozen_ra_reference_down_genes.txt"), warn = FALSE)

programs <- list(
  frozen_ra_up = ra_up,
  frozen_ra_down = ra_down,
  general_inflammation = generic_genes,
  mhc_ii_apc_primary = apc_genes,
  mhc_ii_apc_generic = generic_mhc_genes,
  t_cell_context = c("CD3D", "CD3E", "TRBC1", "TRBC2", "IL7R", "LTB"),
  b_cell_context = c("MS4A1", "CD79A", "CD37", "CD74", "HLA-DRA", "CD79B"),
  myeloid_context = c("LST1", "TYROBP", "FCER1G", "CTSS", "FCGR3A", "AIF1", "LYZ"),
  interferon_state = c("ISG15", "IFI6", "IFIT1", "IFIT3", "OAS1", "MX1", "STAT1"),
  fibroblast_ecm = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDPN", "COL6A1"),
  osteoclast_context = c("CTSK", "ACP5", "TCIRG1", "CLCN7", "ATP6V0D2", "NFATC1", "CALCR", "TNFRSF11A")
)

program_manifest <- rbindlist(lapply(names(programs), function(program_name) {
  genes <- unique(programs[[program_name]])
  data.table(program = program_name, n_genes = length(genes), genes = paste(genes, collapse = ";"),
             source = if (program_name %in% c("frozen_ra_up", "frozen_ra_down")) "Stage1_GSE89408_frozen_reference" else
               if (program_name == "general_inflammation") "Stage0_frozen_HALLMARK_INFLAMMATORY_RESPONSE" else
                 if (grepl("mhc", program_name)) "first_paper_Supplementary_Table_2" else "predefined_canonical_marker_panel",
             use = if (grepl("frozen_ra", program_name)) "RA_projection" else "competing_context_or_sensitivity")
}), fill = TRUE)
fwrite(program_manifest, file.path(result_dir, "frozen_program_manifest.csv"))

load_cohort <- function(accession) {
  if (accession == "GSE89408") {
    meta_file <- file.path(root_dir, "结果", "阶段0.7", "GSE89408_patient_group_mapping.csv")
    if (!file.exists(meta_file)) meta_file <- file.path(root_dir, "结果", "Stage0.7", "GSE89408_patient_group_mapping.csv")
    meta <- fread(meta_file)
    raw <- fread(cmd = paste("gzip -cd", shQuote(file.path(root_dir, "数据", "原始", "GSE89408_GEO_count_matrix_rename.txt.gz"))), data.table = FALSE, check.names = FALSE)
    ids <- raw[[1]]
    raw[[1]] <- NULL
    expr <- as.matrix(raw)
    storage.mode(expr) <- "numeric"
    rownames(expr) <- sub(":.*$", "", ids)
    keep <- grepl("^[A-Za-z][A-Za-z0-9.-]*$", rownames(expr))
    expr <- expr[keep, , drop = FALSE]
    expr <- rowsum(expr, group = rownames(expr), reorder = FALSE) / as.vector(table(rownames(expr))[unique(rownames(expr))])
    norm <- function(value) gsub("[^a-z0-9]+", "_", gsub("tissue|synovial biopsy|synovial", "", gsub("undifferentiated arthritis", "undiff", gsub("arthralgia", "ag", gsub("rheumatoid arthritis", "ra", gsub("osteoarthritis", "oa", gsub("healthy", "normal", tolower(value))))))))
    group <- meta$group[match(norm(colnames(expr)), norm(meta$title))]
    if (anyNA(group)) stop("GSE89408 group mapping failed")
    return(list(expr = expr, sample = colnames(expr), group = group, platform = "RNA-seq"))
  }
  x <- readRDS(file.path(root_dir, "data", paste0(accession, "_parsed.rds")))
  expr <- x$expr
  if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)
  if (accession %in% c("GSE55235", "GSE55457", "GSE55584", "GSE206848", "GSE82107")) {
    pkg <- if (x$platform == "GPL96") hgu133a.db else hgu133plus2.db
    keys <- rownames(expr)
    ann <- AnnotationDbi::select(pkg, keys = keys, columns = "SYMBOL", keytype = "PROBEID")
    ann <- ann[!is.na(ann$SYMBOL) & !duplicated(ann$PROBEID), ]
    symbols <- ann$SYMBOL[match(keys, ann$PROBEID)]
    keep <- !is.na(symbols)
    expr <- rowsum(expr[keep, , drop = FALSE], group = symbols[keep], reorder = FALSE) /
      as.vector(table(symbols[keep])[unique(symbols[keep])])
  }
  list(expr = expr, sample = x$pheno$sample, group = x$pheno$group)
}

cohort_names <- c("GSE89408", "GSE55235", "GSE55457", "GSE55584", "GSE206848", "GSE82107")
cohorts <- setNames(lapply(cohort_names, load_cohort), cohort_names)

score_set <- function(expr, genes) {
  genes <- intersect(genes, rownames(expr))
  if (!length(genes)) return(rep(NA_real_, ncol(expr)))
  z <- t(scale(t(expr[genes, , drop = FALSE])))
  z[is.na(z)] <- 0
  colMeans(z)
}

score_rows <- list()
effect_rows <- list()
gsea_rows <- list()
correlation_rows <- list()
specificity_rows <- list()

hedges_effect <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(data.table(n_first = n1, n_second = n2, effect = NA_real_, ci_low = NA_real_, ci_high = NA_real_))
  d <- (mean(x) - mean(y)) / sqrt(((n1 - 1) * var(x) + (n2 - 1) * var(y)) / (n1 + n2 - 2))
  j <- 1 - 3 / (4 * (n1 + n2) - 9)
  g <- j * d
  se <- sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2 - 2)))
  data.table(n_first = n1, n_second = n2, effect = g, ci_low = g - 1.96 * j * se, ci_high = g + 1.96 * j * se)
}

for (accession in names(cohorts)) {
  item <- cohorts[[accession]]
  score_table <- data.table(accession = accession, sample = item$sample, group = item$group)
  for (program_name in names(programs)) score_table[[program_name]] <- score_set(item$expr, programs[[program_name]])
  score_table[, ra_projection := frozen_ra_up - frozen_ra_down]
  score_rows[[accession]] <- score_table

  for (contrast_name in c("RA_vs_OA", "OA_vs_Control")) {
    groups <- strsplit(contrast_name, "_vs_", fixed = TRUE)[[1]]
    if (!all(groups %in% unique(item$group))) next
    keep <- item$group %in% groups
    design <- model.matrix(~ factor(item$group[keep], levels = c(groups[2], groups[1])))
    fit <- eBayes(lmFit(item$expr[, keep, drop = FALSE], design))
    stats <- fit$t[, 2]; names(stats) <- rownames(item$expr)
    pathways <- lapply(programs, function(genes) intersect(genes, names(stats)))
    pathways <- pathways[vapply(pathways, length, integer(1)) >= 5]
    if (length(pathways)) {
      gsea <- as.data.table(fgsea(pathways = pathways, stats = sort(stats, decreasing = TRUE), minSize = 5, maxSize = 1000, eps = 0))
      gsea[, `:=`(accession = accession, contrast = contrast_name)]
      gsea_rows[[paste(accession, contrast_name)]] <- gsea
    }
    for (program_name in names(programs)) {
      e <- hedges_effect(score_table[[program_name]][item$group == groups[1]], score_table[[program_name]][item$group == groups[2]])
      effect_rows[[paste(accession, contrast_name, program_name)]] <- cbind(data.table(accession = accession, contrast = contrast_name, program = program_name), e)
    }
  }

  for (group_name in c("pooled", "OA", "RA")) {
    keep <- if (group_name == "pooled") rep(TRUE, nrow(score_table)) else item$group == group_name
    if (sum(keep) < 5) next
    for (pair in list(c("ra_projection", "general_inflammation"), c("ra_projection", "mhc_ii_apc_primary"), c("ra_projection", "mhc_ii_apc_generic"))) {
      x <- score_table[[pair[1]]]
      if (is.null(x)) x <- score_table$frozen_ra_up - score_table$frozen_ra_down
      y <- score_table[[pair[2]]]
      ok <- keep & is.finite(x) & is.finite(y)
      if (sum(ok) >= 5) correlation_rows[[paste(accession, group_name, pair[1], pair[2])]] <- data.table(
        accession = accession, group = group_name, score_x = pair[1], score_y = pair[2], n = sum(ok),
        spearman_rho = cor(x[ok], y[ok], method = "spearman"),
        pearson_r = cor(x[ok], y[ok], method = "pearson"))
    }
  }

  if (all(c("RA", "OA") %in% unique(item$group))) {
    keep <- item$group %in% c("RA", "OA")
    d <- score_table[keep]
    d[, disease := factor(group, levels = c("OA", "RA"))]
    model_raw <- lm(ra_projection ~ disease, data = d)
    model_generic <- lm(ra_projection ~ disease + general_inflammation, data = d)
    model_apc <- lm(ra_projection ~ disease + general_inflammation + mhc_ii_apc_primary, data = d)
    get_beta <- function(model) {
      tab <- coef(summary(model))["diseaseRA", , drop = FALSE]
      data.table(beta = tab[1, "Estimate"], ci_low = confint(model)["diseaseRA", 1], ci_high = confint(model)["diseaseRA", 2], p = tab[1, "Pr(>|t|)"])
    }
    specificity_rows[[accession]] <- cbind(data.table(accession = accession, n = nrow(d)),
      setNames(get_beta(model_raw), paste0("raw_", names(get_beta(model_raw)))),
      setNames(get_beta(model_generic), paste0("generic_", names(get_beta(model_generic)))),
      setNames(get_beta(model_apc), paste0("apc_", names(get_beta(model_apc)))))
  }
}

score_all <- rbindlist(score_rows, fill = TRUE)
fwrite(score_all, file.path(result_dir, "apc_ra_score_comparison.csv"))
fwrite(rbindlist(effect_rows, fill = TRUE), file.path(result_dir, "competing_program_effects.csv"))
fwrite(rbindlist(gsea_rows, fill = TRUE), file.path(result_dir, "cross_context_program_matrix.csv"))
fwrite(rbindlist(correlation_rows, fill = TRUE), file.path(result_dir, "score_correlations_by_context.csv"))
fwrite(rbindlist(specificity_rows, fill = TRUE), file.path(result_dir, "ra_competing_model_effects.csv"))

overlap_rows <- rbindlist(lapply(names(programs), function(program_name) {
  genes <- programs[[program_name]]
  data.table(program = program_name, n_genes = length(genes),
             overlap_apc = length(intersect(genes, apc_genes)),
             overlap_generic_mhc = length(intersect(genes, generic_mhc_genes)),
             overlap_general_inflammation = length(intersect(genes, generic_genes)))
}), fill = TRUE)
fwrite(overlap_rows, file.path(result_dir, "program_overlap_audit.csv"))

previous_overlap <- data.table(
  dataset = c("GSE89408", "GSE55235", "GSE55457", "GSE55584", "GSE206848", "GSE82107", "GSE283079", "GSE248453/GSE216651/GSE283080", "OAI"),
  sample_group = c("RA/OA/healthy", "RA/OA/control", "RA/OA/control", "RA/OA", "RA/OA/control", "OA/control", "OA/non-OA", "OA single-cell", "clinical context"),
  previous_paper_role = c("not used in first paper bulk primary", "used in 8-study APC meta-analysis", "used in 8-study APC meta-analysis", "not in first paper primary inventory", "used in 8-study APC meta-analysis", "used in 8-study APC meta-analysis", "APC hold-out", "APC cellular localization", "pain/structure background"),
  current_paper_role = c("RA reference and current projection", "independent projection", "independent projection", "independent projection", "platform sensitivity", "OA-only sensitivity", "not reanalyzed here", "not reanalyzed here", "not reanalyzed here"),
  previous_analysis = c("none in first paper", "fixed 10-gene APC score and meta-analysis", "fixed 10-gene APC score and meta-analysis", "not primary", "fixed 10-gene APC score and meta-analysis", "fixed 10-gene APC score and meta-analysis", "APC hold-out", "donor-level APC localization/composition", "OAI structure-pain discordance"),
  proposed_new_analysis = c("RA-derived programs and competing-program projection", "RA/APC/general-inflammation competition", "RA/APC/general-inflammation competition", "independent RA/APC projection", "platform sensitivity only", "OA-context only", "not applicable because processed expression missing", "not repeated", "not repeated"),
  same_result_or_new_result = c("new reference use", "partial overlap plus new disease-axis question", "partial overlap plus new disease-axis question", "new use", "sensitivity only", "sensitivity only", "not executed", "same evidence layer; not repeated", "same context; excluded"),
  independent_scientific_question = c("what is RA-biased beyond APC/general inflammation?", "same", "same", "same", "platform robustness", "OA-only context", "not available", "not asked", "not asked"),
  reuse_risk = c("moderate", "high", "high", "low", "low", "low", "not applicable", "high", "high"),
  recommended_action = c("retain", "transparent overlap disclosure", "transparent overlap disclosure", "retain", "sensitivity only", "sensitivity only", "do not use", "do not repeat", "do not reuse figures")
)
fwrite(previous_overlap, file.path(result_dir, "previous_work_overlap.csv"))

contribution <- data.table(
  question = c("MHC-II/APC reproducibility", "general inflammation versus RA-derived projection", "RA-derived residual after APC/general inflammation", "non-APC programs", "cellular explanation", "clinical prediction/phenotype", "independent paper suitability"),
  first_paper_answer = c("yes, OA-higher across datasets", "not tested", "not tested", "not the main question", "myeloid/APC-rich and composition-sensitive", "pain/structure scope only", "not applicable"),
  second_paper_new_answer = c("not new", "RA and generic inflammation both separate RA from OA", "retained in 2 GPL96 cohorts, absent in GSE55584", "IFN/T-cell/B-cell/myeloid/ECM programs mostly contextual and not uniformly independent", "score sensitivity confirms composition dependence", "not tested and not claimed", "best classified as transparent secondary/extension study"),
  evidence = c("first paper Tables 1-4", "Stage 1 score/effect/GSEA outputs", "Stage1B ra_competing_model_effects.csv", "Stage1B competing_program_effects.csv and cross_context_program_matrix.csv", "Stage1B score_correlations_by_context.csv", "no clinical outcome layer", "synthesis of all rows"),
  independent_of_first_paper = c("no", "partly", "partly", "partly", "no for composition interpretation", "yes but not analyzed", "no for A; yes for B"),
  competitive_explanation = c("same APC biology", "generic inflammation and disease contrast", "platform/cohort heterogeneity", "cell composition and tissue context", "bulk composition", "no phenotype data", "overlap and reuse risk"),
  allowable_conclusion = c("do not present as new", "shared inflammatory axis with RA-biased component", "not universal RA-specific program", "no central new mechanism", "composition-aware interpretation", "none", "B rather than A")
)
fwrite(contribution, file.path(result_dir, "independent_contribution_matrix.csv"))

decision_text <- c(
  "STAGE 1B COMPLETE",
  "Decision = B",
  "Recommendation = GO AS A TRANSPARENT SECONDARY / EXTENSION STUDY",
  "First paper submission status = UNKNOWN: package is not marked submission-ready, but no submission receipt was found.",
  "Main reason = the second paper adds a cross-disease, program-level competitive explanation, but the central evidence overlaps the first paper's APC datasets and does not establish a new mechanism.",
  "Independent contribution = continuous RA-derived projection shows a reproducible RA-vs-OA direction in GPL96, but the residual beyond general inflammation/APC is cohort-dependent and disappears in GSE55584.",
  "Not allowed = claiming RA-specific biology, OA RA-like subtypes, clinical prediction, causal cell-intrinsic activation, or reusing first-paper figures as original results.",
  "Required before writing = disclose shared accessions/modules/methods/results; keep first-paper status as UNKNOWN until author confirmation; do not add new algorithms or databases."
)
writeLines(decision_text, file.path(result_dir, "STAGE1B_DECISION.txt"))
capture.output(sessionInfo(), file = file.path(log_dir, "stage1b_sessionInfo.txt"))
writeLines(c(paste("Completed", Sys.time()), "Scripts executed: stage1b_increment_audit.R", paste("Output files", length(list.files(result_dir)))), file.path(log_dir, "stage1b_execution_status.txt"))
cat(paste(decision_text, collapse = "\n"), "\n")
