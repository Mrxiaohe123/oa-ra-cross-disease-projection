options(stringsAsFactors = FALSE)

out_dir <- "ANALYSIS_GATE4_SC_INTAKE_PILOT_2026-10-30"
dataset_name <- if (length(commandArgs(trailingOnly = TRUE))) commandArgs(trailingOnly = TRUE)[1] else "GSE283080"
if (!dataset_name %in% c("GSE283080", "GSE248453")) stop("Unsupported dataset: ", dataset_name)
result_prefix <- tolower(dataset_name)
data_dir <- file.path(out_dir, "数据", dataset_name)
log_dir <- file.path(out_dir, "日志")
result_dir <- file.path(out_dir, "结果")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(Matrix))

up_genes <- unique(trimws(readLines("结果/阶段1/frozen_ra_reference_up_genes.txt")))
down_genes <- unique(trimws(readLines("结果/阶段1/frozen_ra_reference_down_genes.txt")))
up_genes <- up_genes[nzchar(up_genes)]
down_genes <- down_genes[nzchar(down_genes)]

if (dataset_name == "GSE283080") {
  sample_info <- data.frame(
    gsm = c("GSM8655601", "GSM8655602", "GSM8655603", "GSM8655604"),
    sample_label = c("Infla1", "Infla2", "Fibro1", "Fibro2"),
    oa_context = c("inflammatory", "inflammatory", "fibrotic", "fibrotic"),
    donor_unit = c("GSM8655601", "GSM8655602", "GSM8655603", "GSM8655604"),
    tissue = "knee synovium", disease = "OA",
    study_role = "discovery_localization_not_external_validation",
    stringsAsFactors = FALSE
  )
} else {
  sample_info <- data.frame(
    gsm = paste0("GSM", 7914562:7914569),
    sample_label = c("DK1_low", "DK2_high", "DK3_low", "DK4_low", "DK5_high", "DK6_high", "DK7_high", "DK8_low"),
    oa_context = c("low_pain", "high_pain", "low_pain", "low_pain", "high_pain", "high_pain", "high_pain", "low_pain"),
    donor_unit = paste0("GSM", 7914562:7914569),
    tissue = "knee synovium", disease = "OA",
    study_role = "independent_OA_pain_context_validation",
    stringsAsFactors = FALSE
  )
}

marker_sets <- list(
  fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "THY1", "FAP", "COL3A1"),
  myeloid = c("LST1", "TYROBP", "FCER1G", "CTSS", "LYZ", "CD68", "CTSD"),
  t_cell = c("CD3D", "CD3E", "TRBC1", "IL7R", "LTB", "CD2"),
  b_cell = c("CD79A", "MS4A1", "CD37", "CD74", "HLA-DRA", "CD79B", "CD37"),
  endothelial = c("EMCN", "PECAM1", "VWF", "KDR", "ESAM", "ENG"),
  pericyte = c("RGS5", "MCAM", "CSPG4", "PDGFRB", "DES"),
  mast = c("KIT", "MS4A2", "CPA3", "TPSAB1"),
  nk_cell = c("NKG7", "GNLY", "PRF1", "GZMB", "KLRD1"),
  dendritic = c("FCER1A", "CD1C", "CLEC10A", "CST3"),
  monocyte = c("LYZ", "S100A8", "S100A9", "FCN1", "CTSS"),
  macrophage = c("LST1", "TYROBP", "FCER1G", "CD68", "MSR1", "C1QA", "C1QB")
)

read_tenx <- function(prefix) {
  feature_path <- file.path(data_dir, paste0(prefix, "_features.tsv.gz"))
  barcode_path <- file.path(data_dir, paste0(prefix, "_barcodes.tsv.gz"))
  matrix_path <- file.path(data_dir, paste0(prefix, "_matrix.mtx.gz"))
  if (!all(file.exists(c(feature_path, barcode_path, matrix_path)))) {
    stop("Missing 10X file for ", prefix)
  }
  features <- read.delim(gzfile(feature_path), header = FALSE, sep = "\t",
                         quote = "", comment.char = "", stringsAsFactors = FALSE)
  barcodes <- readLines(gzfile(barcode_path), warn = FALSE)
  mat <- as(readMM(gzfile(matrix_path)), "dgCMatrix")
  if (nrow(mat) != nrow(features) || ncol(mat) != length(barcodes)) {
    stop("Matrix dimension mismatch for ", prefix)
  }
  gene_id <- as.character(features[[1]])
  gene_symbol <- if (ncol(features) >= 2L) as.character(features[[2]]) else gene_id
  gene_symbol[is.na(gene_symbol) | gene_symbol == ""] <- gene_id[is.na(gene_symbol) | gene_symbol == ""]
  list(mat = mat, gene_id = gene_id, gene_symbol = gene_symbol, barcodes = barcodes,
       feature_count = nrow(features), cell_count = ncol(mat))
}

calculate_rank_score <- function(mat, gene_symbol, gene_set, max_rank = 1500L) {
  target_rows <- which(gene_symbol %in% gene_set)
  available_genes <- unique(gene_symbol[target_rows])
  scores <- numeric(ncol(mat))
  detected <- integer(ncol(mat))
  if (!length(target_rows)) {
    return(list(score = scores, detected = detected, available_gene_count = 0L,
                target_row_count = 0L))
  }
  target_flag <- logical(length(gene_symbol))
  target_flag[target_rows] <- TRUE
  for (cell_index in seq_len(ncol(mat))) {
    start_index <- mat@p[cell_index] + 1L
    end_index <- mat@p[cell_index + 1L]
    if (start_index > end_index) next
    rows <- mat@i[start_index:end_index] + 1L
    values <- mat@x[start_index:end_index]
    order_index <- order(-values, rows)
    top_n <- min(max_rank, length(order_index))
    top_order <- order_index[seq_len(top_n)]
    top_rows <- rows[top_order]
    hits <- target_flag[top_rows]
    if (any(hits)) {
      ranks <- seq_len(top_n)[hits]
      scores[cell_index] <- sum((max_rank - ranks + 1) / max_rank) / length(available_genes)
      detected[cell_index] <- length(unique(gene_symbol[top_rows[hits]]))
    }
  }
  list(score = scores, detected = detected, available_gene_count = length(available_genes),
       target_row_count = length(target_rows))
}

calculate_marker_scores <- function(mat, gene_symbol, lib_size, marker_sets) {
  scores <- matrix(NA_real_, nrow = ncol(mat), ncol = length(marker_sets),
                   dimnames = list(NULL, names(marker_sets)))
  available <- integer(length(marker_sets))
  names(available) <- names(marker_sets)
  for (marker_name in names(marker_sets)) {
    markers <- marker_sets[[marker_name]]
    rows <- which(gene_symbol %in% markers)
    available[marker_name] <- length(unique(gene_symbol[rows]))
    if (length(rows)) {
      values <- Matrix::colSums(mat[rows, , drop = FALSE]) / lib_size * 1e4
      scores[, marker_name] <- log1p(as.numeric(values) / length(rows))
    }
  }
  list(scores = scores, available = available)
}

qc_rows <- list()
cell_rows <- list()
celltype_rows <- list()
donor_rows <- list()

for (sample_index in seq_len(nrow(sample_info))) {
  info <- sample_info[sample_index, , drop = FALSE]
  prefix <- paste0(info$gsm, "_", info$sample_label)
  x <- read_tenx(prefix)
  mat <- x$mat
  gene_symbol <- x$gene_symbol
  lib_size <- Matrix::colSums(mat)
  n_features <- Matrix::colSums(mat > 0)
  mito_rows <- grepl("^(MT-|MT\\.)", toupper(gene_symbol))
  mito_counts <- if (any(mito_rows)) Matrix::colSums(mat[mito_rows, , drop = FALSE]) else rep(0, ncol(mat))
  pct_mito <- ifelse(lib_size > 0, 100 * mito_counts / lib_size, NA_real_)
  keep <- n_features >= 200 & lib_size >= 500 & n_features <= 10000 & pct_mito <= 20

  rank_up <- calculate_rank_score(mat[, keep, drop = FALSE], gene_symbol, up_genes)
  rank_down <- calculate_rank_score(mat[, keep, drop = FALSE], gene_symbol, down_genes)
  marker <- calculate_marker_scores(mat[, keep, drop = FALSE], gene_symbol, lib_size[keep], marker_sets)
  marker_matrix <- marker$scores
  top_type <- apply(marker_matrix, 1, function(x) {
    if (all(is.na(x))) return("unassigned")
    names(x)[which.max(x)]
  })
  top_value <- apply(marker_matrix, 1, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
  sorted_values <- t(apply(marker_matrix, 1, function(x) sort(x, decreasing = TRUE, na.last = NA)))
  second_value <- apply(sorted_values, 1, function(x) if (length(x) >= 2L) x[2] else 0)
  marker_confidence <- ifelse(is.na(top_value) | top_value < 0.1 | top_value < 1.25 * (second_value + 1e-8),
                              "low_confidence", "exploratory_marker_label")
  cell_type <- ifelse(marker_confidence == "low_confidence", "unassigned_low_confidence", top_type)
  composite <- rank_up$score - rank_down$score

  qc_rows[[sample_index]] <- data.frame(
    gsm = info$gsm, sample_label = info$sample_label, oa_context = info$oa_context,
    disease = info$disease, tissue = info$tissue, donor_unit = info$donor_unit,
    feature_count = x$feature_count, raw_cell_count = x$cell_count,
    kept_cell_count = sum(keep), kept_fraction = mean(keep),
    median_total_counts = median(lib_size), median_detected_genes = median(n_features),
    median_mito_percent = median(pct_mito, na.rm = TRUE),
    ra_up_genes_available = rank_up$available_gene_count,
    ra_down_genes_available = rank_down$available_gene_count,
    ra_up_gene_rows = rank_up$target_row_count,
    ra_down_gene_rows = rank_down$target_row_count,
    max_rank = 1500L, qc_rule = "n_features 200-10000; counts >=500; mt <=20%",
    qc_status = ifelse(sum(keep) > 0, "PASS_FOR_PILOT", "FAIL_NO_CELLS_AFTER_FIXED_QC"),
    annotation_status = "EXPLORATORY_MARKER_MAX_NO_AUTHOR_CELL_LABELS",
    stringsAsFactors = FALSE
  )

  cell_rows[[sample_index]] <- data.frame(
    gsm = info$gsm, sample_label = info$sample_label, oa_context = info$oa_context,
    donor_unit = info$donor_unit, barcode = x$barcodes[keep],
    total_counts = lib_size[keep], detected_genes = n_features[keep],
    mito_percent = pct_mito[keep], ra_up_rank_score = rank_up$score,
    ra_down_rank_score = rank_down$score, ra_composite_rank_score = composite,
    ra_up_detected_genes = rank_up$detected, ra_down_detected_genes = rank_down$detected,
    cell_type = cell_type, marker_confidence = marker_confidence,
    stringsAsFactors = FALSE
  )

  for (cell_type_name in unique(cell_type)) {
    selected <- cell_type == cell_type_name
    celltype_rows[[length(celltype_rows) + 1L]] <- data.frame(
      gsm = info$gsm, sample_label = info$sample_label, oa_context = info$oa_context,
      donor_unit = info$donor_unit, cell_type = cell_type_name,
      n_cells = sum(selected),
      ra_up_mean = mean(rank_up$score[selected]), ra_up_median = median(rank_up$score[selected]),
      ra_down_mean = mean(rank_down$score[selected]), ra_down_median = median(rank_down$score[selected]),
      ra_composite_mean = mean(composite[selected]), ra_composite_median = median(composite[selected]),
      ra_up_detected_mean = mean(rank_up$detected[selected]), ra_down_detected_mean = mean(rank_down$detected[selected]),
      annotation_status = "EXPLORATORY_MARKER_MAX_NO_AUTHOR_CELL_LABELS",
      stringsAsFactors = FALSE
    )
  }

  donor_rows[[sample_index]] <- data.frame(
    dataset = dataset_name, gsm = info$gsm, donor_unit = info$donor_unit,
    disease = info$disease, oa_context = info$oa_context, tissue = info$tissue,
    n_cells = sum(keep), ra_up_score_mean = mean(rank_up$score),
    ra_down_score_mean = mean(rank_down$score), ra_composite_score_mean = mean(composite),
    ra_up_score_median = median(rank_up$score), ra_down_score_median = median(rank_down$score),
    ra_composite_score_median = median(composite), validation_role = "OA_localization_only",
    status = "EXPLORATORY_NOT_INDEPENDENT_RA_OA_VALIDATION",
    stringsAsFactors = FALSE
  )
}

write.table(do.call(rbind, qc_rows), file.path(result_dir, paste0(result_prefix, "_qc_and_coverage.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, cell_rows), file.path(result_dir, paste0(result_prefix, "_cell_scores.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, celltype_rows), file.path(result_dir, paste0(result_prefix, "_celltype_programme_pilot.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, donor_rows), file.path(result_dir, paste0(result_prefix, "_donor_pseudobulk_summary.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(log_dir, paste0(result_prefix, "_pilot_sessionInfo.txt")))
cat(dataset_name, " pilot completed\n")
