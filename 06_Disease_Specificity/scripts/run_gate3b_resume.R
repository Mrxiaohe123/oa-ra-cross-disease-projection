options(stringsAsFactors = FALSE)

out_dir <- "ANALYSIS_GATE3B_RESUME"
lib_dir <- file.path(out_dir, "独立R库")
.libPaths(c(normalizePath(lib_dir, mustWork = FALSE), .libPaths()))

suppressPackageStartupMessages({
  library(affy)
  library(Biobase)
  library(hgu133plus2cdf)
  library(limma)
  library(R.utils)
})

log_dir <- file.path(out_dir, "日志")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(log_dir, "analysis_sessionInfo.txt"))

raw_tar <- file.path(out_dir, "原始CEL", "GSE36700_RAW.tar")
cel_dir <- file.path(out_dir, "原始CEL", "解压")
dir.create(cel_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(raw_tar)) stop("RAW tar not found")

untar(raw_tar, exdir = cel_dir)
cel_files <- list.files(cel_dir, pattern = "\\.CEL(\\.gz)?$", recursive = TRUE,
                        full.names = TRUE, ignore.case = TRUE)
cel_gz_candidates <- cel_files[grepl("\\.gz$", cel_files, ignore.case = TRUE)]
cel_plain_candidates <- cel_files[!grepl("\\.gz$", cel_files, ignore.case = TRUE)]
if (length(cel_gz_candidates) == 25L) {
  cel_files <- cel_gz_candidates
} else if (length(cel_plain_candidates) == 25L) {
  cel_files <- cel_plain_candidates
} else {
  stop("Expected 25 CEL files, found compressed=", length(cel_gz_candidates),
       ", uncompressed=", length(cel_plain_candidates))
}

cel_gz <- cel_files[grepl("\\.gz$", cel_files, ignore.case = TRUE)]
if (length(cel_gz)) {
  for (f in cel_gz) {
    dest <- sub("\\.gz$", "", f, ignore.case = TRUE)
    if (!file.exists(dest)) {
      R.utils::gunzip(f, destname = dest, overwrite = FALSE, remove = FALSE,
                      skip = FALSE)
    }
  }
}
cel_files <- list.files(cel_dir, recursive = TRUE, full.names = TRUE,
                        ignore.case = TRUE)
cel_files <- cel_files[grepl("\\.CEL$", cel_files, ignore.case = TRUE) &
                       !grepl("\\.gz$", cel_files, ignore.case = TRUE)]
if (length(cel_files) != 25L) stop("Expected 25 decompressed CEL files, found ", length(cel_files))

meta_path <- file.path("ANALYSIS_GATE3B_2026-10-30", "01_GSE36700_SAMPLE_METADATA.tsv")
meta <- read.delim(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta[order(meta$sample_index), , drop = FALSE]
gsm_order <- meta$gsm
cel_by_gsm <- lapply(gsm_order, function(gsm) {
  hit <- cel_files[grepl(gsm, basename(cel_files), fixed = TRUE)]
  hit <- hit[grepl("\\.CEL$", hit, ignore.case = TRUE)]
  if (length(hit) != 1L) stop("GSM-to-CEL mapping not unique for ", gsm, ": ", paste(hit, collapse = ";"))
  hit
})
cel_by_gsm <- unlist(cel_by_gsm, use.names = FALSE)
write.table(data.frame(sample_index = seq_along(gsm_order), gsm = gsm_order,
                       cel_path = cel_by_gsm),
            file.path(out_dir, "cel_manifest.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

abatch <- ReadAffy(filenames = basename(cel_by_gsm),
                  celfile.path = dirname(cel_by_gsm[1]))
eset_probe <- rma(abatch, verbose = FALSE)
probe_expr <- exprs(eset_probe)
colnames(probe_expr) <- gsm_order
saveRDS(eset_probe, file.path(out_dir, "gse36700_rma_probe_expression.rds"))
gz <- gzfile(file.path(out_dir, "gse36700_rma_probe_expression.tsv.gz"), "wt")
write.table(probe_expr, gz, sep = "\t", quote = FALSE, col.names = NA)
close(gz)

annot_path <- file.path("ANALYSIS_GATE3B_2026-10-30", "geo_cache", "GPL570.annot.gz")
annot_lines <- readLines(gzfile(annot_path), warn = FALSE)
start <- which(annot_lines == "!platform_table_begin")
if (length(start) != 1L) stop("GPL570 annotation table marker not unique")
end <- which(seq_along(annot_lines) > start & grepl("^!platform_table_end", annot_lines))
end <- if (length(end)) end[1L] else length(annot_lines) + 1L
annot_text <- paste(annot_lines[(start + 1L):(end - 1L)], collapse = "\n")
ann <- read.delim(textConnection(annot_text), check.names = FALSE, quote = "",
                  comment.char = "", stringsAsFactors = FALSE)
names(ann)[1:4] <- c("probe_id", "gene_title", "gene_symbol", "gene_id")

symbol_list <- lapply(strsplit(trimws(ann$gene_symbol), "///", fixed = TRUE), function(x) {
  x <- unique(trimws(x))
  x[nzchar(x) & !x %in% c("---", "NA")]
})
valid_unique <- lengths(symbol_list) == 1L & ann$probe_id %in% rownames(probe_expr)
probe_map <- data.frame(probe_id = ann$probe_id[valid_unique],
                        gene_symbol = vapply(symbol_list[valid_unique], `[[`, character(1), 1L),
                        stringsAsFactors = FALSE)
probe_map <- probe_map[!duplicated(probe_map$probe_id), , drop = FALSE]
write.table(probe_map, file.path(out_dir, "probe_to_gene_included.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

probe_idx <- split(probe_map$probe_id, probe_map$gene_symbol)
gene_expr <- do.call(rbind, lapply(names(probe_idx), function(gene) {
  apply(probe_expr[probe_idx[[gene]], , drop = FALSE], 2, median, na.rm = TRUE)
}))
rownames(gene_expr) <- names(probe_idx)
colnames(gene_expr) <- gsm_order
saveRDS(gene_expr, file.path(out_dir, "gse36700_rma_gene_expression.rds"))
gz <- gzfile(file.path(out_dir, "gse36700_rma_gene_expression.tsv.gz"), "wt")
write.table(gene_expr, gz, sep = "\t", quote = FALSE, col.names = NA)
close(gz)

up <- scan("结果/阶段1/frozen_ra_reference_up_genes.txt", what = "character", quiet = TRUE)
down <- scan("结果/阶段1/frozen_ra_reference_down_genes.txt", what = "character", quiet = TRUE)
if (length(up) != 150L || length(down) != 150L) stop("Frozen signature length mismatch")

all_z <- t(scale(t(gene_expr), center = TRUE, scale = TRUE))
bad_z <- !is.finite(all_z)
all_z[bad_z] <- NA_real_

score_from_genes <- function(z, genes) {
  use <- intersect(genes, rownames(z))
  if (!length(use)) return(rep(NA_real_, ncol(z)))
  colMeans(z[use, , drop = FALSE], na.rm = TRUE)
}
score <- score_from_genes(all_z, up) - score_from_genes(all_z, down)
up_use <- intersect(up, rownames(all_z))
down_use <- intersect(down, rownames(all_z))
coverage <- data.frame(up_available = length(up_use), up_total = length(up),
                       down_available = length(down_use), down_total = length(down),
                       up_fraction = length(up_use) / length(up),
                       down_fraction = length(down_use) / length(down))
write.table(coverage, file.path(out_dir, "ra_score_coverage.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
if (length(up_use) < 120L || length(down_use) < 120L) stop("Coverage below locked 120/150 threshold")

score_out <- data.frame(gsm = gsm_order, disease = meta$disease_from_title,
                        primary_score = as.numeric(score),
                        up_available = length(up_use), down_available = length(down_use),
                        up_fraction = length(up_use) / length(up),
                        down_fraction = length(down_use) / length(down),
                        score_status = "CONFIRMED")
write.table(score_out, file.path(out_dir, "03_RA_SCORE_PER_SAMPLE.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

exact_compare <- function(a, b) {
  vals <- c(a, b)
  n_a <- length(a)
  observed <- mean(a) - mean(b)
  combs <- combn(seq_along(vals), n_a)
  perm <- apply(combs, 2, function(idx) mean(vals[idx]) - mean(vals[-idx]))
  p_exact <- mean(abs(perm) >= abs(observed))
  welch <- t.test(a, b, var.equal = FALSE, conf.level = 0.95)
  data.frame(n_a = length(a), n_b = length(b), mean_a = mean(a), sd_a = sd(a),
             median_a = median(a), min_a = min(a), max_a = max(a),
             mean_b = mean(b), sd_b = sd(b), median_b = median(b),
             min_b = min(b), max_b = max(b), delta_a_minus_b = observed,
             ci95_lower = unname(welch$conf.int[1]), ci95_upper = unname(welch$conf.int[2]),
             p_exact_two_sided = p_exact, n_permutations = ncol(combs))
}

ra_idx <- which(meta$disease_from_title == "RA")
oa_idx <- which(meta$disease_from_title == "OA")
primary <- exact_compare(score[ra_idx], score[oa_idx])
primary$comparison <- "RA_vs_OA"
primary$status <- "CONFIRMED"
write.table(primary[, c("comparison", setdiff(names(primary), c("comparison", "status")), "status")],
            file.path(out_dir, "04_RA_OA_PRIMARY_RESULT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

other_groups <- c("SLE", "MIC", "SA")
secondary <- do.call(rbind, lapply(other_groups, function(g) {
  idx <- which(meta$disease_from_title == g)
  out <- exact_compare(score[ra_idx], score[idx])
  out$comparison <- paste0("RA_vs_", g)
  out
}))
secondary$holm_p <- p.adjust(secondary$p_exact_two_sided, method = "holm")
secondary$status <- "CONFIRMED"
write.table(secondary[, c("comparison", setdiff(names(secondary), c("comparison", "status")), "status")],
            file.path(out_dir, "05_NONRA_DISEASE_COMPARISONS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

manifest <- read.csv("结果/Stage1B增量验证/frozen_program_manifest.csv", stringsAsFactors = FALSE)
program_genes <- setNames(strsplit(manifest$genes, ";", fixed = TRUE), manifest$program)
comparator_genes <- unique(unlist(program_genes[setdiff(names(program_genes), c("frozen_ra_up", "frozen_ra_down"))]))

program_names <- setdiff(names(program_genes), c("frozen_ra_up", "frozen_ra_down"))
program_rows <- lapply(program_names, function(p) {
  genes <- intersect(program_genes[[p]], rownames(all_z))
  vals <- score_from_genes(all_z, genes)
  if (length(genes) >= 2L) {
    cmp <- exact_compare(vals[ra_idx], vals[oa_idx])
    data.frame(control_family = "frozen_program", control_name = p,
               available_genes = length(genes), total_genes = length(program_genes[[p]]),
               coverage = length(genes) / length(program_genes[[p]]),
               delta = cmp$delta_a_minus_b, ci95_lower = cmp$ci95_lower,
               ci95_upper = cmp$ci95_upper, p_exact_two_sided = cmp$p_exact_two_sided,
               status = "CONFIRMED")
  } else {
    data.frame(control_family = "frozen_program", control_name = p,
               available_genes = length(genes), total_genes = length(program_genes[[p]]),
               coverage = length(genes) / length(program_genes[[p]]),
               delta = NA, ci95_lower = NA, ci95_upper = NA,
               p_exact_two_sided = NA, status = "NOT_COMPLETED_LOW_COVERAGE")
  }
})
program_rows <- do.call(rbind, program_rows)

all_gene_candidates <- rownames(all_z)
all_gene_candidates <- all_gene_candidates[apply(all_z[all_gene_candidates, , drop = FALSE], 1, function(x) all(is.finite(x)))]
bg <- setdiff(all_gene_candidates, c(up, down, comparator_genes))
gene_mean_all <- rowMeans(gene_expr[all_gene_candidates, , drop = FALSE], na.rm = TRUE)
gene_sd_all <- apply(gene_expr[all_gene_candidates, , drop = FALSE], 1, sd, na.rm = TRUE)
gene_mean <- gene_mean_all[bg]
gene_sd <- gene_sd_all[bg]
qbin <- function(x) pmin(5L, floor((rank(x, ties.method = "first") - 1) * 5 / length(x)) + 1L)
bin_mean_all <- qbin(gene_mean_all)
bin_sd_all <- qbin(gene_sd_all)
names(bin_mean_all) <- names(gene_mean_all)
names(bin_sd_all) <- names(gene_sd_all)
gene_bin_all <- paste(bin_mean_all, bin_sd_all, sep = ":")
names(gene_bin_all) <- names(gene_mean_all)
bin_mean <- bin_mean_all[bg]
bin_sd <- bin_sd_all[bg]
gene_bin <- gene_bin_all[bg]

set.seed(20261030)
choose_matched <- function(target, already) {
  chosen <- character(0)
  for (g in target) {
    if (!g %in% names(gene_bin_all)) return(NULL)
    gb <- strsplit(gene_bin_all[[g]], ":", fixed = TRUE)[[1]]
    gi <- as.integer(gb[1]); gj <- as.integer(gb[2])
    avail <- setdiff(names(gene_bin)[bin_mean == gi & bin_sd == gj], c(already, chosen))
    if (!length(avail)) {
      d <- abs(bin_mean - gi) + abs(bin_sd - gj)
      avail <- setdiff(names(gene_bin)[d == min(d)], c(already, chosen))
    }
    if (length(avail) < 1L) return(NULL)
    avail <- sort(as.character(avail))
    pick <- floor(runif(1L, min = 0, max = length(avail))) + 1L
    chosen <- c(chosen, avail[pick])
  }
  chosen
}

null_delta <- rep(NA_real_, 2000L)
null_records <- vector("list", 2000L)
valid <- 0L
for (i in seq_len(2000L)) {
  nup <- choose_matched(up_use, character(0))
  ndown <- choose_matched(down_use, nup)
  if (is.null(nup) || is.null(ndown) || length(unique(c(nup, ndown))) != length(nup) + length(ndown)) next
  valid <- valid + 1L
  nscore <- score_from_genes(all_z, nup) - score_from_genes(all_z, ndown)
  null_delta[valid] <- mean(nscore[ra_idx]) - mean(nscore[oa_idx])
  null_records[[valid]] <- data.frame(set_id = valid, direction = c(rep("up", length(nup)), rep("down", length(ndown))), gene = c(nup, ndown))
}
null_delta <- null_delta[seq_len(valid)]
null_empirical <- if (valid > 0L) {
  (1 + sum(abs(null_delta) >= abs(primary$delta_a_minus_b))) / (1 + length(null_delta))
} else {
  NA_real_
}
null_df <- data.frame(control_family = "matched_random_sets", control_name = "mean_sd_matched_2000",
                      available_genes = NA, total_genes = NA, coverage = NA,
                      delta = primary$delta_a_minus_b, ci95_lower = NA, ci95_upper = NA,
                      p_exact_two_sided = null_empirical, status = if (valid == 2000L) "CONFIRMED" else "PARTIAL_MATCHING_FAILED")
program_rows <- rbind(program_rows, null_df)
write.table(program_rows, file.path(out_dir, "06_NEGATIVE_CONTROLS.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (valid > 0L) {
  saveRDS(null_delta, file.path(out_dir, "matched_null_delta.rds"))
  null_list <- do.call(rbind, null_records[seq_len(valid)])
  gz <- gzfile(file.path(out_dir, "matched_null_gene_sets.tsv.gz"), "wt")
  write.table(null_list, gz, sep = "\t", quote = FALSE, row.names = FALSE)
  close(gz)
}

writeLines(capture.output(summary(gene_expr)), file.path(log_dir, "gene_matrix_summary.txt"))
writeLines(capture.output(summary(score)), file.path(log_dir, "score_summary.txt"))
cat("RMA and Gate3B analysis completed\n")
