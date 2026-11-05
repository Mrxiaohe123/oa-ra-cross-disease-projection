options(stringsAsFactors = FALSE)
root <- normalizePath(".", mustWork = TRUE)
out <- file.path(root, "ANALYSIS_GATE5C_A_DIRECTIONAL_DECOMPOSITION")
res_dir <- file.path(out, "结果")
log_dir <- file.path(out, "日志")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(AnnotationDbi)
  library(hgu133a.db)
  library(hgu133plus2.db)
})

read_semicolon <- function(path) {
  z <- unlist(strsplit(paste(readLines(path, warn = FALSE)[-1], collapse = ""), ";", fixed = TRUE))
  z <- unique(toupper(trimws(z)))
  z[nzchar(z)]
}
up_path <- file.path(root, "投稿最终版/GitHub_release/oa-ra-cross-disease-projection/data/gene_sets/RA_up_150.tsv")
down_path <- file.path(root, "投稿最终版/GitHub_release/oa-ra-cross-disease-projection/data/gene_sets/RA_down_150.tsv")
ra_up <- read_semicolon(up_path)
ra_down <- read_semicolon(down_path)
stopifnot(length(ra_up) == 150L, length(ra_down) == 150L)

row_z <- function(expr) {
  expr <- as.matrix(expr)
  m <- rowMeans(expr, na.rm = TRUE)
  s <- apply(expr, 1, sd, na.rm = TRUE)
  s[!is.finite(s) | s == 0] <- 1
  z <- (expr - m) / s
  rownames(z) <- rownames(expr)
  z
}
to_log <- function(expr) if (max(expr, na.rm = TRUE) > 50) log2(expr + 1) else expr
score <- function(z, genes) {
  use <- intersect(toupper(genes), toupper(rownames(z)))
  if (!length(use)) return(rep(NA_real_, ncol(z)))
  ix <- match(use, toupper(rownames(z)))
  colMeans(z[ix, , drop = FALSE], na.rm = TRUE)
}
coverage <- function(z) {
  data.frame(
    up_available = sum(ra_up %in% toupper(rownames(z))),
    up_fraction = mean(ra_up %in% toupper(rownames(z))),
    down_available = sum(ra_down %in% toupper(rownames(z))),
    down_fraction = mean(ra_down %in% toupper(rownames(z))),
    stringsAsFactors = FALSE
  )
}

make_gene_matrix <- function(expr, platform) {
  ap <- if (platform == "GPL96") hgu133a.db else if (platform == "GPL570") hgu133plus2.db else stop(platform)
  kt <- if ("PROBEID" %in% keytypes(ap)) "PROBEID" else keytypes(ap)[1]
  ann <- AnnotationDbi::select(ap, keys = rownames(expr), columns = "SYMBOL", keytype = kt)
  ann <- ann[!is.na(ann$SYMBOL) & ann$SYMBOL != "", ]
  ann <- ann[!duplicated(ann[[kt]]), ]
  sy <- ann$SYMBOL[match(rownames(expr), ann[[kt]])]
  keep <- !is.na(sy)
  expr <- expr[keep, , drop = FALSE]
  sy <- sy[keep]
  expr <- rowsum(expr, group = sy, reorder = FALSE) / as.vector(table(sy)[unique(sy)])
  rownames(expr) <- unique(sy)
  list(expr = expr, mapped_features = sum(keep), total_features = length(keep))
}

add_scores <- function(expr, meta, cohort, source_cluster, scope = "OA_bulk", scale_label = "cohort_row_z") {
  z <- row_z(to_log(expr))
  up <- score(z, ra_up)
  down <- score(z, ra_down)
  sc <- data.frame(
    cohort = cohort, source_cluster = source_cluster, scope = scope,
    sample_id = meta$sample, group = meta$group, title = meta$title,
    P_up = up, P_down = -down, S_additive = up - down,
    stringsAsFactors = FALSE
  )
  cv <- coverage(z)
  cv$cohort <- cohort
  cv$source_cluster <- source_cluster
  cv$scale <- scale_label
  sc$coverage_up <- cv$up_available
  sc$coverage_down <- cv$down_available
  list(scores = sc, coverage = cv, expr = z)
}

read_parsed <- function(g) {
  x <- readRDS(file.path(root, "data", paste0(g, "_parsed.rds")))
  p <- x$pheno
  p$sample <- as.character(p$sample)
  p$title <- as.character(p$title)
  p$group <- as.character(p$group)
  cluster <- if (g %in% c("GSE55235", "GSE55457", "GSE55584")) "Woetzel_shared_source" else g
  mapped <- make_gene_matrix(x$expr, x$platform)
  add_scores(mapped$expr, p, g, cluster, "OA_bulk", paste0(x$platform, "_to_gene_row_z"))
}

# GSE283079 exact reconstruction of the established Stage2C scoring rule.
tpm_path <- file.path(root, "04_结果/Stage2B基因矩阵/GSE283079_gene_tpm.tsv.gz")
tx_path <- file.path(root, "04_结果/Stage2B基因矩阵/GENCODE_v47_tx2gene.tsv.gz")
man_path <- file.path(root, "04_结果/Stage2B技术QC/GSE283079_analysis_sample_manifest_frozen.csv")
tpm <- read.delim(gzfile(tpm_path), check.names = FALSE, row.names = 1)
tpm <- as.matrix(tpm)
storage.mode(tpm) <- "numeric"
man <- fread(man_path, data.table = FALSE)
man <- man[match(colnames(tpm), man$SRR), ]
tx <- read.delim(gzfile(tx_path), check.names = FALSE)
tx$gene_id_clean <- sub("\\..*$", "", tx$gene_id)
tx <- tx[!duplicated(tx$gene_id_clean), ]
gid <- sub("\\..*$", "", rownames(tpm))
sym <- tx$gene_symbol[match(gid, tx$gene_id_clean)]
sym[is.na(sym) | sym == ""] <- gid[is.na(sym) | sym == ""]
z283 <- row_z(log2(tpm + 1))
rownames(z283) <- sym
up283 <- score(z283, ra_up)
down283 <- score(z283, ra_down)
frozen <- fread(file.path(root, "04_结果/Stage2C独立验证/GSE283079_OA36_frozen_program_scores.csv"), data.table = FALSE)
fmatch <- frozen[match(man$SRR, frozen$SRR), ]
sc283 <- data.frame(
  cohort = "GSE283079", source_cluster = "GSE283079",
  scope = ifelse(man$group == "OA", "OA_bulk", "non_OA_reference"),
  sample_id = man$SRR, group = man$group, title = man$GSM,
  P_up = up283, P_down = -down283, S_additive = up283 - down283,
  frozen_score = fmatch$ra_projection,
  score_difference = (up283 - down283) - fmatch$ra_projection,
  coverage_up = sum(ra_up %in% sym), coverage_down = sum(ra_down %in% sym),
  stringsAsFactors = FALSE
)
cov283 <- data.frame(
  cohort = "GSE283079", source_cluster = "GSE283079",
  scale = "log2_TPM_plus_1_cohort_row_z",
  up_available = sum(ra_up %in% sym), up_fraction = mean(ra_up %in% sym),
  down_available = sum(ra_down %in% sym), down_fraction = mean(ra_down %in% sym),
  stringsAsFactors = FALSE
)

bulk <- list()
bulk[["GSE283079"]] <- list(scores = sc283, coverage = cov283)
for (g in c("GSE55235", "GSE55457", "GSE55584", "GSE82107", "GSE206848")) bulk[[g]] <- read_parsed(g)

# GSE89408 direction check; this is discovery/projection-internal, not independent validation.
g894 <- fread(cmd = paste("gzip -cd", shQuote(file.path(root, "数据/原始/GSE89408_GEO_count_matrix_rename.txt.gz"))), data.table = FALSE, check.names = FALSE)
genes894 <- sub(":.*$", "", g894[[1]])
e894 <- as.matrix(g894[, -1])
storage.mode(e894) <- "numeric"
e894 <- rowsum(e894, genes894, reorder = FALSE) / as.vector(table(genes894)[unique(genes894)])
m894 <- fread(file.path(root, "结果/Stage0.7/GSE89408_patient_group_mapping.csv"), data.table = FALSE)
p894 <- data.frame(sample = colnames(e894), title = colnames(e894), stringsAsFactors = FALSE)
if (nrow(m894) != ncol(e894)) stop("GSE89408 expression/metadata row count mismatch")
p894$group <- m894$group
if (anyNA(p894$group)) stop("GSE89408 sample-group mapping not complete")
bulk[["GSE89408"]] <- add_scores(e894, p894, "GSE89408", "GSE89408_discovery_and_projection", "discovery_internal", "log2_RSEM_like_plus_1_cohort_row_z")

# GSE36700 RMA reference; auxiliary RA/OA direction check.
g367_expr <- readRDS(file.path(root, "ANALYSIS_GATE3B_RESUME/gse36700_rma_gene_expression.rds"))
g367m <- fread(file.path(root, "ANALYSIS_GATE3B_RESUME/03_RA_SCORE_PER_SAMPLE.tsv"), data.table = FALSE)
p367 <- data.frame(sample = g367m$gsm, title = g367m$gsm, group = g367m$disease, stringsAsFactors = FALSE)
g367_obj <- add_scores(g367_expr, p367, "GSE36700", "GSE36700_independent_disease_reference", "RA_OA_auxiliary", "RMA_log2_cohort_row_z")

all_sample <- rbindlist(lapply(bulk, function(x) as.data.table(x$scores)), fill = TRUE)
all_sample <- rbind(all_sample, as.data.table(g367_obj$scores), fill = TRUE)
fwrite(all_sample, file.path(res_dir, "02_SAMPLE_LEVEL_DIRECTIONAL_SCORES.tsv"), sep = "\t", quote = FALSE, na = "NA")

decomp <- function(sc, cohort, source_cluster, group_filter = "OA") {
  x <- sc[sc$group == group_filter, , drop = FALSE]
  x <- x[is.finite(x$P_up) & is.finite(x$P_down), , drop = FALSE]
  n <- nrow(x)
  if (n < 2) return(NULL)
  u <- x$P_up; d <- x$P_down; s <- u + d
  out <- data.frame(
    cohort = cohort, source_cluster = source_cluster, n_records = n,
    donor_status = if (cohort == "GSE283079") "unknown_public_run_manifest" else "sample_labels_used; cross-study donor identity unresolved",
    var_p_up = var(u), var_p_down = var(d), cov_p_up_down = cov(u, d), var_s = var(s),
    cov_p_up_s = cov(u, s), cov_p_down_s = cov(d, s),
    cov_sum_minus_var_s = cov(u, s) + cov(d, s) - var(s),
    cor_p_up_p_down = cor(u, d), cor_p_up_s = cor(u, s), cor_p_down_s = cor(d, s),
    mean_p_up = mean(u), mean_p_down = mean(d), mean_s = mean(s), stringsAsFactors = FALSE
  )
  if (n >= 10) {
    set.seed(20261101 + sum(utf8ToInt(cohort)))
    b <- replicate(2000, { ii <- sample.int(n, n, replace = TRUE); c(var(u[ii]), var(d[ii]), cov(u[ii], d[ii]), var(s[ii])) })
    out$bootstrap_var_up_low <- quantile(b[1, ], .025); out$bootstrap_var_up_high <- quantile(b[1, ], .975)
    out$bootstrap_var_down_low <- quantile(b[2, ], .025); out$bootstrap_var_down_high <- quantile(b[2, ], .975)
    out$bootstrap_cov_low <- quantile(b[3, ], .025); out$bootstrap_cov_high <- quantile(b[3, ], .975)
    out$bootstrap_var_s_low <- quantile(b[4, ], .025); out$bootstrap_var_s_high <- quantile(b[4, ], .975)
    out$bootstrap_status <- "sample_resampling_2000"
  } else out$bootstrap_status <- "not_reported_n_less_than_10"
  out
}

oa_decomp <- rbindlist(lapply(names(bulk), function(g) decomp(bulk[[g]]$scores, g, unique(bulk[[g]]$scores$source_cluster), "OA")), fill = TRUE)
oa_decomp <- rbind(oa_decomp, decomp(g367_obj$scores, "GSE36700", "GSE36700_independent_disease_reference", "OA"), fill = TRUE)
fwrite(oa_decomp, file.path(res_dir, "04_VARIANCE_AND_COVARIANCE_DECOMPOSITION.tsv"), sep = "\t", quote = FALSE, na = "NA")

structure <- oa_decomp
structure$ra_up_coverage <- NA_real_
structure$ra_down_coverage <- NA_real_
structure$coverage_scale <- NA_character_
for (i in seq_len(nrow(structure))) {
  g <- structure$cohort[i]
  cv <- if (g %in% names(bulk)) bulk[[g]]$coverage else g367_obj$coverage
  structure$ra_up_coverage[i] <- cv$up_fraction[1]
  structure$ra_down_coverage[i] <- cv$down_fraction[1]
  structure$coverage_scale[i] <- cv$scale[1]
}
structure$directional_pattern <- ifelse(structure$cov_p_up_down > 0, "coordinated_same_direction", "opposing_or_uncorrelated")
fwrite(structure, file.path(res_dir, "03_WITHIN_COHORT_DIRECTIONAL_STRUCTURE.tsv"), sep = "\t", quote = FALSE, na = "NA")

stable <- structure[, c("cohort", "source_cluster", "n_records", "donor_status", "ra_up_coverage", "ra_down_coverage", "var_p_up", "var_p_down", "cov_p_up_down", "var_s", "cov_p_up_s", "cov_p_down_s", "cov_sum_minus_var_s", "cor_p_up_p_down", "cor_p_up_s", "cor_p_down_s", "mean_p_up", "mean_p_down", "mean_s", "directional_pattern", "coverage_scale")]
stable$accession_role <- ifelse(stable$cohort == "GSE89408", "discovery_and_projection; not independent", ifelse(stable$cohort == "GSE283079", "primary independent OA expression reconstruction", "OA accession-level source check"))
fwrite(stable, file.path(res_dir, "05_CROSS_ACCESSION_DIRECTIONAL_STABILITY.tsv"), sep = "\t", quote = FALSE, na = "NA")

welch_perm <- function(x, y, seed = 20261101) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(data.frame(n_ra = length(x), n_oa = length(y), effect = NA, ci_low = NA, ci_high = NA, p_welch = NA, p_perm = NA))
  tt <- t.test(x, y, var.equal = FALSE); alln <- c(x, y); nr <- length(x); total <- choose(length(alln), nr)
  set.seed(seed)
  if (total <= 10000) vals <- combn(seq_along(alln), nr, FUN = function(ii) mean(alln[ii]) - mean(alln[-ii])) else vals <- replicate(100000, { ii <- sample.int(length(alln), nr); mean(alln[ii]) - mean(alln[-ii]) })
  obs <- mean(x) - mean(y)
  data.frame(n_ra = length(x), n_oa = length(y), effect = obs, ci_low = tt$conf.int[1], ci_high = tt$conf.int[2], p_welch = tt$p.value, p_perm = (sum(abs(vals) >= abs(obs)) + 1) / (length(vals) + 1))
}

contrast_rows <- list(); k <- 0L
for (g in c("GSE283079", "GSE55235", "GSE55457", "GSE55584", "GSE82107", "GSE206848", "GSE89408", "GSE36700")) {
  sc <- if (g == "GSE36700") g367_obj$scores else bulk[[g]]$scores
  if (!all(c("RA", "OA") %in% unique(sc$group))) next
  for (pn in c("P_up", "P_down", "S_additive")) {
    z <- welch_perm(sc[sc$group == "RA", pn], sc[sc$group == "OA", pn], 20261101 + length(contrast_rows))
    k <- k + 1L
    contrast_rows[[k]] <- data.frame(
      dataset = g, source_cluster = unique(sc$source_cluster), programme = pn,
      scale = if (g == "GSE36700") g367_obj$coverage$scale else bulk[[g]]$coverage$scale,
      n_ra = z$n_ra, n_oa = z$n_oa, effect_RA_minus_OA = z$effect,
      ci_low = z$ci_low, ci_high = z$ci_high, p_welch = z$p_welch,
      p_permutation = z$p_perm,
      interpretation = if (g == "GSE89408") "internal discovery check; non-independent" else "auxiliary within-study contrast",
      stringsAsFactors = FALSE
    )
  }
}

# Gate5B external comparisons are appended as rank-score auxiliary evidence, not pooled with bulk z scores.
g314 <- fread(file.path(root, "ANALYSIS_GATE5B_BOUNDED_EXTERNAL_VALIDATION/结果/GSE314080_sample_scores.tsv"), data.table = FALSE)
g766 <- fread(file.path(root, "ANALYSIS_GATE5B_BOUNDED_EXTERNAL_VALIDATION/结果/GSE7669_sample_scores.tsv"), data.table = FALSE)
for (q in list(list(d = "GSE314080", x = g314), list(d = "GSE7669", x = g766))) {
  xx <- q$x
  for (pn in c("RA_up", "RA_down", "RA_composite")) {
    v <- if (pn == "RA_up") xx$RA_up else if (pn == "RA_down") -xx$RA_down else xx$RA_composite
    z <- welch_perm(v[xx$group == "RA"], v[xx$group == "OA"], 20261200)
    contrast_rows[[length(contrast_rows) + 1L]] <- data.frame(
      dataset = q$d, source_cluster = q$d,
      programme = if (pn == "RA_up") "P_up_rank" else if (pn == "RA_down") "P_down_rank" else "S_rank",
      scale = "within-sample rank percentile", n_ra = z$n_ra, n_oa = z$n_oa,
      effect_RA_minus_OA = z$effect, ci_low = z$ci_low, ci_high = z$ci_high,
      p_welch = z$p_welch, p_permutation = z$p_perm,
      interpretation = "Gate5B auxiliary; platform/cell-preparation-specific",
      stringsAsFactors = FALSE
    )
  }
}
contrasts <- rbindlist(contrast_rows, fill = TRUE)
fwrite(contrasts, file.path(res_dir, "07_RA_OA_DIRECTIONAL_CONTRASTS.tsv"), sep = "\t", quote = FALSE, na = "NA")

tech <- rbindlist(lapply(names(bulk), function(g) {
  cv <- bulk[[g]]$coverage
  data.frame(dataset = g, up_available = cv$up_available, up_fraction = cv$up_fraction,
             down_available = cv$down_available, down_fraction = cv$down_fraction,
             low_down_coverage = as.numeric(cv$down_fraction < 0.8), scale = cv$scale,
             technical_qc_available = if (g %in% c("GSE283079", "GSE89408")) "limited_bulk_QC" else "no_gene_level_QC_in_this_stage",
             notes = if (cv$down_fraction < 0.8) "RA-down coverage low; direction interpreted cautiously" else "coverage adequate but expression-scale sensitivity remains", stringsAsFactors = FALSE)
}), fill = TRUE)
tech <- rbind(tech, data.frame(dataset = "GSE36700", up_available = g367_obj$coverage$up_available, up_fraction = g367_obj$coverage$up_fraction, down_available = g367_obj$coverage$down_available, down_fraction = g367_obj$coverage$down_fraction, low_down_coverage = FALSE, scale = g367_obj$coverage$scale, technical_qc_available = "RMA probe/gene QC available", notes = "processed independently in Gate3B; no claim of RA-specificity", stringsAsFactors = FALSE), fill = TRUE)
fwrite(tech, file.path(res_dir, "09_RA_DOWN_TECHNICAL_AND_COVERAGE_SENSITIVITY.tsv"), sep = "\t", quote = FALSE, na = "NA")

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo.txt"))
writeLines(c("Gate 5C-A executed", paste("bulk cohorts", paste(names(bulk), collapse = ",")), "GSE36700 auxiliary directional reconstruction completed", "GSE314080/GSE7669 rank scores reused as auxiliary; no new Gate5C-B analysis"), file.path(log_dir, "execution_status.txt"))
message("Gate5C-A core computation completed")
