#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({ library(limma) })

root <- normalizePath(getwd(), mustWork = TRUE)
dir.create("results", showWarnings = FALSE)
dir.create("logs", showWarnings = FALSE)

parse_meta_line <- function(lines, key) {
  z <- lines[grepl(paste0("^!", key, "\\t"), lines)]
  if (!length(z)) return(character())
  vals <- strsplit(z[1], "\\t", fixed = FALSE)[[1]][-1]
  vals <- sub("^\"", "", vals); vals <- sub("\"$", "", vals)
  vals
}

parse_matrix <- function(path) {
  con <- gzfile(path, "rt"); lines <- readLines(con, warn = FALSE); close(con)
  b <- which(lines == "!series_matrix_table_begin")[1]
  e <- which(lines == "!series_matrix_table_end")[1]
  if (is.na(b) || is.na(e)) stop("Matrix table delimiters missing: ", path)
  dat <- read.delim(textConnection(lines[(b + 1):(e - 1)]), check.names = FALSE,
                    row.names = 1, comment.char = "", stringsAsFactors = FALSE)
  sample_ids <- parse_meta_line(lines, "Sample_geo_accession")
  titles <- parse_meta_line(lines, "Sample_title")
  sources <- parse_meta_line(lines, "Sample_source_name_ch1")
  if (!length(sample_ids)) sample_ids <- colnames(dat)
  if (length(titles) != ncol(dat)) titles <- rep(NA_character_, ncol(dat))
  if (length(sources) != ncol(dat)) sources <- rep(NA_character_, ncol(dat))
  pd <- data.frame(sample = sample_ids, title = titles, source = sources,
                   stringsAsFactors = FALSE)
  txt <- tolower(paste(pd$title, pd$source))
  pd$group <- "unknown"
  pd$group[grepl("rheumatoid|\\bra_|(^|[| ])ras[0-9]", txt)] <- "RA"
  pd$group[grepl("osteoarth|\\boa_|(^|[| ])oas[0-9]|(^|[| ])oa-[0-9]", txt)] <- "OA"
  pd$group[grepl("normal|healthy|non-osteo|no joint|control|\\bnd_|(^|[| ])ns[0-9]|(^|[| ])hc-[0-9]", txt)] <- "Control"
  list(expr = as.matrix(dat), pheno = pd,
       accession = sub("_series_matrix.*", "", basename(path)),
       title = parse_meta_line(lines, "Series_title")[1],
       platform = parse_meta_line(lines, "Series_platform_id")[1])
}

files <- list.files("data", pattern = "_series_matrix\\.txt\\.gz$", full.names = TRUE)
objs <- lapply(files, parse_matrix)
names(objs) <- vapply(objs, `[[`, "", "accession")

summary <- do.call(rbind, lapply(objs, function(x) {
  data.frame(accession = x$accession, platform = x$platform,
             n_probes = nrow(x$expr), n_samples = ncol(x$expr),
             groups = paste(names(table(x$pheno$group)), as.integer(table(x$pheno$group)), sep="=", collapse=";"),
             title = x$title, stringsAsFactors = FALSE)
}))
write.csv(summary, "results/geo_matrix_summary.csv", row.names = FALSE)

for (x in objs) {
  write.csv(x$pheno, file.path("results", paste0(x$accession, "_sample_audit.csv")), row.names = FALSE)
  q <- data.frame(sample = colnames(x$expr),
                  median_log2 = apply(log2(x$expr + 1), 2, median, na.rm=TRUE),
                  iqr_log2 = apply(log2(x$expr + 1), 2, IQR, na.rm=TRUE),
                  mean_log2 = colMeans(log2(x$expr + 1), na.rm=TRUE),
                  stringsAsFactors=FALSE)
  q$group <- x$pheno$group[match(q$sample, x$pheno$sample)]
  write.csv(q, file.path("results", paste0(x$accession, "_sample_qc.csv")), row.names=FALSE)
  saveRDS(x, file.path("data", paste0(x$accession, "_parsed.rds")))
}

# Deliberately simple, reproducible projection audit on the shared GPL96 cohorts.
# Training: GSE55235 (RA vs Control); projection: OA samples in GSE55457/GSE55584.
train <- objs[["GSE55235"]]
if (!is.null(train) && all(c("RA", "Control") %in% train$pheno$group)) {
  keep <- train$pheno$group %in% c("RA", "Control")
  y <- factor(train$pheno$group[keep], levels = c("Control", "RA"))
  xlog <- normalizeBetweenArrays(log2(train$expr[, keep] + 1), method = "quantile")
  design <- model.matrix(~ y)
  fit <- eBayes(lmFit(xlog, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  tt$probe <- rownames(tt)
  write.csv(tt, "results/GSE55235_RA_vs_Control_probe_DE.csv", row.names = FALSE)
  up <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > 0]
  dn <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC < 0]
  if (length(up) < 10) up <- rownames(tt)[order(tt$logFC, decreasing = TRUE)][seq_len(min(100, nrow(tt)))]
  if (length(dn) < 10) dn <- rownames(tt)[order(tt$logFC)][seq_len(min(100, nrow(tt)))]
  score_one <- function(obj, label) {
    z <- normalizeBetweenArrays(log2(obj$expr + 1), method = "quantile")
    common_up <- intersect(up, rownames(z)); common_dn <- intersect(dn, rownames(z))
    score <- colMeans(z[common_up, , drop=FALSE]) - colMeans(z[common_dn, , drop=FALSE])
    data.frame(accession = label, sample = colnames(z), group = obj$pheno$group,
               title = obj$pheno$title, RA_convergence_score = as.numeric(score),
               n_up = length(common_up), n_down = length(common_dn), stringsAsFactors=FALSE)
  }
  # Only GPL96 cohorts are scored here. GPL570 probe identifiers are not a valid
  # cross-platform mapping without an explicit probe-to-gene annotation layer.
  subobjs <- objs[intersect(c("GSE55235", "GSE55457", "GSE55584"), names(objs))]
  scores <- do.call(rbind, Map(score_one, subobjs, names(subobjs)))
  write.csv(scores, "results/RA_convergence_scores.csv", row.names = FALSE)
  generic <- rep(NA_real_, ncol(train$expr))
  if (all(c("OA", "Control") %in% train$pheno$group)) {
    keep2 <- train$pheno$group %in% c("OA", "Control")
    yy <- factor(train$pheno$group[keep2], levels=c("Control","OA"))
    fit2 <- eBayes(lmFit(normalizeBetweenArrays(log2(train$expr[,keep2]+1), method="quantile"), model.matrix(~yy)))
    tt2 <- topTable(fit2, coef=2, number=Inf, sort.by="P")
    generic_up <- rownames(tt2)[tt2$adj.P.Val < .05 & tt2$logFC > 0]
    generic_dn <- rownames(tt2)[tt2$adj.P.Val < .05 & tt2$logFC < 0]
    if (length(generic_up) && length(generic_dn)) {
      generic <- colMeans(log2(train$expr[intersect(generic_up, rownames(train$expr)),,drop=FALSE]+1)) -
        colMeans(log2(train$expr[intersect(generic_dn, rownames(train$expr)),,drop=FALSE]+1))
    }
    write.csv(tt2, "results/GSE55235_OA_vs_Control_probe_DE.csv", row.names=FALSE)
  }
  if (any(is.finite(generic))) {
    train_scores <- scores[scores$accession == "GSE55235",]
    train_scores$generic_inflammation_score <- generic[match(train_scores$sample, colnames(train$expr))]
    write.csv(train_scores, "results/GSE55235_score_comparison.csv", row.names=FALSE)
    model <- lm(RA_convergence_score ~ generic_inflammation_score + group, data=train_scores)
    capture.output(summary(model), file="results/GSE55235_RA_score_adjusted_for_generic_inflammation.txt")
    write.csv(data.frame(metric=c("Spearman_all", "Spearman_OA"),
                         rho=c(cor(train_scores$RA_convergence_score, train_scores$generic_inflammation_score, method="spearman"),
                               cor(train_scores$RA_convergence_score[train_scores$group=="OA"], train_scores$generic_inflammation_score[train_scores$group=="OA"], method="spearman"))),
              "results/GSE55235_score_correlations.csv", row.names=FALSE)
  }

  # Prespecified descriptive validation: no cutoff-based subtype claim is made here.
  score_stats <- do.call(rbind, lapply(split(scores, scores$accession), function(d) {
    oa <- d$RA_convergence_score[d$group == "OA"]
    ra <- d$RA_convergence_score[d$group == "RA"]
    data.frame(accession = unique(d$accession), n_OA = length(oa), n_RA = length(ra),
               OA_median = if(length(oa)) median(oa) else NA_real_,
               RA_median = if(length(ra)) median(ra) else NA_real_,
               OA_IQR = if(length(oa)) IQR(oa) else NA_real_,
               RA_IQR = if(length(ra)) IQR(ra) else NA_real_,
               wilcox_p = if(length(oa) && length(ra)) wilcox.test(oa, ra, exact=FALSE)$p.value else NA_real_,
               stringsAsFactors=FALSE)
  }))
  write.csv(score_stats, "results/RA_convergence_group_stats.csv", row.names=FALSE)
}

capture.output(sessionInfo(), file="logs/local_matrix_sessionInfo.txt")
print(summary)
if (file.exists("results/RA_convergence_scores.csv")) print(read.csv("results/RA_convergence_scores.csv"))
