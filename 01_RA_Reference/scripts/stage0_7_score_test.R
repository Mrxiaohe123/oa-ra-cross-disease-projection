#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(limma)
  library(msigdbr)
})

dir.create("结果/阶段0.7", recursive = TRUE, showWarnings = FALSE)
dir.create("数据/元数据", recursive = TRUE, showWarnings = FALSE)
dir.create("日志", recursive = TRUE, showWarnings = FALSE)

meta <- read.csv("结果/阶段0.7/GSE89408_patient_group_mapping.csv", check.names = FALSE)
raw <- fread(cmd = "gzip -cd 数据/原始/GSE89408_GEO_count_matrix_rename.txt.gz",
             data.table = FALSE, check.names = FALSE)
gene_id <- raw[[1]]
raw[[1]] <- NULL
counts <- as.matrix(raw)
rownames(counts) <- gene_id
storage.mode(counts) <- "numeric"

gene_symbol <- sub(":.*$", "", rownames(counts))
keep_symbol <- grepl("^[A-Za-z][A-Za-z0-9.-]*$", gene_symbol)
counts <- counts[keep_symbol, , drop = FALSE]
gene_symbol <- gene_symbol[keep_symbol]
counts <- rowsum(counts, group = gene_symbol, reorder = FALSE) / as.vector(table(gene_symbol)[unique(gene_symbol)])

normalize_label <- function(x) {
  x <- tolower(x)
  x <- gsub("healthy", "normal", x)
  x <- gsub("osteoarthritis", "oa", x)
  x <- gsub("rheumatoid arthritis", "ra", x)
  x <- gsub("arthralgia", "ag", x)
  x <- gsub("undifferentiated arthritis", "undiff", x)
  x <- gsub("tissue|synovial biopsy|synovial", "", x)
  gsub("[^a-z0-9]+", "_", x)
}
sample_group <- meta$group[match(normalize_label(colnames(counts)), normalize_label(meta$title))]
if (anyNA(sample_group)) stop("Sample-group mapping failed")

# Freeze the general-inflammation program before computing any disease score.
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
generic_genes <- sort(unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_INFLAMMATORY_RESPONSE"]))
writeLines(generic_genes, "数据/元数据/frozen_HALLMARK_INFLAMMATORY_RESPONSE_genes.txt")

log_cpm <- cpm(counts, log = TRUE, prior.count = 1)
ra_keep <- sample_group %in% c("RA", "healthy")
y <- factor(sample_group[ra_keep], levels = c("healthy", "RA"))
design <- model.matrix(~ y)
y_ra <- DGEList(counts = counts[, ra_keep, drop = FALSE])
y_ra <- calcNormFactors(y_ra)
v <- voom(y_ra, design, plot = FALSE)
fit <- eBayes(lmFit(v, design))
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
tt$gene_symbol <- rownames(tt)
write.csv(tt, "结果/阶段0.7/GSE89408_RA_vs_healthy_reference.csv", row.names = FALSE)

up <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > 0]
down <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC < 0]
if (length(up) < 20) up <- rownames(tt)[order(tt$logFC, decreasing = TRUE)][seq_len(min(100, nrow(tt)))]
if (length(down) < 20) down <- rownames(tt)[order(tt$logFC)][seq_len(min(100, nrow(tt)))]
writeLines(up, "数据/元数据/frozen_RA_reference_up_genes.txt")
writeLines(down, "数据/元数据/frozen_RA_reference_down_genes.txt")

score_up <- colMeans(log_cpm[intersect(up, rownames(log_cpm)), , drop = FALSE])
score_down <- colMeans(log_cpm[intersect(down, rownames(log_cpm)), , drop = FALSE])
ra_score <- score_up - score_down
generic_score <- colMeans(log_cpm[intersect(generic_genes, rownames(log_cpm)), , drop = FALSE])
score_table <- data.frame(sample = colnames(log_cpm), group = sample_group,
                          RA_convergence_score = as.numeric(ra_score),
                          general_inflammation_score = as.numeric(generic_score),
                          stringsAsFactors = FALSE)
write.csv(score_table, "结果/阶段0.7/GSE89408_RA_and_inflammation_scores.csv", row.names = FALSE)

summ <- do.call(rbind, lapply(split(score_table, score_table$group), function(d) {
  data.frame(group = unique(d$group), n = nrow(d),
             RA_median = median(d$RA_convergence_score),
             RA_iqr = IQR(d$RA_convergence_score),
             inflammation_median = median(d$general_inflammation_score),
             inflammation_iqr = IQR(d$general_inflammation_score), stringsAsFactors = FALSE)
}))
write.csv(summ, "结果/阶段0.7/GSE89408_score_group_summary.csv", row.names = FALSE)

fit_specificity <- lm(RA_convergence_score ~ general_inflammation_score + group,
                      data = subset(score_table, group %in% c("healthy", "OA", "RA")))
capture.output(summary(fit_specificity), file = "结果/阶段0.7/GSE89408_RA_score_adjusted_for_frozen_inflammation.txt")

clinical_fields <- grep("pain|koos|womac|oarsi|histolog|radiograph|kl|clinical|score|severity|outcome",
                        names(meta), ignore.case = TRUE, value = TRUE)
clinical_test <- data.frame(
  data_source = "GSE89408",
  candidate_clinical_fields = paste(clinical_fields, collapse = ";"),
  phenotype_increment_testable = FALSE,
  reason = "GEO sample metadata contain disease/group labels and ACPA-related fields but no OA patient-level pain, radiographic, OARSI, or synovial histology outcome",
  stringsAsFactors = FALSE
)
write.csv(clinical_test, "结果/阶段0.7/OA_clinical_increment_availability.csv", row.names = FALSE)

capture.output(sessionInfo(), file = "日志/stage0_7_score_sessionInfo.txt")
print(summ)
print(clinical_test)
