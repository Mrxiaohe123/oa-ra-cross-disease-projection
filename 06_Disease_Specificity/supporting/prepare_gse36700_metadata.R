options(stringsAsFactors = FALSE)
out_dir <- "ANALYSIS_GATE3B_2026-10-30"
cache_dir <- file.path(out_dir, "geo_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(GEOquery))

gse_obj <- getGEO(
  "GSE36700",
  GSEMatrix = TRUE,
  getGPL = FALSE,
  destdir = cache_dir
)

if (is.list(gse_obj) && !inherits(gse_obj, "ExpressionSet")) {
  eset <- gse_obj[[1L]]
} else {
  eset <- gse_obj
}

sample_meta <- Biobase::pData(eset)
expr <- Biobase::exprs(eset)

write.table(
  sample_meta,
  file = file.path(out_dir, "gse36700_sample_metadata_raw.tsv"),
  sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA
)
gz <- gzfile(file.path(out_dir, "gse36700_processed_expression.tsv.gz"), "wt")
write.table(expr, file = gz, sep = "\t", quote = FALSE, col.names = NA)
close(gz)

platform_info <- data.frame(
  accession = "GSE36700",
  platform = annotation(eset),
  n_features = nrow(expr),
  n_samples = ncol(expr),
  expression_class = class(expr)[1L],
  stringsAsFactors = FALSE
)
write.table(
  platform_info,
  file = file.path(out_dir, "gse36700_expression_inventory.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("accession\tGSE36700\n")
cat("platform\t", annotation(eset), "\n", sep = "")
cat("features\t", nrow(expr), "\n", sep = "")
cat("samples\t", ncol(expr), "\n", sep = "")
cat("metadata_columns\t", ncol(sample_meta), "\n", sep = "")
