#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, timeout = 1200)
suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
})

root <- normalizePath(file.path(getwd()), mustWork = TRUE)
dir.create(file.path(root, "data"), showWarnings = FALSE)
dir.create(file.path(root, "results"), showWarnings = FALSE)
dir.create(file.path(root, "logs"), showWarnings = FALSE)

accessions <- c("GSE55235", "GSE55457", "GSE55584", "GSE82107", "GSE206848")

extract_group <- function(pd) {
  txt <- tolower(apply(pd, 1, paste, collapse = " | "))
  out <- rep("unknown", length(txt))
  out[grepl("rheumatoid|\\bra_", txt)] <- "RA"
  out[grepl("osteoarth|\\boa_", txt)] <- "OA"
  out[grepl("normal|healthy|non-osteo|no joint|control|\\bnd_", txt)] <- "Control"
  out
}

summaries <- list()
for (acc in accessions) {
  message("Downloading/parsing ", acc)
  g <- getGEO(acc, GSEMatrix = TRUE, getGPL = FALSE, destdir = file.path(root, "data"))
  if (!is.list(g)) g <- list(g)
  for (i in seq_along(g)) {
    eset <- g[[i]]
    pd <- pData(eset)
    fd <- fData(eset)
    grp <- extract_group(pd)
    sample_tbl <- data.frame(
      accession = acc,
      sample = rownames(pd),
      platform = annotation(eset),
      title = if ("title" %in% names(pd)) pd$title else NA_character_,
      source_name = if ("source_name_ch1" %in% names(pd)) pd$source_name_ch1 else NA_character_,
      inferred_group = grp,
      stringsAsFactors = FALSE
    )
    write.csv(sample_tbl, file.path(root, "results", paste0(acc, "_samples.csv")), row.names = FALSE)
    write.csv(pd, file.path(root, "results", paste0(acc, "_pheno.csv")), row.names = TRUE)
    saveRDS(eset, file.path(root, "data", paste0(acc, "_eset_", i, ".rds")))
    summaries[[length(summaries) + 1L]] <- data.frame(
      accession = acc, object = i, platform = annotation(eset),
      n_features = nrow(exprs(eset)), n_samples = ncol(exprs(eset)),
      groups = paste(names(table(grp)), as.integer(table(grp)), sep = "=", collapse = ";"),
      title = if ("title" %in% names(pd)) pd$title[1] else NA_character_,
      stringsAsFactors = FALSE
    )
    if (nrow(fd) > 0) write.csv(fd, file.path(root, "results", paste0(acc, "_feature_data.csv")), row.names = TRUE)
  }
}

summary_df <- do.call(rbind, summaries)
write.csv(summary_df, file.path(root, "results", "geo_series_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(root, "logs", "sessionInfo.txt"))
writeLines(c(
  paste("Completed:", format(Sys.time())),
  paste("Working directory:", root),
  paste("Accessions:", paste(accessions, collapse = ", "))
), file.path(root, "logs", "stage0_geo_audit_complete.txt"))

print(summary_df)
