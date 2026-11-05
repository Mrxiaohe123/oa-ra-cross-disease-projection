#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(data.table))

root <- normalizePath(getwd(), mustWork = TRUE)
dir.create("数据/原始", recursive = TRUE, showWarnings = FALSE)
dir.create("数据/元数据", recursive = TRUE, showWarnings = FALSE)
dir.create("日志", recursive = TRUE, showWarnings = FALSE)
dir.create("结果/阶段0.7", recursive = TRUE, showWarnings = FALSE)
dir.create("代码", recursive = TRUE, showWarnings = FALSE)

parse_soft <- function(path) {
  con <- gzfile(path, "rt"); z <- readLines(con, warn = FALSE); close(con)
  starts <- grep("^\\^SAMPLE", z)
  if (!length(starts)) stop("No SAMPLE blocks in ", path)
  ends <- c(starts[-1] - 1L, length(z))
  rows <- lapply(seq_along(starts), function(i) {
    block <- z[starts[i]:ends[i]]
    sample_lines <- block[grepl("^!Sample_", block)]
    one <- list()
    for (ln in sample_lines) {
      sp <- strsplit(ln, " = ", fixed = TRUE)[[1]]
      if (length(sp) < 2) next
      key <- sub("^!Sample_", "", sp[1])
      val <- paste(sp[-1], collapse = " = ")
      val <- sub("^\"", "", val); val <- sub("\"$", "", val)
      if (key %in% names(one)) one[[key]] <- paste(one[[key]], val, sep = "; ") else one[[key]] <- val
    }
    as.data.frame(one, stringsAsFactors = FALSE)
  })
  keys <- unique(unlist(lapply(rows, names)))
  do.call(rbind, lapply(rows, function(one) {
    vals <- lapply(keys, function(k) if (k %in% names(one)) one[[k]][1] else NA_character_)
    names(vals) <- keys
    as.data.frame(vals, stringsAsFactors = FALSE)
  }))
}

clean_gse89408 <- function(pd) {
  title <- tolower(if ("title" %in% names(pd)) pd$title else rep("", nrow(pd)))
  source <- tolower(if ("source_name_ch1" %in% names(pd)) pd$source_name_ch1 else rep("", nrow(pd)))
  txt <- paste(title, source)
  pd$group <- "unknown"
  pd$group[grepl("healthy", txt)] <- "healthy"
  pd$group[grepl("osteoarthritis", txt)] <- "OA"
  pd$group[grepl("rheumatoid arthritis", txt)] <- "RA"
  pd$group[grepl("arthralgia", txt)] <- "arthralgia"
  pd$group[grepl("undifferentiated arthritis", txt)] <- "UA"
  pd
}

clean_gse283079 <- function(pd) {
  title <- tolower(if ("title" %in% names(pd)) pd$title else rep("", nrow(pd)))
  source <- tolower(if ("source_name_ch1" %in% names(pd)) pd$source_name_ch1 else rep("", nrow(pd)))
  txt <- paste(title, source)
  pd$group <- "unknown"
  pd$group[grepl("osteoarthritis|oa[_ ]syn", txt)] <- "OA"
  pd$group[grepl("non[- ]oa|control|healthy", txt)] <- "non_OA"
  pd
}

gse89408 <- clean_gse89408(parse_soft("数据/元数据/GSE89408_family.soft.gz"))
gse283079 <- clean_gse283079(parse_soft("数据/元数据/GSE283079_family.soft.gz"))
write.csv(gse89408, "结果/阶段0.7/GSE89408_patient_group_mapping.csv", row.names = FALSE)
write.csv(gse283079, "结果/阶段0.7/GSE283079_patient_group_mapping.csv", row.names = FALSE)

read_gse89408_matrix <- function(path) {
  # GEO count matrix is a gzipped tab-delimited gene x sample table.
  x <- fread(cmd = paste("gzip -cd", shQuote(path)), data.table = FALSE, check.names = FALSE)
  names(x)[1] <- "gene"
  rownames(x) <- x$gene
  x$gene <- NULL
  as.matrix(x)
}

  expr <- read_gse89408_matrix("数据/原始/GSE89408_GEO_count_matrix_rename.txt.gz")
sample_ids <- colnames(expr)
label_key <- function(x) {
  x <- tolower(x)
  x <- gsub("healthy", "normal", x)
  x <- gsub("osteoarthritis", "oa", x)
  x <- gsub("rheumatoid arthritis", "ra", x)
  x <- gsub("arthralgia", "ag", x)
  x <- gsub("undifferentiated arthritis", "undiff", x)
  x <- gsub("tissue|synovial biopsy|synovial", "", x)
  gsub("[^a-z0-9]+", "_", x)
}
idx <- match(label_key(sample_ids), label_key(gse89408$title))
mapping_ok <- !is.na(idx)
mapping <- data.frame(expression_sample = sample_ids,
                      metadata_sample = gse89408$geo_accession[idx],
                      mapped = mapping_ok,
                      group = gse89408$group[idx],
                      stringsAsFactors = FALSE)
write.csv(mapping, "结果/阶段0.7/GSE89408_expression_metadata_join.csv", row.names = FALSE)
write.csv(data.frame(n_genes = nrow(expr), n_samples = ncol(expr),
                     n_mapped = sum(mapping_ok),
                     group_table = paste(names(table(mapping$group)), as.integer(table(mapping$group)), collapse=";")),
          "结果/阶段0.7/GSE89408_expression_summary.csv", row.names = FALSE)

gse283079_expr <- data.frame(n_samples = nrow(gse283079),
                             expression_matrix_available = FALSE,
                             official_matrix_status = "not found by official GEO matrix/supplementary URLs",
                             raw_reads_status = "available through SRA according to GEO sample records",
                             stringsAsFactors = FALSE)
write.csv(gse283079_expr, "结果/阶段0.7/GSE283079_expression_access.csv", row.names = FALSE)

capture.output(sessionInfo(), file = "日志/stage0_7_sessionInfo.txt")
writeLines(c(
  paste("Completed", Sys.time()),
  paste("GSE89408 expression samples", ncol(expr)),
  paste("GSE89408 mapped samples", sum(mapping_ok)),
  paste("GSE283079 metadata samples", nrow(gse283079)),
  "GSE283079 processed expression matrix was not available from official GEO matrix/supplementary paths."
), "日志/stage0_7_acceptance_complete.txt")

print(table(gse89408$group))
print(table(gse283079$group))
print(head(mapping))
