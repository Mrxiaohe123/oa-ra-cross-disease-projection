options(stringsAsFactors = FALSE)

library(readxl)
library(data.table)
library(pdftools)

root_dir <- getwd()
raw_dir <- file.path(root_dir, "数据", "原始", "GSE283079_原论文补充")
meta_dir <- file.path(root_dir, "数据", "元数据")
result_dir <- file.path(root_dir, "结果", "阶段0.8")
log_dir <- file.path(root_dir, "日志", "阶段0.8")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

pdf_file <- file.path(raw_dir, "jciinsight-10-183690-s202.pdf")
xlsx_file <- file.path(raw_dir, "jciinsight-10-183690-s203.xlsx")

stopifnot(file.exists(pdf_file), file.exists(xlsx_file))

sha256_value <- vapply(c(pdf_file, xlsx_file), function(file_name) {
  output <- system2("shasum", c("-a", "256", shQuote(file_name)), stdout = TRUE)
  strsplit(output, "[[:space:]]+")[[1]][1]
}, character(1))

file_manifest <- data.table(
  file_name = basename(c(pdf_file, xlsx_file)),
  file_path = c(pdf_file, xlsx_file),
  file_size_bytes = file.info(c(pdf_file, xlsx_file))$size,
  sha256 = sha256_value
)
fwrite(file_manifest, file.path(result_dir, "supplement_file_manifest.csv"))

sheet_names <- excel_sheets(xlsx_file)
sheet_summary <- rbindlist(lapply(sheet_names, function(sheet_name) {
  sheet_data <- read_excel(xlsx_file, sheet = sheet_name, col_names = FALSE)
  sheet_data <- as.data.table(sheet_data)
  out_file <- file.path(result_dir, paste0("supporting_values_", make.names(sheet_name), ".csv"))
  fwrite(sheet_data, out_file)
  data.table(
    sheet_name = sheet_name,
    nrow = nrow(sheet_data),
    ncol = ncol(sheet_data),
    output_file = out_file,
    first_row = paste(as.character(unlist(sheet_data[1, ])), collapse = " | ")
  )
}), fill = TRUE)
fwrite(sheet_summary, file.path(result_dir, "supporting_values_sheet_summary.csv"))

pdf_text <- pdf_text(pdf_file)
writeLines(pdf_text, file.path(result_dir, "supplemental_data_text.txt"), useBytes = TRUE)

geo_file <- file.path(result_dir, "GSE283079_geo_patient_expression_mapping.csv")
if (file.exists(file.path(root_dir, "结果", "阶段0.7", "GSE283079_patient_group_mapping.csv"))) {
  geo_data <- fread(file.path(root_dir, "结果", "阶段0.7", "GSE283079_patient_group_mapping.csv"))
} else if (file.exists(file.path(root_dir, "结果", "Stage0.7", "GSE283079_patient_group_mapping.csv"))) {
  geo_data <- fread(file.path(root_dir, "结果", "Stage0.7", "GSE283079_patient_group_mapping.csv"))
} else {
  geo_data <- data.table()
}
if (nrow(geo_data) > 0) fwrite(geo_data, geo_file)

run_info_file <- file.path(meta_dir, "GSE283079_SRA_runinfo.csv")
if (file.exists(run_info_file) && nrow(geo_data) > 0) {
  run_info <- fread(run_info_file)
  sample_audit <- merge(
    geo_data[, .(geo_accession, title, group, description, relation, supplementary_file_1)],
    run_info[, .(SampleName, Run, bases, size_MB, LibraryLayout, BioProject, SRAStudy)],
    by.x = "geo_accession", by.y = "SampleName", all.x = TRUE
  )
  sample_audit[, raw_read_entry := !is.na(Run)]
  sample_audit[, processed_expression_entry := FALSE]
  sample_audit[, exact_patient_phenotype_entry := FALSE]
  sample_audit[, group_level_phenotype_entry := group %in% c("OA", "non_OA")]
  fwrite(sample_audit, file.path(result_dir, "GSE283079_sample_key_audit.csv"))
  cost_summary <- data.table(
    total_runs = nrow(run_info),
    total_samples = uniqueN(run_info$SampleName),
    total_bases = sum(run_info$bases, na.rm = TRUE),
    total_gigabases = sum(run_info$bases, na.rm = TRUE) / 1e9,
    total_download_mb = sum(run_info$size_MB, na.rm = TRUE),
    total_download_gb = sum(run_info$size_MB, na.rm = TRUE) / 1024,
    paired_end_runs = sum(run_info$LibraryLayout == "PAIRED", na.rm = TRUE),
    distinct_bioprojects = paste(unique(run_info$BioProject), collapse = ";"),
    distinct_sra_studies = paste(unique(run_info$SRAStudy), collapse = ";")
  )
  fwrite(cost_summary, file.path(result_dir, "GSE283079_raw_read_cost_summary.csv"))
}

fig2a_file <- file.path(result_dir, "supporting_values_Fig..2A.csv")
if (file.exists(fig2a_file)) {
  fig2a <- fread(fig2a_file, header = FALSE, fill = TRUE)
  count_row <- function(index) sum(!is.na(suppressWarnings(as.numeric(fig2a[[index]][-(1:3)]))))
  fig2a_count <- data.table(
    metric = c("Total", "Symptom", "Pain", "ADL", "Sports", "QOL"),
    inflammatory_numeric_points = c(count_row(1), count_row(4), count_row(7), count_row(10), count_row(13), count_row(16)),
    fibrotic_numeric_points = c(count_row(2), count_row(5), count_row(8), count_row(11), count_row(14), count_row(17)),
    patient_identifier_present = FALSE,
    exact_gsm_link_present = FALSE
  )
  fwrite(fig2a_count, file.path(result_dir, "paper_koos_point_count_audit.csv"))
}

mapping_audit <- data.table(
  cohort = c("GSE283079 OA", "GSE283079 non-OA", "GSE283079 all GEO samples"),
  expected_samples = c(36L, 5L, 41L),
  geo_metadata_samples = c(
    sum(grepl("OA", geo_data$group, fixed = TRUE) & !grepl("non", geo_data$group, ignore.case = TRUE)),
    sum(grepl("non", geo_data$group, ignore.case = TRUE)),
    nrow(geo_data)
  ),
  processed_expression_samples = c(0L, 0L, 0L),
  phenotype_rows_in_geo = c(0L, 0L, 0L),
  status = c("raw_reads_only_in_GEO", "raw_reads_only_in_GEO", "metadata_only_for_current_audit")
)
fwrite(mapping_audit, file.path(result_dir, "expression_phenotype_availability.csv"))

session_file <- file.path(log_dir, "stage0_8_sessionInfo.txt")
writeLines(capture.output(sessionInfo()), session_file)
writeLines(c(
  "Stage 0.8 script completed",
  paste("pdf_file", normalizePath(pdf_file)),
  paste("xlsx_file", normalizePath(xlsx_file)),
  paste("sheet_count", length(sheet_names)),
  paste("geo_row_count", nrow(geo_data))
), file.path(log_dir, "stage0_8_execution_status.txt"))

cat("Stage 0.8 audit completed\n")
cat("Supporting sheets:", length(sheet_names), "\n")
cat("GEO mapping rows:", nrow(geo_data), "\n")
