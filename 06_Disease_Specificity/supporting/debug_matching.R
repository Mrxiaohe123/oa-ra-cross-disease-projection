options(stringsAsFactors = FALSE)
out_dir <- "ANALYSIS_GATE3B_RESUME"
gene_expr <- readRDS(file.path(out_dir, "gse36700_rma_gene_expression.rds"))
all_z <- t(scale(t(gene_expr), center = TRUE, scale = TRUE))
up <- scan("结果/阶段1/frozen_ra_reference_up_genes.txt", what = "character", quiet = TRUE)
down <- scan("结果/阶段1/frozen_ra_reference_down_genes.txt", what = "character", quiet = TRUE)
manifest <- read.csv("结果/Stage1B增量验证/frozen_program_manifest.csv", stringsAsFactors = FALSE)
program_genes <- setNames(strsplit(manifest$genes, ";", fixed = TRUE), manifest$program)
comparator_genes <- unique(unlist(program_genes[setdiff(names(program_genes), c("frozen_ra_up", "frozen_ra_down"))]))
all_gene_candidates <- rownames(all_z)
all_gene_candidates <- all_gene_candidates[apply(all_z[all_gene_candidates, , drop = FALSE], 1, function(x) all(is.finite(x)))]
bg <- setdiff(all_gene_candidates, c(up, down, comparator_genes))
gene_mean_all <- rowMeans(gene_expr[all_gene_candidates, , drop = FALSE], na.rm = TRUE)
gene_sd_all <- apply(gene_expr[all_gene_candidates, , drop = FALSE], 1, sd, na.rm = TRUE)
qbin <- function(x) pmin(5L, floor((rank(x, ties.method = "first") - 1) * 5 / length(x)) + 1L)
bin_mean_all <- qbin(gene_mean_all)
bin_sd_all <- qbin(gene_sd_all)
gene_bin_all <- paste(bin_mean_all, bin_sd_all, sep = ":")
names(gene_bin_all) <- names(gene_mean_all)
bin_mean <- bin_mean_all[bg]
bin_sd <- bin_sd_all[bg]
gene_bin <- gene_bin_all[bg]
up_use <- intersect(up, rownames(all_z))
down_use <- intersect(down, rownames(all_z))
cat("all", length(all_gene_candidates), "bg", length(bg), "up", length(up_use), "down", length(down_use), "\n")
cat("names_all", sum(up_use %in% names(gene_bin_all)), "names_bg", sum(up_use %in% names(gene_bin)), "\n")
cat("gene_bin length", length(gene_bin), "names", length(names(gene_bin)), "\n")
print(sort(table(gene_bin_all), decreasing = TRUE)[1:10])
cat("bin counts", sum(bin_mean == 4), sum(bin_sd == 3), sum(bin_mean == 4 & bin_sd == 3), "\n")
for (g in up_use[1:10]) {
  gb <- strsplit(gene_bin_all[[g]], ":", fixed = TRUE)[[1]]
  gi <- as.integer(gb[1]); gj <- as.integer(gb[2])
  avail <- setdiff(names(gene_bin)[bin_mean == gi & bin_sd == gj], character(0))
  cat(g, gene_bin_all[[g]], "same_bin", length(avail), "\n")
}
set.seed(20261030)
choose_debug <- function(target, already) {
  chosen <- character(0)
  for (k in seq_along(target)) {
    g <- target[k]
    gb <- strsplit(gene_bin_all[[g]], ":", fixed = TRUE)[[1]]
    gi <- as.integer(gb[1]); gj <- as.integer(gb[2])
    avail <- setdiff(names(gene_bin)[bin_mean == gi & bin_sd == gj], c(already, chosen))
    if (!length(avail)) {
      d <- abs(bin_mean - gi) + abs(bin_sd - gj)
      avail <- setdiff(names(gene_bin)[d == min(d)], c(already, chosen))
    }
    if (length(avail) < 1L) {
      cat("FAIL", k, g, "target_bin", gi, gj, "chosen", length(chosen), "\n")
      return(NULL)
    }
    avail <- sort(as.character(avail))
    pick <- floor(runif(1L, min = 0, max = length(avail))) + 1L
    chosen <- c(chosen, avail[pick])
  }
  chosen
}
u <- choose_debug(up_use, character(0))
cat("up chosen", if (is.null(u)) 0 else length(u), "\n")
d <- choose_debug(down_use, u)
cat("down chosen", if (is.null(d)) 0 else length(d), "\n")
