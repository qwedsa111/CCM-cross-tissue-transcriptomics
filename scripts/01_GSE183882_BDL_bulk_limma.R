#!/usr/bin/env Rscript
# ==============================================================================
# GSE183882 Mouse BDL Liver Bulk RNA-seq Differential Expression Analysis
# ==============================================================================
# Cleaned from the original 04_bulk.R workflow to retain only the GSE183882
# dataset reported in the manuscript (Table 2; Section 2.3), removing sandbox-
# specific library paths, unused exploratory datasets, and legacy errors.
#
# Manuscript:
#   Cross-tissue transcriptomic integration identifies liver-heart fibrotic
#   programs and candidate MSC-EV miRNAs in cirrhotic cardiomyopathy (V4.0)
#
# Input (download from NCBI GEO: GSE183882):
#   GSE183882_normalized_counts_mouse_deseq2.txt.gz
#   (DESeq2-normalized matrix whose header line omits the leading gene-ID label;
#    row identifiers are Ensembl gene IDs, mapped to MGI symbols separately.)
#
# Statistical method:
#   - Transformation: log2(DESeq2-normalized count + 1)
#   - Contrasts analyzed separately:
#       1) BDL day 7 (BDL7) vs. Sham  (n = 4 animals/group)
#       2) BDL day 28 (BDL28) vs. Sham (n = 4 animals/group)
#   - Model: limma-trend with robust empirical Bayes moderation
#     (lmFit -> contrasts.fit -> eBayes(robust = TRUE, trend = TRUE))
#   - Multiple-testing adjustment: Benjamini-Hochberg (BH) FDR
#
# Usage:
#   Rscript scripts/01_GSE183882_BDL_bulk_limma.R [input_matrix] [output_dir]
#
# Default relative paths (run from repository root):
#   input_matrix = "data/GSE183882/GSE183882_normalized_counts_mouse_deseq2.txt.gz"
#   output_dir   = "results"
# ==============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(limma)
})

# ------------------------------------------------------------------------------
# 1. Parse command-line arguments (relative paths by default)
# ------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path("data", "GSE183882", "GSE183882_normalized_counts_mouse_deseq2.txt.gz")
}

out_dir <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  "results"
}

if (!file.exists(input_file)) {
  stop(
    "Input matrix not found: ", input_file, "\n",
    "Download GSE183882_normalized_counts_mouse_deseq2.txt.gz from NCBI GEO ",
    "(accession GSE183882) and place it in data/GSE183882/ or pass its path."
  )
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 2. Matrix reader and limma-trend differential expression function
#    (exact mathematical implementation from original 04_bulk.R)
# ------------------------------------------------------------------------------
read_matrix_noheader <- function(f) {
  con <- gzfile(f, open = "rt")
  on.exit(close(con), add = TRUE)
  first_line <- readLines(con, n = 1)
  cols <- strsplit(trimws(first_line), "[[:space:]]+")[[1]]

  x <- read.table(
    gzfile(f),
    skip = 1,
    header = FALSE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    sep = "",
    comment.char = ""
  )
  colnames(x) <- c("gene", cols)
  rownames(x) <- x$gene
  x <- x[, -1, drop = FALSE]
  x[] <- lapply(x, as.numeric)
  return(x)
}

run_limma_trend <- function(x, groups, g1, g0, label, log_offset = 1) {
  keep <- groups %in% c(g1, g0)
  x_sub <- x[, keep, drop = FALSE]
  grp_sub <- groups[keep]

  y <- log2(as.matrix(x_sub) + log_offset)
  design <- model.matrix(~ 0 + factor(grp_sub, levels = c(g0, g1)))
  colnames(design) <- c("Control", "Case")

  fit <- lmFit(y, design)
  fit <- contrasts.fit(fit, makeContrasts(Case - Control, levels = design))
  fit <- eBayes(fit, robust = TRUE, trend = TRUE)

  tab <- topTable(fit, number = Inf, sort.by = "P")
  tab$gene <- rownames(tab)
  tab$FDR <- tab$adj.P.Val

  write.csv(tab, file.path(out_dir, paste0(label, "_DEG.csv")), row.names = TRUE)
  list(tab = tab, y = y, groups = grp_sub)
}

# ------------------------------------------------------------------------------
# 3. Run GSE183882 BDL day 7 vs. Sham and BDL day 28 vs. Sham
# ------------------------------------------------------------------------------
expr_mat <- read_matrix_noheader(input_file)
sample_names <- colnames(expr_mat)

grp <- ifelse(
  grepl("BDL7", sample_names), "BDL7",
  ifelse(
    grepl("BDL28", sample_names), "BDL28",
    ifelse(grepl("Sham", sample_names), "Sham", NA_character_)
  )
)

valid_samples <- !is.na(grp)
expr_mat <- expr_mat[, valid_samples, drop = FALSE]
grp <- grp[valid_samples]

message(sprintf(
  "GSE183882 loaded: %d features x %d samples (Sham=%d, BDL7=%d, BDL28=%d)",
  nrow(expr_mat), ncol(expr_mat),
  sum(grp == "Sham"), sum(grp == "BDL7"), sum(grp == "BDL28")
))

res_day7  <- run_limma_trend(expr_mat, grp, g1 = "BDL7",  g0 = "Sham", label = "GSE183882_BDL7_vs_Sham")
res_day28 <- run_limma_trend(expr_mat, grp, g1 = "BDL28", g0 = "Sham", label = "GSE183882_BDL28_vs_Sham")

# Export biological design table
design_df <- data.frame(sample = colnames(expr_mat), group = grp)
write.csv(design_df, file.path(out_dir, "GSE183882_design.csv"), row.names = FALSE)

message("Completed GSE183882 limma-trend analysis. Outputs written to: ", out_dir)
