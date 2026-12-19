# ==============================================================================
# fill_nominal_p_and_overlap_check.R
# Local Pre-Submission Audit & Genome-Wide Cross-Tissue Concordance Script
# ==============================================================================
# Purpose:
#   1. Extract the 8 missing exact nominal P values for Table 4 (marked with '—†')
#      from your local GSE277073 (limma-trend) and GSE304630 (edgeR QL) CSV files.
#   2. Perform an optional genome-wide cross-tissue overlap test (Fisher's exact
#      test + Spearman log2FC correlation) between BDL liver (GSE183882) and
#      murine cardiac datasets (GSE277073 / GSE304630) to strengthen statistical
#      rigor if requested during peer review.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

# ---- EDIT THESE PATHS TO MATCH YOUR LOCAL CSV OUTPUTS ----
gse183882_d28_csv <- "results/GSE183882_BDL_D28_vs_Sham_limma.csv"
gse277073_csv     <- "results/GSE277073_CCl4_CF_limma_trend.csv"
gse304630_wd24_csv <- "results/GSE304630_FozWD24w_vs_WTchow_edgeR.csv"
gse304630_reg_csv  <- "results/GSE304630_R8w_vs_FozWD24w_edgeR.csv"

extract_genes <- function(path, genes, gene_col = "Gene") {
  if (!file.exists(path)) {
    message("File not found (update path): ", path)
    return(NULL)
  }
  df <- read.csv(path, stringsAsFactors = FALSE)
  df %>% filter(tolower(.data[[gene_col]]) %in% tolower(genes))
}

cat("=== 1. Missing Nominal P Values for Table 4 ===\n")
print(extract_genes(gse277073_csv, c("Fn1", "Postn")))
print(extract_genes(gse304630_wd24_csv, c("Icam1", "Col6a2", "Col6a1", "Col6a3")))
print(extract_genes(gse304630_reg_csv, c("Lgals3", "Postn")))

cat("\n=== 2. Genome-Wide Liver-Heart Concordance Check (Fisher + Spearman) ===\n")
run_overlap <- function(liver_path, heart_path, label,
                        l_gene="Gene", l_fc="logFC", l_fdr="adj.P.Val",
                        h_gene="Gene", h_fc="logFC", h_fdr="FDR") {
  if (!file.exists(liver_path) || !file.exists(heart_path)) {
    message("Skipping ", label, " (update CSV paths first).")
    return(invisible(NULL))
  }
  liv <- read.csv(liver_path, stringsAsFactors = FALSE) %>%
    transmute(gene = toupper(.data[[l_gene]]), fc_l = .data[[l_fc]], fdr_l = .data[[l_fdr]]) %>%
    distinct(gene, .keep_all = TRUE)
  hrt <- read.csv(heart_path, stringsAsFactors = FALSE) %>%
    transmute(gene = toupper(.data[[h_gene]]), fc_h = .data[[h_fc]], fdr_h = .data[[h_fdr]]) %>%
    distinct(gene, .keep_all = TRUE)
  m <- inner_join(liv, hrt, by = "gene")
  up_l <- m$fc_l > 0 & m$fdr_l < 0.05
  up_h <- m$fc_h > 0 & m$fdr_h < 0.05
  ft <- fisher.test(table(LiverUp = up_l, HeartUp = up_h), alternative = "greater")
  sp <- cor.test(m$fc_l, m$fc_h, method = "spearman")
  cat(sprintf("%s: universe=%d | shared_up=%d | Fisher OR=%.2f, P=%.3e | Spearman rho=%.3f, P=%.3e\n",
              label, nrow(m), sum(up_l & up_h), ft$estimate, ft$p.value, sp$estimate, sp$p.value))
}

run_overlap(gse183882_d28_csv, gse277073_csv, "BDL_D28 vs CCl4_CF", h_fdr = "adj.P.Val")
run_overlap(gse183882_d28_csv, gse304630_wd24_csv, "BDL_D28 vs MASLD_HFpEF_Heart", h_fdr = "FDR")
