#!/usr/bin/env Rscript
# GSE136103 donor-level pseudobulk differential expression
# Version 0.3: primary lineage-restricted analyses + all-fractions sensitivity analyses.
# Statistical method: edgeR quasi-likelihood pipeline with TMM normalization.
# Biological replicate: donor (not individual cell).
#
# Usage:
#   Rscript run_edgeR_pseudobulk_v0.3.R /path/to/input_package /path/to/output
#
# Required input files:
#   sample_manifest_primary.csv
#   sample_manifest_sensitivity.csv
#   pseudobulk_primary_MPs_CD45pos.csv.gz
#   pseudobulk_primary_Endothelia_CD45neg.csv.gz
#   pseudobulk_primary_Mesenchyme_CD45neg.csv.gz
#   pseudobulk_sensitivity_allFractions_MPs.csv.gz
#   pseudobulk_sensitivity_allFractions_Endothelia.csv.gz
#   pseudobulk_sensitivity_allFractions_Mesenchyme.csv.gz

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "."
output_dir <- if (length(args) >= 2) args[[2]] else file.path(input_dir, "edgeR_results_v0.3")

if (!requireNamespace("edgeR", quietly = TRUE)) {
  stop("Package 'edgeR' is not installed. Install Bioconductor edgeR before running.")
}
suppressPackageStartupMessages(library(edgeR))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
primary_dir <- file.path(output_dir, "primary")
sensitivity_dir <- file.path(output_dir, "sensitivity")
dir.create(primary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sensitivity_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(output_dir, "edgeR_run_log.txt")
sink(log_file, split = TRUE)

cat("GSE136103 edgeR pseudobulk analysis v0.3\n")
cat("Input directory:", normalizePath(input_dir), "\n")
cat("Output directory:", normalizePath(output_dir), "\n")
cat("edgeR version:", as.character(packageVersion("edgeR")), "\n\n")

primary_manifest <- read.csv(
  file.path(input_dir, "sample_manifest_primary.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)
sensitivity_manifest <- read.csv(
  file.path(input_dir, "sample_manifest_sensitivity.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)

# Robustly coerce CSV logical fields, while rejecting unknown values.
as_flag <- function(x, field_name) {
  if (is.logical(x)) return(x)
  y <- tolower(trimws(as.character(x)))
  out <- ifelse(y %in% c("true", "t", "1", "yes"), TRUE,
                ifelse(y %in% c("false", "f", "0", "no"), FALSE, NA))
  if (anyNA(out)) stop("Unrecognized logical value in ", field_name)
  as.logical(out)
}

primary_manifest$include_min20 <- as_flag(primary_manifest$include_min20, "primary include_min20")
sensitivity_manifest$include_min20 <- as_flag(sensitivity_manifest$include_min20, "sensitivity include_min20")

candidate_genes <- c(
  "SPP1", "TREM2", "LGALS3", "CCL2", "TNFSF12", "PDGFB", "TGFB1",
  "COL1A1", "POSTN", "VCAM1", "ICAM1", "CD44", "ITGA5", "ITGB1",
  "TNFRSF12A", "PDGFRB", "CCR2", "TGFBR1", "TGFBR2", "GPNMB",
  "APOE", "TYROBP", "LST1", "FCER1G"
)

read_count_matrix <- function(path) {
  x <- read.csv(gzfile(path), row.names = 1, check.names = FALSE)
  x <- as.matrix(x)
  if (is.null(rownames(x)) || anyNA(rownames(x)) || any(rownames(x) == "")) {
    stop("Missing/blank gene identifiers in ", basename(path))
  }
  if (anyDuplicated(rownames(x))) {
    stop("Duplicated gene identifiers in ", basename(path))
  }
  suppressWarnings(storage.mode(x) <- "numeric")
  if (anyNA(x) || any(!is.finite(x))) stop("Non-finite counts in ", basename(path))
  if (any(x < 0)) stop("Negative counts in ", basename(path))
  if (any(abs(x - round(x)) > 0)) stop("Non-integer raw counts in ", basename(path))
  storage.mode(x) <- "integer"
  x
}

run_edger <- function(cell_type, count_file, manifest, analysis_type, out_dir) {
  cat("\n----------------------------------------\n")
  cat("Analysis:", analysis_type, "| Cell type:", cell_type, "\n")
  cat("Count matrix:", count_file, "\n")

  counts_all <- read_count_matrix(file.path(input_dir, count_file))
  if (anyDuplicated(colnames(counts_all))) stop("Duplicated sample columns in ", count_file)

  meta_all <- manifest[manifest$cell_type == cell_type, , drop = FALSE]
  meta <- meta_all[meta_all$include_min20, , drop = FALSE]

  if (nrow(meta) == 0) stop("No eligible samples for ", analysis_type, "/", cell_type)
  if (anyDuplicated(meta$sample_id)) stop("Duplicated sample_id in manifest for ", cell_type)
  missing_ids <- setdiff(meta$sample_id, colnames(counts_all))
  if (length(missing_ids) > 0) {
    stop("Manifest samples missing from matrix: ", paste(missing_ids, collapse = ", "))
  }

  # Keep only manifest-approved samples; this explicitly excludes low-cell columns.
  counts <- counts_all[, meta$sample_id, drop = FALSE]
  if (!identical(colnames(counts), meta$sample_id)) stop("Sample order mismatch after alignment")

  if (anyDuplicated(meta$donor)) stop("A donor appears more than once in ", cell_type)
  meta$condition <- factor(meta$condition, levels = c("Healthy", "Cirrhotic"))
  group_n <- table(meta$condition)
  if (length(group_n) != 2 || any(group_n < 2)) {
    stop("Insufficient donor-level replicates for ", analysis_type, "/", cell_type)
  }

  cat("Donor-level n: Healthy =", as.integer(group_n[["Healthy"]]),
      "; Cirrhotic =", as.integer(group_n[["Cirrhotic"]]), "\n")
  cat("Genes before filterByExpr:", nrow(counts), "\n")
  cat("Library sizes:", paste(colSums(counts), collapse = ", "), "\n")

  y <- DGEList(counts = counts, group = meta$condition)
  keep <- filterByExpr(y, group = meta$condition)
  if (sum(keep) < 2) stop("Too few genes retained by filterByExpr")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")

  design <- model.matrix(~ condition, data = meta)
  if (qr(design)$rank < ncol(design)) stop("Design matrix is not full rank")
  if (!("conditionCirrhotic" %in% colnames(design))) {
    stop("Expected coefficient conditionCirrhotic not found")
  }

  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = "conditionCirrhotic")
  tab <- topTags(qlf, n = Inf, sort.by = "PValue")$table
  tab$gene <- rownames(tab)
  tab <- tab[, c("gene", setdiff(colnames(tab), "gene")), drop = FALSE]

  prefix <- paste0(analysis_type, "_", cell_type)
  write.csv(tab, file.path(out_dir, paste0("DEG_edgeR_", prefix, ".csv")), row.names = FALSE)
  write.csv(meta, file.path(out_dir, paste0("manifest_", prefix, ".csv")), row.names = FALSE)

  candidate_present <- data.frame(
    gene = candidate_genes,
    retained_by_filterByExpr = candidate_genes %in% rownames(y),
    stringsAsFactors = FALSE
  )
  candidate_tab <- merge(candidate_present, tab, by = "gene", all.x = TRUE, sort = FALSE)
  write.csv(candidate_tab, file.path(out_dir, paste0("candidate_genes_", prefix, ".csv")),
            row.names = FALSE)

  norm_samples <- y$samples
  norm_samples$sample_id <- rownames(norm_samples)
  norm_samples$condition <- meta$condition[match(norm_samples$sample_id, meta$sample_id)]
  norm_samples$donor <- meta$donor[match(norm_samples$sample_id, meta$sample_id)]
  write.csv(norm_samples, file.path(out_dir, paste0("normalization_", prefix, ".csv")),
            row.names = FALSE)

  write.csv(
    data.frame(gene = rownames(y), stringsAsFactors = FALSE),
    file.path(out_dir, paste0("genes_retained_", prefix, ".csv")),
    row.names = FALSE
  )

  summary_row <- data.frame(
    analysis = analysis_type,
    cell_type = cell_type,
    n_healthy = as.integer(group_n[["Healthy"]]),
    n_cirrhotic = as.integer(group_n[["Cirrhotic"]]),
    genes_input = nrow(counts),
    genes_retained = nrow(y),
    min_cells = 20,
    contrast = "Cirrhotic_vs_Healthy",
    significant_FDR_0.05 = sum(tab$FDR < 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  cat("Genes after filterByExpr:", nrow(y), "\n")
  cat("Genes FDR < 0.05:", summary_row$significant_FDR_0.05, "\n")
  cat("Top genes:\n")
  print(utils::head(tab, 10))
  return(summary_row)
}

summary_rows <- list()

# Primary analyses: retain the prespecified lineage-specific sort fraction.
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "MPs", "pseudobulk_primary_MPs_CD45pos.csv.gz",
  primary_manifest, "primary", primary_dir
)
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "Endothelia", "pseudobulk_primary_Endothelia_CD45neg.csv.gz",
  primary_manifest, "primary", primary_dir
)
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "Mesenchyme", "pseudobulk_primary_Mesenchyme_CD45neg.csv.gz",
  primary_manifest, "primary", primary_dir
)

# Sensitivity analyses: use all available sort fractions, with the same >=20-cell rule.
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "MPs", "pseudobulk_sensitivity_allFractions_MPs.csv.gz",
  sensitivity_manifest, "sensitivity", sensitivity_dir
)
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "Endothelia", "pseudobulk_sensitivity_allFractions_Endothelia.csv.gz",
  sensitivity_manifest, "sensitivity", sensitivity_dir
)
summary_rows[[length(summary_rows) + 1]] <- run_edger(
  "Mesenchyme", "pseudobulk_sensitivity_allFractions_Mesenchyme.csv.gz",
  sensitivity_manifest, "sensitivity", sensitivity_dir
)

summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(output_dir, "edgeR_analysis_summary.csv"), row.names = FALSE)

capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
cat("\nAll six edgeR analyses completed successfully.\n")
print(summary_table)

sink()
