#!/usr/bin/env Rscript
# Non-rounded fractional/estimated count differential expression via DESeq2 median-of-ratios size factors + limma::voom

suppressPackageStartupMessages({
  library(jsonlite)
  library(limma)
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: run_limma_voom.R <counts.tsv> <samples.tsv> <output.json> [design_formula]")
}

counts_path <- args[1]
samples_path <- args[2]
out_path <- args[3]
design_str <- if (length(args) >= 4) args[4] else "~ 0 + condition"

counts_df <- read.delim(counts_path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
samples_df <- read.delim(samples_path, check.names = FALSE, stringsAsFactors = FALSE)
counts_mat <- as.matrix(counts_df[, samples_df$sample_id, drop = FALSE])
storage.mode(counts_mat) <- "numeric"

samples_df$condition <- factor(samples_df$condition, levels = c("control", "treatment"))
if ("batch" %in% colnames(samples_df) && length(unique(samples_df$batch)) > 1) {
  samples_df$batch <- factor(samples_df$batch)
}
if ("biological_source" %in% colnames(samples_df) && length(unique(samples_df$biological_source)) > 1) {
  samples_df$biological_source <- factor(samples_df$biological_source)
}

design <- model.matrix(as.formula(design_str), data = samples_df)
keep <- rowSums(counts_mat >= 10) >= min(table(samples_df$condition))
if (sum(keep) < 10) {
  keep <- rowSums(counts_mat > 0) > 0
}
counts_sub <- counts_mat[keep, , drop = FALSE]
sf <- tryCatch(
  DESeq2::estimateSizeFactorsForMatrix(counts_sub, type = "ratio"),
  error = function(e) DESeq2::estimateSizeFactorsForMatrix(counts_sub, type = "poscounts")
)
eff_lib_size <- sf * mean(colSums(counts_sub))
v <- limma::voom(counts = counts_sub, design = design, lib.size = eff_lib_size, plot = FALSE)
fit <- limma::lmFit(v, design)

if (grepl("~\\s*0\\s*\\+", design_str)) {
  cont <- limma::makeContrasts(treatment_vs_control = conditiontreatment - conditioncontrol, levels = design)
  fit2 <- limma::contrasts.fit(fit, cont)
} else {
  fit2 <- fit
}
fit2 <- limma::eBayes(fit2)
coef_name <- if ("treatment_vs_control" %in% colnames(fit2$coefficients)) "treatment_vs_control" else grep("conditiontreatment", colnames(fit2$coefficients), value = TRUE)[1]
tt <- limma::topTable(fit2, coef = coef_name, number = Inf, sort.by = "none")
tt$gene_id <- rownames(tt)
tt$base_mean <- rowMeans(counts_mat[rownames(tt), , drop = FALSE])

res <- list(
  status = "OK",
  method = "limma_voom_median_of_ratios",
  test_statistic_type = "moderated_t",
  r_version = R.version.string,
  packages = list(
    limma = as.character(packageVersion("limma")),
    DESeq2 = as.character(packageVersion("DESeq2"))
  ),
  n_genes_input = nrow(counts_mat),
  n_genes_tested = nrow(tt),
  results = tt[, c("gene_id", "base_mean", "logFC", "t", "P.Value", "adj.P.Val")]
)
jsonlite::write_json(res, out_path, auto_unbox = TRUE)
