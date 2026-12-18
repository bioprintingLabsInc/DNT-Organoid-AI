#!/usr/bin/env Rscript
# Universal edgeR-TMM Quasi-Likelihood Differential Expression Runner
# Suitable for unnormalized integer or unrounded fractional/estimated gene-level counts
# (e.g., Salmon/RSEM gene counts without transcript EffectiveLength).

suppressPackageStartupMessages({
  library(jsonlite)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: run_edger_tmm.R <counts.tsv> <samples.tsv> <output.json> [design_formula]")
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
y <- edgeR::DGEList(counts = counts_mat, group = samples_df$condition)
keep <- edgeR::filterByExpr(y, design = design)
if (sum(keep) < 10) {
  keep <- rowSums(counts_mat > 0) > 0
}
y <- y[keep, , keep.lib.sizes = FALSE]
y <- edgeR::calcNormFactors(y, method = "TMM")
y <- edgeR::estimateDisp(y, design, robust = TRUE)
fit <- edgeR::glmQLFit(y, design, robust = TRUE)

if (grepl("~\\s*0\\s*\\+", design_str)) {
  cont <- limma::makeContrasts(treatment_vs_control = conditiontreatment - conditioncontrol, levels = design)
  qlf <- edgeR::glmQLFTest(fit, contrast = cont)
} else {
  coef_idx <- grep("conditiontreatment", colnames(design))[1]
  qlf <- edgeR::glmQLFTest(fit, coef = coef_idx)
}

tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
tt$gene_id <- rownames(tt)
tt$base_mean <- rowMeans(counts_mat[rownames(tt), , drop = FALSE])
tt$stat_f <- tt$F

res <- list(
  status = "OK",
  method = "edger_tmm_qlf",
  test_statistic_type = "quasi_likelihood_f",
  r_version = R.version.string,
  packages = list(
    edgeR = as.character(packageVersion("edgeR")),
    limma = as.character(packageVersion("limma"))
  ),
  n_genes_input = nrow(counts_mat),
  n_genes_tested = nrow(tt),
  tmm_norm_factors = as.numeric(y$samples$norm.factors),
  results = tt[, c("gene_id", "base_mean", "logFC", "stat_f", "PValue", "FDR")]
)
jsonlite::write_json(res, out_path, auto_unbox = TRUE)
