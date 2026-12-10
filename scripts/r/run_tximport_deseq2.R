#!/usr/bin/env Rscript

# Headless R execution bridge for transcript-length-aware differential expression
# Uses official Bioconductor tximport + DESeq2::DESeqDataSetFromTximport (avgTxLength offset)

suppressPackageStartupMessages({
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  cat("Usage: Rscript run_tximport_deseq2.R <samples.tsv> <tx2gene.tsv> <out.json> <formula>\n", file = stderr())
  quit(status = 1)
}

samples_path <- args[1]
tx2gene_path <- args[2]
out_path <- args[3]
formula_str <- args[4]

req_pkgs <- c("tximport", "DESeq2")
for (p in req_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop(paste("Missing required R package:", p))
  }
}

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})

samples_df <- read.delim(samples_path, stringsAsFactors = FALSE, check.names = FALSE)
tx2g_raw <- read.delim(tx2gene_path, stringsAsFactors = FALSE, check.names = FALSE)
if (ncol(tx2g_raw) < 2) {
  stop("tx2gene file must have at least 2 columns (TXNAME, GENEID)")
}
tx2g <- data.frame(
  TXNAME = sub("\\.[0-9]+$", "", as.character(tx2g_raw[[1]])),
  GENEID = sub("\\.[0-9]+$", "", as.character(tx2g_raw[[2]])),
  stringsAsFactors = FALSE
)
tx2g <- tx2g[!is.na(tx2g$TXNAME) & tx2g$TXNAME != "" & !is.na(tx2g$GENEID) & tx2g$GENEID != "", ]
tx2g <- unique(tx2g)
ambig_n <- sum(duplicated(tx2g$TXNAME))
if (ambig_n > 0) {
  stop(paste("Ambiguous transcript-to-gene mappings detected in tx2gene reference:", ambig_n))
}

files <- setNames(as.character(samples_df$quant_file), as.character(samples_df$sample_id))
if (!all(file.exists(files))) {
  missing_f <- files[!file.exists(files)]
  stop(paste("Missing Salmon quant file(s):", paste(missing_f, collapse = ", ")))
}

# Verify transcript overlap with tx2gene across ALL sample files
per_sample_overlap <- list()
min_overlap_pct <- 100.0
for (sid in names(files)) {
  sf <- read.delim(files[[sid]], stringsAsFactors = FALSE, check.names = FALSE)
  sf_tx <- unique(sub("\\.[0-9]+$", "", as.character(sf$Name)))
  ov_n <- sum(sf_tx %in% tx2g$TXNAME)
  ov_pct <- if (length(sf_tx) > 0) (100.0 * ov_n / length(sf_tx)) else 0.0
  if (ov_n == 0) {
    stop(paste("Zero overlap between Salmon transcript IDs and tx2gene reference for sample:", sid))
  }
  min_overlap_pct <- min(min_overlap_pct, ov_pct)
  per_sample_overlap[[sid]] <- list(
    salmon_transcripts = length(sf_tx),
    matched_transcripts = ov_n,
    overlap_percent = round(ov_pct, 4)
  )
}

txi <- tximport::tximport(
  files = files,
  type = "salmon",
  tx2gene = tx2g,
  ignoreTxVersion = TRUE,
  countsFromAbundance = "no"
)

samples_df$condition <- factor(samples_df$condition, levels = c("control", "treatment"))
if (grepl("\\bbatch\\b", formula_str) && "batch" %in% colnames(samples_df)) {
  if (any(is.na(samples_df$batch) | trimws(as.character(samples_df$batch)) == "")) {
    stop("Design formula references 'batch' but one or more samples lack batch metadata.")
  }
  samples_df$batch <- factor(samples_df$batch)
}
if (grepl("\\bbiological_source\\b", formula_str) && "biological_source" %in% colnames(samples_df)) {
  if (any(is.na(samples_df$biological_source) | trimws(as.character(samples_df$biological_source)) == "")) {
    stop("Design formula references 'biological_source' but one or more samples lack biological_source metadata.")
  }
  samples_df$biological_source <- factor(samples_df$biological_source)
}
rownames(samples_df) <- samples_df$sample_id

design_formula <- as.formula(formula_str)
dds <- DESeq2::DESeqDataSetFromTximport(txi, colData = samples_df, design = design_formula)

n_ctrl <- sum(samples_df$condition == "control")
n_trt <- sum(samples_df$condition == "treatment")
min_grp <- max(1L, min(n_ctrl, n_trt))
keep <- rowSums(DESeq2::counts(dds) >= 10) >= min_grp
if (sum(keep) < 10) {
  keep <- rowSums(DESeq2::counts(dds) > 0) > 0
}
total_txi_genes <- nrow(dds)
dds_sub <- dds[keep, ]
evaluated_genes <- nrow(dds_sub)

dds_sub <- DESeq2::DESeq(dds_sub, quiet = TRUE)
res <- DESeq2::results(dds_sub, contrast = c("condition", "treatment", "control"))
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

# Classify status faithfully without fabricating missing values
res_df$result_status <- "OK"
res_df$result_status[is.na(res_df$log2FoldChange) | is.na(res_df$stat)] <- "NON_ESTIMABLE"
res_df$result_status[!is.na(res_df$log2FoldChange) & !is.na(res_df$stat) & is.na(res_df$pvalue)] <- "OUTLIER"
res_df$result_status[!is.na(res_df$pvalue) & is.na(res_df$padj)] <- "LOW_COUNT"

out_rows <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "result_status")]

out_obj <- list(
  status = "OK",
  method = "deseq2_tximport_wald",
  de_version = "deseq2_tximport_v1",
  r_version = paste0(R.version$major, ".", R.version$minor),
  packages = list(
    tximport = as.character(packageVersion("tximport")),
    DESeq2 = as.character(packageVersion("DESeq2"))
  ),
  formula = formula_str,
  tx_reference_overlap = list(
    ambiguous_tx_mappings = ambig_n,
    min_overlap_percent = round(min_overlap_pct, 4),
    per_sample = per_sample_overlap
  ),
  counts_summary = list(
    total_genes_in_txi = total_txi_genes,
    evaluated_genes = evaluated_genes,
    excluded_low_count_genes = total_txi_genes - evaluated_genes
  ),
  results = out_rows
)

jsonlite::write_json(out_obj, out_path, auto_unbox = TRUE, na = "null")
