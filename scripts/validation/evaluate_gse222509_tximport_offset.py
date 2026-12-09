"""Evaluate tximport-equivalent DESeq2(normMatrix=avgTxLength) on GSE222509 Salmon quantifications."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import tarfile

import numpy as np
import pandas as pd
from scipy import stats

os.chdir(r"C:\Projects\DNT-Organoid-AI")
R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"
OUT_DIR = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch\benchmarks")
OUT_DIR.mkdir(parents=True, exist_ok=True)

pipe_csv = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch\e2e_runs\RUN_20261208_205334_GSE222509_d0d5bb6b\deseq2_results.csv")
pipe_df = pd.read_csv(pipe_csv)
ctrl_sids = str(pipe_df["control_gsm_ids"].iloc[0]).split(";")
trt_sids = str(pipe_df["treatment_gsm_ids"].iloc[0]).split(";")
all_sids = ctrl_sids + trt_sids

tx2g = {}
with open("data/references/ensembl_transcript_to_gene.tsv", encoding="utf-8") as f:
    next(f)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            tx2g[parts[0].split(".", 1)[0]] = parts[1].split(".", 1)[0]

nr_dict, el_dict = {}, {}
with tarfile.open("data/raw/GSE222509/GSE222509_RAW.tar", "r") as tf:
    for m in tf.getmembers():
        if not m.isfile():
            continue
        gsm = Path(m.name).name.split("_", 1)[0]
        with gzip.open(tf.extractfile(m), "rt", encoding="utf-8") as gf:
            qdf = pd.read_csv(gf, sep="\t", usecols=["Name", "EffectiveLength", "TPM", "NumReads"])
        qdf["gene_id"] = qdf["Name"].astype(str).str.split(".").str[0].map(tx2g)
        qdf = qdf.dropna(subset=["gene_id"])
        qdf["ab_len"] = qdf["TPM"] * qdf["EffectiveLength"]
        g = qdf.groupby("gene_id")
        nr_dict[gsm] = g["NumReads"].sum()
        tp = g["TPM"].sum()
        # tximport abundance-weighted average transcript length; fallback to simple mean EffectiveLength when TPM==0
        el_w = g["ab_len"].sum() / tp.replace(0, np.nan)
        el_s = g["EffectiveLength"].mean()
        el_dict[gsm] = el_w.fillna(el_s)

nr_df = pd.DataFrame(nr_dict)[all_sids].fillna(0.0)
el_df = pd.DataFrame(el_dict)[all_sids]
# Fill any remaining NA EffectiveLength across samples with row mean, then global median
el_df = el_df.apply(lambda r: r.fillna(r.mean()), axis=1).fillna(float(el_df.median().median()))
el_df = el_df.clip(lower=1.0)

nr_tsv = OUT_DIR / "gse222509_tximport_counts.tsv"
el_tsv = OUT_DIR / "gse222509_tximport_avglen.tsv"
out_csv = OUT_DIR / "gse222509_deseq2_tximport_offset.csv"
nr_df.round().astype(int).to_csv(nr_tsv, sep="\t")
el_df.to_csv(el_tsv, sep="\t")

r_script = OUT_DIR / "run_deseq2_tximport_offset.R"
r_script.write_text(f"""
suppressPackageStartupMessages({{ library(DESeq2) }})
cts <- as.matrix(read.delim("{nr_tsv.as_posix()}", row.names=1, check.names=FALSE))
storage.mode(cts) <- "integer"
avgTxLength <- as.matrix(read.delim("{el_tsv.as_posix()}", row.names=1, check.names=FALSE))
storage.mode(avgTxLength) <- "numeric"
avgTxLength <- avgTxLength[rownames(cts), colnames(cts), drop=FALSE]

coldata <- data.frame(
  condition = factor(c(rep("control", {len(ctrl_sids)}), rep("treatment", {len(trt_sids)})), levels=c("control","treatment")),
  row.names = colnames(cts)
)
dds <- DESeqDataSetFromMatrix(countData=cts, colData=coldata, design=~ condition)
# Exact tximport DESeqDataSetFromTximport normalizationFactors(dds) offset formula:
normMat <- avgTxLength / exp(rowMeans(log(avgTxLength)))
normCts <- cts / normMat
eff.lib <- apply(normCts, 2, function(x) sum(x))
# Standard DESeq2 median-of-ratios on length-corrected counts, multiplied by normMat
dds <- estimateSizeFactors(dds, normMatrix=normMat)
keep <- rowSums(counts(dds) >= 10) >= {min(len(ctrl_sids), len(trt_sids))}
dds <- dds[keep, ]
dds <- DESeq(dds, quiet=TRUE)
res <- as.data.frame(results(dds, contrast=c("condition","treatment","control")))
res$gene_id <- rownames(res)
write.csv(res[, c("gene_id","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")], "{out_csv.as_posix()}", row.names=FALSE)
""", encoding="utf-8")
subprocess.run([R_BIN, str(r_script)], check=True)

tx_df = pd.read_csv(out_csv).dropna(subset=["log2FoldChange", "stat", "padj"])
m = pipe_df.merge(tx_df, left_on="canonical_gene_id", right_on="gene_id", how="inner")
m = m.dropna(subset=["log2_fold_change", "log2FoldChange", "wald_statistic", "stat", "adjusted_p_value_bh", "padj"])
sig_pipe = set(m.loc[m["adjusted_p_value_bh"] < 0.05, "canonical_gene_id"])
sig_tx = set(m.loc[m["padj"] < 0.05, "canonical_gene_id"])
shared_sig = sig_pipe & sig_tx
jacc = len(shared_sig) / len(sig_pipe | sig_tx) if (sig_pipe | sig_tx) else 1.0
dir_conc = float(((m[m["canonical_gene_id"].isin(shared_sig)]["log2_fold_change"] > 0) == (m[m["canonical_gene_id"].isin(shared_sig)]["log2FoldChange"] > 0)).mean())

# Also compare tximport avgTxLength DESeq2 against lengthScaledTPM voom
ls_df = pd.read_csv(OUT_DIR / "ref_gse222509_ls.csv").dropna(subset=["logFC", "t", "adj.P.Val"])
m_ls = ls_df.merge(tx_df, on="gene_id", how="inner")
sig_ls = set(m_ls.loc[m_ls["adj.P.Val"] < 0.05, "gene_id"])
sig_tx2 = set(m_ls.loc[m_ls["padj"] < 0.05, "gene_id"])
jacc_ls = len(sig_ls & sig_tx2) / len(sig_ls | sig_tx2) if (sig_ls | sig_tx2) else 1.0

summary = {
    "numreads_voom_vs_deseq2_tximport_offset": {
        "n_shared": int(len(m)),
        "r_log2fc": float(stats.pearsonr(m["log2_fold_change"], m["log2FoldChange"]).statistic),
        "rho_log2fc": float(stats.spearmanr(m["log2_fold_change"], m["log2FoldChange"]).statistic),
        "r_stat": float(stats.pearsonr(m["wald_statistic"], m["stat"]).statistic),
        "sig_numreads_voom": int(len(sig_pipe)),
        "sig_deseq2_tximport_offset": int(len(sig_tx)),
        "jaccard_fdr05": float(jacc),
        "dir_concordance_shared_sig": dir_conc,
    },
    "length_scaled_tpm_voom_vs_deseq2_tximport_offset": {
        "n_shared": int(len(m_ls)),
        "r_log2fc": float(stats.pearsonr(m_ls["logFC"], m_ls["log2FoldChange"]).statistic),
        "r_stat": float(stats.pearsonr(m_ls["t"], m_ls["stat"]).statistic),
        "sig_length_scaled_tpm": int(len(sig_ls)),
        "sig_deseq2_tximport_offset": int(len(sig_tx2)),
        "jaccard_fdr05": float(jacc_ls),
    },
}
Path("docs/results/scientific_audit/evidence/gse222509_tximport_evaluation.json").write_text(
    json.dumps(summary, indent=2), encoding="utf-8"
)
print(json.dumps(summary, indent=2))
