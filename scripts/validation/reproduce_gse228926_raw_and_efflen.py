from pathlib import Path
import gzip
import json
import os
import subprocess
import tarfile

import numpy as np
import pandas as pd
from scipy import stats

os.chdir(r"C:\Projects\DNT-Organoid-AI")
SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")
EXT_DIR = SCRATCH / "ext_pub"
R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"

# 1. GSE228926 Raw-Count Reproduction vs Publication DESeq2 columns (W_un vs W_mmp9)
xl = pd.read_excel(EXT_DIR / "GSE228926_S5.xlsx", sheet_name="Sheet1")
ctrl_cols = ["W1_S56_L002.raw", "W2_S57_L002.raw", "W3_S58_L002.raw", "W4_S59_L002.raw"]
trt_cols = ["W_MMP9_1_S68_L002.raw", "W_MMP9_3_S69_L002.raw", "W_MMP9_4_S70_L002.raw"]

raw_df = xl[["Unnamed: 0"] + ctrl_cols + trt_cols].dropna(subset=["Unnamed: 0"]).copy()
raw_df = raw_df.groupby("Unnamed: 0", as_index=True).sum()
raw_tsv = EXT_DIR / "gse228926_w_raw.tsv"
raw_df.to_csv(raw_tsv, sep="\t")
deseq_out = EXT_DIR / "gse228926_w_deseq2_repro.csv"
r_script = EXT_DIR / "repro_gse228926.R"
r_script.write_text(f"""
suppressPackageStartupMessages({{ library(DESeq2) }})
cts <- as.matrix(read.delim("{raw_tsv.as_posix()}", row.names=1, check.names=FALSE))
storage.mode(cts) <- "integer"
coldata <- data.frame(condition=factor(c(rep("control", 4), rep("treatment", 3)), levels=c("control","treatment")), row.names=colnames(cts))
dds <- DESeqDataSetFromMatrix(countData=cts, colData=coldata, design=~ condition)
dds <- DESeq(dds, quiet=TRUE)
res <- as.data.frame(results(dds, contrast=c("condition","treatment","control")))
res$gene_symbol <- rownames(res)
write.csv(res[, c("gene_symbol","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")], "{deseq_out.as_posix()}", row.names=FALSE)
""", encoding="utf-8")
subprocess.run([R_BIN, str(r_script)], check=True)

repro = pd.read_csv(deseq_out)
pub = xl[["Unnamed: 0", "W_un_W_mmp9.log2FoldChange", "W_un_W_mmp9.pvalue", "W_un_W_mmp9.padj"]].rename(columns={"Unnamed: 0": "gene_symbol"})
m = repro.merge(pub, on="gene_symbol").dropna(subset=["log2FoldChange", "W_un_W_mmp9.log2FoldChange", "padj", "W_un_W_mmp9.padj"])
# Harmonize treatment-control direction: publication column W_un_W_mmp9 reports log2(W_un / W_mmp9);
# negate to align both sides to W_mmp9 / W_un (treatment vs control).
m["pub_log2fc_harmonized_trt_vs_ctrl"] = -1.0 * m["W_un_W_mmp9.log2FoldChange"]
sig_repro = set(m.loc[m["padj"] < 0.05, "gene_symbol"])
sig_pub = set(m.loc[m["W_un_W_mmp9.padj"] < 0.05, "gene_symbol"])
shared_sig = sig_repro & sig_pub
dir_conc_shared = float(((m[m["gene_symbol"].isin(shared_sig)]["log2FoldChange"] > 0) == (m[m["gene_symbol"].isin(shared_sig)]["pub_log2fc_harmonized_trt_vs_ctrl"] > 0)).mean()) if shared_sig else None
l4_03 = {
    "contrast_harmonization": "Publication W_un_W_mmp9 (log2(W_un/W_mmp9)) negated to match W_mmp9/W_un (treatment/control)",
    "n_shared": int(len(m)),
    "signed_r_log2fc_harmonized": float(stats.pearsonr(m["log2FoldChange"], m["pub_log2fc_harmonized_trt_vs_ctrl"]).statistic),
    "signed_rho_log2fc_harmonized": float(stats.spearmanr(m["log2FoldChange"], m["pub_log2fc_harmonized_trt_vs_ctrl"]).statistic),
    "sig_repro_fdr05": int(len(sig_repro)),
    "sig_pub_fdr05": int(len(sig_pub)),
    "shared_sig_count": int(len(shared_sig)),
    "dir_concordance_all_harmonized": float(((m["log2FoldChange"] > 0) == (m["pub_log2fc_harmonized_trt_vs_ctrl"] > 0)).mean()),
    "dir_concordance_shared_sig_harmonized": dir_conc_shared,
    "subset_limitation": "Supplementary Table 5 contains a restricted 273-gene subset rather than the full transcriptome, altering DESeq2 empirical Bayes dispersion shrinkage and BH FDR multiplicity (18 vs 42 DEGs at FDR < 0.05).",
}

# 2. Salmon EffectiveLength cross-sample variation in GSE222509
tx2g = {}
with open("data/references/ensembl_transcript_to_gene.tsv", encoding="utf-8") as f:
    next(f)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            tx2g[parts[0].split(".", 1)[0]] = parts[1].split(".", 1)[0]

el_dict, nr_dict = {}, {}
with tarfile.open("data/raw/GSE222509/GSE222509_RAW.tar", "r") as tf:
    for mem in tf.getmembers():
        if not mem.isfile():
            continue
        gsm = Path(mem.name).name.split("_", 1)[0]
        with gzip.open(tf.extractfile(mem), "rt", encoding="utf-8") as gf:
            qdf = pd.read_csv(gf, sep="\t", usecols=["Name", "EffectiveLength", "TPM", "NumReads"])
        qdf["gene_id"] = qdf["Name"].astype(str).str.split(".").str[0].map(tx2g)
        qdf = qdf.dropna(subset=["gene_id"])
        qdf["ab_len"] = qdf["TPM"] * qdf["EffectiveLength"]
        g = qdf.groupby("gene_id")
        tp = g["TPM"].sum()
        el_dict[gsm] = g["ab_len"].sum() / tp.replace(0, np.nan)
        nr_dict[gsm] = g["NumReads"].sum()

el_df = pd.DataFrame(el_dict).dropna()
cv = (el_df.std(axis=1) / el_df.mean(axis=1)).dropna()
nr_df = pd.DataFrame(nr_dict).fillna(0.0)
nr_df_sub = nr_df.loc[el_df.index]
eff_audit = {
    "expressed_genes_with_el": int(len(cv)),
    "median_cross_sample_el_cv": float(cv.median()),
    "p90_cross_sample_el_cv": float(cv.quantile(0.90)),
    "genes_el_cv_gt_10pct": int((cv > 0.10).sum()),
    "pct_genes_el_cv_gt_10pct": float((cv > 0.10).mean() * 100.0),
    "median_sample_depth_numreads": float(nr_df.sum(axis=0).median()),
}

out = {"L4-03_gse228926_raw_repro": l4_03, "GSE222509_effective_length_audit": eff_audit}
Path("docs/results/scientific_audit/evidence/repro_and_efflen_audit.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(json.dumps(out, indent=2))
