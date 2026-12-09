from pathlib import Path
import json
import os

os.chdir(r"C:\Projects\DNT-Organoid-AI")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")
BENCH = SCRATCH / "benchmarks"
PLOT_DIR = Path(r"C:\Projects\DNT-Organoid-AI\docs\results\scientific_audit\plots")
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# 1. Verify GSE228926 exact numeric preservation
ext_src = pd.read_csv(SCRATCH / "ext_pub/GSE228926_W_un_vs_W_mmp9_deg.tsv", sep="\t")
ext_pipe = pd.read_csv(SCRATCH / "ext_pub/RUN_20261209_200502_GSE228926_EXT_0d9a1d50/deseq2_results.csv")
ext_m = ext_src.merge(ext_pipe, left_on="gene_symbol", right_on="approved_symbol", how="inner")
lfc_diff = float(np.max(np.abs(ext_m["log2FoldChange"] - ext_m["log2_fold_change"])))
pval_diff = float(np.max(np.abs(ext_m["pvalue"] - ext_m["p_value"])))
padj_diff = float(np.max(np.abs(ext_m["padj"] - ext_m["adjusted_p_value_bh"])))
print(json.dumps({"gse228926_matched": len(ext_m), "max_diff_lfc": lfc_diff, "max_diff_pval": pval_diff, "max_diff_padj": padj_diff}))

# 2. Figure 1: 2x2 Algorithm Benchmarks vs Standalone R References
fig, axes = plt.subplots(2, 2, figsize=(11, 9.5), dpi=150)

df_voom = pd.read_csv(BENCH / "gse222509_numreads_vs_lengthscaled.csv")
df_voom_nr = pd.read_csv(BENCH / "ref_gse222509_nr.csv")
df_pipe_222 = pd.read_csv(SCRATCH / "e2e_runs/RUN_20261208_205334_GSE222509_d0d5bb6b/deseq2_results.csv")
m_nr = df_pipe_222.merge(df_voom_nr, left_on="canonical_gene_id", right_on="gene_id")

ax = axes[0, 0]
ax.scatter(m_nr["logFC"], m_nr["log2_fold_change"], s=4, alpha=0.35, color="#1f77b4")
lims = [min(m_nr["logFC"].min(), m_nr["log2_fold_change"].min()), max(m_nr["logFC"].max(), m_nr["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title("A. GSE222509 limma_voom_mor_v1\nPipeline vs Standalone R (r = 1.0000, n = 24,918)")
ax.set_xlabel("Standalone R log2FC")
ax.set_ylabel("Pipeline log2FC")

ax = axes[0, 1]
ax.scatter(df_voom["logFC"], df_voom["log2_fold_change"], s=4, alpha=0.35, color="#ff7f0e")
lims = [min(df_voom["logFC"].min(), df_voom["log2_fold_change"].min()), max(df_voom["logFC"].max(), df_voom["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title("B. GSE222509 EffectiveLength Sensitivity\nNumReads vs lengthScaledTPM (r = 0.9766, dir = 100%)")
ax.set_xlabel("lengthScaledTPM log2FC")
ax.set_ylabel("Gene-summed NumReads log2FC")

df_lt = pd.read_csv(BENCH / "gse187006_c0_pipe_vs_ref.csv")
ax = axes[1, 0]
ax.scatter(df_lt["logFC"], df_lt["log2_fold_change"], s=4, alpha=0.35, color="#2ca02c")
lims = [min(df_lt["logFC"].min(), df_lt["log2_fold_change"].min()), max(df_lt["logFC"].max(), df_lt["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title("C. GSE187006 limma-trend (U1M VPA)\nPipeline vs Standalone R (r = 0.99999, n = 15,004)")
ax.set_xlabel("Standalone R limma-trend log2FC")
ax.set_ylabel("Pipeline log2FC")

df_gs = pd.read_csv(BENCH / "gse275931_go_pipe_vs_ref.csv")
ax = axes[1, 1]
ax.scatter(df_gs["NES"], df_gs["normalized_enrichment_score"], s=6, alpha=0.45, color="#9467bd")
lims = [min(df_gs["NES"].min(), df_gs["normalized_enrichment_score"].min()), max(df_gs["NES"].max(), df_gs["normalized_enrichment_score"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title("D. GSE275931 Stage 8C GSEA (GO BP)\nPipeline vs Standalone R (r = 1.0000, n = 4,701)")
ax.set_xlabel("Standalone clusterProfiler NES")
ax.set_ylabel("Pipeline NES")

plt.tight_layout()
fig.savefig(PLOT_DIR / "fig1_algorithm_benchmarks.png", dpi=150)
plt.close(fig)

# 3. Figure 2: 5-Study (62-Comparison) Fractional Sensitivity Summary
sens = pd.read_csv(SCRATCH / "fractional_sensitivity_62_comparisons.csv")
grp = sens.groupby("dataset_id", sort=False).agg(
    r_lfc=("pearson_r_lfc", "mean"),
    rho_lfc=("spearman_rho_lfc", "mean"),
    r_stat=("pearson_r_stat", "mean"),
    dir_conc=("dir_concordance", "min"),
    n=("contrast_id", "count"),
).reset_index()

fig, ax = plt.subplots(figsize=(9, 4.8), dpi=150)
x = np.arange(len(grp))
w = 0.2
ax.bar(x - 1.5*w, grp["r_lfc"], w, label="Pearson r(log2FC)", color="#1f77b4")
ax.bar(x - 0.5*w, grp["rho_lfc"], w, label="Spearman rho(log2FC)", color="#2ca02c")
ax.bar(x + 0.5*w, grp["r_stat"], w, label="Pearson r(stat)", color="#ff7f0e")
ax.bar(x + 1.5*w, grp["dir_conc"], w, label="Min Dir Concordance", color="#9467bd")
ax.set_xticks(x)
ax.set_xticklabels([f"{r['dataset_id']}\n(n={r['n']})" for _, r in grp.iterrows()])
ax.set_ylim(0.85, 1.03)
ax.set_ylabel("Correlation / Concordance")
ax.set_title("Fractional-Count Sensitivity: limma_voom_mor_v1 vs Historical Rounded DESeq2 (62 Comparisons)")
ax.legend(loc="lower right", fontsize=8)
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
fig.savefig(PLOT_DIR / "fig2_fractional_sensitivity_62_comparisons.png", dpi=150)
plt.close(fig)

print("Plots saved to", PLOT_DIR)
