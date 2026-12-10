"""Validate official GSE222509 tximport + DESeq2 against all 3 prior benchmarks and generate plots."""

import json
import os
from pathlib import Path

os.chdir(r"C:\Projects\DNT-Organoid-AI")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")
TX_RUN = Path(r"C:\Projects\DNT-Organoid-AI\outputs\runs\RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d")
tx_df = pd.read_csv(TX_RUN / "deseq2_results.csv")

voom_nr_df = pd.read_csv(SCRATCH / "e2e_runs/RUN_20261208_205334_GSE222509_d0d5bb6b/deseq2_results.csv")
voom_ls_df = pd.read_csv(SCRATCH / "benchmarks/ref_gse222509_ls.csv")
eq_tx_df = pd.read_csv(SCRATCH / "benchmarks/gse222509_deseq2_tximport_offset.csv")


def _compare(df_a: pd.DataFrame, df_b: pd.DataFrame, b_cols: dict[str, str]) -> tuple[dict, pd.DataFrame]:
    m = df_a.merge(df_b, left_on="canonical_gene_id", right_on=b_cols["id"], how="inner")
    m = m.dropna(
        subset=[
            "log2_fold_change",
            b_cols["lfc"],
            "wald_statistic",
            b_cols["stat"],
            "adjusted_p_value_bh",
            b_cols["padj"],
        ]
    )
    sig_a = set(m.loc[m["adjusted_p_value_bh"] < 0.05, "canonical_gene_id"])
    sig_b = set(m.loc[m[b_cols["padj"]] < 0.05, "canonical_gene_id"])
    shared_sig = sig_a & sig_b
    jacc = len(shared_sig) / len(sig_a | sig_b) if (sig_a | sig_b) else 1.0
    sub = m[m["canonical_gene_id"].isin(shared_sig)]
    dir_conc = float(((sub["log2_fold_change"] > 0) == (sub[b_cols["lfc"]] > 0)).mean()) if len(sub) else 1.0
    res = {
        "tximport_evaluated_total": int(len(df_a)),
        "shared_with_valid_padj": int(len(m)),
        "r_log2fc": float(stats.pearsonr(m["log2_fold_change"], m[b_cols["lfc"]]).statistic),
        "rho_log2fc": float(stats.spearmanr(m["log2_fold_change"], m[b_cols["lfc"]]).statistic),
        "r_stat": float(stats.pearsonr(m["wald_statistic"], m[b_cols["stat"]]).statistic),
        "r_padj": float(stats.pearsonr(m["adjusted_p_value_bh"], m[b_cols["padj"]]).statistic),
        "max_abs_diff_padj": float(np.max(np.abs(m["adjusted_p_value_bh"] - m[b_cols["padj"]]))),
        "sig_tximport_fdr05": int(len(sig_a)),
        "sig_comparator_fdr05": int(len(sig_b)),
        "deg_overlap_count": int(len(shared_sig)),
        "jaccard_fdr05": float(jacc),
        "dir_concordance_shared_sig": dir_conc,
    }
    return res, m


# Compare vs Gene-Summed NumReads voom
m_nr_plot = tx_df.merge(
    voom_nr_df[["canonical_gene_id", "log2_fold_change", "wald_statistic", "adjusted_p_value_bh"]].rename(
        columns={"log2_fold_change": "nr_lfc", "wald_statistic": "nr_stat", "adjusted_p_value_bh": "nr_padj"}
    ),
    on="canonical_gene_id",
).dropna(subset=["log2_fold_change", "nr_lfc", "wald_statistic", "nr_stat", "adjusted_p_value_bh", "nr_padj"])

sig_tx_nr = set(m_nr_plot.loc[m_nr_plot["adjusted_p_value_bh"] < 0.05, "canonical_gene_id"])
sig_nr = set(m_nr_plot.loc[m_nr_plot["nr_padj"] < 0.05, "canonical_gene_id"])
shared_nr = sig_tx_nr & sig_nr
c_nr = {
    "tximport_evaluated_total": int(len(tx_df)),
    "shared_with_valid_padj": int(len(m_nr_plot)),
    "r_log2fc": float(stats.pearsonr(m_nr_plot["log2_fold_change"], m_nr_plot["nr_lfc"]).statistic),
    "rho_log2fc": float(stats.spearmanr(m_nr_plot["log2_fold_change"], m_nr_plot["nr_lfc"]).statistic),
    "r_stat": float(stats.pearsonr(m_nr_plot["wald_statistic"], m_nr_plot["nr_stat"]).statistic),
    "r_padj": float(stats.pearsonr(m_nr_plot["adjusted_p_value_bh"], m_nr_plot["nr_padj"]).statistic),
    "max_abs_diff_padj": float(np.max(np.abs(m_nr_plot["adjusted_p_value_bh"] - m_nr_plot["nr_padj"]))),
    "sig_tximport_fdr05": int(len(sig_tx_nr)),
    "sig_comparator_fdr05": int(len(sig_nr)),
    "deg_overlap_count": int(len(shared_nr)),
    "jaccard_fdr05": float(len(shared_nr) / len(sig_tx_nr | sig_nr)),
    "dir_concordance_shared_sig": float(((m_nr_plot[m_nr_plot["canonical_gene_id"].isin(shared_nr)]["log2_fold_change"] > 0) == (m_nr_plot[m_nr_plot["canonical_gene_id"].isin(shared_nr)]["nr_lfc"] > 0)).mean()),
}

c_ls, m_ls = _compare(tx_df, voom_ls_df, {"id": "gene_id", "lfc": "logFC", "stat": "t", "padj": "adj.P.Val"})
c_eq, m_eq = _compare(tx_df, eq_tx_df, {"id": "gene_id", "lfc": "log2FoldChange", "stat": "stat", "padj": "padj"})

out = {
    "vs_gene_summed_numreads_limma_voom": c_nr,
    "vs_length_scaled_tpm_limma_voom": c_ls,
    "vs_tximport_equivalent_deseq2_offset": c_eq,
}
Path("docs/results/scientific_audit/evidence/gse222509_tximport_validation.json").write_text(
    json.dumps(out, indent=2), encoding="utf-8"
)
print(json.dumps(out, indent=2))

# Plot 3-panel validation comparison
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), dpi=150)

ax = axes[0]
ax.scatter(m_nr_plot["nr_lfc"], m_nr_plot["log2_fold_change"], s=4, alpha=0.35, color="#1f77b4")
lims = [min(m_nr_plot["nr_lfc"].min(), m_nr_plot["log2_fold_change"].min()), max(m_nr_plot["nr_lfc"].max(), m_nr_plot["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title(f"A. vs Gene-Summed NumReads voom\nr(log2FC)={c_nr['r_log2fc']:.4f}, r(stat)={c_nr['r_stat']:.4f}\nJaccard={c_nr['jaccard_fdr05']:.4f}")
ax.set_xlabel("Gene-Summed NumReads voom log2FC")
ax.set_ylabel("Official tximport + DESeq2 log2FC")

ax = axes[1]
ax.scatter(m_ls["logFC"], m_ls["log2_fold_change"], s=4, alpha=0.35, color="#ff7f0e")
lims = [min(m_ls["logFC"].min(), m_ls["log2_fold_change"].min()), max(m_ls["logFC"].max(), m_ls["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title(f"B. vs lengthScaledTPM voom\nr(log2FC)={c_ls['r_log2fc']:.4f}, r(stat)={c_ls['r_stat']:.4f}\nJaccard={c_ls['jaccard_fdr05']:.4f}")
ax.set_xlabel("lengthScaledTPM voom log2FC")
ax.set_ylabel("Official tximport + DESeq2 log2FC")

ax = axes[2]
ax.scatter(m_eq["log2FoldChange"], m_eq["log2_fold_change"], s=4, alpha=0.35, color="#2ca02c")
lims = [min(m_eq["log2FoldChange"].min(), m_eq["log2_fold_change"].min()), max(m_eq["log2FoldChange"].max(), m_eq["log2_fold_change"].max())]
ax.plot(lims, lims, "r--", lw=1)
ax.set_title(f"C. vs tximport-Equiv DESeq2 Offset\nr(log2FC)={c_eq['r_log2fc']:.4f}, r(stat)={c_eq['r_stat']:.4f}\nJaccard={c_eq['jaccard_fdr05']:.4f}")
ax.set_xlabel("tximport-Equiv DESeq2 Offset log2FC")
ax.set_ylabel("Official tximport + DESeq2 log2FC")

plt.tight_layout()
fig.savefig("docs/results/scientific_audit/plots/fig3_gse222509_tximport_validation.png", dpi=150)
plt.close(fig)
print("Saved fig3_gse222509_tximport_validation.png")
