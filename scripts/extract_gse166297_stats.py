import pandas as pd
import glob
import json
from pathlib import Path

run_dir = Path("outputs/runs/RUN_20261129_205951_GSE166297_d364ac86")

# 1. Stage 6A QC Metrics
with open(run_dir / "qc_report.json") as f:
    qc = json.load(f)
print("=== STAGE 6A QC ===")
print("QC Status:", qc.get("status"))
print("Total Samples:", len(qc.get("sample_metrics", {})))
if "sample_metrics" in qc:
    libs = [v.get("total_counts", 0) for v in qc["sample_metrics"].values()]
    print(f"Library sizes (mean): {sum(libs)/len(libs):.1f}, min: {min(libs)}, max: {max(libs)}")

# 2. Stage 6C Size Factors
with open(run_dir / "run_manifest.json") as f:
    mf = json.load(f)
for st in mf.get("stages", []):
    if st.get("stage_id") == "stage_6c_normalization":
        sfs = list(st.get("metrics", {}).get("size_factors", {}).values())
        print(f"Size factors (n={len(sfs)}): mean={sum(sfs)/len(sfs):.4f}, min={min(sfs):.4f}, max={max(sfs):.4f}")

# 3. Stage 7B DESeq2
df_de = pd.read_csv(run_dir / "deseq2_results.csv")
print("\n=== STAGE 7B DESEQ2 SUMMARY ===")
cids = sorted(df_de["contrast_id"].unique())
de_summary = []
for cid in cids:
    short_cid = cid.replace("contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_", "").replace("_vs_cond_exp_GSE166297_01_control", "")
    grp = df_de[df_de["contrast_id"] == cid]
    sig_fdr = grp[grp["adjusted_p_value_bh"] < 0.05]
    sig_deg = grp[(grp["adjusted_p_value_bh"] < 0.05) & (grp["log2_fold_change"].abs() >= 0.5)]
    up = grp[(grp["adjusted_p_value_bh"] < 0.05) & (grp["log2_fold_change"] >= 0.5)].sort_values("log2_fold_change", ascending=False)
    down = grp[(grp["adjusted_p_value_bh"] < 0.05) & (grp["log2_fold_change"] <= -0.5)].sort_values("log2_fold_change", ascending=True)
    top_up_genes = [f"{r['approved_symbol']} (+{r['log2_fold_change']:.2f})" for _, r in up.head(3).iterrows()]
    top_down_genes = [f"{r['approved_symbol']} ({r['log2_fold_change']:.2f})" for _, r in down.head(3).iterrows()]
    de_summary.append({
        "contrast": short_cid,
        "fdr_05": len(sig_fdr),
        "deg_lfc05": len(sig_deg),
        "up": len(up),
        "down": len(down),
        "top_up": ", ".join(top_up_genes),
        "top_down": ", ".join(top_down_genes),
    })

de_df = pd.DataFrame(de_summary)
print(de_df.to_string(index=False))

# 4. Stage 8C GSEA Summary
print("\n=== STAGE 8C GSEA SUMMARY ===")
go_files = sorted(run_dir.glob("gsea_go_bp_contrast_*.csv"))
gsea_summary = []
for gf in go_files:
    df_go = pd.read_csv(gf)
    cid = df_go["contrast_id"].iloc[0]
    short_cid = cid.replace("contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_", "").replace("_vs_cond_exp_GSE166297_01_control", "")
    sig_go = df_go[df_go["is_significant"] == True]
    top_go = [f"{r['pathway_name']} (NES={r['normalized_enrichment_score']:.2f})" for _, r in sig_go.head(2).iterrows()]
    
    # match kegg file
    kf_name = gf.name.replace("gsea_go_bp_", "gsea_kegg_")
    kf = run_dir / kf_name
    if kf.exists():
        df_kegg = pd.read_csv(kf)
        sig_kegg = df_kegg[df_kegg["is_significant"] == True]
        top_kegg = [f"{r['pathway_name']} (NES={r['normalized_enrichment_score']:.2f})" for _, r in sig_kegg.head(2).iterrows()]
    else:
        sig_kegg = []
        top_kegg = []
        
    gsea_summary.append({
        "contrast": short_cid,
        "sig_go_bp": len(sig_go),
        "sig_kegg": len(sig_kegg),
        "top_go": "; ".join(top_go),
        "top_kegg": "; ".join(top_kegg),
    })

gsea_df = pd.DataFrame(gsea_summary)
print(gsea_df.to_string(index=False))
