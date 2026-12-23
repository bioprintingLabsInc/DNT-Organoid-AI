"""Task 2 — Statistical Threshold Validation (FDR 0.05 vs FDR 0.01) Across All 242 Accepted Comparisons.

Preserves all previously validated results and performs an independent sensitivity analysis
using existing verified adjusted p-values (no model refitting, no FASTQ reprocessing).
"""
from __future__ import annotations

import hashlib
import json
import platform
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTER_PATH = REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
ACTIVE_XLSX_PATH = REPO_ROOT / "outputs/DNT_Active_Scientific_Review.xlsx"
OUT_DIR = REPO_ROOT / "docs/results/scientific_audit/task2_fdr_sensitivity"
OUT_XLSX = REPO_ROOT / "outputs/Task_2_FDR_Sensitivity_Analysis.xlsx"

BRAIN_DEV_REGEX = re.compile(
    r"neuron|neural|synap|axon|dendrit|glia|astrocyt|oligodendrocyt|myelin|"
    r"brain|cortex|cortical|neurogen|neurodev|nervous|neurotransmit|dopamin|"
    r"seroton|gaba|glutamat|cholinerg|wnt|notch|hedgehog|extracellular matrix|focal adhesion",
    re.IGNORECASE,
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1024 * 1024), b""):
            h.update(ch)
    return h.hexdigest()


def _resolve_de_path(dataset_id: str, run_id: str) -> Path:
    rdir = REPO_ROOT / "outputs/runs" / run_id
    direct = rdir / "deseq2_results.csv"
    if direct.is_file():
        return direct
    rec_man = rdir / "stage8_recovery_manifest.json"
    if rec_man.is_file():
        rm = json.loads(rec_man.read_text(encoding="utf-8"))
        if rm.get("loaded_stage7b_csv"):
            p = Path(rm["loaded_stage7b_csv"])
            p = p if p.is_absolute() else REPO_ROOT / p
            if p.is_file():
                return p
    if dataset_id == "GSE63935":
        p = REPO_ROOT / "outputs/runs/RUN_20261208_045655_GSE63935_53e3e750/deseq2_results.csv"
        if p.is_file():
            return p
    raise FileNotFoundError(f"Could not resolve deseq2_results.csv for {dataset_id} ({run_id})")


def _load_pathway_dfs(dataset_id: str, run_id: str) -> tuple[pd.DataFrame, pd.DataFrame, list[Path]]:
    """Load GO BP and KEGG results for a dataset, handling recovery runs and GSE129241."""
    rdir = REPO_ROOT / "outputs/runs" / run_id
    used_files: list[Path] = []

    def _load_kind(prefix: str, combined_name: str, override_dir: Path | None = None) -> pd.DataFrame:
        search_dir = override_dir or rdir
        comb = search_dir / combined_name
        if comb.is_file():
            used_files.append(comb)
            return pd.read_csv(comb)
        parts = sorted(search_dir.glob(f"{prefix}*.csv"))
        if parts:
            used_files.extend(parts)
            dfs = [pd.read_csv(p) for p in parts if p.stat().st_size > 0]
            return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
        return pd.DataFrame()

    go_override = (
        REPO_ROOT / "outputs/runs/RUN_20261216_183914_GSE129241_RECOVERY_2f10535b"
        if dataset_id == "GSE129241"
        else None
    )
    go_df = _load_kind("gsea_go_bp_", "gsea_go_bp_results.csv", override_dir=go_override)
    kegg_df = _load_kind("gsea_kegg_", "gsea_kegg_results.csv")
    return go_df, kegg_df, used_files


def run_analysis() -> dict[str, Any]:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Confirm starting inventory
    reg = pd.read_csv(REGISTER_PATH)
    act = reg[reg["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"])].copy()
    xl_act = pd.ExcelFile(ACTIVE_XLSX_PATH, engine="openpyxl")
    act_chem_sheet = xl_act.parse("Chemical & DNT Labels")
    act_gsm_sheet = xl_act.parse("Dataset & Sample Metadata")

    def _extract_gsm_set(s: pd.Series) -> set[str]:
        return set(s.astype(str).str.extract(r"(GSM\d+)", expand=False).dropna().tolist())

    chem_lbl_map = dict(
        zip(
            act_chem_sheet["Chemical Name"].astype(str).str.strip().str.lower(),
            act_chem_sheet["Revised DNT Classification"].astype(str).str.strip(),
        )
    )
    chem_lbl_counts = act_chem_sheet["Revised DNT Classification"].value_counts().to_dict()
    inventory_check = {
        "accepted_datasets": int(act["dataset_id"].nunique()),
        "accepted_comparisons": int(len(act)),
        "unique_chemicals": int(act["compound_name"].nunique()),
        "unique_active_gsms": int(len(_extract_gsm_set(act_gsm_sheet["GSM Accession"]))),
        "chemical_label_counts": {k: int(v) for k, v in chem_lbl_counts.items()},
        "excluded_comparisons_kept_excluded": int(len(reg) - len(act)),
    }
    assert inventory_check["accepted_datasets"] == 26
    assert inventory_check["accepted_comparisons"] == 242
    assert inventory_check["unique_chemicals"] == 112
    assert inventory_check["unique_active_gsms"] == 756
    assert inventory_check["chemical_label_counts"].get("Positive") == 44
    assert inventory_check["chemical_label_counts"].get("Negative") == 24
    assert inventory_check["chemical_label_counts"].get("Ambiguous") == 20
    assert inventory_check["chemical_label_counts"].get("Unlabeled") == 24

    # 2-3. Evaluate every accepted comparison across DE & Pathways
    comp_rows: list[dict[str, Any]] = []
    pathway_rows: list[dict[str, Any]] = []
    input_checksums: dict[str, str] = {
        str(REGISTER_PATH.relative_to(REPO_ROOT)): _sha256(REGISTER_PATH),
    }

    # Track gene-level signatures for Section 5
    pos_gene_chems_005: dict[str, set[str]] = defaultdict(set)
    pos_gene_chems_001: dict[str, set[str]] = defaultdict(set)
    chem_study_genes_005: dict[str, dict[str, set[str]]] = defaultdict(dict)
    chem_study_genes_001: dict[str, dict[str, set[str]]] = defaultdict(dict)
    brain_pw_summary: list[dict[str, Any]] = []
    limitations: list[str] = []

    for (ds_id, run_id), grp in act.groupby(["dataset_id", "run_id"], sort=True):
        de_path = _resolve_de_path(str(ds_id), str(run_id))
        input_checksums[str(de_path.relative_to(REPO_ROOT))] = _sha256(de_path)
        de_df = pd.read_csv(de_path)
        go_df, kegg_df, pw_files = _load_pathway_dfs(str(ds_id), str(run_id))
        for pf in pw_files:
            input_checksums[str(pf.relative_to(REPO_ROOT))] = _sha256(pf)

        for _, reg_r in grp.iterrows():
            cid = str(reg_r["contrast_id"])
            chem = str(reg_r["compound_name"])
            chem_lbl = chem_lbl_map.get(chem.strip().lower(), "Unknown")
            method = str(reg_r["analysis_method"])

            dsub = de_df[de_df["contrast_id"] == cid].copy()
            padj_col = "adjusted_p_value_bh" if "adjusted_p_value_bh" in dsub.columns else "adjusted_p_value"
            valid_de = dsub.dropna(subset=[padj_col])
            if len(valid_de) == 0 and len(dsub) > 0:
                limitations.append(f"{ds_id} / {cid}: missing adjusted p-values")

            sig05_df = valid_de[valid_de[padj_col] < 0.05]
            sig01_df = valid_de[valid_de[padj_col] < 0.01]
            s05 = set(sig05_df["canonical_gene_id"].astype(str))
            s01 = set(sig01_df["canonical_gene_id"].astype(str))
            assert s01.issubset(s05), f"Strict subset invariant failed for {cid}!"

            n05 = len(s05)
            n01 = len(s01)
            ret_pct = (100.0 * n01 / n05) if n05 > 0 else np.nan
            jacc = (len(s01 & s05) / len(s01 | s05)) if (s01 | s05) else 1.0

            # Track Section 5 chemical/gene patterns
            if chem_lbl == "Positive":
                for g in s05:
                    pos_gene_chems_005[g].add(chem)
                for g in s01:
                    pos_gene_chems_001[g].add(chem)
            chem_study_genes_005[chem].setdefault(str(ds_id), set()).update(s05)
            chem_study_genes_001[chem].setdefault(str(ds_id), set()).update(s01)

            # Pathway comparison for this contrast
            def _pw_stats(pw_df: pd.DataFrame, db_name: str) -> dict[str, Any]:
                if pw_df.empty or "contrast_id" not in pw_df.columns:
                    return {"eval": 0, "sig05": 0, "sig01": 0, "ret": np.nan, "brain05": 0, "brain01": 0}
                psub = pw_df[pw_df["contrast_id"] == cid].dropna(subset=["adjusted_p_value"])
                p05 = psub[psub["adjusted_p_value"] < 0.05]
                p01 = psub[psub["adjusted_p_value"] < 0.01]
                assert set(p01["pathway_id"].astype(str)).issubset(set(p05["pathway_id"].astype(str)))
                b05 = int(p05["pathway_name"].astype(str).str.contains(BRAIN_DEV_REGEX).sum())
                b01 = int(p01["pathway_name"].astype(str).str.contains(BRAIN_DEV_REGEX).sum())
                if b05 > 0:
                    for _, br in p05[p05["pathway_name"].astype(str).str.contains(BRAIN_DEV_REGEX)].iterrows():
                        brain_pw_summary.append({
                            "dataset_id": ds_id,
                            "contrast_id": cid,
                            "compound_name": chem,
                            "dnt_label": chem_lbl,
                            "database": db_name,
                            "pathway_id": br["pathway_id"],
                            "pathway_name": br["pathway_name"],
                            "nes": br.get("normalized_enrichment_score"),
                            "adjusted_p_value": br["adjusted_p_value"],
                            "sig_005": True,
                            "sig_001": bool(br["adjusted_p_value"] < 0.01),
                        })
                return {
                    "eval": int(len(psub)),
                    "sig05": int(len(p05)),
                    "sig01": int(len(p01)),
                    "ret": round(100.0 * len(p01) / len(p05), 2) if len(p05) > 0 else np.nan,
                    "brain05": b05,
                    "brain01": b01,
                }

            go_st = _pw_stats(go_df, "GO_BP")
            kegg_st = _pw_stats(kegg_df, "KEGG")

            comp_rows.append({
                "dataset_id": ds_id,
                "run_id": run_id,
                "contrast_id": cid,
                "compound_name": chem,
                "dnt_label": chem_lbl,
                "dose_value": reg_r["dose_value"],
                "dose_unit": reg_r["dose_unit"],
                "analysis_method": method,
                "acceptance_decision": reg_r["acceptance_decision"],
                "genes_evaluated": int(len(valid_de)),
                "sig_005": n05,
                "up_005": int((sig05_df["log2_fold_change"] > 0).sum()),
                "down_005": int((sig05_df["log2_fold_change"] < 0).sum()),
                "sig_001": n01,
                "up_001": int((sig01_df["log2_fold_change"] > 0).sum()),
                "down_001": int((sig01_df["log2_fold_change"] < 0).sum()),
                "retained_pct": round(ret_pct, 2) if not np.isnan(ret_pct) else np.nan,
                "jaccard_overlap": round(jacc, 4),
                "is_strict_subset": True,
                "zero_at_005": n05 == 0,
                "zero_at_001": n01 == 0,
                "lost_all_sig_at_001": (n05 > 0) and (n01 == 0),
            })

            pathway_rows.append({
                "dataset_id": ds_id,
                "contrast_id": cid,
                "compound_name": chem,
                "dnt_label": chem_lbl,
                "go_evaluated": go_st["eval"],
                "go_sig_005": go_st["sig05"],
                "go_sig_001": go_st["sig01"],
                "go_retained_pct": go_st["ret"],
                "go_brain_dev_005": go_st["brain05"],
                "go_brain_dev_001": go_st["brain01"],
                "kegg_evaluated": kegg_st["eval"],
                "kegg_sig_005": kegg_st["sig05"],
                "kegg_sig_001": kegg_st["sig01"],
                "kegg_retained_pct": kegg_st["ret"],
                "kegg_brain_dev_005": kegg_st["brain05"],
                "kegg_brain_dev_001": kegg_st["brain01"],
            })

    comp_df = pd.DataFrame(comp_rows)
    pw_df = pd.DataFrame(pathway_rows)
    assert len(comp_df) == 242, f"Expected 242 comparisons, got {len(comp_df)}"

    # Verify GSE210682 exact numbers
    gse210 = comp_df[comp_df["dataset_id"] == "GSE210682"].set_index("contrast_id")
    line_a_cid = [c for c in gse210.index if "ipsc_line_a" in c][0]
    line_b_cid = [c for c in gse210.index if "ipsc_line_b" in c][0]
    assert int(gse210.loc[line_a_cid, "sig_005"]) == 10145 and int(gse210.loc[line_a_cid, "sig_001"]) == 8061
    assert int(gse210.loc[line_b_cid, "sig_005"]) == 6373 and int(gse210.loc[line_b_cid, "sig_001"]) == 4227

    # Dataset-level summary
    ds_df = (
        comp_df.groupby(["dataset_id", "analysis_method"], as_index=False)
        .agg(
            comparisons=("contrast_id", "count"),
            unique_chemicals=("compound_name", "nunique"),
            mean_genes_evaluated=("genes_evaluated", "mean"),
            total_sig_005=("sig_005", "sum"),
            total_sig_001=("sig_001", "sum"),
            median_sig_005=("sig_005", "median"),
            median_sig_001=("sig_001", "median"),
            zero_at_005=("zero_at_005", "sum"),
            zero_at_001=("zero_at_001", "sum"),
            lost_all_sig_at_001=("lost_all_sig_at_001", "sum"),
        )
    )
    ds_df["retained_pct"] = np.where(ds_df["total_sig_005"] > 0, (100.0 * ds_df["total_sig_001"] / ds_df["total_sig_005"]).round(2), np.nan)

    # Chemical-level summary
    chem_df = (
        comp_df.groupby(["compound_name", "dnt_label"], as_index=False)
        .agg(
            datasets=("dataset_id", "nunique"),
            comparisons=("contrast_id", "count"),
            total_sig_005=("sig_005", "sum"),
            total_sig_001=("sig_001", "sum"),
            max_sig_005=("sig_005", "max"),
            max_sig_001=("sig_001", "max"),
            zero_at_005=("zero_at_005", "sum"),
            zero_at_001=("zero_at_001", "sum"),
            lost_all_sig_at_001=("lost_all_sig_at_001", "sum"),
        )
    )
    chem_df["retained_pct"] = np.where(chem_df["total_sig_005"] > 0, (100.0 * chem_df["total_sig_001"] / chem_df["total_sig_005"]).round(2), np.nan)

    # Section 5: Genetic signature implications
    lbl_summary = (
        comp_df.groupby("dnt_label", as_index=False)
        .agg(
            chemicals=("compound_name", "nunique"),
            comparisons=("contrast_id", "count"),
            total_sig_005=("sig_005", "sum"),
            total_sig_001=("sig_001", "sum"),
            median_sig_005=("sig_005", "median"),
            median_sig_001=("sig_001", "median"),
            zero_at_005=("zero_at_005", "sum"),
            zero_at_001=("zero_at_001", "sum"),
            lost_all_sig_at_001=("lost_all_sig_at_001", "sum"),
        )
    )
    lbl_summary["retained_pct"] = (100.0 * lbl_summary["total_sig_001"] / lbl_summary["total_sig_005"]).round(2)

    # Cross-study consistency for repeated chemicals (>=2 datasets)
    rep_rows = []
    for chem, ds_map in sorted(chem_study_genes_005.items()):
        if len(ds_map) >= 2:
            ds_list = sorted(ds_map.keys())
            all_005 = [chem_study_genes_005[chem][d] for d in ds_list]
            all_001 = [chem_study_genes_001[chem][d] for d in ds_list]
            inter_005 = set.intersection(*all_005) if all_005 else set()
            union_005 = set.union(*all_005) if all_005 else set()
            inter_001 = set.intersection(*all_001) if all_001 else set()
            union_001 = set.union(*all_001) if all_001 else set()
            rep_rows.append({
                "compound_name": chem,
                "dnt_label": chem_lbl_map.get(chem.strip().lower(), "Unknown"),
                "n_datasets": len(ds_list),
                "datasets": ";".join(ds_list),
                "union_005": len(union_005),
                "shared_across_all_005": len(inter_005),
                "cross_study_jaccard_005": round(len(inter_005) / len(union_005), 4) if union_005 else 0.0,
                "union_001": len(union_001),
                "shared_across_all_001": len(inter_001),
                "cross_study_jaccard_001": round(len(inter_001) / len(union_001), 4) if union_001 else 0.0,
            })
    rep_df = pd.DataFrame(rep_rows)

    # Recurrent genes across DNT-positive chemicals
    rec_rows = []
    all_pos_genes = set(pos_gene_chems_005.keys()) | set(pos_gene_chems_001.keys())
    for g in all_pos_genes:
        c05 = len(pos_gene_chems_005.get(g, set()))
        c01 = len(pos_gene_chems_001.get(g, set()))
        if c05 >= 10 or c01 >= 10:
            rec_rows.append({"canonical_gene_id": g, "n_pos_chems_005": c05, "n_pos_chems_001": c01})
    rec_df = pd.DataFrame(rec_rows).sort_values(["n_pos_chems_005", "n_pos_chems_001"], ascending=False)

    brain_df = pd.DataFrame(brain_pw_summary)

    # Save CSVs & JSONs
    comp_df.to_csv(OUT_DIR / "1_comparison_level_fdr_sensitivity_242.csv", index=False)
    ds_df.to_csv(OUT_DIR / "2_dataset_level_summary_26.csv", index=False)
    chem_df.to_csv(OUT_DIR / "3_chemical_level_summary_112.csv", index=False)
    rec_df.to_csv(OUT_DIR / "4b_recurrent_positive_genes_005_vs_001.csv", index=False)
    rep_df.to_csv(OUT_DIR / "4c_repeated_chemical_cross_study_consistency.csv", index=False)
    pw_df.to_csv(OUT_DIR / "5_pathway_threshold_comparison.csv", index=False)
    brain_df.to_csv(OUT_DIR / "5b_brain_development_pathway_retention.csv", index=False)

    sig_implications = {
        "inventory_verified": inventory_check,
        "overall_de": {
            "total_sig_005": int(comp_df["sig_005"].sum()),
            "total_sig_001": int(comp_df["sig_001"].sum()),
            "overall_retained_pct": round(100.0 * comp_df["sig_001"].sum() / comp_df["sig_005"].sum(), 2),
            "median_per_comp_005": float(comp_df["sig_005"].median()),
            "median_per_comp_001": float(comp_df["sig_001"].median()),
            "zero_at_005_count": int(comp_df["zero_at_005"].sum()),
            "zero_at_001_count": int(comp_df["zero_at_001"].sum()),
            "lost_all_sig_at_001_count": int(comp_df["lost_all_sig_at_001"].sum()),
        },
        "overall_pathways": {
            "go_sig_005": int(pw_df["go_sig_005"].sum()),
            "go_sig_001": int(pw_df["go_sig_001"].sum()),
            "go_retained_pct": round(100.0 * pw_df["go_sig_001"].sum() / pw_df["go_sig_005"].sum(), 2),
            "go_brain_dev_005": int(pw_df["go_brain_dev_005"].sum()),
            "go_brain_dev_001": int(pw_df["go_brain_dev_001"].sum()),
            "kegg_sig_005": int(pw_df["kegg_sig_005"].sum()),
            "kegg_sig_001": int(pw_df["kegg_sig_001"].sum()),
            "kegg_retained_pct": round(100.0 * pw_df["kegg_sig_001"].sum() / pw_df["kegg_sig_005"].sum(), 2),
            "kegg_brain_dev_005": int(pw_df["kegg_brain_dev_005"].sum()),
            "kegg_brain_dev_001": int(pw_df["kegg_brain_dev_001"].sum()),
        },
        "by_dnt_label": lbl_summary.to_dict("records"),
        "recurrent_pos_genes_ge10_chems": {
            "at_005": int((rec_df["n_pos_chems_005"] >= 10).sum()),
            "at_001": int((rec_df["n_pos_chems_001"] >= 10).sum()),
            "at_005_ge15": int((rec_df["n_pos_chems_005"] >= 15).sum()),
            "at_001_ge15": int((rec_df["n_pos_chems_001"] >= 15).sum()),
        },
        "gse210682_verified": {
            "ipsc_line_a": {"sig_005": int(gse210.loc[line_a_cid, "sig_005"]), "sig_001": int(gse210.loc[line_a_cid, "sig_001"])},
            "ipsc_line_b": {"sig_005": int(gse210.loc[line_b_cid, "sig_005"]), "sig_001": int(gse210.loc[line_b_cid, "sig_001"])},
        },
    }
    (OUT_DIR / "4_gene_overlap_and_signature_implications.json").write_text(json.dumps(sig_implications, indent=2), encoding="utf-8")

    repro = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": platform.python_version(),
        "pandas_version": pd.__version__,
        "numpy_version": np.__version__,
        "platform": platform.platform(),
        "calculation_method": "Exact subset comparison of existing BH-adjusted p-values (< 0.05 vs < 0.01) across 242 accepted comparisons; ranked GSEA inputs preserved unchanged.",
        "input_files_count": len(input_checksums),
        "input_checksums": input_checksums,
        "limitations": limitations or ["None: all 242 accepted comparisons had valid adjusted p-values."],
    }
    (OUT_DIR / "6_scientific_validation_and_reproducibility_report.json").write_text(json.dumps(repro, indent=2), encoding="utf-8")

    # Charts for Dr. Lee
    plt.figure(figsize=(8, 4.5))
    m_df = comp_df.groupby("analysis_method")[["sig_005", "sig_001"]].sum()
    x = np.arange(len(m_df))
    plt.bar(x - 0.18, m_df["sig_005"], width=0.35, label="FDR < 0.05", color="#2b6cb0")
    plt.bar(x + 0.18, m_df["sig_001"], width=0.35, label="FDR < 0.01", color="#dd6b20")
    plt.xticks(x, m_df.index, rotation=20, ha="right")
    plt.ylabel("Total Significant DEGs")
    plt.title("Significant DEGs by Statistical Method: FDR 0.05 vs 0.01")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_deg_retention_by_method.png", dpi=150)
    plt.close()

    plt.figure(figsize=(7.5, 4.5))
    x2 = np.arange(len(lbl_summary))
    plt.bar(x2 - 0.18, lbl_summary["median_sig_005"], width=0.35, label="FDR < 0.05 (Median)", color="#2f855a")
    plt.bar(x2 + 0.18, lbl_summary["median_sig_001"], width=0.35, label="FDR < 0.01 (Median)", color="#c53030")
    plt.xticks(x2, lbl_summary["dnt_label"])
    plt.ylabel("Median Significant DEGs / Comparison")
    plt.title("Median DEGs by DNT Chemical Class: FDR 0.05 vs 0.01")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_positive_vs_negative_degs.png", dpi=150)
    plt.close()

    plt.figure(figsize=(7.5, 4.5))
    cats = ["GO BP (All)", "GO BP (Brain-Dev)", "KEGG (All)", "KEGG (Brain-Dev)"]
    v05 = [sig_implications["overall_pathways"]["go_sig_005"], sig_implications["overall_pathways"]["go_brain_dev_005"], sig_implications["overall_pathways"]["kegg_sig_005"], sig_implications["overall_pathways"]["kegg_brain_dev_005"]]
    v01 = [sig_implications["overall_pathways"]["go_sig_001"], sig_implications["overall_pathways"]["go_brain_dev_001"], sig_implications["overall_pathways"]["kegg_sig_001"], sig_implications["overall_pathways"]["kegg_brain_dev_001"]]
    x3 = np.arange(len(cats))
    plt.bar(x3 - 0.18, v05, width=0.35, label="FDR < 0.05", color="#4c51bf")
    plt.bar(x3 + 0.18, v01, width=0.35, label="FDR < 0.01", color="#d69e2e")
    plt.xticks(x3, cats)
    plt.ylabel("Significant Pathway Hits")
    plt.title("Pathway Retention (All vs Brain-Development): FDR 0.05 vs 0.01")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig3_pathway_retention_and_brain_dev.png", dpi=150)
    plt.close()

    # Consolidated Excel workbook for Dr. Lee
    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
        pd.DataFrame([
            {"Metric": "Accepted Datasets", "Value": inventory_check["accepted_datasets"]},
            {"Metric": "Accepted Comparisons", "Value": inventory_check["accepted_comparisons"]},
            {"Metric": "Unique Active Chemicals", "Value": inventory_check["unique_chemicals"]},
            {"Metric": "Unique Active GSMs", "Value": inventory_check["unique_active_gsms"]},
            {"Metric": "Total Significant DEGs (FDR < 0.05)", "Value": sig_implications["overall_de"]["total_sig_005"]},
            {"Metric": "Total Significant DEGs (FDR < 0.01)", "Value": sig_implications["overall_de"]["total_sig_001"]},
            {"Metric": "Overall DEG Retention (%)", "Value": sig_implications["overall_de"]["overall_retained_pct"]},
            {"Metric": "Comparisons w/ Zero DEGs (0.05 -> 0.01)", "Value": f"{sig_implications['overall_de']['zero_at_005_count']} -> {sig_implications['overall_de']['zero_at_001_count']} (+{sig_implications['overall_de']['lost_all_sig_at_001_count']} lost)"},
            {"Metric": "GO BP Significant Hits (0.05 -> 0.01)", "Value": f"{sig_implications['overall_pathways']['go_sig_005']} -> {sig_implications['overall_pathways']['go_sig_001']} ({sig_implications['overall_pathways']['go_retained_pct']}%)"},
            {"Metric": "KEGG Significant Hits (0.05 -> 0.01)", "Value": f"{sig_implications['overall_pathways']['kegg_sig_005']} -> {sig_implications['overall_pathways']['kegg_sig_001']} ({sig_implications['overall_pathways']['kegg_retained_pct']}%)"},
        ]).to_excel(writer, sheet_name="Executive Summary", index=False)
        lbl_summary.to_excel(writer, sheet_name="By DNT Class", index=False)
        ds_df.to_excel(writer, sheet_name="Dataset Summary", index=False)
        chem_df.to_excel(writer, sheet_name="Chemical Summary", index=False)
        comp_df.to_excel(writer, sheet_name="Comparison Details (242)", index=False)
        pw_df.to_excel(writer, sheet_name="Pathway Comparison", index=False)
        rep_df.to_excel(writer, sheet_name="Cross-Study Consistency", index=False)
        rec_df.head(500).to_excel(writer, sheet_name="Recurrent Pos Genes", index=False)

    print(json.dumps(sig_implications, indent=2))
    return sig_implications


if __name__ == "__main__":
    run_analysis()
