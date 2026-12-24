#!/usr/bin/env python3
"""Stage 9 Pre-Training Consolidation: Gene & Pathway Index Across 26 Datasets, 242 Comparisons, 112 Chemicals.

Read-only consolidation of existing validated Stage 7B (differential expression) and
Stage 8C (GO BP & KEGG GSEA) results. Does NOT finalize provisional chemical labels,
select genetic signatures, or initiate model training.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
REGISTER_PATH = REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
CHEM_REG_PATH = REPO_ROOT / "docs/results/scientific_audit/task3_chemical_classification/1_corrected_112_chemical_classification_register.csv"
CHEM_TOTALS_PATH = REPO_ROOT / "docs/results/scientific_audit/task3_chemical_classification/3_updated_chemical_and_comparison_totals.json"
OUT_DIR = REPO_ROOT / "docs/results/scientific_audit/stage9_12_audit"
OUT_CSV = OUT_DIR / "consolidated_242_comparisons_gene_pathway_index.csv"
OUT_JSON = OUT_DIR / "consolidated_242_gene_pathway_summary.json"


def _norm_c(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(s).lower()).strip("_")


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


def _load_pathway_dfs(dataset_id: str, run_id: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    rdir = REPO_ROOT / "outputs/runs" / run_id

    def _load_kind(prefix: str, combined_name: str, override_dir: Path | None = None) -> pd.DataFrame:
        search_dir = override_dir or rdir
        comb = search_dir / combined_name
        if comb.is_file():
            return pd.read_csv(comb)
        parts = sorted(search_dir.glob(f"{prefix}*.csv"))
        if parts:
            dfs = [pd.read_csv(p) for p in parts if p.stat().st_size > 0]
            return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
        return pd.DataFrame()

    go_override = (
        REPO_ROOT / "outputs/runs/RUN_20261216_183914_GSE129241_RECOVERY_2f10535b"
        if dataset_id == "GSE129241"
        else None
    )
    return _load_kind("gsea_go_bp_", "gsea_go_bp_results.csv", override_dir=go_override), _load_kind("gsea_kegg_", "gsea_kegg_results.csv")


def _filter_contrast(df: pd.DataFrame, cid: str) -> pd.DataFrame:
    if df.empty:
        return df
    for col in ("contrast_id", "comparison_id"):
        if col in df.columns:
            return df[df[col].astype(str) == str(cid)]
    return df


def main() -> None:
    acc = pd.read_csv(REGISTER_PATH)
    active = acc[acc["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"])].copy()
    chem_reg = pd.read_csv(CHEM_REG_PATH)
    chem_totals = json.loads(CHEM_TOTALS_PATH.read_text(encoding="utf-8"))

    # Map normalized compound name -> Task 3/3B record
    chem_map = {}
    for _, r in chem_reg.iterrows():
        chem_map[_norm_c(r["canon_key"])] = r
        chem_map[_norm_c(r["chemical_name"])] = r
    if "2_4_di_tert_butylphenol_dtbp_provisional" in chem_map:
        chem_map["2_6_di_tert_butylphenol_dtbp"] = chem_map["2_4_di_tert_butylphenol_dtbp_provisional"]
    if "dodecyl_gallate_dg_provisional" in chem_map:
        chem_map["dg"] = chem_map["dodecyl_gallate_dg_provisional"]
    if "beta_estradiol" in chem_map:
        chem_map["estradiol"] = chem_map["beta_estradiol"]

    de_cache: dict[tuple[str, str], pd.DataFrame] = {}
    pw_cache: dict[tuple[str, str], tuple[pd.DataFrame, pd.DataFrame]] = {}
    de_path_cache: dict[tuple[str, str], str] = {}

    rows = []
    for _, r in active.iterrows():
        ds = str(r["dataset_id"])
        rid = str(r["run_id"])
        cid = str(r["contrast_id"])
        key = (ds, rid)
        if key not in de_cache:
            dp = _resolve_de_path(ds, rid)
            de_path_cache[key] = str(dp.relative_to(REPO_ROOT))
            de_cache[key] = pd.read_csv(dp, low_memory=False)
            pw_cache[key] = _load_pathway_dfs(ds, rid)

        de_sub = _filter_contrast(de_cache[key], cid)
        go_sub = _filter_contrast(pw_cache[key][0], cid)
        kegg_sub = _filter_contrast(pw_cache[key][1], cid)

        padj_col = next((c for c in ("adjusted_p_value_bh", "adjusted_p_value", "padj", "adj_p_val", "FDR") if c in de_sub.columns), None)
        n_genes = int(len(de_sub))
        n_deg_05 = int((pd.to_numeric(de_sub[padj_col], errors="coerce") < 0.05).sum()) if padj_col else 0
        n_deg_01 = int((pd.to_numeric(de_sub[padj_col], errors="coerce") < 0.01).sum()) if padj_col else 0

        go_pcol = next((c for c in ("adjusted_p_value", "p.adjust", "padj", "FDR") if c in go_sub.columns), None)
        kegg_pcol = next((c for c in ("adjusted_p_value", "p.adjust", "padj", "FDR") if c in kegg_sub.columns), None)
        n_go_sig = int((pd.to_numeric(go_sub[go_pcol], errors="coerce") < 0.05).sum()) if go_pcol else 0
        n_kegg_sig = int((pd.to_numeric(kegg_sub[kegg_pcol], errors="coerce") < 0.05).sum()) if kegg_pcol else 0

        nk = _norm_c(r["compound_name"])
        cr = chem_map.get(nk)
        if cr is None:
            for k2, v2 in chem_map.items():
                if nk in k2 or k2 in nk:
                    cr = v2
                    break

        rows.append({
            "dataset_id": ds,
            "run_id": rid,
            "contrast_id": cid,
            "compound_name": r["compound_name"],
            "canon_key": cr["canon_key"] if cr is not None else nk,
            "dose_value": r["dose_value"],
            "dose_unit": r["dose_unit"],
            "analysis_method": r["analysis_method"],
            "acceptance_decision": r["acceptance_decision"],
            "stage8b_predictive_eligibility": r["stage8b_predictive_eligibility"],
            "provisional_dnt_classification": cr["task3_classification"] if cr is not None else "UNKNOWN",
            "task3b_proposed_classification": cr["task3b_proposed_classification"] if cr is not None else "UNKNOWN",
            "label_approval_status": "PENDING_TEAM_APPROVAL",
            "de_genes_evaluated": n_genes,
            "degs_fdr_05": n_deg_05,
            "degs_fdr_01": n_deg_01,
            "go_bp_terms_evaluated": int(len(go_sub)),
            "go_bp_sig_05": n_go_sig,
            "kegg_terms_evaluated": int(len(kegg_sub)),
            "kegg_sig_05": n_kegg_sig,
            "de_source_path": de_path_cache[key],
        })

    out_df = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(OUT_CSV, index=False, encoding="utf-8")

    summary = {
        "active_datasets": int(out_df["dataset_id"].nunique()),
        "active_comparisons": int(len(out_df)),
        "active_unique_chemicals": int(out_df["canon_key"].nunique()),
        "excluded_or_pending_comparisons": int(len(acc) - len(active)),
        "total_de_gene_rows": int(out_df["de_genes_evaluated"].sum()),
        "total_degs_fdr_05": int(out_df["degs_fdr_05"].sum()),
        "total_degs_fdr_01": int(out_df["degs_fdr_01"].sum()),
        "total_go_bp_rows": int(out_df["go_bp_terms_evaluated"].sum()),
        "total_go_bp_sig_05": int(out_df["go_bp_sig_05"].sum()),
        "total_kegg_rows": int(out_df["kegg_terms_evaluated"].sum()),
        "total_kegg_sig_05": int(out_df["kegg_sig_05"].sum()),
        "label_approval_status": "PENDING_TEAM_APPROVAL" if chem_totals.get("pending_team_approval") else "APPROVED",
        "training_ready": False,
        "blocking_reasons": [
            "Provisional chemical labels awaiting Dr. Lee / Dr. Pranav approval",
            "Stage 10 grouped dataset splitter not yet implemented in src/models/ or src/validation/",
            "Stage 11 training-only / CV-fold signature discovery not yet implemented in src/models/",
            "Stage 12 model training, calibration, and untouched test evaluation not yet implemented in src/models/ or src/validation/",
        ],
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("Consolidated Stage 9 index:", OUT_CSV)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
