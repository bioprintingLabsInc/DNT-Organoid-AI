"""Standalone AOP integration runner (disabled by default in Milestone 1)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.aop.config import AOPConfig, get_milestone_model_configurations
from src.aop.database import load_curated_aop_database
from src.aop.governance import assert_no_aop_leakage
from src.aop.mapping import map_contrast_tables_to_aop_events
from src.aop.scoring import compute_key_event_scores, summarize_chemical_aop_evidence

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_STAGE9_INDEX = (
    REPO_ROOT
    / "docs"
    / "results"
    / "scientific_audit"
    / "stage9_12_audit"
    / "consolidated_242_comparisons_gene_pathway_index.csv"
)
DEFAULT_AOP_OUT_DIR = REPO_ROOT / "docs" / "results" / "aop"


def _load_sig_genes_by_contrast(de_path: Path, fdr_cutoff: float = 0.05) -> dict[str, list[str]]:
    """Read a DE CSV once (filtering only needed columns) and index significant genes by contrast_id."""
    if not de_path.exists():
        return {}
    header = pd.read_csv(de_path, nrows=0).columns.tolist()
    padj_col = next(
        (c for c in ("adjusted_p_value_bh", "padj", "adj.P.Val", "FDR") if c in header),
        None,
    )
    gene_col = next(
        (c for c in ("approved_symbol", "gene_symbol", "hgnc_symbol", "symbol", "gene_id", "Gene") if c in header),
        None,
    )
    if not padj_col or not gene_col:
        return {}
    usecols = [c for c in ("contrast_id", gene_col, padj_col) if c in header]
    out: dict[str, list[str]] = {}
    for chunk in pd.read_csv(de_path, usecols=usecols, chunksize=250_000):
        sig = chunk[pd.to_numeric(chunk[padj_col], errors="coerce") < fdr_cutoff]
        if sig.empty:
            continue
        if "contrast_id" in sig.columns:
            for cid, grp in sig.groupby("contrast_id"):
                out.setdefault(str(cid), []).extend(str(x) for x in grp[gene_col].dropna().tolist())
        else:
            out.setdefault("__single__", []).extend(str(x) for x in sig[gene_col].dropna().tolist())
    return out


def _load_sig_pathways_by_contrast(
    path: Path, fdr_cutoff: float = 0.05
) -> dict[str, tuple[list[str], list[str]]]:
    """Read a GSEA CSV once and index significant pathway IDs and names by contrast_id."""
    if not path.exists():
        return {}
    header = pd.read_csv(path, nrows=0).columns.tolist()
    padj_col = next(
        (c for c in ("adjusted_p_value", "p.adjust", "padj", "FDR", "qvalue") if c in header),
        None,
    )
    id_col = next((c for c in ("pathway_id", "ID", "term_id") if c in header), None)
    desc_col = next((c for c in ("pathway_name", "Description", "term_name") if c in header), None)
    if not padj_col:
        return {}
    usecols = [c for c in ("contrast_id", id_col, desc_col, padj_col) if c and c in header]
    df = pd.read_csv(path, usecols=usecols)
    sig = df[pd.to_numeric(df[padj_col], errors="coerce") < fdr_cutoff]
    out: dict[str, tuple[list[str], list[str]]] = {}
    if sig.empty:
        return out
    if "contrast_id" in sig.columns:
        for cid, grp in sig.groupby("contrast_id"):
            ids = [str(x) for x in grp[id_col].dropna().tolist()] if id_col else []
            descs = [str(x) for x in grp[desc_col].dropna().tolist()] if desc_col else []
            out[str(cid)] = (ids, descs)
    else:
        ids = [str(x) for x in sig[id_col].dropna().tolist()] if id_col else []
        descs = [str(x) for x in sig[desc_col].dropna().tolist()] if desc_col else []
        out["__single__"] = (ids, descs)
    return out


def run_aop_integration(
    config: AOPConfig | None = None,
    allow_standalone: bool = False,
    stage9_index_path: Path = DEFAULT_STAGE9_INDEX,
    output_dir: Path = DEFAULT_AOP_OUT_DIR,
) -> dict[str, Any]:
    """Run AOP database curation and transcriptomic mapping without modifying Stage 1-8D."""
    cfg = config or AOPConfig()
    if not cfg.enable_aop_integration and not allow_standalone:
        raise RuntimeError(
            "AOP integration is disabled by default (ENABLE_AOP_INTEGRATION=False). "
            "Pass allow_standalone=True for offline Milestone 2 preparation only."
        )

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    aops, mappings, provenance = load_curated_aop_database()

    # 1. Export curated AOP database & KERs
    aop_df = pd.DataFrame([a.to_dict() for a in aops])
    aop_df.to_csv(out_dir / "aop_curated_database.csv", index=False)

    ker_rows = [ker.to_dict() for a in aops for ker in a.relationships]
    pd.DataFrame(ker_rows).to_csv(out_dir / "aop_key_event_relationships.csv", index=False)

    # 2. Export AOP-gene-pathway mapping & evidence register
    mapping_df = pd.DataFrame([m.to_dict() for m in mappings])
    mapping_df.to_csv(out_dir / "aop_gene_pathway_mapping_register.csv", index=False)

    # 3. Map existing Stage 9 consolidated contrasts, reading each unique run file once
    index_df = pd.read_csv(stage9_index_path)
    score_rows: list[dict[str, Any]] = []
    contrasts_with_local_files = 0
    contrasts_archived_remote = 0

    de_cache: dict[str, dict[str, list[str]]] = {}
    go_cache: dict[str, dict[str, tuple[list[str], list[str]]]] = {}
    kegg_cache: dict[str, dict[str, tuple[list[str], list[str]]]] = {}

    for de_rel, grp in index_df.groupby("de_source_path", dropna=False):
        de_rel_str = str(de_rel).strip() if pd.notna(de_rel) else ""
        de_path = REPO_ROOT / de_rel_str if de_rel_str else Path("__missing__")
        if not de_path.exists():
            contrasts_archived_remote += int(len(grp))
            continue

        if de_rel_str not in de_cache:
            de_cache[de_rel_str] = _load_sig_genes_by_contrast(de_path)
            go_cache[de_rel_str] = _load_sig_pathways_by_contrast(de_path.parent / "gsea_go_bp_results.csv")
            kegg_cache[de_rel_str] = _load_sig_pathways_by_contrast(de_path.parent / "gsea_kegg_results.csv")

        de_by_cid = de_cache[de_rel_str]
        go_by_cid = go_cache[de_rel_str]
        kegg_by_cid = kegg_cache[de_rel_str]

        for _, row in grp.iterrows():
            contrasts_with_local_files += 1
            cid = str(row["contrast_id"])
            sig_genes = de_by_cid.get(cid, de_by_cid.get("__single__", []))
            go_ids, go_descs = go_by_cid.get(cid, go_by_cid.get("__single__", ([], [])))
            kegg_ids, kegg_descs = kegg_by_cid.get(cid, kegg_by_cid.get("__single__", ([], [])))
            hits = map_contrast_tables_to_aop_events(
                mappings,
                sig_genes=sig_genes,
                sig_go_ids=go_ids,
                sig_go_descriptions=go_descs,
                sig_kegg_ids=kegg_ids,
                sig_kegg_descriptions=kegg_descs,
            )
            ke_scores = compute_key_event_scores(
                contrast_id=cid,
                dataset_id=str(row["dataset_id"]),
                canon_key=str(row["canon_key"]),
                mappings=mappings,
                mapped_hits=hits,
                exclude_cohort_overlapping_evidence=cfg.exclude_cohort_overlapping_evidence,
            )
            score_rows.extend(s.to_dict() for s in ke_scores)

    scores_df = pd.DataFrame(score_rows)
    if not scores_df.empty:
        assert_no_aop_leakage(scores_df.columns, context="standalone_aop_scores")
    scores_df.to_csv(out_dir / "aop_contrast_key_event_scores.csv", index=False)

    chem_summary_df = summarize_chemical_aop_evidence(score_rows)
    if not chem_summary_df.empty:
        assert_no_aop_leakage(chem_summary_df.columns, context="chemical_aop_summary")
    chem_summary_df.to_csv(out_dir / "aop_chemical_evidence_summary.csv", index=False)

    summary = {
        "enable_aop_integration": cfg.enable_aop_integration,
        "enable_aop_features_for_training": cfg.enable_aop_features_for_training,
        "enable_aop_ui": cfg.enable_aop_ui,
        "standalone_mode_executed": True,
        "database_provenance": provenance,
        "stage9_contrasts_inspected": int(len(index_df)),
        "contrasts_with_local_stage7b_8c_files": contrasts_with_local_files,
        "contrasts_archived_in_google_drive": contrasts_archived_remote,
        "key_event_scores_generated": int(len(score_rows)),
        "milestone_model_configurations": get_milestone_model_configurations(),
    }
    (out_dir / "aop_pipeline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
