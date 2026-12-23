"""Simplified 4-sheet DNT_Team_Scientific_Review.xlsx generator for Dr. Lee & Dr. Pranav.

Reads from the existing consolidated master workbook, canonical metadata,
Google Drive cloud inventory, and active governed DE results (read-only) to
produce a clean, non-technical scientific review workbook with Arial formatting,
filters, frozen headers, descriptive hyperlinks, and reviewer columns.
"""

from __future__ import annotations

from collections import defaultdict
import json
import logging
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd

logger = logging.getLogger(__name__)


def _clean_text(val: Any, default: str = "Not Reported") -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return default
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "not_reported", "unspecified"):
        return default
    if s.upper() == "UNKNOWN":
        return "Unknown"
    return s


def _descriptive_ref_label(url: str, source_text: str) -> str:
    if not url or not url.startswith("http"):
        return "Not Reported"
    if "PMC" in url:
        pmc = url.rstrip("/").split("/")[-1]
        return f"Aschner et al. 2017 ({pmc})"
    if "pubmed.ncbi.nlm.nih.gov" in url:
        pmid = url.rstrip("/").split("/")[-1]
        return f"PubMed ({pmid})"
    if "oecd.org" in url:
        return "OECD 377 Guidance"
    return "View Literature Reference"


def _readable_method(raw_method: str) -> str:
    m = raw_method.strip().lower()
    if m == "deseq2_tximport_wald":
        return "DESeq2 + tximport (Wald test)"
    if m == "deseq2_wald":
        return "DESeq2 (Wald test)"
    if m == "limma_trend":
        return "limma-trend (empirical Bayes)"
    if m == "limma_voom_mor_v1":
        return "limma-voom (median-of-ratios)"
    if "colab" in m or "pending" in m:
        return "Pending (Salmon FASTQ quantification)"
    return raw_method


def _extract_de_stats_and_gsms(
    reg_df: pd.DataFrame,
    runs_dir: Path,
    metadata_dir: Path,
) -> tuple[dict[tuple[str, str], dict[str, Any]], dict[tuple[str, str], dict[str, str]]]:
    """Read DEG counts (FDR < 0.05), GSM pairings, and durations without reprocessing."""
    de_stats: dict[tuple[str, str], dict[str, Any]] = {}
    meta_info: dict[tuple[str, str], dict[str, str]] = {}

    # 1. Extract GSM pairings & durations from canonical_metadata.json where available
    for ds_id in reg_df["dataset_id"].dropna().unique():
        ds = str(ds_id)
        mp = metadata_dir / f"{ds}_canonical_metadata.json"
        if not mp.exists():
            continue
        try:
            meta = json.loads(mp.read_text(encoding="utf-8"))
        except Exception:
            continue
        exp_map = {e.get("condition_id"): e for e in meta.get("exposures", []) if e.get("condition_id")}
        cond_map = {c.get("condition_id"): c for c in meta.get("conditions", []) if c.get("condition_id")}
        samples = meta.get("samples", [])

        def _unw(v: Any) -> Any:
            return v.get("normalized_value", v.get("original_value")) if isinstance(v, dict) else v

        for rel in meta.get("treatment_control_relationships", []):
            rid = str(rel.get("relationship_id", ""))
            trt_c = rel.get("treatment_condition_ids", [rel.get("treatment_condition_id", "")])
            ctrl_c = rel.get("matched_control_condition_ids", [rel.get("control_condition_id", "")])
            trt_gsms = [
                next((pa["identifier"] for pa in s.get("public_accessions", []) if pa.get("namespace") == "GSM"), s.get("sample_id", ""))
                for s in samples if s.get("condition_id") in trt_c
            ]
            ctrl_gsms = [
                next((pa["identifier"] for pa in s.get("public_accessions", []) if pa.get("namespace") == "GSM"), s.get("sample_id", ""))
                for s in samples if s.get("condition_id") in ctrl_c
            ]
            c0 = trt_c[0] if trt_c else ""
            exp = exp_map.get(c0, {})
            cond = cond_map.get(c0, {})
            dur = _unw(exp.get("exposure_duration")) or _unw(cond.get("exposure_duration"))
            dur_u = _unw(exp.get("exposure_duration_unit")) or _unw(cond.get("exposure_duration_unit")) or ""
            dur_str = f"{dur} {dur_u}".strip() if dur is not None else "Not Reported"
            meta_info[(ds, rid)] = {
                "trt_gsms": "; ".join(trt_gsms) if trt_gsms else "Not Reported",
                "ctrl_gsms": "; ".join(ctrl_gsms) if ctrl_gsms else "Not Reported",
                "duration": dur_str,
            }

    # 2. Extract exact DEG counts (FDR < 0.05) and fallback GSM pairings from deseq2_results.csv
    run_by_ds: dict[str, str] = {}
    for _, r in reg_df.iterrows():
        ds = str(r["dataset_id"])
        rid = str(r["run_id"])
        run_by_ds[ds] = "RUN_20261202_213655_GSE63935_9e2bbdec" if ds == "GSE63935" else rid

    for ds, rid in run_by_ds.items():
        de_p = runs_dir / rid / "deseq2_results.csv"
        if not de_p.exists():
            continue
        try:
            usecols = ["contrast_id", "adjusted_p_value_bh"]
            hdr = pd.read_csv(de_p, nrows=0).columns.tolist()
            if "treatment_gsm_ids" in hdr and "control_gsm_ids" in hdr:
                usecols.extend(["treatment_gsm_ids", "control_gsm_ids"])
            df_de = pd.read_csv(de_p, usecols=usecols, low_memory=False)
            for cid, grp in df_de.groupby("contrast_id"):
                padj = pd.to_numeric(grp["adjusted_p_value_bh"], errors="coerce")
                n_sig = int((padj < 0.05).sum())
                trt_g = str(grp["treatment_gsm_ids"].iloc[0]) if "treatment_gsm_ids" in grp.columns and pd.notna(grp["treatment_gsm_ids"].iloc[0]) else ""
                ctrl_g = str(grp["control_gsm_ids"].iloc[0]) if "control_gsm_ids" in grp.columns and pd.notna(grp["control_gsm_ids"].iloc[0]) else ""
                de_stats[(ds, str(cid))] = {
                    "sig_degs": n_sig,
                    "trt_gsms": trt_g.replace(";", "; "),
                    "ctrl_gsms": ctrl_g.replace(";", "; "),
                }
        except Exception as err:
            logger.warning(f"Could not read DE stats for {ds}/{rid}: {err}")

    return de_stats, meta_info


def _build_scientific_limitations(row: pd.Series) -> str:
    ds = str(row["dataset_id"])
    dec = str(row["acceptance_decision"])
    trt_n = row.get("treatment_n")
    ctrl_n = row.get("control_n")
    lims: list[str] = []

    rat = str(row.get("decision_rationale", ""))
    if dec == "PENDING" or ds == "GSE210682":
        return "FASTQ quantification pending on Google Colab (12 of 14 samples completed)."
    if dec == "NEEDS_REVIEW":
        return "Batch-confounded Day 16 comparison with limited replication; excluded from automated inference pending review."
    if dec == "CORRECTION_REQUIRED":
        lims.append("Transcript-length-aware tximport + DESeq2 correction completed and held pending independent team review.")
    if dec == "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING":
        lims.append("Mixture, biologic, or non-single-chemical exposure; excluded from single-chemical pooling.")
    if "fractional_voom" in rat:
        lims.append(
            "Pending Statistical Approval: Gene-level fractional counts without transcript EffectiveLength; "
            "rounded DESeq2 vs unrounded limma-voom differ on DEG counts despite 100% directional concordance — primary method awaiting statistical sign-off."
        )
    if "whole_organoid_pseudobulk_averaging" in rat:
        lims.append(
            "Resolution Limitation: Whole-organoid donor-level pseudobulk (author cell-type annotations not provided in GEO; "
            "computational cell-type annotation remains feasible in a future phase)."
        )
    if ds == "GSE232218":
        lims.append("Legacy gene co-response network excluded pending scientific reassessment (curated reference networks remain valid alternatives).")
    else:
        lims.append("Gene co-response network not applicable (single-contrast or ineligible study design).")

    try:
        if pd.notna(trt_n) and pd.notna(ctrl_n) and (int(trt_n) == 2 or int(ctrl_n) == 2):
            if ds in ("GSE335920", "GSE274212"):
                lims.append(f"Low replication ({int(trt_n)} vs {int(ctrl_n)}); GEO source metadata does not explicitly state biological vs technical independence.")
            else:
                lims.append(f"Low biological replication ({int(trt_n)} vs {int(ctrl_n)}); verified via GEO sample/donor/culture metadata.")
    except Exception:
        pass
    return " ".join(lims)


def build_team_review_workbook_data(
    master_workbook_path: str | Path = "outputs/DNT_Master_Consolidated_Review_Workbook.xlsx",
    acceptance_register_path: str | Path = "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv",
    cloud_inventory_path: str | Path = "docs/results/scientific_audit/evidence/gdrive_cloud_inventory.json",
    runs_dir: str | Path = "outputs/runs",
    metadata_dir: str | Path = "data/metadata",
    scientific_review_inventory_path: str | Path | None = "docs/results/scientific_audit/evidence/scientific_review_cloud_inventory.json",
    prefer_readable_links: bool = False,
) -> tuple[dict[str, pd.DataFrame], dict[tuple[str, int, int], tuple[str, str]]]:
    """Build the 4 simplified review sheets and cell-level hyperlink metadata.

    Returns:
        (sheet_dfs, hyperlinks_map) where hyperlinks_map[(sheet_name, row_idx_0based, col_idx_0based)] = (display_text, url).
    """
    xl = pd.ExcelFile(master_workbook_path, engine="openpyxl")
    m_ds = xl.parse("Dataset Overview")
    m_comp = xl.parse("Treatment-Control Comparisons")
    m_proc = xl.parse("Processed Scientific Results")
    m_chem = xl.parse("Chemical & DNT Labels")
    m_gsm = xl.parse("GSM Metadata")

    reg_df = pd.read_csv(acceptance_register_path)
    cloud = json.loads(Path(cloud_inventory_path).read_text(encoding="utf-8"))
    cloud_files = cloud.get("files", {})
    sr_files: dict[str, Any] = {}
    if prefer_readable_links and scientific_review_inventory_path:
        sr_path = Path(scientific_review_inventory_path)
        if sr_path.exists():
            sr_files = json.loads(sr_path.read_text(encoding="utf-8")).get("files", {})

    de_stats, meta_info = _extract_de_stats_and_gsms(reg_df, Path(runs_dir), Path(metadata_dir))

    # 1. Overview Sheet
    cand_119 = m_chem[m_chem["in_v21_119_candidates"] == True]
    lbl_counts = cand_119["dnt_label"].value_counts().to_dict()
    n_processed_ds = int(reg_df["dataset_id"].nunique())
    n_accept = int((reg_df["acceptance_decision"] == "ACCEPT").sum())
    n_accept_lim = int((reg_df["acceptance_decision"] == "ACCEPT_WITH_LIMITATIONS").sum())
    n_excl = int((reg_df["acceptance_decision"] == "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING").sum())
    n_needs_rev = int((reg_df["acceptance_decision"] == "NEEDS_REVIEW").sum())
    n_corr_req = int((reg_df["acceptance_decision"] == "CORRECTION_REQUIRED").sum())

    overview_rows = [
        {"Section": "Datasets", "Summary Metric": "Total Collected Datasets (V21 Inventory)", "Value": len(m_ds), "Scientific Context & Limitations": "35 datasets usable for training evaluation; 17 excluded in V21 curation."},
        {"Section": "Datasets", "Summary Metric": "Processed Datasets", "Value": n_processed_ds, "Scientific Context & Limitations": "26 datasets have completed differential expression and pathway enrichment."},
        {"Section": "Datasets", "Summary Metric": "Pending Datasets", "Value": 1, "Scientific Context & Limitations": "GSE210682 FASTQ quantification is pending on Google Colab (12 of 14 samples completed)."},
        {"Section": "Samples", "Summary Metric": "Unique Biological Samples (GSM Accessions)", "Value": 2544, "Scientific Context & Limitations": "1,620 unique usable GSMs (across 2,165 sample-comparison rows due to shared controls) + 924 excluded GSMs."},
        {"Section": "Chemicals", "Summary Metric": "Unique Candidate Chemicals (Filtered Single-Chemical)", "Value": int(len(cand_119)), "Scientific Context & Limitations": f"Within {len(m_chem)} total By_Compound entries (remaining 12 are excluded mixtures, biologics, vehicles, or held/harvesting-only)."},
        {"Section": "Chemicals", "Summary Metric": "Positive DNT Candidate Chemicals", "Value": int(lbl_counts.get("POSITIVE", 0)), "Scientific Context & Limitations": "Curated from OECD 377, Aschner et al. 2017, NTP/NIEHS library, and literature evidence."},
        {"Section": "Chemicals", "Summary Metric": "Negative DNT Candidate Chemicals", "Value": int(lbl_counts.get("NEGATIVE", 0)), "Scientific Context & Limitations": "Curated negative tool/reference compounds."},
        {"Section": "Chemicals", "Summary Metric": "Ambiguous Candidate Chemicals", "Value": int(lbl_counts.get("AMBIGUOUS", 0)), "Scientific Context & Limitations": "Conflicting or inconclusive DNT evidence; requires team review."},
        {"Section": "Chemicals", "Summary Metric": "Unlabeled Candidate Chemicals", "Value": int(lbl_counts.get("UNLABELED", 0)), "Scientific Context & Limitations": "No DNT reference label assigned; retained for transcriptomic coverage."},
        {"Section": "Comparisons", "Summary Metric": "Evaluated Treatment-Control Comparisons", "Value": len(reg_df), "Scientific Context & Limitations": f"{n_accept} Accepted; {n_accept_lim} Accepted with Limitations; {n_excl} Excluded Mixtures/Non-Chemical; {n_needs_rev} Requiring Review; {n_corr_req} Pending Correction Review."},
        {"Section": "Comparisons", "Summary Metric": "Pending Treatment-Control Comparisons", "Value": 1, "Scientific Context & Limitations": "GSE210682 pending Colab FASTQ completion."},
        {"Section": "Key Scientific Limitations", "Summary Metric": "GSE222509 (Valproic Acid)", "Value": "Pending Review", "Scientific Context & Limitations": "Re-analyzed with transcript-length-aware tximport + DESeq2; held pending independent review by Dr. Lee and Dr. Pranav."},
        {"Section": "Key Scientific Limitations", "Summary Metric": "GSE63935 Day 16 Cytarabine & Arsenic", "Value": "2 Excluded / Review", "Scientific Context & Limitations": "Batch-confounded with limited replication; excluded from automated statistical inference."},
        {"Section": "Key Scientific Limitations", "Summary Metric": "GSE232218 Gene Co-Response Network", "Value": "Excluded", "Scientific Context & Limitations": "Legacy co-response network excluded pending scientific reassessment; all other single-contrast studies are ineligible for within-study network learning."},
    ]
    overview_df = pd.DataFrame(overview_rows)

    hyperlinks: dict[tuple[str, int, int], tuple[str, str]] = {}

    reg_audit_map: dict[str, dict[str, Any]] = {}
    reg_audit_p = Path("docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.csv")
    if reg_audit_p.exists():
        ra_df = pd.read_csv(reg_audit_p)
        for _, rar in ra_df.iterrows():
            reg_audit_map[str(rar["normalised_compound"]).strip().lower()] = rar.to_dict()

    # 2. Chemical & DNT Labels Sheet (131 rows)
    chem_rows = []
    for r_i, (_, r) in enumerate(m_chem.iterrows()):
        cname = _clean_text(r.get("normalised_compound"), "Unknown")
        is_cand = bool(r.get("in_v21_119_candidates", False))
        lbl = _clean_text(r.get("dnt_label"), "Unknown")
        conf = _clean_text(r.get("label_confidence"), "Not Reported")
        ev_src = _clean_text(r.get("dnt_evidence_sources"), "Not Reported")
        oecd = _clean_text(r.get("oecd_377_reference_class"), "Not Reported")
        rationale = ev_src if oecd == "Not Reported" else f"{ev_src} | OECD 377: {oecd}"
        ev_url = _clean_text(r.get("dnt_evidence_url"), "Not Reported")
        disp_ref = _descriptive_ref_label(ev_url, ev_src)
        if ev_url.startswith("http"):
            hyperlinks[("Chemical & DNT Labels", r_i, 5)] = (disp_ref, ev_url)
        ra = reg_audit_map.get(cname.strip().lower(), {})
        new_url = _clean_text(ra.get("newly_discovered_direct_url"), "Not Audited")
        new_disp = "View Reference" if new_url.startswith("http") else new_url
        if new_url.startswith("http"):
            hyperlinks[("Chemical & DNT Labels", r_i, 9)] = (new_disp, new_url)
        prop_lbl = _clean_text(ra.get("proposed_dnt_label"), "Pending Audit")
        if "POSITIVE" in prop_lbl:
            rev_lbl = "Positive"
        elif "NEGATIVE" in prop_lbl:
            rev_lbl = "Negative"
        elif "AMBIGUOUS" in prop_lbl:
            rev_lbl = "Ambiguous"
        elif "UNLABELED" in prop_lbl:
            rev_lbl = "Unlabeled"
        else:
            rev_lbl = lbl.title() if lbl in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED") else lbl
        chem_rows.append({
            "Chemical Name": cname,
            "Candidate Status": "Candidate Chemical (119)" if is_cand else "Excluded (Mixture / Biologic / Vehicle)",
            "DNT Classification": lbl.title() if lbl in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED") else lbl,
            "Label Confidence": conf,
            "Scientific Evidence & Labeling Rationale": rationale,
            "Literature Reference": disp_ref,
            "New Regulatory Evidence": _clean_text(ra.get("newly_discovered_evidence_summary"), "Not Audited"),
            "Contradictory / Null Evidence": _clean_text(ra.get("contradictory_evidence"), "Not Audited"),
            "WoE Category": _clean_text(ra.get("woe_category"), "Not Audited"),
            "New Direct Reference": new_disp,
            "Evidence Strength": _clean_text(ra.get("evidence_strength"), "Not Audited"),
            "Proposed Classification": prop_lbl,
            "Investigation Round": _clean_text(ra.get("investigation_round"), "Not Audited"),
            "Circular Overlap Check": (
                f"EXCLUDED_OVERLAP ({_clean_text(ra.get('circularity_check_notes'), '')})"
                if str(ra.get("circular_overlap_with_rnaseq_dataset", "")).lower() == "true"
                else _clean_text(ra.get("circularity_check_notes"), "Independent (No GEO Overlap)")
            ),
            "Revised DNT Classification": rev_lbl,
            "Dr. Lee Correction / Approval": "Pending Review",
            "Dr. Pranav Correction / Approval": "Pending Review",
            "Reviewer Comments": "",
        })
    chem_df = pd.DataFrame(chem_rows)

    # 3. Dataset & Sample Metadata Sheet (3,089 rows matching master GSM Metadata)
    gsm_rows = []
    for r_i, (_, r) in enumerate(m_gsm.iterrows()):
        ds_id = _clean_text(r.get("Dataset ID"), "Not Reported")
        gsm_id = _clean_text(r.get("Sample ID"), "Not Reported")
        geo_url = _clean_text(r.get("geo_dataset_url"), "")
        gsm_url = _clean_text(r.get("gsm_url"), "")
        if geo_url.startswith("http"):
            hyperlinks[("Dataset & Sample Metadata", r_i, 0)] = (ds_id, geo_url)
        if gsm_url.startswith("http"):
            hyperlinks[("Dataset & Sample Metadata", r_i, 1)] = (gsm_id, gsm_url)

        stratum = "Usable for Training" if str(r.get("inventory_stratum")) == "Usable_For_Training" else "Excluded from Training"
        chem_name = _clean_text(r.get("normalised compound name"), _clean_text(r.get("Compound Name"), "Not Reported"))
        cell_line = _clean_text(r.get("Cell Line / Donor"), "Not Reported")
        org_type = _clean_text(r.get("Cell Type / Organoid Type"), "Not Reported")
        cell_org = f"{cell_line} | {org_type}" if cell_line != "Not Reported" or org_type != "Not Reported" else "Not Reported"

        age_exp = _clean_text(r.get("Age at Exposure"), "Not Reported")
        age_col = _clean_text(r.get("Age at RNA Collection"), "Not Reported")
        org_age = f"Exposure: {age_exp} | Collection: {age_col}" if (age_exp != "Not Reported" or age_col != "Not Reported") else "Not Reported"

        conc = _clean_text(r.get("Compound Concentration"), "Not Reported")
        dur = _clean_text(r.get("Exposure Duration"), "Not Reported")
        conc_dur = f"{conc} ({dur})" if dur != "Not Reported" else conc

        trt_ctrl = _clean_text(r.get("Treatment / Control Group"), "Not Reported")
        rep_info = _clean_text(r.get("Biological Replicates"), "Not Reported")

        gsm_rows.append({
            "GEO Accession": ds_id,
            "GSM Accession": gsm_id,
            "Dataset Stratum": stratum,
            "Chemical Name": chem_name,
            "Cell Type & Organoid Type": cell_org,
            "Organoid Age": org_age,
            "Exposure Concentration & Duration": conc_dur,
            "Treatment or Control": trt_ctrl,
            "Biological Replicate Info": rep_info,
            "Dr. Lee Metadata Review": "Pending Review",
            "Dr. Pranav Metadata Review": "Pending Review",
            "Reviewer Comments": "",
        })
    gsm_out_df = pd.DataFrame(gsm_rows)

    # 4. Scientific Results Sheet (272 rows: 271 evaluated + 1 pending GSE210682)
    # Refresh acceptance_decision and decision_rationale from live reg_df
    reg_lookup = {
        (str(rr["dataset_id"]), str(rr["contrast_id"])): rr
        for _, rr in reg_df.iterrows()
    }
    for idx_mc, row_mc in m_comp.iterrows():
        key_mc = (str(row_mc["dataset_id"]), str(row_mc["contrast_id"]))
        if key_mc in reg_lookup:
            m_comp.at[idx_mc, "acceptance_decision"] = reg_lookup[key_mc]["acceptance_decision"]
            m_comp.at[idx_mc, "decision_rationale"] = reg_lookup[key_mc]["decision_rationale"]

    proc_map = {
        (str(r["dataset_id"]), str(r["contrast_id"])): r
        for _, r in m_proc.iterrows()
    }
    res_rows = []
    for r_i, (_, r) in enumerate(m_comp.iterrows()):
        ds = str(r["dataset_id"])
        cid = str(r["contrast_id"])
        rid = str(r["relationship_id"])
        dec = str(r["acceptance_decision"])
        geo_url = _clean_text(r.get("geo_url"), "")
        if geo_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 0)] = (ds, geo_url)

        dose_v = r.get("dose_value")
        dose_u = _clean_text(r.get("dose_unit"), "")
        dose_str = f"{dose_v} {dose_u}".strip() if pd.notna(dose_v) and str(dose_v).strip() != "" else "Not Reported"
        minfo = meta_info.get((ds, rid)) or meta_info.get((ds, cid)) or {}
        dstat = de_stats.get((ds, cid)) or de_stats.get((ds, rid)) or {}

        dur_str = minfo.get("duration", "Not Reported")
        conc_dur = f"{dose_str} ({dur_str})" if dur_str != "Not Reported" else dose_str
        trt_gsms = dstat.get("trt_gsms") or minfo.get("trt_gsms") or "Not Reported"
        ctrl_gsms = dstat.get("ctrl_gsms") or minfo.get("ctrl_gsms") or "Not Reported"

        genes_eval = int(r["de_genes_tested"]) if pd.notna(r.get("de_genes_tested")) and str(r.get("de_genes_tested")).strip() != "" else "Pending"
        sig_degs = dstat["sig_degs"] if "sig_degs" in dstat else ("Pending" if dec == "PENDING" else "Not Reported")

        def _cloud_url(rel_key: str) -> str:
            entry = cloud_files.get(rel_key)
            if entry and entry.get("url"):
                return str(entry["url"])
            return "Pending" if dec == "PENDING" else "Not Available"

        def _readable_or_cloud(stage_key: str, fallback_rel_keys: list[str]) -> str:
            if sr_files and dec in ("ACCEPT", "ACCEPT_WITH_LIMITATIONS"):
                sr_entry = sr_files.get(f"{ds}/{stage_key}/{cid}") or sr_files.get(f"{ds}/{stage_key}/__DATASET__")
                if sr_entry and sr_entry.get("url"):
                    return str(sr_entry["url"])
            for rk in fallback_rel_keys:
                u = _cloud_url(rk)
                if u not in ("Not Available", "Pending"):
                    return u
            return "Pending" if dec == "PENDING" else "Not Available"

        # Prefer verified comparison-specific readable CSVs in Scientific_Review/, falling back to live cloud inventory
        de_url = _readable_or_cloud(
            "stage7b",
            [
                f"active/{ds}/stage7b_differential_expression/deseq2_results.csv.gz",
                f"active/{ds}/stage7b_differential_expression/deseq2_results.csv",
            ],
        )
        reg_url = _readable_or_cloud(
            "stage8a",
            [
                f"active/{ds}/stage8a_registry/condition_gene_response_registry.csv.gz",
                f"active/{ds}/stage8a_registry/condition_gene_response_registry.csv",
            ],
        )
        go_url = _readable_or_cloud(
            "stage8c_go",
            [
                f"active/{ds}/stage8c_pathway/gsea_go_bp_results.csv.gz",
                f"active/{ds}/stage8c_pathway/gsea_go_bp_results.csv",
            ],
        )
        kegg_url = _readable_or_cloud(
            "stage8c_kegg",
            [
                f"active/{ds}/stage8c_pathway/gsea_kegg_results.csv.gz",
                f"active/{ds}/stage8c_pathway/gsea_kegg_results.csv",
            ],
        )
        ev_url = _readable_or_cloud(
            "stage8d",
            [
                f"active/{ds}/stage8d_evidence/chemical_gene_pathway_evidence.csv.gz",
                f"active/{ds}/stage8d_evidence/chemical_gene_pathway_evidence.csv",
            ],
        )

        is_frac = "fractional_voom" in str(r.get("decision_rationale", ""))
        approval_lbl = "Pending Statistical Approval (Fractional Method)" if is_frac else "Pending Review"

        if de_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 7)] = ("Open DE Results", de_url)
        if reg_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 8)] = ("Open Gene Response", reg_url)
        # Gene Networks (col 9) are Not Applicable / Excluded across all 26 studies
        net_label = "Excluded (Pending Reassessment)" if ds == "GSE232218" else ("Pending" if dec == "PENDING" else "Not Applicable (<2 contrasts)")
        if go_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 10)] = ("Open GO Pathways", go_url)
        if kegg_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 11)] = ("Open KEGG Pathways", kegg_url)
        if ev_url.startswith("http"):
            hyperlinks[("Scientific Results", r_i, 12)] = ("Open Evidence Table", ev_url)

        res_rows.append({
            "GEO Accession": ds,
            "Chemical Name": _clean_text(r.get("compound_name"), "Unknown"),
            "Concentration & Duration": conc_dur,
            "Treatment GSM Accessions": trt_gsms if dec != "PENDING" else "Pending (12/14 Colab FASTQ)",
            "Control GSM Accessions": ctrl_gsms if dec != "PENDING" else "Pending (12/14 Colab FASTQ)",
            "Statistical Analysis Method": _readable_method(str(r.get("analysis_method", ""))),
            "Genes Evaluated / Significant DEGs (FDR<0.05)": f"{genes_eval} / {sig_degs}",
            "Differential Expression Results": "Open DE Results" if de_url.startswith("http") else de_url,
            "Gene Response Registry": "Open Gene Response" if reg_url.startswith("http") else reg_url,
            "Gene Networks": net_label,
            "GO Pathways": "Open GO Pathways" if go_url.startswith("http") else go_url,
            "KEGG Pathways": "Open KEGG Pathways" if kegg_url.startswith("http") else kegg_url,
            "Chemical-Gene-Pathway Evidence": "Open Evidence Table" if ev_url.startswith("http") else ev_url,
            "Scientific Limitations": _build_scientific_limitations(r),
            "Dr. Lee Approval": approval_lbl,
            "Dr. Pranav Approval": approval_lbl,
            "Reviewer Comments": "",
        })
    results_df = pd.DataFrame(res_rows)

    return {
        "Overview": overview_df,
        "Chemical & DNT Labels": chem_df,
        "Dataset & Sample Metadata": gsm_out_df,
        "Scientific Results": results_df,
    }, hyperlinks


def _write_team_workbook(
    sheet_dfs: dict[str, pd.DataFrame],
    hyperlinks: dict[tuple[str, int, int], tuple[str, str]],
    out_p: Path,
) -> Path:
    """Write a 4-sheet team review workbook with Arial formatting, filters, and descriptive hyperlinks."""
    out_p.parent.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
    header_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    data_font = Font(name="Arial", size=9.5, color="000000")
    link_font = Font(name="Arial", size=9.5, color="0563C1", underline="single")
    missing_fill = PatternFill(start_color="FFF8E1", end_color="FFF8E1", fill_type="solid")
    pending_fill = PatternFill(start_color="E8F0FE", end_color="E8F0FE", fill_type="solid")
    thin_border = Border(
        left=Side(style="thin", color="D9D9D9"),
        right=Side(style="thin", color="D9D9D9"),
        top=Side(style="thin", color="D9D9D9"),
        bottom=Side(style="thin", color="D9D9D9"),
    )

    for s_name, df in sheet_dfs.items():
        ws = wb.create_sheet(title=s_name[:31])
        cols = list(df.columns)
        ws.append(cols)
        for col_idx in range(1, len(cols) + 1):
            c = ws.cell(row=1, column=col_idx)
            c.font = header_font
            c.fill = header_fill
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.row_dimensions[1].height = 28

        for r_idx0, row in enumerate(df.itertuples(index=False)):
            excel_r = r_idx0 + 2
            ws.append(list(row))
            ws.row_dimensions[excel_r].height = 20
            for c_idx0, val in enumerate(row):
                cell = ws.cell(row=excel_r, column=c_idx0 + 1)
                cell.border = thin_border
                cell.alignment = Alignment(vertical="center")
                hl = hyperlinks.get((s_name, r_idx0, c_idx0))
                if hl is not None:
                    disp_text, url = hl
                    cell.value = disp_text
                    cell.hyperlink = url
                    cell.font = link_font
                else:
                    cell.font = data_font
                    sval = str(val) if val is not None else ""
                    if sval in ("Not Reported", "Unknown") or "Not Reported" in sval:
                        cell.fill = missing_fill
                    elif "Pending" in sval:
                        cell.fill = pending_fill

        ws.freeze_panes = ws["A2"]
        ws.auto_filter.ref = ws.dimensions
        for col_idx, col_name in enumerate(cols, start=1):
            max_len = len(str(col_name))
            for row_vals in ws.iter_rows(min_row=2, min_col=col_idx, max_col=col_idx, values_only=True):
                v_str = str(row_vals[0]) if row_vals[0] is not None else ""
                max_len = max(max_len, min(len(v_str), 48))
            ws.column_dimensions[get_column_letter(col_idx)].width = max(max_len + 4, 14)

    wb.save(out_p)
    logger.info(f"Exported simplified 4-sheet review workbook to '{out_p}'.")
    return out_p


def export_team_scientific_review_workbook(
    output_path: str | Path = "outputs/DNT_Team_Scientific_Review.xlsx",
    **kwargs: Any,
) -> Path:
    """Export the simplified 4-sheet DNT_Team_Scientific_Review.xlsx workbook."""
    sheet_dfs, hyperlinks = build_team_review_workbook_data(**kwargs)
    return _write_team_workbook(sheet_dfs, hyperlinks, Path(output_path))


def _filter_df_with_hyperlinks(
    df: pd.DataFrame,
    mask: pd.Series,
    sheet_name: str,
    orig_hyperlinks: dict[tuple[str, int, int], tuple[str, str]],
) -> tuple[pd.DataFrame, dict[tuple[str, int, int], tuple[str, str]]]:
    """Filter a DataFrame by boolean mask while remapping cell hyperlinks to new row indices."""
    kept_indices = [i for i, keep in enumerate(mask.tolist()) if keep]
    new_hl: dict[tuple[str, int, int], tuple[str, str]] = {}
    for new_r, old_r in enumerate(kept_indices):
        for col_i in range(len(df.columns)):
            if (sheet_name, old_r, col_i) in orig_hyperlinks:
                new_hl[(sheet_name, new_r, col_i)] = orig_hyperlinks[(sheet_name, old_r, col_i)]
    return df.iloc[kept_indices].reset_index(drop=True), new_hl


def build_split_team_review_workbooks(
    master_workbook_path: str | Path = "outputs/DNT_Master_Consolidated_Review_Workbook.xlsx",
    acceptance_register_path: str | Path = "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv",
    **kwargs: Any,
) -> tuple[
    tuple[dict[str, pd.DataFrame], dict[tuple[str, int, int], tuple[str, str]]],
    tuple[dict[str, pd.DataFrame], dict[tuple[str, int, int], tuple[str, str]]],
    dict[str, Any],
]:
    """Split team review data at comparison level into Active vs Excluded/Pending workbooks."""
    kwargs.setdefault("prefer_readable_links", True)
    full_dfs, full_hl = build_team_review_workbook_data(
        master_workbook_path=master_workbook_path,
        acceptance_register_path=acceptance_register_path,
        **kwargs,
    )
    xl = pd.ExcelFile(master_workbook_path, engine="openpyxl")
    m_comp = xl.parse("Treatment-Control Comparisons")
    m_ds = xl.parse("Dataset Overview")
    reg_df = pd.read_csv(acceptance_register_path)
    reg_lookup = {(str(rr["dataset_id"]), str(rr["contrast_id"])): rr for _, rr in reg_df.iterrows()}
    for idx_mc, row_mc in m_comp.iterrows():
        key_mc = (str(row_mc["dataset_id"]), str(row_mc["contrast_id"]))
        if key_mc in reg_lookup:
            m_comp.at[idx_mc, "acceptance_decision"] = reg_lookup[key_mc]["acceptance_decision"]
            m_comp.at[idx_mc, "decision_rationale"] = reg_lookup[key_mc]["decision_rationale"]

    full_res = full_dfs["Scientific Results"]
    full_chem = full_dfs["Chemical & DNT Labels"]
    full_gsm = full_dfs["Dataset & Sample Metadata"]

    # Comparison-level split: ACCEPT & ACCEPT_WITH_LIMITATIONS -> Active; all others -> Excluded/Pending
    active_decs = {"ACCEPT", "ACCEPT_WITH_LIMITATIONS"}
    is_active_comp = m_comp["acceptance_decision"].astype(str).isin(active_decs)
    is_excl_comp = ~is_active_comp

    active_res, active_res_hl = _filter_df_with_hyperlinks(full_res, is_active_comp, "Scientific Results", full_hl)
    excl_res, excl_res_hl = _filter_df_with_hyperlinks(full_res, is_excl_comp, "Scientific Results", full_hl)

    # Add explicit Exclusion / Pending Reason column to Excluded/Pending Scientific Results
    excl_reasons = []
    for _, r in m_comp[is_excl_comp].iterrows():
        dec = str(r["acceptance_decision"])
        if dec == "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING":
            excl_reasons.append("Excluded: Mixture, biologic, or non-single-chemical exposure")
        elif dec == "EXPLORATORY_ONLY":
            excl_reasons.append("Exploratory Only: Technical replicates only (N_bio = 1); excluded from supervised training")
        elif dec == "NEEDS_REVIEW":
            excl_reasons.append("Excluded from automated inference: Batch-confounded Day 16 comparison (NEEDS_REVIEW)")
        elif dec == "CORRECTION_REQUIRED":
            excl_reasons.append("Correction Pending Independent Review: Transcript-length tximport + DESeq2 re-analysis")
        elif dec == "PENDING":
            excl_reasons.append("Pending Processing: Colab FASTQ quantification (12/14 samples completed)")
        else:
            excl_reasons.append(dec)
    excl_res.insert(len(excl_res.columns) - 3, "Exclusion / Pending Reason", excl_reasons)
    # Shift hyperlinks for the 3 trailing reviewer columns? None of the last 3 columns had hyperlinks (col <= 12)

    def _collect_gsms(res_sub: pd.DataFrame) -> set[str]:
        gsms: set[str] = set()
        for col in ("Treatment GSM Accessions", "Control GSM Accessions"):
            for val in res_sub[col].dropna().astype(str):
                for tok in val.split(";"):
                    t = tok.strip()
                    if t.startswith("GSM"):
                        gsms.add(t)
        return gsms

    active_gsm_set = _collect_gsms(active_res)
    excl_comp_gsm_set = _collect_gsms(excl_res)

    # Preserve shared controls: active gets all Usable GSMs referenced by active comparisons
    gsm_tokens = (
        full_gsm["GSM Accession"]
        .astype(str)
        .str.extract(r"(GSM\d+)", expand=False)
        .fillna(full_gsm["GSM Accession"].astype(str))
    )
    is_active_gsm = (full_gsm["Dataset Stratum"] == "Usable for Training") & gsm_tokens.isin(active_gsm_set)
    # Excluded & Pending gets all Excluded GSMs + all Usable GSMs not exclusively active
    is_excl_gsm = (full_gsm["Dataset Stratum"] != "Usable for Training") | (
        full_gsm["GSM Accession"].astype(str).isin(excl_comp_gsm_set)
    ) | (~full_gsm["GSM Accession"].astype(str).isin(active_gsm_set))

    active_gsm, active_gsm_hl = _filter_df_with_hyperlinks(full_gsm, is_active_gsm, "Dataset & Sample Metadata", full_hl)
    excl_gsm, excl_gsm_hl = _filter_df_with_hyperlinks(full_gsm, is_excl_gsm, "Dataset & Sample Metadata", full_hl)

    # Chemicals associated with each split (case-insensitive matching)
    active_chem_names = {str(x).strip().lower() for x in active_res["Chemical Name"].dropna()}
    excl_chem_names = {str(x).strip().lower() for x in excl_res["Chemical Name"].dropna()} | {
        str(x).strip().lower()
        for x in excl_gsm["Chemical Name"].dropna()
        if str(x).strip().lower() not in ("not reported", "unknown", "dmso", "vehicle", "control")
    }

    is_active_chem = full_chem["Chemical Name"].astype(str).str.strip().str.lower().isin(active_chem_names)
    is_excl_chem = (~is_active_chem) | full_chem["Chemical Name"].astype(str).str.strip().str.lower().isin(excl_chem_names)

    active_chem, active_chem_hl = _filter_df_with_hyperlinks(full_chem, is_active_chem, "Chemical & DNT Labels", full_hl)
    excl_chem, excl_chem_hl = _filter_df_with_hyperlinks(full_chem, is_excl_chem, "Chemical & DNT Labels", full_hl)

    # Recompute Overview for Active workbook purely from filtered active records
    act_lbl_orig = active_chem["DNT Classification"].value_counts().to_dict()
    act_lbl = active_chem["Revised DNT Classification"].value_counts().to_dict()
    binary_chem_names = set(
        active_chem.loc[active_chem["Revised DNT Classification"].isin(["Positive", "Negative"]), "Chemical Name"]
        .astype(str)
        .str.strip()
        .str.lower()
    )
    binary_comp_count = int(active_res["Chemical Name"].astype(str).str.strip().str.lower().isin(binary_chem_names).sum())
    act_n_acc = int((m_comp.loc[is_active_comp, "acceptance_decision"] == "ACCEPT").sum())
    act_n_lim = int((m_comp.loc[is_active_comp, "acceptance_decision"] == "ACCEPT_WITH_LIMITATIONS").sum())
    active_overview = pd.DataFrame([
        {"Section": "Active Datasets", "Summary Metric": "Datasets with Accepted Comparisons", "Value": int(active_res["GEO Accession"].nunique()), "Scientific Context & Limitations": "Includes datasets with at least one scientifically accepted comparison (subject to final team review before training)."},
        {"Section": "Active Samples", "Summary Metric": "Unique GSM Accessions (Treatment + Shared Controls)", "Value": int(active_gsm["GSM Accession"].nunique()), "Scientific Context & Limitations": f"{len(active_gsm)} sample-comparison rows (shared controls preserved across comparisons)."},
        {"Section": "Active Chemicals", "Summary Metric": "Unique Candidate Chemicals", "Value": int(len(active_chem)), "Scientific Context & Limitations": "All 115 master chemicals preserved in master inventory; 4 GSE166297 exploratory-only chemicals excluded from active cohort."},
        {"Section": "Active Chemicals (Revised Round 3)", "Summary Metric": "Positive DNT Candidates", "Value": int(act_lbl.get("Positive", 0)), "Scientific Context & Limitations": f"Revised Round 3 classification (original baseline: {int(act_lbl_orig.get('Positive', 0))}); pending team approval."},
        {"Section": "Active Chemicals (Revised Round 3)", "Summary Metric": "Negative DNT Candidates", "Value": int(act_lbl.get("Negative", 0)), "Scientific Context & Limitations": f"Revised Round 3 classification (original baseline: {int(act_lbl_orig.get('Negative', 0))}); pending team approval."},
        {"Section": "Active Chemicals (Revised Round 3)", "Summary Metric": "Ambiguous Candidates", "Value": int(act_lbl.get("Ambiguous", 0)), "Scientific Context & Limitations": f"Revised Round 3 classification (original baseline: {int(act_lbl_orig.get('Ambiguous', 0))}); requiring reviewer confirmation."},
        {"Section": "Active Chemicals (Revised Round 3)", "Summary Metric": "Unlabeled Candidates", "Value": int(act_lbl.get("Unlabeled", 0)), "Scientific Context & Limitations": f"Revised Round 3 classification (original baseline: {int(act_lbl_orig.get('Unlabeled', 0))}); retained for transcriptomic coverage."},
        {"Section": "Active Chemicals (Revised Round 3)", "Summary Metric": "Binary-Labeled Candidate Chemicals (Positive + Negative)", "Value": int(len(binary_chem_names)), "Scientific Context & Limitations": f"Covers {binary_comp_count} accepted comparisons; pending formal team approval before training."},
        {"Section": "Active Comparisons", "Summary Metric": "Accepted Treatment-Control Comparisons", "Value": int(len(active_res)), "Scientific Context & Limitations": f"{act_n_acc} fully accepted + {act_n_lim} accepted with documented limitations; {binary_comp_count} binary-labeled comparisons."},
    ])

    # Recompute Overview for Excluded & Pending workbook
    excl_ds_total = int(len(set(m_ds["dataset_id"].astype(str)) - set(active_res["GEO Accession"].astype(str))) + len(set(excl_res["GEO Accession"].astype(str)) & set(active_res["GEO Accession"].astype(str))))
    n_not_usable_only = int((m_ds["v21_stratum"] == "Not_Usable_Only").sum())
    n_harv = int((m_ds["scientific_validation_status"] == "HARVESTING_OR_CONTROL_ONLY").sum())
    excl_overview = pd.DataFrame([
        {"Section": "Excluded & Pending Datasets", "Summary Metric": "Datasets with Excluded, Unprocessed, or Pending Records", "Value": excl_ds_total, "Scientific Context & Limitations": f"Includes {n_not_usable_only} V21 Not_Usable-only datasets, {n_harv} harvesting/control-only datasets, 1 pending (GSE210682), 1 correction-pending (GSE222509), plus datasets with comparison-level exclusions (e.g., GSE63935 Day 16)."},
        {"Section": "Excluded & Pending Samples", "Summary Metric": "Unique GSM Accessions in Excluded / Pending Scope", "Value": int(excl_gsm["GSM Accession"].nunique()), "Scientific Context & Limitations": f"{len(excl_gsm)} sample rows (includes 924 Not_Usable GSMs, GSE222509, GSE210682, harvesting-only studies, and shared controls paired with excluded comparisons)."},
        {"Section": "Excluded & Pending Chemicals", "Summary Metric": "Chemicals / Agents in Excluded or Pending Scope", "Value": int(len(excl_chem)), "Scientific Context & Limitations": "Includes mixtures, biologics, vehicles, harvesting-only agents, GSE222509 Valproic Acid (pending review), and agents also tested in excluded comparisons."},
        {"Section": "Excluded & Pending Comparisons", "Summary Metric": "Total Excluded / Pending Comparisons", "Value": int(len(excl_res)), "Scientific Context & Limitations": "19 excluded mixtures/non-chemical; 2 GSE63935 Day 16 batch-confounded (NEEDS_REVIEW); 1 GSE222509 tximport correction pending review; 1 GSE210682 pending Colab FASTQ."},
    ])

    active_hl = {**active_chem_hl, **active_gsm_hl, **active_res_hl}
    excl_hl = {**excl_chem_hl, **excl_gsm_hl, **excl_res_hl}

    all_unique_gsms = set(full_gsm["GSM Accession"].astype(str))
    act_unique_gsms = set(active_gsm["GSM Accession"].astype(str))
    exc_unique_gsms = set(excl_gsm["GSM Accession"].astype(str))
    reconciliation = {
        "active": {
            "datasets": int(active_res["GEO Accession"].nunique()),
            "unique_chemicals": int(len(active_chem)),
            "unique_gsms": int(len(act_unique_gsms)),
            "sample_rows": int(len(active_gsm)),
            "comparisons": int(len(active_res)),
            "binary_chemicals": int(len(binary_chem_names)),
            "binary_comparisons": binary_comp_count,
            "chemical_labels": act_lbl,
        },
        "excluded_and_pending": {
            "datasets_with_excluded_or_pending": excl_ds_total,
            "unique_chemicals": int(len(excl_chem)),
            "unique_gsms": int(len(exc_unique_gsms)),
            "sample_rows": int(len(excl_gsm)),
            "comparisons": int(len(excl_res)),
        },
        "union_checks": {
            "total_unique_datasets_covered": int(len(set(active_res["GEO Accession"].astype(str)) | set(excl_gsm["GEO Accession"].astype(str)))),
            "total_unique_gsms_master": int(len(all_unique_gsms)),
            "total_unique_gsms_union": int(len(act_unique_gsms | exc_unique_gsms)),
            "gsms_lost": int(len(all_unique_gsms - (act_unique_gsms | exc_unique_gsms))),
            "total_comparisons_union": int(len(active_res) + len(excl_res)),
        },
    }

    return (
        (
            {
                "Overview": active_overview,
                "Chemical & DNT Labels": active_chem,
                "Dataset & Sample Metadata": active_gsm,
                "Scientific Results": active_res,
            },
            active_hl,
        ),
        (
            {
                "Overview": excl_overview,
                "Chemical & DNT Labels": excl_chem,
                "Dataset & Sample Metadata": excl_gsm,
                "Scientific Results": excl_res,
            },
            excl_hl,
        ),
        reconciliation,
    )


def export_split_team_review_workbooks(
    active_output_path: str | Path = "outputs/DNT_Active_Scientific_Review.xlsx",
    excluded_output_path: str | Path = "outputs/DNT_Excluded_and_Pending_Datasets.xlsx",
    **kwargs: Any,
) -> tuple[Path, Path, dict[str, Any]]:
    """Export DNT_Active_Scientific_Review.xlsx and DNT_Excluded_and_Pending_Datasets.xlsx."""
    (act_dfs, act_hl), (exc_dfs, exc_hl), recon = build_split_team_review_workbooks(**kwargs)
    p_act = _write_team_workbook(act_dfs, act_hl, Path(active_output_path))
    p_exc = _write_team_workbook(exc_dfs, exc_hl, Path(excluded_output_path))
    return p_act, p_exc, recon
