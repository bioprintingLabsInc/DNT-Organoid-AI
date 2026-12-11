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

    if dec == "PENDING" or ds == "GSE210682":
        return "FASTQ quantification pending on Google Colab (12 of 14 samples completed)."
    if dec == "NEEDS_REVIEW":
        return "Batch-confounded Day 16 comparison with limited replication; excluded from automated inference pending review."
    if dec == "CORRECTION_REQUIRED":
        lims.append("Transcript-length-aware tximport + DESeq2 correction completed and held pending independent team review.")
    if dec == "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING":
        lims.append("Mixture, biologic, or non-single-chemical exposure; excluded from single-chemical pooling.")
    if ds == "GSE232218":
        lims.append("Legacy gene co-response network excluded pending scientific reassessment.")
    else:
        lims.append("Gene co-response network not applicable (single-contrast or ineligible study design).")

    try:
        if pd.notna(trt_n) and pd.notna(ctrl_n) and (int(trt_n) == 2 or int(ctrl_n) == 2):
            lims.append(f"Low biological replication ({int(trt_n)} treated vs {int(ctrl_n)} control).")
    except Exception:
        pass
    return " ".join(lims)


def build_team_review_workbook_data(
    master_workbook_path: str | Path = "outputs/DNT_Master_Consolidated_Review_Workbook.xlsx",
    acceptance_register_path: str | Path = "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv",
    cloud_inventory_path: str | Path = "docs/results/scientific_audit/evidence/gdrive_cloud_inventory.json",
    runs_dir: str | Path = "outputs/runs",
    metadata_dir: str | Path = "data/metadata",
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
        chem_rows.append({
            "Chemical Name": cname,
            "Candidate Status": "Candidate Chemical (119)" if is_cand else "Excluded (Mixture / Biologic / Vehicle)",
            "DNT Classification": lbl.title() if lbl in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED") else lbl,
            "Label Confidence": conf,
            "Scientific Evidence & Labeling Rationale": rationale,
            "Literature Reference": disp_ref,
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

        p_row = proc_map.get((ds, cid))
        de_url = _clean_text(p_row.get("stage7b_differential_expression_link"), "Not Available") if p_row is not None else "Pending"
        reg_url = _clean_text(p_row.get("stage8a_registry_link"), "Not Available") if p_row is not None else "Pending"
        go_url = _clean_text(p_row.get("stage8c_go_kegg_link"), "Not Available") if p_row is not None else "Pending"
        ev_url = _clean_text(p_row.get("stage8d_evidence_link"), "Not Available") if p_row is not None else "Pending"
        kegg_entry = cloud_files.get(f"active/{ds}/stage8c_pathway/gsea_kegg_results.csv.gz")
        kegg_url = kegg_entry["url"] if kegg_entry else ("Pending" if dec == "PENDING" else "Not Available")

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
            "Dr. Lee Approval": "Pending Review",
            "Dr. Pranav Approval": "Pending Review",
            "Reviewer Comments": "",
        })
    results_df = pd.DataFrame(res_rows)

    return {
        "Overview": overview_df,
        "Chemical & DNT Labels": chem_df,
        "Dataset & Sample Metadata": gsm_out_df,
        "Scientific Results": results_df,
    }, hyperlinks


def export_team_scientific_review_workbook(
    output_path: str | Path = "outputs/DNT_Team_Scientific_Review.xlsx",
    **kwargs: Any,
) -> Path:
    """Export the simplified 4-sheet DNT_Team_Scientific_Review.xlsx workbook."""
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    sheet_dfs, hyperlinks = build_team_review_workbook_data(**kwargs)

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
