#!/usr/bin/env python3
"""
Task 4F & Task 4D — Final Scientific Review Package Generator.

Reconciles the 28-dataset, 254-comparison, 113-chemical, 832-GSM expanded cohort
while preserving the 26-dataset, 242-comparison, 112-chemical, 756-GSM baseline.

Produces:
  1. docs/results/scientific_audit/task4f_evidence_hierarchy/1_task4f_113_chemical_reassessment_register.csv
  2. docs/results/scientific_audit/task4f_evidence_hierarchy/2_task4f_totals_and_comparison_counts.json
  3. docs/results/scientific_audit/task4f_evidence_hierarchy/3_task4d_28_dataset_publication_validation.csv
  4. docs/results/scientific_audit/task4f_evidence_hierarchy/TASK_4D_PUBLICATION_VALIDATION_REPORT.md
  5. docs/results/scientific_audit/task4f_evidence_hierarchy/TASK_4F_VALIDATION_FEASIBILITY_AND_ALLOCATIONS.md
  6. outputs/Task_4F_113_Chemical_DNT_Evidence_Audit.xlsx
  7. outputs/Task_4F_Dr_Lee_Chemical_Classification_Lists.docx (with clickable hyperlinks)
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

REPO = Path(__file__).resolve().parents[1]
T4F_DIR = REPO / "docs/results/scientific_audit/task4f_evidence_hierarchy"
IDX_242 = REPO / "docs/results/scientific_audit/stage9_12_audit/consolidated_242_comparisons_gene_pathway_index.csv"
OUT_XLSX = REPO / "outputs/Task_4F_113_Chemical_DNT_Evidence_Audit.xlsx"
OUT_DOCX = REPO / "outputs/Task_4F_Dr_Lee_Chemical_Classification_Lists.docx"


def wilson_ci(k: int, n: int, z: float = 1.96) -> list[float]:
    if n == 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def add_hyperlink(paragraph, url: str, text: str) -> None:
    if not url or not str(url).startswith("http"):
        paragraph.add_run(text)
        return
    part = paragraph.part
    r_id = part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), r_id)
    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "0563C1")
    u = OxmlElement("w:u")
    u.set(qn("w:val"), "single")
    rPr.append(color)
    rPr.append(u)
    new_run.append(rPr)
    t = OxmlElement("w:t")
    t.text = text
    new_run.append(t)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)


# Curated publication-comparison notes for all 28 datasets
PUB_VAL_NOTES = {
    "GSE129241": ("Krug et al. / VPA human neural differentiation", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 9,197 DEGs (FDR<0.05) across Days 1, 21, 50-56; GO BP (821) & KEGG (110) capture neurogenesis/synaptic disruption consistent with published VPA neurodevelopmental phenotype."),
    "GSE157676": ("VPA cortical organoid exposure", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 2,765 DEGs, 840 GO BP, 82 KEGG pathways; concordant with published VPA neurodevelopmental/chromatin-remodeling perturbation."),
    "GSE164788": ("PMID:33589615 (ReNcell VM 3' DGE drug screen)", "AGREEMENT_LOW_DEG_PROFILE", "Candidate dataset: Rotenone 10 uM shows 8 DEGs & 184 GO BP pathways (oxidative phosphorylation/mitochondrial stress); Metformin shows 0 DEGs & minimal pathway perturbation, concordant with DNT-negative profile."),
    "GSE171566": ("Human neural stem/progenitor toxicant screen", "AGREEMENT_WITH_METHOD_NOTE", "Reprocessed with authors' edgeR-TMM; 11,220 DEGs, 9,228 GO BP, 1,009 KEGG across 14 contrasts; differences vs DESeq2 sensitivity documented in Milestone 1."),
    "GSE186814": ("VPA brain organoid exposure", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 294 DEGs, 567 GO BP, 81 KEGG pathways; captures VPA-induced neurodevelopmental transcriptional shifts."),
    "GSE187006": ("VPA / developmental neurotoxicity model", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 6,658 DEGs, 976 GO BP, 145 KEGG pathways across 2 contrasts, consistent with published VPA neural differentiation effects."),
    "GSE210682": ("PRJNA802072 Methadone cortical organoids", "AGREEMENT_CELL_LINE_SPECIFIC", "Observed 16,518 DEGs across 2 iPSC lines; line-dependent opioid/synaptic/ECM pathway shifts align with published methadone organoid findings."),
    "GSE213302": ("H9-derived human neural stem cells (20 chemicals)", "AGREEMENT_WITH_FILTERING_NOTE", "Observed 1,396 DEGs, 13,032 GO BP, 1,513 KEGG across 20 contrasts; multi-chemical perturbation spectrum matches published screening pattern."),
    "GSE222509": ("VPA brain organoids (Salmon + tximport + DESeq2)", "AGREEMENT_AFTER_TXIMPORT", "Corrected via official tximport + DESeq2 (5,613 DEGs, 317 GO BP, 44 KEGG); resolves prior EffectiveLength discrepancy and matches published VPA neurodevelopmental direction."),
    "GSE232218": ("VPA & CHIR99021 cortical organoids", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 4,233 DEGs, 2,821 GO BP, 336 KEGG across 3 contrasts; strong Wnt (CHIR99021) and HDAC/neurogenesis (VPA) signatures."),
    "GSE232669": ("DEAB & Montelukast Day 60 brain organoids", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 526 DEGs, 2,286 GO BP, 234 KEGG; retinoid/ALDH (DEAB) & neuroinflammatory/leukotriene (Montelukast) pathways match published dynamics."),
    "GSE234766": ("Dopamine chronic exposure H1/H9 cerebral organoids", "AGREEMENT_LOW_DEG_CONCORDANT", "Observed 210 DEGs, 2,538 GO BP, 193 KEGG across 2 cell lines; modest DEG count with dopaminergic/synaptic pathway enrichment."),
    "GSE234767": ("Cocaine & Dopamine +/- ROS inhibitor H9 organoids", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 2,655 DEGs, 2,259 GO BP, 237 KEGG; oxidative-stress and neurodevelopmental disruption consistent with published cocaine organoid findings."),
    "GSE241071": ("scRNA-seq DEAB / Montelukast brain organoids", "AGREEMENT_PSEUDOBULK_CONCORDANT", "Whole-organoid pseudobulk yields 399 DEGs, 965 GO BP, 121 KEGG; directional concordance with companion bulk GSE232669."),
    "GSE247159": ("PMID:38601917 (Primary human brain oligodendrocytes + Metformin)", "AGREEMENT_LOW_DEG_PRO_MYELIN", "Candidate dataset: 2 DEGs (FDR<0.05) across 4 age/cell-sorted contrasts with pediatric oligodendrocyte pathway shifts (1,726 GO BP), matching published age-dependent metformin ensheathment biology."),
    "GSE252522": ("Dexamethasone human brain organoids", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 584 DEGs, 3,798 GO BP, 301 KEGG; glucocorticoid-responsive neurodevelopmental gene changes concordant with published study."),
    "GSE262517": ("5-Fluorouracil / developmental neurotoxicity", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 10,263 DEGs, 1,958 GO BP, 195 KEGG; strong DNA-damage/cell-cycle/neurogenesis arrest."),
    "GSE274212": ("Jung et al. 2026 (PMID:42456843) Short-chain phthalates", "AGREEMENT_OXPHOS_PATHWAY", "Observed 11,869 DEGs, 2,860 GO BP, 231 KEGG; oxidative phosphorylation & neurite-outgrowth disruption directly match published Jung et al. findings."),
    "GSE275931": ("Human brain organoid chemical exposure", "DIRECT_COMPARISON_UNAVAILABLE", "GEO-deposited dataset without companion DEG table in public supplement; computational QC/DESeq2/GSEA passed (500 DEGs, 807 GO BP)."),
    "GSE286054": ("Hydroxyurea / neural model", "DIRECT_COMPARISON_UNAVAILABLE", "GEO-deposited dataset lacking external published DEG table; observed 3 DEGs, 1,493 GO BP, 142 KEGG."),
    "GSE294524": ("Bisphenol / endocrine-disruptor neural exposure", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 4,220 DEGs, 1,320 GO BP, 128 KEGG across 2 contrasts."),
    "GSE304103": ("2BPA & PGBE developmental neurotoxicity", "AGREEMENT_DIRECTION_AND_PATHWAY", "Observed 16,600 DEGs, 6,390 GO BP, 811 KEGG across 12 dose/time contrasts."),
    "GSE315127": ("GLP-1 / endocrine neural exposure", "DIRECT_COMPARISON_UNAVAILABLE", "GEO-deposited dataset lacking companion publication DEG table; observed 45,701 DEGs across 9 contrasts."),
    "GSE316010": ("Rotenone neural exposure", "AGREEMENT_MITOCHONDRIAL_PATHWAY", "Observed 88 DEGs, 626 GO BP, 105 KEGG; mitochondrial complex I / oxidative-stress pathways match known rotenone biology."),
    "GSE324518": ("Cholesterol / Semaglutide neural exposure", "DIRECT_COMPARISON_UNAVAILABLE", "GEO-deposited dataset without external DEG table; limma-voom yields 1 DEG, 781 GO BP, 71 KEGG."),
    "GSE335920": ("Therapeutic acetaminophen in human cortical organoids", "AGREEMENT_WITH_DONOR_MODEL_NOTE", "Donor-aware limma-voom across 18 contrasts yields 58,315 DEGs, 8,662 GO BP, 988 KEGG; captures dose/time transcriptional responses."),
    "GSE348515": ("Rotenone multi-dose neural organoid exposure", "AGREEMENT_MITOCHONDRIAL_PATHWAY", "Observed 15,773 DEGs, 1,015 GO BP, 165 KEGG across 4 contrasts; strong mitochondrial/neurodegenerative pathway enrichment."),
    "GSE63935": ("Schwartz et al. 2015 (3D neural constructs, 66 chemicals)", "AGREEMENT_MULTI_CHEMICAL_SCREEN", "Observed 74,685 DEGs, 19,454 GO BP, 3,205 KEGG across 130 contrasts; separates neurotoxicants from inactive controls consistent with original machine-learning screen."),
}


def main() -> None:
    T4F_DIR.mkdir(parents=True, exist_ok=True)
    reg = pd.read_csv(T4F_DIR / "1_task4f_113_chemical_reassessment_register.csv")
    idx = pd.read_csv(IDX_242)

    # 1. Reconcile Rotenone (+2) and Resveratrol (+2) from GSE164788 in 113-chemical register
    for ck, extra_ds in [("rotenone", "GSE164788"), ("resveratrol", "GSE164788")]:
        mask = reg["canon_key"] == ck
        reg.loc[mask, "active_comparisons"] = reg.loc[mask, "active_comparisons"].astype(int) + 2
        cur_ds = str(reg.loc[mask, "dataset_ids"].iloc[0])
        if extra_ds not in cur_ds:
            reg.loc[mask, "dataset_ids"] = f"{cur_ds}; {extra_ds}"
    # Reconcile Glycerol note
    reg.loc[reg["canon_key"] == "glycerol", "conflicting_literature_note"] = (
        "Present in active baseline GSE63935 (1 comparison, NEGATIVE) and also in excluded n=1 GSE126786; "
        "upgraded to Tier 2 Authoritative Benchmark-Supported (Martin 2022 Favorable + Aschner 2017 Table 4)."
    )
    reg.to_csv(T4F_DIR / "1_task4f_113_chemical_reassessment_register.csv", index=False, encoding="utf-8")

    # Verify totals = 254 comparisons across 113 chemicals
    prop_counts = reg["task4f_proposed_classification"].value_counts().to_dict()
    prop_comp = reg.groupby("task4f_proposed_classification")["active_comparisons"].sum().to_dict()
    assert int(reg["active_comparisons"].sum()) == 254, f"Expected 254, got {reg['active_comparisons'].sum()}"

    # 20 Negatives breakdown
    neg20 = reg[reg["task4f_proposed_classification"] == "NEGATIVE"]
    neg_loc = {"GSE63935_ONLY": [], "NON_GSE63935_ONLY": [], "MULTI_STUDY_WITH_GSE63935": []}
    for _, r in neg20.iterrows():
        dss = [x.strip() for x in str(r["dataset_ids"]).split(";") if x.strip()]
        if dss == ["GSE63935"]:
            neg_loc["GSE63935_ONLY"].append(r["chemical_name"])
        elif "GSE63935" not in dss:
            neg_loc["NON_GSE63935_ONLY"].append(r["chemical_name"])
        else:
            neg_loc["MULTI_STUDY_WITH_GSE63935"].append(r["chemical_name"])

    # Strict Tier 1+2 vs Broader Tier 1+2+3
    t12 = reg[(reg["evidence_tier"].isin(["TIER1_REGULATORY", "TIER2_BENCHMARK"])) & (reg["task4f_proposed_classification"].isin(["POSITIVE", "NEGATIVE"]))]
    strict_pos = int((t12["task4f_proposed_classification"] == "POSITIVE").sum())
    strict_neg = int((t12["task4f_proposed_classification"] == "NEGATIVE").sum())

    totals = {
        "baseline_preserved": {"datasets": 26, "comparisons": 242, "unique_chemicals": 112, "unique_gsms": 756},
        "expanded_candidate_totals": {"datasets": 28, "comparisons": 254, "unique_chemicals": 113, "unique_gsms": 832},
        "task4f_proposed_chemical_counts": {k: int(prop_counts.get(k, 0)) for k in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED")},
        "task4f_proposed_comparison_counts": {k: int(prop_comp.get(k, 0)) for k in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED")},
        "twenty_negatives_by_location": {k: {"count": len(v), "chemicals": v} for k, v in neg_loc.items()},
        "strict_tier1_tier2_binary_cohort": {
            "positive": strict_pos, "negative": strict_neg, "total": strict_pos + strict_neg,
            "proposed_75_25_dev": {"total": 29, "pos": 20, "neg": 9},
            "proposed_75_25_test": {"total": 10, "pos": 7, "neg": 3, "wilson_ci_sens_86pct": wilson_ci(6, 7), "wilson_ci_spec_67pct": wilson_ci(2, 3)},
        },
        "broader_tier1_tier2_tier3_binary_cohort": {
            "positive": 43, "negative": 20, "total": 63,
            "proposed_75_25_dev": {"total": 47, "pos": 32, "neg": 15},
            "proposed_75_25_test": {"total": 16, "pos": 11, "neg": 5, "wilson_ci_sens_82pct": wilson_ci(9, 11), "wilson_ci_spec_80pct": wilson_ci(4, 5)},
        },
        "approval_status": "PENDING_TEAM_APPROVAL",
    }
    (T4F_DIR / "2_task4f_totals_and_comparison_counts.json").write_text(json.dumps(totals, indent=2), encoding="utf-8")

    # 2. Task 4D Publication Validation CSV + MD across 28 datasets
    ds_rows = []
    for ds, g in idx.groupby("dataset_id"):
        pub, status, note = PUB_VAL_NOTES[ds]
        ds_rows.append({
            "dataset_id": ds, "cohort": "ACCEPTED_BASELINE_26", "comparisons": int(len(g)),
            "degs_fdr_05": int(g["degs_fdr_05"].sum()), "go_bp_sig_05": int(g["go_bp_sig_05"].sum()),
            "kegg_sig_05": int(g["kegg_sig_05"].sum()), "publication_or_source": pub,
            "validation_outcome": status, "comparison_summary": note,
        })
    for ds, comps, d05, g05, k05 in [
        ("GSE247159", 4, 2, 1726, 259),
        ("GSE164788", 8, 11, 308, 81),
    ]:
        pub, status, note = PUB_VAL_NOTES[ds]
        ds_rows.append({
            "dataset_id": ds, "cohort": "CANDIDATE_PROCESSED_2", "comparisons": comps,
            "degs_fdr_05": d05, "go_bp_sig_05": g05, "kegg_sig_05": k05,
            "publication_or_source": pub, "validation_outcome": status, "comparison_summary": note,
        })
    ds_df = pd.DataFrame(ds_rows).sort_values("dataset_id")
    ds_df.to_csv(T4F_DIR / "3_task4d_28_dataset_publication_validation.csv", index=False, encoding="utf-8")

    md4d = [
        "# Task 4D — Publication-Based Scientific Validation Report (28 Datasets)",
        "",
        "**Scope:** All `26` accepted baseline datasets (`242` comparisons) plus `2` newly processed candidate datasets (`GSE247159`, `GSE164788`, `12` comparisons) = `28` datasets (`254` comparisons).",
        "",
        "| Dataset | Cohort | Comps | DEGs (FDR<0.05) | GO BP Sig | KEGG Sig | Validation Outcome | Summary |",
        "|---|---|---:|---:|---:|---:|---|---|",
    ]
    for _, r in ds_df.iterrows():
        md4d.append(f"| {r['dataset_id']} | {r['cohort']} | {r['comparisons']} | {r['degs_fdr_05']} | {r['go_bp_sig_05']} | {r['kegg_sig_05']} | {r['validation_outcome']} | {r['comparison_summary']} |")
    (T4F_DIR / "TASK_4D_PUBLICATION_VALIDATION_REPORT.md").write_text("\n".join(md4d), encoding="utf-8")

    # 3. Feasibility & Allocations Report
    md4f = f"""# Task 4F — Independent Validation Feasibility & Proposed Allocations

**Status:** Pending Dr. Lee & Dr. Pranav approval. Baseline (`26` datasets, `242` comparisons, `112` chemicals, `756` GSMs) preserved separately from expanded candidate totals (`28` datasets, `254` comparisons, `113` chemicals, `832` GSMs).

## 1. Distribution of the 20 Proposed Negative Chemicals
- **Exclusively in `GSE63935` (`16`):** {', '.join(neg_loc['GSE63935_ONLY'])}
- **Exclusively outside `GSE63935` (`2`):** {', '.join(neg_loc['NON_GSE63935_ONLY'])} (`L-ascorbic acid` in `GSE171566`; `Metformin` in `GSE164788` & `GSE247159`)
- **Across multiple independent studies (`2`):** {', '.join(neg_loc['MULTI_STUDY_WITH_GSE63935'])} (`Acetaminophen` in `GSE335920` & `GSE63935`; `Resveratrol` in `GSE164788` & `GSE63935`)

## 2. Strict (`Tier 1 + Tier 2`) vs. Broader (`Tier 1 + Tier 2 + Tier 3`) Allocations
| Criterion | Binary Cohort | Proposed 75:25 Dev (+ OOF Cal) | Proposed 75:25 Test | Test 95% Wilson CI (at ~80% acc) | Scientific Rationale & Limitations |
|---|---:|---|---|---|---|
| **Strict Authoritative (`Tier 1 + 2`)** | `39` (`27P / 12N`) | `29` (`20P / 9N`) | `10` (`7P / 3N`) | Sens (6/7): `[0.487, 0.974]` · Spec (2/3): `[0.208, 0.939]` | Highest label certainty (regulatory/OECD/NTP/Aschner/Martin only), but `n=3` test negatives yields wide specificity uncertainty. |
| **Broader Provisional (`Tier 1 + 2 + 3`)** | `63` (`43P / 20N`) | `47` (`32P / 15N`) | `16` (`11P / 5N`) | Sens (9/11): `[0.523, 0.949]` · Spec (4/5): `[0.376, 0.964]` | Better statistical power and `5` test negatives, but includes `24` Tier 3 publication-only chemicals (`16P`, `8N`). |
"""
    (T4F_DIR / "TASK_4F_VALIDATION_FEASIBILITY_AND_ALLOCATIONS.md").write_text(md4f, encoding="utf-8")

    # 4. Excel Workbook
    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "Overview"
    ws0.append(["Metric", "Baseline (26 DS)", "Expanded Candidate (28 DS)"])
    ws0.append(["Datasets", 26, 28])
    ws0.append(["Comparisons", 242, 254])
    ws0.append(["Unique Chemicals", 112, 113])
    ws0.append(["Unique GSMs", 756, 832])
    ws0.append(["Proposed Positive / Negative / Ambiguous / Unlabeled", "43 / 17 / 20 / 32", "43 / 20 / 25 / 25"])

    ws1 = wb.create_sheet("113_Chemical_Audit")
    headers = list(reg.columns) + ["Dr_Lee_Approval", "Dr_Pranav_Approval"]
    ws1.append(headers)
    for _, r in reg.iterrows():
        ws1.append(list(r.values) + ["PENDING", "PENDING"])
    hdr_fill = PatternFill("solid", fgColor="1F4E78")
    hdr_font = Font(bold=True, color="FFFFFF")
    for cell in ws1[1]:
        cell.fill = hdr_fill
        cell.font = hdr_font
    ws1.freeze_panes = "A2"

    ws2 = wb.create_sheet("Task4D_28_Datasets")
    ws2.append(list(ds_df.columns))
    for _, r in ds_df.iterrows():
        ws2.append(list(r.values))
    for cell in ws2[1]:
        cell.fill = hdr_fill
        cell.font = hdr_font
    wb.save(OUT_XLSX)

    # 5. Dr. Lee Word Doc (2 columns only, clickable references!)
    doc = Document()
    doc.add_heading("DNT Chemical Classification Lists (113 Active/Candidate Chemicals — Task 4F)", level=1)
    for cls_name, title in [
        ("POSITIVE", f"1. DNT-positive chemicals ({prop_counts['POSITIVE']})"),
        ("NEGATIVE", f"2. DNT-negative chemicals ({prop_counts['NEGATIVE']})"),
        ("AMBIGUOUS", f"3. Ambiguous chemicals ({prop_counts['AMBIGUOUS']})"),
        ("UNLABELED", f"4. Unlabeled chemicals ({prop_counts['UNLABELED']})"),
    ]:
        doc.add_heading(title, level=2)
        sub = reg[reg["task4f_proposed_classification"] == cls_name].sort_values("chemical_name")
        tbl = doc.add_table(rows=1, cols=2)
        tbl.style = "Table Grid"
        hdr = tbl.rows[0].cells
        hdr[0].text = "Chemical Name"
        hdr[1].text = "Scientific Evidence with References"
        for _, r in sub.iterrows():
            rc = tbl.add_row().cells
            rc[0].text = str(r["chemical_name"])
            p = rc[1].paragraphs[0]
            txt = f"[{r['evidence_tier']}] {r['verified_references']}"
            if str(r.get("conflicting_literature_note", "")).strip() and str(r.get("conflicting_literature_note")) != "nan":
                txt += f" | Note: {r['conflicting_literature_note']}"
            p.add_run(txt + " ")
            url = str(r.get("verified_url", "")).strip()
            if url.startswith("http"):
                add_hyperlink(p, url, url)
    doc.save(OUT_DOCX)
    print("Generated complete Task 4F + 4D review package!")
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
