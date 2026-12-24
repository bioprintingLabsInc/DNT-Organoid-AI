#!/usr/bin/env python3
"""
Generate the 3 concise, non-expert-friendly Word documents for Dr. Lee:
  1. outputs/1_Dr_Lee_DNT_Chemical_Classification.docx
  2. outputs/2_Dr_Lee_Pipeline_Validation_Report.docx
  3. outputs/3_Dr_Lee_Model_Development_and_Validation_Plan.docx

Formatting: Arial 12 pt body text, Arial 14 pt bold headings, clickable hyperlinks.
"""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd
from docx import Document
from docx.shared import Pt
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

REPO = Path(__file__).resolve().parents[1]
T4F_DIR = REPO / "docs/results/scientific_audit/task4f_evidence_hierarchy"
OUT_DIR = REPO / "outputs"


def _set_arial_styles(doc: Document) -> None:
    normal = doc.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(12)
    for h in ("Heading 1", "Heading 2", "Heading 3"):
        st = doc.styles[h]
        st.font.name = "Arial"
        st.font.size = Pt(14)
        st.font.bold = True


def _add_hyperlink(paragraph, url: str, text: str) -> None:
    if not url or not str(url).startswith("http"):
        r = paragraph.add_run(text)
        r.font.name = "Arial"
        r.font.size = Pt(12)
        return
    part = paragraph.part
    r_id = part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), r_id)
    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    rFonts = OxmlElement("w:rFonts")
    rFonts.set(qn("w:ascii"), "Arial")
    rFonts.set(qn("w:hAnsi"), "Arial")
    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), "24")  # 12 pt = 24 half-pts
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "0563C1")
    u = OxmlElement("w:u")
    u.set(qn("w:val"), "single")
    rPr.append(rFonts)
    rPr.append(sz)
    rPr.append(color)
    rPr.append(u)
    new_run.append(rPr)
    t = OxmlElement("w:t")
    t.text = text
    new_run.append(t)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)


def _add_p(doc: Document, text: str) -> None:
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.name = "Arial"
    r.font.size = Pt(12)


def _style_table(tbl) -> None:
    tbl.style = "Table Grid"
    for row in tbl.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.name = "Arial"
                    r.font.size = Pt(12)


def build_doc1_chemicals() -> None:
    reg = pd.read_csv(T4F_DIR / "1_task4f_113_chemical_reassessment_register.csv")
    totals = json.loads((T4F_DIR / "2_task4f_totals_and_comparison_counts.json").read_text(encoding="utf-8"))
    cc = totals["task4f_proposed_chemical_counts"]

    doc = Document()
    _set_arial_styles(doc)
    doc.add_heading("1. DNT Chemical Classification (113 Chemicals)", level=1)
    _add_p(doc, (
        f"This document summarizes the proposed developmental neurotoxicity (DNT) classifications for all 113 chemicals "
        f"(112 baseline chemicals plus Metformin from candidate datasets GSE164788 and GSE247159): "
        f"{cc['POSITIVE']} Positive, {cc['NEGATIVE']} Negative, {cc['AMBIGUOUS']} Ambiguous, and {cc['UNLABELED']} Unlabeled. "
        f"Regulatory classifications and OECD/NTP/Aschner/Martin benchmarks are prioritized over individual publications, "
        f"and conflicting studies are noted separately. All proposed changes remain pending team approval."
    ))

    for cls_name, title in [
        ("POSITIVE", f"DNT-Positive Chemicals ({cc['POSITIVE']})"),
        ("NEGATIVE", f"DNT-Negative Chemicals ({cc['NEGATIVE']})"),
        ("AMBIGUOUS", f"Ambiguous Chemicals ({cc['AMBIGUOUS']})"),
        ("UNLABELED", f"Unlabeled Chemicals ({cc['UNLABELED']})"),
    ]:
        doc.add_heading(title, level=2)
        sub = reg[reg["task4f_proposed_classification"] == cls_name].sort_values("chemical_name")
        tbl = doc.add_table(rows=1, cols=2)
        hdr = tbl.rows[0].cells
        hdr[0].text = "Chemical Name"
        hdr[1].text = "Supporting Evidence, Conflicting Notes, and References"
        for _, r in sub.iterrows():
            rc = tbl.add_row().cells
            rc[0].text = str(r["chemical_name"])
            p = rc[1].paragraphs[0]
            txt = f"[{r['evidence_tier']}] {r['verified_references']}"
            conf = str(r.get("conflicting_literature_note", "") or "")
            if conf and conf != "nan":
                txt += f" | Conflicting/Note: {conf}"
            run = p.add_run(txt + " ")
            run.font.name = "Arial"
            run.font.size = Pt(12)
            url = str(r.get("verified_url", "") or "").strip()
            if url.startswith("http"):
                _add_hyperlink(p, url, url)
        _style_table(tbl)

    doc.save(OUT_DIR / "1_Dr_Lee_DNT_Chemical_Classification.docx")


def build_doc2_validation() -> None:
    ds_df = pd.read_csv(T4F_DIR / "3_task4d_28_dataset_publication_validation.csv")
    cp_df = pd.read_csv(T4F_DIR / "4_task4d_254_comparison_evidence_register.csv")
    oc_cp = cp_df["validation_outcome"].value_counts().to_dict()
    oc_ds = ds_df["dataset_rollup_outcome"].value_counts().to_dict()

    doc = Document()
    _set_arial_styles(doc)
    doc.add_heading("2. Pipeline Validation Report (28 Datasets, 254 Comparisons)", level=1)
    _add_p(doc, (
        "This report summarizes numerical reproducibility and publication-based validation across our 26 validated "
        "baseline datasets (242 comparisons) and 2 newly processed candidate datasets (GSE247159 and GSE164788, 12 comparisons; "
        "kept separate pending approval)."
    ))

    doc.add_heading("Key Validation Outcomes", level=2)
    _add_p(doc, (
        f"Across 254 comparisons: Qualitative Biological Agreement = {oc_cp.get('QUALITATIVE_BIOLOGICAL_AGREEMENT', 0)}, "
        f"Quantitative Reproduction = {oc_cp.get('QUANTITATIVE_REPRODUCTION', 0)}, "
        f"Conflicting Findings = {oc_cp.get('CONFLICTING_FINDINGS', 0)}, and "
        f"Unavailable Evidence = {oc_cp.get('UNAVAILABLE_EVIDENCE', 0)}. "
        f"Across 28 datasets: Qualitative Biological Agreement = {oc_ds.get('QUALITATIVE_BIOLOGICAL_AGREEMENT', 0)}, "
        f"Unavailable Evidence = {oc_ds.get('UNAVAILABLE_EVIDENCE', 0)}."
    ))
    _add_p(doc, (
        "Important Methodological Notes & Limitations: "
        "(1) Agreement is assigned only when supported by an identifiable published finding, never from DEG counts alone. "
        "(2) GSE129241 was analyzed using limma-trend (not DESeq2), reproducing MARCKSL1 downregulation on Day 1 (Chanda et al. 2019, PMID:31155484). "
        "(3) For GSE252522 (Dony et al. 2025, PMID:39951527), nonsignificant whole-organoid bulk LFCs for inhibitory-neuron markers are not treated as disagreement with cell-type-specific single-cell findings."
    ))

    doc.add_heading("Dataset-Level Summary (28 Datasets)", level=2)
    tbl = doc.add_table(rows=1, cols=4)
    hdr = tbl.rows[0].cells
    hdr[0].text = "Dataset"
    hdr[1].text = "Method & Comps"
    hdr[2].text = "Validation Outcome"
    hdr[3].text = "Publication Reference"
    for _, r in ds_df.iterrows():
        rc = tbl.add_row().cells
        rc[0].text = str(r["dataset_id"])
        rc[1].text = f"{r['analysis_method']} ({r['comparisons']})"
        rc[2].text = str(r["dataset_rollup_outcome"])
        p = rc[3].paragraphs[0]
        _add_hyperlink(p, str(r["publication_url"]), str(r["publication_citation"]))
    _style_table(tbl)

    doc.save(OUT_DIR / "2_Dr_Lee_Pipeline_Validation_Report.docx")


def build_doc3_modeling_plan() -> None:
    totals = json.loads((T4F_DIR / "2_task4f_totals_and_comparison_counts.json").read_text(encoding="utf-8"))
    st = totals["strict_tier1_tier2_binary_cohort"]
    br = totals["broader_tier1_tier2_tier3_binary_cohort"]
    neg_loc = totals["twenty_negatives_by_location"]

    doc = Document()
    _set_arial_styles(doc)
    doc.add_heading("3. Model Development and Validation Plan", level=1)
    _add_p(doc, (
        "No chemical labels, data partitions, genetic signatures, or AI models have been finalized or trained. "
        "This plan outlines the proposed Stage 10-12 strategy awaiting research-team approval."
    ))

    doc.add_heading("Proposed Chemical Allocations (75:25 Development + OOF Calibration : Untouched Test)", level=2)
    _add_p(doc, (
        f"1. Strict Authoritative Evidence (Tier 1 + Tier 2 only: {st['total']} chemicals = {st['positive']} Positive, {st['negative']} Negative): "
        f"Proposed {st['proposed_75_25_dev']['total']} Development ({st['proposed_75_25_dev']['pos']}P / {st['proposed_75_25_dev']['neg']}N) "
        f"with out-of-fold CV probability calibration, and {st['proposed_75_25_test']['total']} Untouched Test "
        f"({st['proposed_75_25_test']['pos']}P / {st['proposed_75_25_test']['neg']}N)."
    ))
    _add_p(doc, (
        f"2. Broader Provisional Evidence (Tier 1 + Tier 2 + Tier 3: {br['total']} chemicals = {br['positive']} Positive, {br['negative']} Negative): "
        f"Proposed {br['proposed_75_25_dev']['total']} Development ({br['proposed_75_25_dev']['pos']}P / {br['proposed_75_25_dev']['neg']}N) "
        f"with out-of-fold CV calibration, and {br['proposed_75_25_test']['total']} Untouched Test "
        f"({br['proposed_75_25_test']['pos']}P / {br['proposed_75_25_test']['neg']}N)."
    ))

    doc.add_heading("Leakage Prevention & Independent-Study Limitations", level=2)
    _add_p(doc, (
        "All repeated chemicals, stereoisomers (Retinoic acid and Isotretinoin), and dependent study pairs "
        "(GSE232669/GSE241071 and GSE234766/GSE234767) are grouped strictly before splitting. "
        "Feature selection, scaling, and parameter tuning run strictly inside CV training folds, and full-cohort "
        "Task 2 recurrent-gene lists are prohibited from feature selection."
    ))
    _add_p(doc, (
        f"Independent-Study Limitation: {neg_loc['GSE63935_ONLY']['count']} of 20 proposed negative chemicals appear exclusively in GSE63935; "
        f"{neg_loc['NON_GSE63935_ONLY']['count']} appear exclusively outside GSE63935 (L-ascorbic acid, Metformin); "
        f"and {neg_loc['MULTI_STUDY_WITH_GSE63935']['count']} span multiple studies (Acetaminophen, Resveratrol). "
        "Prospective organoid RNA-seq experiments, chemical descriptors (Stage 8E), and AOP integration remain in Milestone 2."
    ))
    p = doc.add_paragraph()
    r = p.add_run("Reference Framework: ")
    r.font.name = "Arial"
    r.font.size = Pt(12)
    _add_hyperlink(p, "https://doi.org/10.1016/j.ntt.2022.107117", "Martin et al. (2022) Negative DNT Reference Review")

    doc.save(OUT_DIR / "3_Dr_Lee_Model_Development_and_Validation_Plan.docx")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    build_doc1_chemicals()
    build_doc2_validation()
    build_doc3_modeling_plan()
    print("Generated 3 Arial-formatted Word documents for Dr. Lee in", OUT_DIR)


if __name__ == "__main__":
    main()
