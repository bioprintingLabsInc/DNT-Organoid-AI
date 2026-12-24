import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "docs/results/scientific_audit/task3_chemical_classification"


def test_task3_deliverables_exist_and_reconcile():
    csv_path = OUT_DIR / "1_corrected_112_chemical_classification_register.csv"
    json_path = OUT_DIR / "3_updated_chemical_and_comparison_totals.json"
    md_path = OUT_DIR / "2_reference_verification_report.md"
    xlsx_path = REPO / "outputs/Task_3_112_Chemical_DNT_Evidence_Audit.xlsx"
    docx_path = REPO / "outputs/Task_3_Dr_Lee_Chemical_Classification_Lists.docx"

    for p in [csv_path, json_path, md_path, xlsx_path, docx_path]:
        assert p.exists() and p.stat().st_size > 0, f"Missing or empty: {p}"

    df = pd.read_csv(csv_path)
    totals = json.loads(json_path.read_text(encoding="utf-8"))

    assert len(df) == 112
    assert int(df["active_comparisons"].sum()) == 242
    assert totals["active_datasets"] == 26
    assert totals["active_comparisons"] == 242
    assert totals["active_unique_chemicals"] == 112
    assert sum(totals["task3_chemical_counts"].values()) == 112
    assert sum(totals["task3_comparison_counts"].values()) == 242
    assert totals["pending_team_approval"] is True

    # Verify author-only / unverified-analogy chemicals were reclassified to UNLABELED
    unlabeled_keys = set(df[df["task3_classification"] == "UNLABELED"]["canon_key"])
    for k in ["amprolium", "4-hydroxy-tamoxifen", "arabinose", "carbenicillin", "ficoll 400", "maltose", "peg 3350", "pvp (polyvinylpyrrolidone)"]:
        assert k in unlabeled_keys, f"Expected {k} to be UNLABELED"

    # Verify Methadone is included as POSITIVE
    meth = df[df["canon_key"] == "methadone"]
    assert len(meth) == 1
    assert meth.iloc[0]["task3_classification"] == "POSITIVE"
    assert int(meth.iloc[0]["active_comparisons"]) == 2

    # Verify evidence categories & actual supporting conclusions
    assert df["evidence_category"].notna().all()
    assert (df["supporting_conclusion"].astype(str).str.len() > 10).all()
    assert sum(totals["evidence_category_totals"].values()) == 112

    # Verify Dr. Lee Word document has 4 tables with 2 columns each
    from docx import Document
    doc = Document(docx_path)
    assert len(doc.tables) == 4
    for tbl in doc.tables:
        assert len(tbl.columns) == 2
        assert [c.text for c in tbl.rows[0].cells] == ["Chemical Name", "Scientific Evidence with References"]

    # Verify Task 3B provisional identity resolutions & 32-chemical reassessment
    names = set(df["chemical_name"])
    assert "Dodecyl gallate (DG) [Provisional]" in names
    assert "2,4-Di-tert-butylphenol (DTBP) [Provisional]" in names
    assert sum(totals["task3b_32_unlabeled_reassessment"].values()) == 32
    assert totals["task3b_32_unlabeled_reassessment"]["PROPOSED_AMBIGUOUS"] == 6
    assert totals["task3b_32_unlabeled_reassessment"]["RETAIN_UNLABELED"] == 26
    assert totals["task3b_proposed_post_approval_counts"] == {
        "POSITIVE": 43, "NEGATIVE": 17, "AMBIGUOUS": 26, "UNLABELED": 26
    }
    assert sum(totals["task3b_proposed_post_approval_comparison_counts"].values()) == 242
