"""Tests for simplified 4-sheet DNT_Team_Scientific_Review.xlsx workbook."""

import hashlib
from pathlib import Path
import openpyxl

from src.reporting.team_review_export import (
    build_team_review_workbook_data,
    export_team_scientific_review_workbook,
)


def test_team_review_workbook_structure_reconciliation_and_no_technical_ids(tmp_path: Path) -> None:
    """Verify 4 sheets, exact counts vs master workbook, descriptive hyperlinks, Arial font, and no technical IDs."""
    master_p = Path("outputs/DNT_Master_Consolidated_Review_Workbook.xlsx")
    master_sha_before = hashlib.sha256(master_p.read_bytes()).hexdigest()

    dfs, hyperlinks = build_team_review_workbook_data(master_workbook_path=master_p)
    assert list(dfs.keys()) == [
        "Overview",
        "Chemical & DNT Labels",
        "Dataset & Sample Metadata",
        "Scientific Results",
    ]
    assert len(dfs["Chemical & DNT Labels"]) == 131
    assert len(dfs["Dataset & Sample Metadata"]) == 3089
    assert len(dfs["Scientific Results"]) == 272  # 271 evaluated + 1 pending GSE210682

    # Ensure zero internal technical IDs (RUN_, rel_, contrast_) leak into any sheet
    for s_name, df in dfs.items():
        text_dump = df.to_string()
        assert "RUN_2026" not in text_dump, f"Found RUN_ ID in {s_name}"
        assert "rel_cond_" not in text_dump, f"Found relationship ID in {s_name}"
        assert "contrast_GSE" not in text_dump, f"Found contrast ID in {s_name}"

    out_p = export_team_scientific_review_workbook(output_path=tmp_path / "DNT_Team_Scientific_Review.xlsx")
    assert out_p.exists()
    wb = openpyxl.load_workbook(out_p)
    assert wb.sheetnames == [
        "Overview",
        "Chemical & DNT Labels",
        "Dataset & Sample Metadata",
        "Scientific Results",
    ]
    for s_name in wb.sheetnames:
        ws = wb[s_name]
        assert ws.freeze_panes == "A2"
        assert ws.auto_filter.ref is not None
        assert ws.cell(row=1, column=1).font.name == "Arial"

    # Verify descriptive hyperlinks on Scientific Results (no raw long URLs as cell display text)
    ws_res = wb["Scientific Results"]
    hl_cells = [c for row in ws_res.iter_rows(min_row=2) for c in row if c.hyperlink is not None]
    assert len(hl_cells) > 1500
    assert all(not str(c.value).startswith("http") for c in hl_cells)

    # Verify master workbook was NOT modified
    assert hashlib.sha256(master_p.read_bytes()).hexdigest() == master_sha_before


def test_split_active_vs_excluded_workbooks_reconciliation(tmp_path: Path) -> None:
    """Verify comparison-level split, shared controls preservation, zero GSM loss, and unchanged prior workbooks."""
    from src.reporting.team_review_export import export_split_team_review_workbooks

    master_p = Path("outputs/DNT_Master_Consolidated_Review_Workbook.xlsx")
    team_p = Path("outputs/DNT_Team_Scientific_Review.xlsx")
    master_sha = hashlib.sha256(master_p.read_bytes()).hexdigest()
    team_sha = hashlib.sha256(team_p.read_bytes()).hexdigest()

    p_act, p_exc, recon = export_split_team_review_workbooks(
        active_output_path=tmp_path / "DNT_Active_Scientific_Review.xlsx",
        excluded_output_path=tmp_path / "DNT_Excluded_and_Pending_Datasets.xlsx",
    )
    assert p_act.exists() and p_exc.exists()
    assert recon["active"]["comparisons"] == 240
    assert recon["active"]["unique_chemicals"] == 111
    assert recon["active"]["datasets"] == 25
    assert recon["excluded_and_pending"]["comparisons"] == 32
    assert recon["union_checks"]["total_comparisons_union"] == 272
    assert recon["union_checks"]["gsms_lost"] == 0
    assert recon["union_checks"]["total_unique_gsms_union"] == 2544

    wb_act = openpyxl.load_workbook(p_act)
    wb_exc = openpyxl.load_workbook(p_exc)
    assert wb_act.sheetnames == ["Overview", "Chemical & DNT Labels", "Dataset & Sample Metadata", "Scientific Results"]
    assert wb_exc.sheetnames == ["Overview", "Chemical & DNT Labels", "Dataset & Sample Metadata", "Scientific Results"]

    # Verify GSE63935 is split at comparison level (130 active, 2 excluded NEEDS_REVIEW)
    wb_act_ro = openpyxl.load_workbook(p_act)
    ws_act_res = wb_act_ro["Scientific Results"]
    exc_res_df = openpyxl.load_workbook(p_exc, read_only=True)["Scientific Results"]
    act_gse63935 = sum(1 for r in ws_act_res.iter_rows(min_row=2, values_only=True) if r[0] == "GSE63935")
    exc_gse63935 = sum(1 for r in exc_res_df.iter_rows(min_row=2, values_only=True) if r[0] == "GSE63935")
    assert act_gse63935 == 130
    assert exc_gse63935 == 2

    # Verify GSE213302 Stage 8C & 8D hyperlinks point to verified readable Scientific_Review CSVs
    import json

    sr_files = json.loads(
        Path("docs/results/scientific_audit/evidence/scientific_review_cloud_inventory.json").read_text(encoding="utf-8")
    )["files"]
    sr_gse213_go = {v["url"] for k, v in sr_files.items() if k.startswith("GSE213302/stage8c_go/")}
    sr_gse213_kegg = {v["url"] for k, v in sr_files.items() if k.startswith("GSE213302/stage8c_kegg/")}
    sr_gse213_ev = {v["url"] for k, v in sr_files.items() if k.startswith("GSE213302/stage8d/")}
    gse213_rows = [row for row in ws_act_res.iter_rows(min_row=2) if row[0].value == "GSE213302"]
    assert len(gse213_rows) == 20
    assert gse213_rows[0][10].hyperlink.target in sr_gse213_go
    assert gse213_rows[0][11].hyperlink.target in sr_gse213_kegg
    assert gse213_rows[0][12].hyperlink.target in sr_gse213_ev

    # Verify the 34 active fractional-count comparisons (10 GSE166297 moved to Exploratory Only) remain flagged Pending Statistical Approval
    frac_pending = sum(
        1 for row in ws_act_res.iter_rows(min_row=2, values_only=True)
        if row[14] == "Pending Statistical Approval (Fractional Method)"
    )
    assert frac_pending == 34

    # Verify prior workbooks were NOT modified
    assert hashlib.sha256(master_p.read_bytes()).hexdigest() == master_sha
    assert hashlib.sha256(team_p.read_bytes()).hexdigest() == team_sha
