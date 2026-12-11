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
