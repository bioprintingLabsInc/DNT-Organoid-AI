"""Regression tests verifying exclusion enforcement in Stage 8B pooled analyses and training loaders."""
from __future__ import annotations

from types import SimpleNamespace
import pandas as pd

from src.chemical_characterization.governance import load_governed_training_contrasts
from src.features.coresponse.cross_condition import validate_cross_condition_eligibility


def _rec(contrast_id: str, compound_id: str) -> SimpleNamespace:
    return SimpleNamespace(
        contrast_id=contrast_id,
        compound_id=compound_id,
        compound_name=compound_id,
    )


def test_stage8b_excludes_register_excluded_and_exploratory_contrasts(tmp_path) -> None:
    reg_csv = tmp_path / "register.csv"
    pd.DataFrame(
        [
            {"contrast_id": "C_MIX", "acceptance_decision": "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING"},
            {"contrast_id": "C_EXP", "acceptance_decision": "EXPLORATORY_ONLY"},
            {"contrast_id": "C_NR", "acceptance_decision": "NEEDS_REVIEW"},
            *[{"contrast_id": f"C_OK_{i}", "acceptance_decision": "ACCEPT"} for i in range(8)],
        ]
    ).to_csv(reg_csv, index=False)

    records = (
        _rec("C_MIX", "CHEM_MIX"),
        _rec("C_EXP", "CHEM_EXP"),
        _rec("C_NR", "CHEM_NR"),
        *[_rec(f"C_OK_{i}", f"CHEM_OK_{i}") for i in range(8)],
    )
    registry = SimpleNamespace(
        registry_id="reg_test",
        dataset_ids=("TEST_DS",),
        records=records,
    )

    is_elig, n_cond, n_chem, _ = validate_cross_condition_eligibility(
        registry=registry,
        min_conditions=8,
        min_chemicals=8,
        acceptance_register_path=reg_csv,
    )
    assert is_elig is True
    assert n_cond == 8
    assert n_chem == 8

    # If only excluded/exploratory + 7 valid remain -> must be blocked
    registry_short = SimpleNamespace(
        registry_id="reg_short",
        dataset_ids=("TEST_DS",),
        records=records[:10],  # 3 excluded + 7 valid
    )
    is_elig2, n_cond2, n_chem2, _ = validate_cross_condition_eligibility(
        registry=registry_short,
        min_conditions=8,
        min_chemicals=8,
        acceptance_register_path=reg_csv,
    )
    assert is_elig2 is False
    assert n_cond2 == 7
    assert n_chem2 == 7


def test_governed_training_loader_excludes_non_eligible_decisions(tmp_path) -> None:
    reg_csv = tmp_path / "register.csv"
    pd.DataFrame(
        [
            {"dataset_id": "D1", "contrast_id": "C1", "acceptance_decision": "ACCEPT"},
            {"dataset_id": "D1", "contrast_id": "C2", "acceptance_decision": "ACCEPT_WITH_LIMITATIONS"},
            {"dataset_id": "D1", "contrast_id": "C3", "acceptance_decision": "EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING"},
            {"dataset_id": "D2", "contrast_id": "C4", "acceptance_decision": "EXPLORATORY_ONLY"},
            {"dataset_id": "D3", "contrast_id": "C5", "acceptance_decision": "NEEDS_REVIEW"},
        ]
    ).to_csv(reg_csv, index=False)

    df = load_governed_training_contrasts(reg_csv)
    assert set(df["contrast_id"].tolist()) == {"C1", "C2"}
