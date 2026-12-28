"""Leakage-prevention, circularity guards, and Milestone 1 isolation for AOP integration."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pandas as pd

from src.aop.config import AOPConfig, assert_aop_training_enabled
from src.chemical_characterization.governance import (
    FORBIDDEN_LEAKAGE_COLUMNS,
    assert_no_label_leakage,
)

# Additional AOP-specific shortcut columns that MUST NEVER enter predictive feature matrices.
FORBIDDEN_AOP_SHORTCUT_COLUMNS: frozenset[str] = frozenset(
    {
        "compound_name",
        "chemical_name",
        "known_aop_stressor_match",
        "oecd_stressor_label",
        "chemical_hazard_class",
        "regulatory_hazard_classification",
        "known_chemical_to_aop_link",
    }
)

# PMIDs of studies already present in our 28-dataset RNA-seq cohort to flag circularity.
COHORT_STUDY_PMIDS: frozenset[str] = frozenset(
    {
        "26392547",  # GSE63935 (Schwartz et al. 2015)
        "31155484",  # GSE129241 (Chanda et al. 2019)
        "33311479",  # GSE157676 (Lee et al. 2020)
        "33589615",  # GSE164788 (Rodriguez et al. 2021)
        "35175820",  # GSE171566 (Caporale et al. 2022)
        "35351869",  # GSE186814 / GSE187006 (Meng et al. 2022)
        "36621967",  # GSE222509 (Leung et al. 2023)
        "37147277",  # GSE210682 (Dwivedi et al. 2023)
        "37398046",  # GSE234766 / GSE234767 (Rudibaugh et al. 2023)
        "37443734",  # GSE232218 (Takla et al. 2023)
        "38601917",  # GSE247159 (Mohammadnia et al. 2024)
        "39569018",  # GSE275931 (LaNoce et al. 2024)
        "39951527",  # GSE252522 (Dony et al. 2025)
        "41106325",  # GSE304103 (Lopez-Rodriguez et al. 2025)
        "41586936",  # GSE294524 (Wang et al. 2026)
        "42167917",  # GSE316010 (Mendez-Vazquez et al. 2026)
        "42230569",  # GSE232669 / GSE241071 (Hao et al. 2026)
        "42805933",  # GSE324518 (Yu et al. 2026)
        "42808816",  # GSE315127 (Zhang et al. 2026)
    }
)


def assert_no_aop_leakage(columns: Iterable[str], context: str = "AOP feature matrix") -> None:
    """Reject both DNT outcome label columns and chemical-identity/AOP shortcut columns."""
    assert_no_label_leakage(columns, context=context)
    col_set = {str(c).strip().lower() for c in columns}
    shortcuts = sorted(col_set & FORBIDDEN_AOP_SHORTCUT_COLUMNS)
    if shortcuts:
        raise ValueError(f"AOP shortcut/identity leakage detected in {context}: {shortcuts}")


def flag_cohort_study_overlap(reference_pmid: str | None) -> bool:
    """Return True if a cited AOP evidence PMID belongs to our 28-dataset RNA-seq cohort."""
    if not reference_pmid:
        return False
    cleaned = str(reference_pmid).strip().replace("PMID:", "").strip()
    return cleaned in COHORT_STUDY_PMIDS


def load_governed_aop_features(
    feature_csv_path: str | Path,
    config: AOPConfig | None = None,
) -> pd.DataFrame:
    """Load AOP features for Milestone 2 modeling; strictly blocked when disabled by default."""
    assert_aop_training_enabled(config)
    df = pd.read_csv(feature_csv_path)
    assert_no_aop_leakage(df.columns, context=str(feature_csv_path))
    return df


def fit_aop_feature_scaler_train_only(
    feature_df: pd.DataFrame,
    train_canon_keys: Iterable[str],
    test_canon_keys: Iterable[str],
    feature_columns: Iterable[str],
) -> tuple[pd.DataFrame, dict[str, dict[str, float]]]:
    """Fit z-score feature scaling strictly on TRAIN compounds, never touching TEST."""
    train_set = {str(k).strip().lower() for k in train_canon_keys}
    test_set = {str(k).strip().lower() for k in test_canon_keys}
    overlap = train_set & test_set
    if overlap:
        raise ValueError(f"Train/test compound overlap detected before AOP scaling: {sorted(overlap)}")

    assert_no_aop_leakage(feature_columns, context="AOP scaler feature_columns")
    train_mask = feature_df["canon_key"].astype(str).str.lower().isin(train_set)
    train_sub = feature_df.loc[train_mask]
    if train_sub.empty:
        raise ValueError("Cannot fit AOP scaler on empty training partition.")

    scaled = feature_df.copy()
    stats: dict[str, dict[str, float]] = {}
    for col in feature_columns:
        mean_val = float(train_sub[col].mean())
        std_val = float(train_sub[col].std(ddof=0))
        safe_std = std_val if std_val > 1e-12 else 1.0
        stats[col] = {"mean": mean_val, "std": safe_std}
        scaled[col] = (scaled[col].astype(float) - mean_val) / safe_std
    return scaled, stats
