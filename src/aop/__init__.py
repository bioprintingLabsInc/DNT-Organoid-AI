"""Milestone 2 Adverse Outcome Pathway (AOP) integration package (DISABLED BY DEFAULT)."""

from src.aop.config import (
    AOPConfig,
    ENABLE_AOP_FEATURES_FOR_TRAINING,
    ENABLE_AOP_INTEGRATION,
    ENABLE_AOP_UI,
    MILESTONE_MODEL_CONFIGURATIONS,
    assert_aop_training_enabled,
    get_milestone_model_configurations,
)
from src.aop.database import load_curated_aop_database
from src.aop.governance import (
    assert_no_aop_leakage,
    fit_aop_feature_scaler_train_only,
    flag_cohort_study_overlap,
    load_governed_aop_features,
)
from src.aop.mapping import map_contrast_tables_to_aop_events
from src.aop.pipeline import run_aop_integration
from src.aop.scoring import compute_key_event_scores, summarize_chemical_aop_evidence
from src.aop.ui import build_aop_ui_payload, render_aop_explorer_tab

__all__ = [
    "AOPConfig",
    "ENABLE_AOP_FEATURES_FOR_TRAINING",
    "ENABLE_AOP_INTEGRATION",
    "ENABLE_AOP_UI",
    "MILESTONE_MODEL_CONFIGURATIONS",
    "assert_aop_training_enabled",
    "assert_no_aop_leakage",
    "build_aop_ui_payload",
    "compute_key_event_scores",
    "fit_aop_feature_scaler_train_only",
    "flag_cohort_study_overlap",
    "get_milestone_model_configurations",
    "load_curated_aop_database",
    "load_governed_aop_features",
    "map_contrast_tables_to_aop_events",
    "render_aop_explorer_tab",
    "run_aop_integration",
    "summarize_chemical_aop_evidence",
]
