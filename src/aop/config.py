"""Configuration controls for Milestone 2 AOP integration (DISABLED BY DEFAULT)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

# Global Milestone 1 governance switches: MUST remain False until explicit team approval.
ENABLE_AOP_INTEGRATION: bool = False
ENABLE_AOP_FEATURES_FOR_TRAINING: bool = False
ENABLE_AOP_UI: bool = False


@dataclass(frozen=True, slots=True)
class AOPConfig:
    """Immutable configuration controlling AOP module execution, training, and UI."""

    enable_aop_integration: bool = ENABLE_AOP_INTEGRATION
    enable_aop_features_for_training: bool = ENABLE_AOP_FEATURES_FOR_TRAINING
    enable_aop_ui: bool = ENABLE_AOP_UI
    database_version: str = "AOP-Wiki-API-2026-12-28"
    require_human_relevance_for_training: bool = True
    exclude_cohort_overlapping_evidence: bool = True

    def is_training_allowed(self) -> bool:
        """Return True only when both AOP integration and training feature flags are enabled."""
        return bool(self.enable_aop_integration and self.enable_aop_features_for_training)

    def is_ui_allowed(self) -> bool:
        """Return True only when both AOP integration and AOP UI flags are enabled."""
        return bool(self.enable_aop_integration and self.enable_aop_ui)


@dataclass(frozen=True, slots=True)
class ModelFeatureConfiguration:
    """Defines Milestone 1 vs. Milestone 2 comparative model feature configurations."""

    config_id: str
    milestone: str
    includes_transcriptomic_signature: bool
    includes_aop_features: bool
    includes_chemical_descriptors: bool
    enabled_by_default: bool
    description: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "config_id": self.config_id,
            "milestone": self.milestone,
            "includes_transcriptomic_signature": self.includes_transcriptomic_signature,
            "includes_aop_features": self.includes_aop_features,
            "includes_chemical_descriptors": self.includes_chemical_descriptors,
            "enabled_by_default": self.enabled_by_default,
            "description": self.description,
        }


MILESTONE_MODEL_CONFIGURATIONS: tuple[ModelFeatureConfiguration, ...] = (
    ModelFeatureConfiguration(
        config_id="Model A",
        milestone="Milestone 1 (Active Baseline)",
        includes_transcriptomic_signature=True,
        includes_aop_features=False,
        includes_chemical_descriptors=False,
        enabled_by_default=True,
        description="Transcriptomic genetic signature only (validated Milestone 1 baseline).",
    ),
    ModelFeatureConfiguration(
        config_id="Model B",
        milestone="Milestone 2 (Disabled Pending Approval)",
        includes_transcriptomic_signature=True,
        includes_aop_features=True,
        includes_chemical_descriptors=False,
        enabled_by_default=False,
        description="Transcriptomic genetic signature + AOP key-event features.",
    ),
    ModelFeatureConfiguration(
        config_id="Model C",
        milestone="Milestone 2 (Disabled Pending Approval)",
        includes_transcriptomic_signature=True,
        includes_aop_features=False,
        includes_chemical_descriptors=True,
        enabled_by_default=False,
        description="Transcriptomic genetic signature + Stage 8E chemical descriptors.",
    ),
    ModelFeatureConfiguration(
        config_id="Model D",
        milestone="Milestone 2 (Disabled Pending Approval)",
        includes_transcriptomic_signature=True,
        includes_aop_features=True,
        includes_chemical_descriptors=True,
        enabled_by_default=False,
        description="Transcriptomic genetic signature + AOP features + Stage 8E chemical descriptors.",
    ),
)


def get_milestone_model_configurations() -> list[dict[str, Any]]:
    """Return serializable definitions for Model A–D configurations."""
    return [cfg.to_dict() for cfg in MILESTONE_MODEL_CONFIGURATIONS]


def assert_aop_training_enabled(config: AOPConfig | None = None) -> None:
    """Raise RuntimeError if AOP features are requested for training while disabled."""
    cfg = config or AOPConfig()
    if not cfg.is_training_allowed():
        raise RuntimeError(
            "AOP features are disabled for Milestone 1 training "
            "(ENABLE_AOP_INTEGRATION=False, ENABLE_AOP_FEATURES_FOR_TRAINING=False). "
            "Explicit research-team approval is required to activate Milestone 2 AOP features."
        )
