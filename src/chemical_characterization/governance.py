"""Scientific governance guards for Stage 8E chemical characterization."""

from __future__ import annotations

import re
from typing import Iterable

from src.chemical_characterization.models import ChemicalCategory

# Outcome/label fields that MUST NEVER appear in predictive feature matrices.
FORBIDDEN_LEAKAGE_COLUMNS: frozenset[str] = frozenset(
    {
        "dnt_label",
        "dnt_outcome_label",
        "dnt_classification",
        "label_confidence",
        "dnt_label_confidence",
        "oecd_377_reference_class",
        "dnt_evidence_sources",
        "dnt_evidence_source",
        "dnt_evidence_url",
        "toxicity_classification",
        "single_chemical_training_eligible",
    }
)

APPLICABLE_ORGANIC_CATEGORIES: frozenset[ChemicalCategory] = frozenset(
    {
        ChemicalCategory.ORGANIC_SMALL_MOLECULE,
        ChemicalCategory.SALT_OR_IONIC_ORGANIC,
    }
)

MASS_CONCENTRATION_TO_G_PER_L: dict[str, float] = {
    "g/l": 1.0,
    "mg/ml": 1.0,
    "mg/l": 1e-3,
    "ug/ml": 1e-3,
    "µg/ml": 1e-3,
    "ug/l": 1e-6,
    "µg/l": 1e-6,
    "ng/ml": 1e-6,
}

MOLAR_TO_UM: dict[str, float] = {
    "m": 1e6,
    "mol/l": 1e6,
    "mm": 1e3,
    "mmol/l": 1e3,
    "um": 1.0,
    "µm": 1.0,
    "umol/l": 1.0,
    "µmol/l": 1.0,
    "nm": 1e-3,
    "nmol/l": 1e-3,
    "pm": 1e-6,
}


def canonicalize_compound_key(name: str) -> str:
    """Create a stable canonical compound identifier from a compound name."""
    cleaned = re.sub(r"[^a-z0-9]+", "_", name.strip().lower()).strip("_")
    return cleaned or "unknown_compound"


def validate_cas_check_digit(cas: str) -> bool:
    """Validate CAS Registry Number format and check digit."""
    m = re.fullmatch(r"(\d{2,7})-(\d{2})-(\d)", cas.strip())
    if not m:
        return False
    digits = m.group(1) + m.group(2)
    check = int(m.group(3))
    total = sum(int(d) * (idx + 1) for idx, d in enumerate(reversed(digits)))
    return (total % 10) == check


def can_compute_organic_descriptors(category: ChemicalCategory | str) -> tuple[bool, str]:
    """Determine whether conventional RDKit small-molecule descriptors/fingerprints apply."""
    cat = ChemicalCategory(category) if not isinstance(category, ChemicalCategory) else category
    if cat in APPLICABLE_ORGANIC_CATEGORIES:
        return True, f"Applicable: {cat.value} has defined organic small-molecule structure."
    reasons = {
        ChemicalCategory.METAL_OR_INORGANIC: "Not applicable: metal/inorganic species; conventional organic QSAR descriptors invalid.",
        ChemicalCategory.ORGANOMETALLIC: "Not applicable: organometallic/coordination species; standard organic parameterization unreliable.",
        ChemicalCategory.POLYMER_OR_MACROMOLECULE: "Not applicable: polymer/macromolecule without fixed small-molecule structure.",
        ChemicalCategory.PEPTIDE_OR_BIOLOGIC: "Not applicable: peptide/biologic macromolecule; use sequence/biologic features instead.",
        ChemicalCategory.MIXTURE: "Not applicable: multi-component mixture without single-structure representation.",
        ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS: "Not applicable: unresolved or ambiguous chemical identity.",
    }
    return False, reasons.get(cat, f"Not applicable: {cat.value}.")


def assert_no_label_leakage(columns: Iterable[str], context: str = "feature matrix") -> None:
    """Raise ValueError if any DNT outcome/label column appears in predictive feature outputs."""
    col_set = {str(c).strip().lower() for c in columns}
    leaked = sorted(col_set & FORBIDDEN_LEAKAGE_COLUMNS)
    if leaked:
        raise ValueError(f"DNT label leakage detected in {context}: {leaked}")


def load_governed_chemical_features(
    feature_csv_path: str | "Path",
) -> "pd.DataFrame":
    """Load Stage 8E feature matrix for production modeling with mandatory quarantine & leakage guards.

    Quarantine filtering is mandatory and cannot be bypassed: only rows with
    ``model_input_allowed == True`` and ``scientific_feature_eligibility == 'ELIGIBLE'``
    are returned, and forbidden DNT label columns always raise ``ValueError``.
    """
    import pandas as pd

    df = pd.read_csv(feature_csv_path)
    assert_no_label_leakage(df.columns, context=str(feature_csv_path))
    if "model_input_allowed" not in df.columns or "scientific_feature_eligibility" not in df.columns:
        raise ValueError(
            f"Governance columns missing in {feature_csv_path}; cannot verify quarantine status."
        )
    return df[
        (df["model_input_allowed"] == True)  # noqa: E712
        & (df["scientific_feature_eligibility"] == "ELIGIBLE")
    ].reset_index(drop=True)


def load_diagnostic_chemical_features_unfiltered(
    feature_csv_path: str | "Path",
) -> "pd.DataFrame":
    """Load Stage 8E feature matrix for offline scientific auditing/diagnostics only.

    Includes quarantined/non-applicable rows for coverage inspection; still enforces
    ``assert_no_label_leakage`` and MUST NOT be used for production model training inputs.
    """
    import pandas as pd

    df = pd.read_csv(feature_csv_path)
    assert_no_label_leakage(df.columns, context=f"diagnostic:{feature_csv_path}")
    return df


def convert_concentration_to_um(
    value: float | None,
    unit: str | None,
    mw_tested_form: float | None,
    tested_form_verified: bool,
) -> tuple[float | None, str]:
    """Convert concentration to micromolar (uM) ONLY when units and tested-form MW are verified."""
    if value is None or not unit:
        return None, "missing_value_or_unit"
    u = unit.strip().lower()
    if u in MOLAR_TO_UM:
        return float(value) * MOLAR_TO_UM[u], "direct_molar_conversion"
    if u in MASS_CONCENTRATION_TO_G_PER_L:
        if not tested_form_verified or mw_tested_form is None or mw_tested_form <= 0:
            return None, "blocked_unverified_tested_form_or_mw"
        g_per_l = float(value) * MASS_CONCENTRATION_TO_G_PER_L[u]
        um = (g_per_l / float(mw_tested_form)) * 1e6
        return um, "converted_via_verified_tested_form_mw"
    return None, f"unsupported_unit:{unit}"


ACTIVE_TRAINING_ACCEPTANCE_DECISIONS: frozenset[str] = frozenset({"ACCEPT", "ACCEPT_WITH_LIMITATIONS"})


def load_governed_training_contrasts(
    acceptance_register_path: str | "Path" | None = None,
) -> "pd.DataFrame":
    """Load only scientifically eligible single-chemical contrasts for downstream training.

    Strictly excludes EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING (mixtures/biologics),
    EXPLORATORY_ONLY (technical replicates N_bio=1), NEEDS_REVIEW, CORRECTION_REQUIRED,
    and PENDING comparisons.
    """
    from pathlib import Path
    import pandas as pd

    reg_path = (
        Path(acceptance_register_path)
        if acceptance_register_path is not None
        else Path(__file__).resolve().parents[2]
        / "docs"
        / "results"
        / "scientific_audit"
        / "FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
    )
    df = pd.read_csv(reg_path)
    return df[df["acceptance_decision"].astype(str).isin(ACTIVE_TRAINING_ACCEPTANCE_DECISIONS)].reset_index(drop=True)

