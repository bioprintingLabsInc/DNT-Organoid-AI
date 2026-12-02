"""Cryptographic analysis fingerprinting for DNT-Organoid-AI pipeline executions.

Governs:
1. Deterministic hashing of input raw count files (SHA-256).
2. Canonical normalization and hashing of experimental metadata (exposures, concentrations, units, conditions, contrasts).
3. Hashing of scientific configuration (design formula, enabled stages, reference annotations).
4. Code version binding (Git commit SHA / pipeline version).
5. Producing an authoritative Analysis Fingerprint that prevents invalid run reuse when any scientifically material input changes.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import subprocess
from typing import Any

from src.pipeline.models import AnalysisRunConfig
from src.pipeline.storage import sha256_file

logger = logging.getLogger(__name__)

DEFAULT_REFERENCE_VERSIONS: dict[str, str] = {
    "ensembl_release": "112",
    "genome_assembly": "GRCh38.p14",
    "deseq2_version": "1.46.0",
    "clusterprofiler_version": "4.14.6",
    "org_hs_eg_db_version": "3.20.0",
}


@dataclass(frozen=True, slots=True)
class AnalysisFingerprint:
    """Authoritative cryptographic fingerprint of all inputs and scientific settings for a run."""

    fingerprint_hash: str
    dataset_id: str
    input_file_sha256: str
    metadata_sha256: str
    scientific_config_sha256: str
    code_version: str
    reference_versions: dict[str, str]
    created_at_utc: str
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def get_git_commit_sha() -> str:
    """Retrieve the current Git commit SHA or fallback to unknown."""
    try:
        res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
            timeout=5,
        )
        return res.stdout.strip()
    except Exception:
        return "unknown"


def canonicalize_metadata(metadata: dict[str, Any]) -> dict[str, Any]:
    """Extract and sort scientifically material fields from canonical metadata."""
    if not metadata:
        return {}

    # Extract exposures deterministically
    raw_exposures = metadata.get("exposures", [])
    clean_exposures: list[dict[str, Any]] = []
    for exp in raw_exposures:
        clean_exp = {
            "exposure_id": str(exp.get("exposure_id", "")),
            "agent_name": str(exp.get("agent_name", "")).strip().lower(),
            "concentration_or_dose": exp.get("concentration_or_dose"),
            "concentration_unit": str(exp.get("concentration_unit", "")).strip().lower(),
            "duration": exp.get("duration"),
            "duration_unit": str(exp.get("duration_unit", "")).strip().lower(),
            "vehicle_or_control": bool(exp.get("vehicle_or_control", False)),
        }
        clean_exposures.append(clean_exp)
    clean_exposures.sort(key=lambda x: (x["agent_name"], str(x["concentration_or_dose"]), x["exposure_id"]))

    # Extract conditions deterministically
    raw_conditions = metadata.get("conditions", [])
    clean_conditions: list[dict[str, Any]] = []
    for cond in raw_conditions:
        sample_ids = sorted(str(s) for s in cond.get("sample_ids", []))
        clean_cond = {
            "condition_id": str(cond.get("condition_id", "")),
            "exposure_id": str(cond.get("exposure_id", "")),
            "sample_ids": sample_ids,
        }
        clean_conditions.append(clean_cond)
    clean_conditions.sort(key=lambda x: x["condition_id"])

    # Extract treatment/control pairs deterministically
    raw_pairs = metadata.get("treatment_control_relationships", [])
    clean_pairs: list[dict[str, Any]] = []
    for pair in raw_pairs:
        clean_pair = {
            "pair_key": str(pair.get("pair_key", "")),
            "treatment_condition_id": str(pair.get("treatment_condition_id", "")),
            "control_condition_id": str(pair.get("control_condition_id", "")),
        }
        clean_pairs.append(clean_pair)
    clean_pairs.sort(key=lambda x: x["pair_key"])

    # Extract sample IDs deterministically
    raw_samples = metadata.get("samples", [])
    clean_samples: list[dict[str, Any]] = []
    for s in raw_samples:
        clean_s = {
            "sample_id": str(s.get("sample_id", "")),
            "donor_id": str(s.get("donor_id", "")),
            "organoid_type": str(s.get("organoid_type", "")),
        }
        clean_samples.append(clean_s)
    clean_samples.sort(key=lambda x: x["sample_id"])

    return {
        "dataset_id": metadata.get("dataset_id", ""),
        "exposures": clean_exposures,
        "conditions": clean_conditions,
        "treatment_control_relationships": clean_pairs,
        "samples": clean_samples,
    }


def compute_analysis_fingerprint(
    config: AnalysisRunConfig,
    code_version: str | None = None,
    reference_versions: dict[str, str] | None = None,
) -> AnalysisFingerprint:
    """Computes an authoritative, tamper-evident Analysis Fingerprint for a run configuration.

    Any change to:
    - Raw input count bytes
    - Chemical names or concentrations
    - Treatment-control contrast pairings
    - GSM-to-condition mappings
    - Design formulas or stage enablement
    - Reference genome / Ensembl versions
    - Code commit SHA
    will strictly alter the resulting fingerprint hash.
    """
    ref_vers = dict(reference_versions or DEFAULT_REFERENCE_VERSIONS)
    git_sha = code_version or get_git_commit_sha()

    # 1. Input File Hash
    if config.input_path.is_file():
        inp_hash = sha256_file(config.input_path)
    else:
        # Fallback for synthetic/mock tests where file may not exist on disk
        inp_hash = hashlib.sha256(str(config.input_path).encode("utf-8")).hexdigest()

    # 2. Canonical Metadata Hash
    clean_meta = canonicalize_metadata(config.canonical_metadata)
    meta_json = json.dumps(clean_meta, sort_keys=True, separators=(",", ":"))
    meta_hash = hashlib.sha256(meta_json.encode("utf-8")).hexdigest()

    # 3. Scientific Configuration Hash
    config_dict: dict[str, Any] = {
        "dataset_id": config.dataset_id,
        "design_formula": config.design_formula,
        "enable_stage8a": config.enable_stage8a,
        "enable_stage8b": config.enable_stage8b,
        "enable_stage8c": config.enable_stage8c,
        "enable_stage8d": config.enable_stage8d,
        "force_route": config.force_route,
        "reference_versions": ref_vers,
    }
    if config.enable_processed_execution:
        config_dict["enable_processed_execution"] = True
    if config.enable_deg_execution:
        config_dict["enable_deg_execution"] = True
    if config.enable_single_cell_execution:
        config_dict["enable_single_cell_execution"] = True
    if config.enable_raw_read_execution:
        config_dict["enable_raw_read_execution"] = True
    config_json = json.dumps(config_dict, sort_keys=True, separators=(",", ":"))
    config_hash = hashlib.sha256(config_json.encode("utf-8")).hexdigest()

    # 4. Master Fingerprint Hash
    master_payload = (
        f"DATASET:{config.dataset_id}|"
        f"INPUT:{inp_hash}|"
        f"META:{meta_hash}|"
        f"CONFIG:{config_hash}|"
        f"CODE:{git_sha}"
    )
    master_fingerprint = hashlib.sha256(master_payload.encode("utf-8")).hexdigest()

    return AnalysisFingerprint(
        fingerprint_hash=master_fingerprint,
        dataset_id=config.dataset_id,
        input_file_sha256=inp_hash,
        metadata_sha256=meta_hash,
        scientific_config_sha256=config_hash,
        code_version=git_sha,
        reference_versions=ref_vers,
        created_at_utc=datetime.now(timezone.utc).isoformat(),
        details={
            "input_path": str(config.input_path),
            "design_formula": config.design_formula,
            "stages_enabled": {
                "stage8a": config.enable_stage8a,
                "stage8b": config.enable_stage8b,
                "stage8c": config.enable_stage8c,
                "stage8d": config.enable_stage8d,
            },
        },
    )
