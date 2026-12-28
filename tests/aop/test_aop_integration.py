"""Validation and governance tests for Milestone 2 AOP integration (disabled by default)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from src.aop.config import (
    AOPConfig,
    ENABLE_AOP_FEATURES_FOR_TRAINING,
    ENABLE_AOP_INTEGRATION,
    ENABLE_AOP_UI,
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
from src.aop.models import (
    AOPGenePathwayMapping,
    EvidenceDirectness,
    OECDEndorsementStatus,
    SpeciesContext,
)
from src.aop.pipeline import DEFAULT_STAGE9_INDEX, run_aop_integration
from src.aop.scoring import compute_key_event_scores
from src.aop.ui import build_aop_ui_payload, render_aop_explorer_tab
from src.pipeline.models import AnalysisRunConfig


def test_aop_disabled_by_default_and_isolated(tmp_path: Path) -> None:
    """Milestone 1 must keep AOP integration, training features, and UI disabled by default."""
    assert ENABLE_AOP_INTEGRATION is False
    assert ENABLE_AOP_FEATURES_FOR_TRAINING is False
    assert ENABLE_AOP_UI is False
    assert (
        AnalysisRunConfig(
            dataset_id="D1",
            input_path=tmp_path,
            output_base_dir=tmp_path,
            canonical_metadata=None,
        ).enable_aop_integration
        is False
    )

    with pytest.raises(RuntimeError, match="disabled by default"):
        run_aop_integration(output_dir=tmp_path)

    dummy_csv = tmp_path / "aop.csv"
    pd.DataFrame({"canon_key": ["vpa"], "aop_score": [0.5]}).to_csv(dummy_csv, index=False)
    with pytest.raises(RuntimeError, match="disabled for Milestone 1 training"):
        load_governed_aop_features(dummy_csv)

    assert build_aop_ui_payload([], [], []) is None
    assert render_aop_explorer_tab([], [], []) is False

    configs = {c["config_id"]: c for c in get_milestone_model_configurations()}
    assert configs["Model A"]["includes_aop_features"] is False
    assert configs["Model A"]["enabled_by_default"] is True
    assert configs["Model B"]["includes_aop_features"] is True
    assert configs["Model B"]["enabled_by_default"] is False
    assert configs["Model D"]["includes_aop_features"] is True
    assert configs["Model D"]["includes_chemical_descriptors"] is True


def test_aop_source_integrity_deduplication_and_oecd_status() -> None:
    """Verify AOP-Wiki provenance, SHA-256 checksums, deduplication, and OECD status separation."""
    aops, mappings, provenance = load_curated_aop_database()
    assert len(aops) == 14
    assert provenance["n_oecd_endorsed"] == 8
    assert provenance["n_under_development"] == 6
    assert len({a.aop_id for a in aops}) == len(aops)
    assert len({(m.aop_id, m.event_id, m.event_type) for m in mappings}) == len(mappings)
    assert len(provenance["dnt_processes_covered"]) == 12
    for aop in aops:
        assert aop.source_url == f"https://aopwiki.org/aops/{aop.aop_id}"
        assert len(aop.raw_cache_sha256) == 64
        assert aop.database_version.startswith("AOP-Wiki")
        assert aop.oecd_status in (
            OECDEndorsementStatus.WPHA_WNT_ENDORSED,
            OECDEndorsementStatus.UNDER_DEVELOPMENT,
        )


def test_gene_pathway_mapping_human_separation_and_conflicting_evidence() -> None:
    """Verify standardized mapping, human vs non-human separation, and unsupported/conflicting handling."""
    human_map = AOPGenePathwayMapping(
        mapping_id="M_HUM",
        aop_id=13,
        event_id=201,
        event_type="MIE",
        event_title="NMDAR antagonism",
        dnt_process="Synapse formation",
        gene_symbols=("GRIN1", "GRIN2B"),
        go_bp_ids=("GO:0007416",),
        go_bp_keywords=("synapse assembly",),
        kegg_ids=("hsa04724",),
        kegg_keywords=("glutamatergic synapse",),
        evidence_directness=EvidenceDirectness.DIRECT_EVIDENCE,
        species_context=SpeciesContext.HUMAN_AND_NON_HUMAN,
        human_relevance_verified=True,
        evidence_source="OECD AOP:13",
        reference_url="https://aopwiki.org/aops/13",
    )
    non_human_map = AOPGenePathwayMapping(
        mapping_id="M_NONHUM",
        aop_id=42,
        event_id=999,
        event_type="KE",
        event_title="Rodent myelination",
        dnt_process="Myelination",
        gene_symbols=("MBP",),
        go_bp_ids=("GO:0042552",),
        go_bp_keywords=("myelination",),
        kegg_ids=(),
        kegg_keywords=(),
        evidence_directness=EvidenceDirectness.INDIRECT_ASSOCIATION,
        species_context=SpeciesContext.NON_HUMAN_MAMMALIAN,
        human_relevance_verified=False,
        evidence_source="OECD AOP:42",
        reference_url="https://aopwiki.org/aops/42",
        conflicting_evidence_note="Limited mature oligodendrocytes in early organoids",
    )
    unsupported_map = AOPGenePathwayMapping(
        mapping_id="M_UNSUP",
        aop_id=999,
        event_id=888,
        event_type="KE",
        event_title="Unsupported event",
        dnt_process="Apoptosis",
        gene_symbols=("CASP3",),
        go_bp_ids=(),
        go_bp_keywords=(),
        kegg_ids=(),
        kegg_keywords=(),
        evidence_directness=EvidenceDirectness.UNSUPPORTED,
        species_context=SpeciesContext.UNSPECIFIED,
        human_relevance_verified=False,
        evidence_source="None",
        reference_url="",
    )

    hits = map_contrast_tables_to_aop_events(
        [human_map, non_human_map, unsupported_map],
        sig_genes=["grin1", "mbp", "casp3"],
        sig_go_ids=["go:0007416", "GO:0042552"],
        sig_kegg_ids=["HSA04724"],
    )
    scores = compute_key_event_scores(
        contrast_id="C1",
        dataset_id="GSE_TEST",
        canon_key="test_chem",
        mappings=[human_map, non_human_map, unsupported_map],
        mapped_hits=hits,
    )
    by_event = {s.event_id: s for s in scores}
    assert by_event[201].evidence_weighted_score > 0.0
    assert by_event[201].human_only_score == by_event[201].evidence_weighted_score
    assert by_event[999].evidence_weighted_score > 0.0
    assert by_event[999].human_only_score == 0.0
    assert by_event[999].non_human_evidence_included is True
    assert "Limited mature oligodendrocytes" in by_event[999].missing_or_conflicting_evidence
    assert by_event[888].evidence_weighted_score == 0.0


def test_leakage_prevention_and_cohort_circularity_guards() -> None:
    """Reject DNT labels and chemical/AOP shortcuts; flag cohort study PMIDs; enforce train-only scaling."""
    with pytest.raises(ValueError, match="leakage"):
        assert_no_aop_leakage(["aop_score", "dnt_label"])
    with pytest.raises(ValueError, match="shortcut"):
        assert_no_aop_leakage(["aop_score", "known_aop_stressor_match"])
    with pytest.raises(ValueError, match="shortcut"):
        assert_no_aop_leakage(["aop_score", "compound_name"])

    assert flag_cohort_study_overlap("26392547") is True
    assert flag_cohort_study_overlap("99999999") is False

    df = pd.DataFrame(
        {
            "canon_key": ["chem_a", "chem_b", "chem_c"],
            "aop_13_score": [0.1, 0.3, 0.9],
        }
    )
    with pytest.raises(ValueError, match="overlap"):
        fit_aop_feature_scaler_train_only(df, ["chem_a", "chem_b"], ["chem_b"], ["aop_13_score"])

    scaled, stats = fit_aop_feature_scaler_train_only(df, ["chem_a", "chem_b"], ["chem_c"], ["aop_13_score"])
    assert abs(stats["aop_13_score"]["mean"] - 0.2) < 1e-9
    assert len(scaled) == 3


def test_standalone_aop_reproducibility_and_stage1_8d_preservation(tmp_path: Path) -> None:
    """Standalone AOP execution must be deterministic and leave Stage 9/1-8D inputs untouched."""
    before_bytes = DEFAULT_STAGE9_INDEX.read_bytes()
    out1 = tmp_path / "run1"
    out2 = tmp_path / "run2"

    res1 = run_aop_integration(allow_standalone=True, output_dir=out1)
    res2 = run_aop_integration(allow_standalone=True, output_dir=out2)

    assert res1["database_provenance"] == res2["database_provenance"]
    assert res1["stage9_contrasts_inspected"] == 242
    assert (out1 / "aop_curated_database.csv").read_bytes() == (out2 / "aop_curated_database.csv").read_bytes()
    assert (out1 / "aop_gene_pathway_mapping_register.csv").read_bytes() == (
        out2 / "aop_gene_pathway_mapping_register.csv"
    ).read_bytes()
    assert DEFAULT_STAGE9_INDEX.read_bytes() == before_bytes
