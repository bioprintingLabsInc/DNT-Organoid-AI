#!/usr/bin/env python3
"""Stage 8B Cross-Condition Co-Response & Reference Network Validation Runner.

Evaluates validated Stage 8A outputs for GSE63935, GSE213302, and GSE166297
without repeating RNA-seq, DE, GO, KEGG, or Stage 8D analyses.
"""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.features.coresponse.cross_condition import (
    analyze_cross_condition_coresponse,
    validate_cross_condition_eligibility,
)
from src.features.coresponse.models import PartitionAssignment
from src.features.coresponse.partitioning import verify_partition_isolation
from src.features.coresponse.qc import audit_biological_network_qc
from src.features.coresponse.reference_network import import_reference_network_from_table
from src.features.coresponse.runner import run_stage8b_pipeline
from src.features.coresponse.serialization import (
    export_network_to_csv,
    export_topology_metrics_to_csv,
)
from src.features.coresponse.topology import (
    compute_gene_network_topology,
    detect_network_modules,
)
from src.features.cross_study.models import (
    ConditionGeneResponseRecord,
    ConditionGeneResponseRegistry,
)
from src.pipeline.stage8_recovery import load_stage8a_registry_from_csv


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _collapse_by_chemical(
    registry: ConditionGeneResponseRegistry,
    dataset_id: str,
) -> ConditionGeneResponseRegistry:
    """Collapse repeated doses/durations per compound_id using median log2FC."""
    template_by_key: dict[tuple[str, str], ConditionGeneResponseRecord] = {}
    rows = []
    for r in registry.records:
        if r.log2_fold_change is not None and not np.isnan(r.log2_fold_change):
            key = (r.compound_id, r.canonical_ensembl_gene_id)
            template_by_key.setdefault(key, r)
            rows.append({
                "compound_id": r.compound_id,
                "gene_id": r.canonical_ensembl_gene_id,
                "log2_fold_change": r.log2_fold_change,
            })
    df = pd.DataFrame(rows)
    agg = df.groupby(["compound_id", "gene_id"], as_index=False)["log2_fold_change"].median()
    collapsed_recs = [
        replace(
            template_by_key[(str(r["compound_id"]), str(r["gene_id"]))],
            contrast_id=f"chem_median_{dataset_id}_{r['compound_id']}",
            log2_fold_change=float(r["log2_fold_change"]),
        )
        for _, r in agg.iterrows()
    ]
    return ConditionGeneResponseRegistry(
        registry_id=f"{registry.registry_id}_chem_collapsed",
        records=tuple(collapsed_recs),
    )


def _bootstrap_edge_stability(
    registry: ConditionGeneResponseRegistry,
    base_edges: set[tuple[str, str]],
    n_resamples: int = 3,
    frac: float = 0.8,
    seed: int = 42,
) -> dict[str, Any]:
    """Subsample independent chemicals (80%) to measure edge Jaccard stability."""
    if not base_edges:
        return {"mean_jaccard": 0.0, "min_jaccard": 0.0, "resamples": []}
    chems = sorted({r.compound_id for r in registry.records})
    k = max(4, int(round(len(chems) * frac)))
    if k >= len(chems):
        return {"mean_jaccard": 1.0, "min_jaccard": 1.0, "resamples": []}
    rng = np.random.default_rng(seed)
    jaccards: list[float] = []
    for idx in range(n_resamples):
        sub_chems = set(rng.choice(chems, size=k, replace=False).tolist())
        net_s, sum_s = analyze_cross_condition_coresponse(
            registry=registry,
            network_id=f"{registry.registry_id}_boot_{idx}",
            training_chemicals=sub_chems,
        )
        sub_edges = {tuple(sorted((e.gene_a_canonical_id, e.gene_b_canonical_id))) for e in net_s.edges}
        union = len(base_edges | sub_edges)
        jacc = len(base_edges & sub_edges) / union if union else 1.0
        jaccards.append(round(float(jacc), 4))
    return {
        "mean_jaccard": round(float(np.mean(jaccards)), 4),
        "min_jaccard": round(float(np.min(jaccards)), 4),
        "resamples": jaccards,
    }


def main() -> None:
    ts = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    run_id = f"RUN_STAGE8B_CROSS_CONDITION_{ts}"
    out_root = REPO_ROOT / "outputs" / "runs" / run_id
    out_root.mkdir(parents=True, exist_ok=True)

    acc_df = pd.read_csv(
        REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
    )

    datasets = {
        "GSE63935": REPO_ROOT / "outputs/runs/RUN_20261208_045655_GSE63935_53e3e750/condition_gene_response_registry.csv",
        "GSE213302": REPO_ROOT / "outputs/runs/RUN_20261201_233112_GSE213302_5abf5d17/condition_gene_response_registry.csv",
        "GSE166297": REPO_ROOT / "outputs/runs/RUN_20261130_003542_GSE166297_dc34efac/condition_gene_response_registry.csv",
    }

    manifest: dict[str, Any] = {
        "run_id": run_id,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "datasets": {},
        "reference_network": {},
        "training_partition_leakage_test": {},
    }

    for ds_id, reg_csv in datasets.items():
        print(f"[{ds_id}] Loading Stage 8A registry...", flush=True)
        ds_dir = out_root / ds_id
        ds_dir.mkdir(parents=True, exist_ok=True)

        full_reg = load_stage8a_registry_from_csv(reg_csv, registry_id=f"stage8a_{ds_id}")
        # Filter strictly to accepted contrasts (exclude NEEDS_REVIEW / EXCLUDE)
        accepted_cids = set(
            acc_df.loc[
                (acc_df["dataset_id"] == ds_id)
                & (acc_df["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"])),
                "contrast_id",
            ].astype(str)
        )
        filtered_recs = tuple(r for r in full_reg.records if r.contrast_id in accepted_cids)
        reg = ConditionGeneResponseRegistry(
            registry_id=f"stage8a_{ds_id}_accepted",
            records=filtered_recs,
        )

        print(f"[{ds_id}] Running contrast-level cross-condition co-response...", flush=True)
        # 1. Contrast-level cross-condition co-response
        net, summary = analyze_cross_condition_coresponse(
            registry=reg,
            network_id=f"coresponse_{ds_id}",
            network_name=f"Cross-Condition Co-Response ({ds_id})",
            partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
        )
        qc_res = audit_biological_network_qc(net)

        edges_csv = ds_dir / f"{ds_id}_cross_condition_edges.csv"
        topo_csv = ds_dir / f"{ds_id}_cross_condition_topology.csv"
        export_network_to_csv(net, edges_csv)
        topo = compute_gene_network_topology(net) if net.edge_count > 0 else []
        if topo:
            export_topology_metrics_to_csv(topo, topo_csv)
        mods = detect_network_modules(net) if net.edge_count > 0 else {}

        # Determinism check (second run)
        net2, _ = analyze_cross_condition_coresponse(
            registry=reg,
            network_id=f"coresponse_{ds_id}",
            network_name=f"Cross-Condition Co-Response ({ds_id})",
            partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
        )
        edges_csv2 = ds_dir / f"{ds_id}_cross_condition_edges_repro.csv"
        export_network_to_csv(net2, edges_csv2)
        reproducible = _sha256(edges_csv) == _sha256(edges_csv2)
        edges_csv2.unlink()

        # 2. Chemical-collapsed independence check
        collapsed_reg = _collapse_by_chemical(reg, ds_id)
        c_elig, c_ncond, c_nchem, c_reason = validate_cross_condition_eligibility(collapsed_reg)
        collapsed_edges_count = 0
        if c_elig:
            c_net, c_sum = analyze_cross_condition_coresponse(
                registry=collapsed_reg,
                network_id=f"coresponse_{ds_id}_chem_collapsed",
                partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
            )
            collapsed_edges_count = c_net.edge_count
            c_edges_csv = ds_dir / f"{ds_id}_chemical_collapsed_edges.csv"
            export_network_to_csv(c_net, c_edges_csv)

        # 3. Bootstrap chemical-subsample stability
        base_edge_set = {tuple(sorted((e.gene_a_canonical_id, e.gene_b_canonical_id))) for e in net.edges}
        stab = _bootstrap_edge_stability(reg, base_edge_set) if summary.is_eligible else {"mean_jaccard": 0.0}

        # 4. Training-only chemical-safe 80/20 split leakage check
        all_chems = sorted({r.compound_id for r in reg.records})
        split_idx = max(1, int(len(all_chems) * 0.8))
        train_chems = set(all_chems[:split_idx])
        held_chems = set(all_chems[split_idx:])
        t_net, t_sum = analyze_cross_condition_coresponse(
            registry=reg,
            network_id=f"coresponse_{ds_id}_train_only",
            training_chemicals=train_chems,
            partition_assignment=PartitionAssignment.TRAINING_ONLY,
        )
        iso_ok, iso_viol = verify_partition_isolation(t_net, held_out_chemicals=held_chems)

        max_fdr_obs = max((e.adjusted_p_value for e in net.edges if e.adjusted_p_value is not None), default=0.0)
        min_abs_r = min((abs(e.statistical_estimate) for e in net.edges if e.statistical_estimate is not None), default=0.0)

        manifest["datasets"][ds_id] = {
            "stage8a_source_csv": str(reg_csv.relative_to(REPO_ROOT)),
            "contrasts_in_stage8a": len({r.contrast_id for r in full_reg.records}),
            "accepted_contrasts_evaluated": summary.evaluated_conditions_count,
            "unique_chemicals_evaluated": summary.evaluated_chemicals_count,
            "contrast_level_eligible": summary.is_eligible,
            "contrast_level_status": str(summary.status),
            "evaluated_genes": summary.evaluated_genes_count,
            "inferred_edges": net.edge_count,
            "max_observed_fdr": max_fdr_obs,
            "min_abs_correlation": min_abs_r,
            "qc_valid": qc_res.is_valid,
            "qc_findings": list(qc_res.findings),
            "topology_nodes": len(topo),
            "detected_modules": len(mods),
            "deterministic_reproducible": reproducible,
            "edges_csv_sha256": _sha256(edges_csv),
            "chemical_collapsed_eligible": c_elig,
            "chemical_collapsed_conditions": c_ncond,
            "chemical_collapsed_chemicals": c_nchem,
            "chemical_collapsed_reason": c_reason,
            "chemical_collapsed_edges": collapsed_edges_count,
            "bootstrap_stability": stab,
            "training_partition_test": {
                "train_chemicals": len(train_chems),
                "held_out_chemicals": len(held_chems),
                "train_network_eligible": t_sum.is_eligible,
                "train_network_edges": t_net.edge_count,
                "partition_isolation_passed": iso_ok,
                "violations": list(iso_viol),
            },
        }

    # Reference Network (strictly separate from empirically inferred networks)
    ref_tsv = REPO_ROOT / "data/references/human_neural_reference_network_v1.tsv"
    ref_net = import_reference_network_from_table(
        ref_tsv,
        source_database="HumanNeuralReference",
        database_version="v1",
        gene_a_col="gene1",
        gene_b_col="gene2",
        gene_a_symbol_col="sym1",
        gene_b_symbol_col="sym2",
        interaction_nature_col="nature",
        evidence_category_col="evidence",
        confidence_score_col="score",
    )
    ref_dir = out_root / "reference_network"
    ref_dir.mkdir(parents=True, exist_ok=True)
    ref_out = run_stage8b_pipeline(
        reference_network=ref_net,
        output_topology_csv=ref_dir / "reference_network_topology.csv",
    )
    ref_edges_csv = ref_dir / "reference_network_edges.csv"
    export_network_to_csv(ref_net, ref_edges_csv)
    manifest["reference_network"] = {
        "source_file": str(ref_tsv.relative_to(REPO_ROOT)),
        "relationship_type": str(ref_net.relationship_type),
        "edge_count": ref_net.edge_count,
        "qc_valid": ref_out["reference_qc"].is_valid,
        "topology_nodes": len(ref_out["reference_topology"]),
    }

    man_path = out_root / "stage8b_execution_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
