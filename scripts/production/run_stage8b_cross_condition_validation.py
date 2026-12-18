#!/usr/bin/env python3
"""Stage 8B Cross-Condition Co-Response & Reference Network Validation Runner.

Enforces unified chemical-independence gating (min_conditions=8, min_chemicals=8,
collapse_repeated_chemicals=True) and full-universe BH FDR across all M=G*(G-1)/2
finite gene pairs, matching orchestrator.py and preflight.py.
"""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.features.coresponse.cross_condition import analyze_cross_condition_coresponse
from src.features.coresponse.models import PartitionAssignment
from src.features.coresponse.partitioning import verify_partition_isolation
from src.features.coresponse.qc import audit_biological_network_qc
from src.features.coresponse.reference_network import import_reference_network_from_table
from src.features.coresponse.runner import (
    apply_frozen_coresponse_network,
    run_stage8b_pipeline,
)
from src.features.coresponse.serialization import (
    export_network_to_csv,
    export_topology_metrics_to_csv,
)
from src.features.coresponse.topology import (
    compute_gene_network_topology,
    detect_network_modules,
)
from src.features.cross_study.models import ConditionGeneResponseRegistry
from src.pipeline.stage8_recovery import load_stage8a_registry_from_csv


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _resolve_stage8a_provenance(ds_id: str, active_run_id: str) -> tuple[Path, str]:
    """Resolve verified Stage 8A CSV from active run_id or its stage8_recovery_manifest.json."""
    run_dir = REPO_ROOT / "outputs" / "runs" / active_run_id
    direct_csv = run_dir / "condition_gene_response_registry.csv"
    if direct_csv.is_file():
        return direct_csv, active_run_id
    rec_man = run_dir / "stage8_recovery_manifest.json"
    if rec_man.is_file():
        d = json.loads(rec_man.read_text(encoding="utf-8"))
        loaded = d.get("loaded_stage8a_csv")
        if loaded:
            p = Path(loaded) if Path(loaded).is_absolute() else REPO_ROOT / loaded
            if p.is_file():
                return p, p.parent.name
        # GSE63935 COMPLETE recovery resumed from RUN_20261208_045655_GSE63935_53e3e750
        if ds_id == "GSE63935":
            p = REPO_ROOT / "outputs/runs/RUN_20261208_045655_GSE63935_53e3e750/condition_gene_response_registry.csv"
            if p.is_file():
                return p, p.parent.name
    raise FileNotFoundError(f"Could not resolve Stage 8A CSV for {ds_id} ({active_run_id})")


def _bootstrap_edge_stability(
    registry: ConditionGeneResponseRegistry,
    base_edges: set[tuple[str, str]],
    n_resamples: int = 5,
    frac: float = 0.8,
    seed: int = 42,
) -> dict[str, Any]:
    """Subsample independent chemicals (80%) to measure edge Jaccard stability."""
    if not base_edges:
        return {"mean_jaccard": 0.0, "min_jaccard": 0.0, "resamples": []}
    chems = sorted({r.compound_id for r in registry.records})
    k = max(8, int(round(len(chems) * frac)))
    if k >= len(chems):
        return {"mean_jaccard": 1.0, "min_jaccard": 1.0, "resamples": []}
    rng = np.random.default_rng(seed)
    jaccards: list[float] = []
    for idx in range(n_resamples):
        sub_chems = set(rng.choice(chems, size=k, replace=False).tolist())
        net_s, _ = analyze_cross_condition_coresponse(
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


def _independent_scipy_bh_check(registry: ConditionGeneResponseRegistry, net: Any) -> dict[str, Any]:
    """Independently verify network r, p, and full-universe BH FDR against scipy.stats."""
    if net.edge_count == 0:
        return {"verified": True, "max_fdr_diff": 0.0}
    rows = [
        {
            "gene_id": r.canonical_ensembl_gene_id,
            "compound_id": r.compound_id,
            "metric": float(r.log2_fold_change),
        }
        for r in registry.records
        if r.log2_fold_change is not None and not np.isnan(r.log2_fold_change)
    ]
    df = pd.DataFrame(rows).groupby(["gene_id", "compound_id"], as_index=False)["metric"].median()
    piv = df.pivot(index="gene_id", columns="compound_id", values="metric").dropna()
    variances = piv.var(axis=1)
    valid = variances[variances > 1e-9].index.tolist()
    if len(valid) > 2000:
        valid = variances.loc[valid].nlargest(2000).index.tolist()
    mat = piv.loc[valid].values
    n_c = mat.shape[1]
    iu, ju = np.triu_indices(mat.shape[0], k=1)
    ranked = np.apply_along_axis(stats.rankdata, 1, mat)
    corr = np.corrcoef(ranked)
    r_vec = corr[iu, ju]
    fin = np.isfinite(r_vec)
    r_fin = r_vec[fin]
    t_vec = r_fin * np.sqrt((n_c - 2) / (1.0 - np.minimum(0.999999, r_fin ** 2)))
    p_vec = stats.t.sf(np.abs(t_vec), df=n_c - 2) * 2.0
    fdr_ref = stats.false_discovery_control(p_vec, method="bh")
    ref_map = {
        tuple(sorted((valid[int(iu[fin][k])], valid[int(ju[fin][k])]))): float(fdr_ref[k])
        for k in np.where((np.abs(r_fin) >= 0.7) & (fdr_ref <= 0.05))[0]
    }
    obs_map = {tuple(sorted((e.gene_a_canonical_id, e.gene_b_canonical_id))): float(e.adjusted_p_value) for e in net.edges}
    exact_edge_set = set(ref_map.keys()) == set(obs_map.keys())
    max_diff = max((abs(ref_map[k] - obs_map[k]) for k in ref_map if k in obs_map), default=0.0)
    return {"verified": bool(exact_edge_set and max_diff < 1e-10), "max_fdr_diff": float(max_diff), "ref_edges": len(ref_map)}


def main() -> None:
    ts = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    run_id = f"RUN_STAGE8B_VALIDATED_{ts}"
    out_root = REPO_ROOT / "outputs" / "runs" / run_id
    out_root.mkdir(parents=True, exist_ok=True)

    acc_df = pd.read_csv(
        REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
    )

    manifest: dict[str, Any] = {
        "run_id": run_id,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "acceptance_criteria": {
            "min_independent_chemicals": 8,
            "collapse_repeated_chemicals": True,
            "fdr_method": "benjamini_hochberg_full_universe",
            "max_fdr": 0.05,
            "min_abs_spearman_r": 0.7,
            "require_deterministic_sha256": True,
            "require_zero_partition_leakage": True,
            "require_scipy_bh_match_tol": 1e-10,
        },
        "datasets": {},
        "reference_network": {},
    }

    for ds_id in ("GSE63935", "GSE213302", "GSE166297"):
        ds_sub = acc_df[acc_df["dataset_id"] == ds_id]
        active_run_id = str(ds_sub["run_id"].iloc[0])
        reg_csv, upstream_stage8a_run_id = _resolve_stage8a_provenance(ds_id, active_run_id)
        reg_sha = _sha256(reg_csv)

        print(f"[{ds_id}] active_run={active_run_id} | stage8a_source={upstream_stage8a_run_id}", flush=True)
        full_reg = load_stage8a_registry_from_csv(reg_csv, registry_id=f"stage8a_{ds_id}")
        accepted_cids = set(
            ds_sub.loc[ds_sub["acceptance_decision"].isin(["ACCEPT", "ACCEPT_WITH_LIMITATIONS"]), "contrast_id"].astype(str)
        )
        reg = ConditionGeneResponseRegistry(
            registry_id=f"stage8a_{ds_id}_accepted",
            records=tuple(r for r in full_reg.records if r.contrast_id in accepted_cids),
        )

        # Unified default gating: min_conditions=8, min_chemicals=8, collapse_repeated_chemicals=True, full-universe BH FDR
        net, summary = analyze_cross_condition_coresponse(
            registry=reg,
            network_id=f"coresponse_{ds_id}",
            network_name=f"Cross-Condition Co-Response ({ds_id})",
            partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
        )
        qc_res = audit_biological_network_qc(net)

        ds_entry: dict[str, Any] = {
            "active_register_run_id": active_run_id,
            "stage8a_upstream_run_id": upstream_stage8a_run_id,
            "stage8a_csv": str(reg_csv.relative_to(REPO_ROOT)).replace("\\", "/"),
            "stage8a_csv_sha256": reg_sha,
            "accepted_contrasts_in_register": len(accepted_cids),
            "unique_chemicals": summary.evaluated_chemicals_count,
            "effective_independent_profiles": summary.evaluated_conditions_count,
            "eligible": summary.is_eligible,
            "status": str(summary.status),
            "reason": summary.scientific_limitations,
            "evaluated_genes": summary.evaluated_genes_count,
            "inferred_edges": net.edge_count,
            "hypothesis_universe_pairs": net.provenance.get("hypothesis_universe_pairs", 0) if net.provenance else 0,
            "qc_valid": qc_res.is_valid,
        }

        if summary.is_eligible:
            ds_dir = out_root / ds_id
            ds_dir.mkdir(parents=True, exist_ok=True)
            edges_csv = ds_dir / f"{ds_id}_cross_condition_edges.csv"
            topo_csv = ds_dir / f"{ds_id}_cross_condition_topology.csv"
            export_network_to_csv(net, edges_csv)
            topo = compute_gene_network_topology(net) if net.edge_count > 0 else []
            if topo:
                export_topology_metrics_to_csv(topo, topo_csv)
            mods = detect_network_modules(net) if net.edge_count > 0 else {}

            # Determinism
            net2, _ = analyze_cross_condition_coresponse(
                registry=reg,
                network_id=f"coresponse_{ds_id}",
                network_name=f"Cross-Condition Co-Response ({ds_id})",
                partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
            )
            edges_csv2 = ds_dir / f"{ds_id}_cross_condition_edges_repro.csv"
            export_network_to_csv(net2, edges_csv2)
            repro = _sha256(edges_csv) == _sha256(edges_csv2)
            edges_csv2.unlink()

            # Independent scipy BH check
            scipy_chk = _independent_scipy_bh_check(reg, net)

            # Bootstrap 80% chemical stability (5 resamples)
            base_edge_set = {tuple(sorted((e.gene_a_canonical_id, e.gene_b_canonical_id))) for e in net.edges}
            stab = _bootstrap_edge_stability(reg, base_edge_set, n_resamples=5)

            # 80/20 training-only partition isolation + frozen submission projection
            all_chems = sorted({r.compound_id for r in reg.records})
            split_idx = int(len(all_chems) * 0.8)
            train_chems = set(all_chems[:split_idx])
            held_chems = set(all_chems[split_idx:])
            t_net, t_sum = analyze_cross_condition_coresponse(
                registry=reg,
                network_id=f"coresponse_{ds_id}_train_only",
                training_chemicals=train_chems,
                partition_assignment=PartitionAssignment.TRAINING_ONLY,
            )
            iso_ok, iso_viol = verify_partition_isolation(t_net, held_out_chemicals=held_chems)
            held_resp_genes = sorted({
                r.canonical_ensembl_gene_id
                for r in reg.records
                if r.compound_id in held_chems and r.adjusted_p_value is not None and r.adjusted_p_value < 0.05
            })
            frozen_proj = apply_frozen_coresponse_network(t_net, responsive_genes=held_resp_genes)

            ds_entry.update({
                "max_observed_fdr": max((e.adjusted_p_value for e in net.edges if e.adjusted_p_value is not None), default=0.0),
                "min_abs_correlation": min((abs(e.statistical_estimate) for e in net.edges if e.statistical_estimate is not None), default=0.0),
                "topology_nodes": len(topo),
                "detected_modules": len(mods),
                "deterministic_reproducible": repro,
                "edges_csv_sha256": _sha256(edges_csv),
                "scipy_bh_verification": scipy_chk,
                "bootstrap_stability": stab,
                "training_partition_test": {
                    "train_chemicals": len(train_chems),
                    "held_out_chemicals": len(held_chems),
                    "train_network_eligible": t_sum.is_eligible,
                    "train_network_edges": t_net.edge_count,
                    "partition_isolation_passed": iso_ok,
                    "violations": list(iso_viol),
                    "frozen_projection_relearned": frozen_proj["relearned"],
                    "frozen_projection_edges": frozen_proj["projected_subnetwork_edges"],
                },
            })
        manifest["datasets"][ds_id] = ds_entry

    # Reference Network (strictly separate)
    ref_tsv = REPO_ROOT / "data/references/human_neural_reference_network_v1.tsv"
    ref_net = import_reference_network_from_table(
        ref_tsv, source_database="HumanNeuralReference", database_version="v1",
        gene_a_col="gene1", gene_b_col="gene2", gene_a_symbol_col="sym1", gene_b_symbol_col="sym2",
        interaction_nature_col="nature", evidence_category_col="evidence", confidence_score_col="score",
    )
    ref_dir = out_root / "reference_network"
    ref_dir.mkdir(parents=True, exist_ok=True)
    ref_out = run_stage8b_pipeline(reference_network=ref_net, output_topology_csv=ref_dir / "reference_network_topology.csv")
    export_network_to_csv(ref_net, ref_dir / "reference_network_edges.csv")
    manifest["reference_network"] = {
        "source_file": str(ref_tsv.relative_to(REPO_ROOT)).replace("\\", "/"),
        "relationship_type": str(ref_net.relationship_type),
        "edge_count": ref_net.edge_count,
        "qc_valid": ref_out["reference_qc"].is_valid,
        "topology_nodes": len(ref_out["reference_topology"]),
    }

    (out_root / "stage8b_execution_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
