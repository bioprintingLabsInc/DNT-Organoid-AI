#!/usr/bin/env python3
"""Independent verification of all 26 datasets / 271 historical comparisons and v2 Stage 7B/8A/8D artifact repair."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
import types
from collections import defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.differential_expression.design import DesignResolver
from src.metadata.integrity import MetadataIntegrityChecker
from src.response_builder.builder import extract_canonical_contrast_context, extract_metadata_value
from src.response_builder.models import ContrastStatus, MolecularResponseContrast

RUNS = [
    ("GSE232218", "RUN_20261129_182654_GSE232218_3bf07923"),
    ("GSE166297", "RUN_20261130_003542_GSE166297_dc34efac"),
    ("GSE335920", "RUN_20261130_073716_GSE335920_21ee6bf8"),
    ("GSE274212", "RUN_20261130_175615_GSE274212_a7c7914e"),
    ("GSE262517", "RUN_20261130_180441_GSE262517_9c7bc017"),
    ("GSE157676", "RUN_20261130_200449_GSE157676_1fedf333"),
    ("GSE232669", "RUN_20261201_163906_GSE232669_d99c3eae"),
    ("GSE324518", "RUN_20261201_165827_GSE324518_5f08fb57"),
    ("GSE315127", "RUN_20261201_171200_GSE315127_d926c7cd"),
    ("GSE234766", "RUN_20261201_175845_GSE234766_bf7087a4"),
    ("GSE234767", "RUN_20261201_180953_GSE234767_c7be6e34"),
    ("GSE348515", "RUN_20261201_183130_GSE348515_4fbbc616"),
    ("GSE275931", "RUN_20261201_192039_GSE275931_49f470c7"),
    ("GSE304103", "RUN_20261201_192631_GSE304103_f42cdbf0"),
    ("GSE171566", "RUN_20261201_203912_GSE171566_de1bd9b3"),
    ("GSE213302", "RUN_20261201_233112_GSE213302_5abf5d17"),
    ("GSE187006", "RUN_20261202_194608_GSE187006_c8656104"),
    ("GSE186814", "RUN_20261202_195310_GSE186814_9af277e3"),
    ("GSE286054", "RUN_20261202_200500_GSE286054_c340049f"),
    ("GSE316010", "RUN_20261202_201508_GSE316010_7618951e"),
    ("GSE252522", "RUN_20261202_205117_GSE252522_62f3bd64"),
    ("GSE241071", "RUN_20261202_205454_GSE241071_3c9ce432"),
    ("GSE222509", "RUN_20261202_210500_GSE222509_ee5690c5"),
    ("GSE63935",  "RUN_20261202_213655_GSE63935_9e2bbdec"),
    ("GSE294524", "RUN_20261204_214522_GSE294524_0abf6924"),
    ("GSE129241", "RUN_20261204_214650_GSE129241_28d28990"),
]

FRACTIONAL_DATASETS = {"GSE166297", "GSE171566", "GSE324518", "GSE335920", "GSE222509"}
SC_PSEUDOBULK_DATASETS = {"GSE186814", "GSE286054", "GSE316010", "GSE252522", "GSE241071"}
PB_GSM_RE = re.compile(r"^pb_(GSM\d+)_")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _val_str(obj: Any) -> str:
    v = extract_metadata_value(obj)
    if v is None:
        return ""
    s = str(v).strip()
    if s.lower() in {"unknown", "missing_not_reported", "not_applicable", "none", "null", "nan"}:
        return ""
    return s


def _norm_key(s: str) -> str:
    return "".join(ch.lower() if ch.isalnum() else "_" for ch in s).strip("_")


def _extract_gsm_from_sample_id(sid: str) -> str:
    m = PB_GSM_RE.match(sid)
    return m.group(1) if m else sid


_HIST_RESOLVER_CACHE: dict[str, Any] = {}
_HIST_RUNNER_CACHE: dict[tuple[str, bool], dict[str, Any]] = {}


def _load_historical_design_resolver(git_sha: str | None) -> Any | None:
    """Load DesignResolver directly from the run's historical Git commit without executing DE."""
    if not git_sha or git_sha == "unknown":
        return None
    if git_sha in _HIST_RESOLVER_CACHE:
        return _HIST_RESOLVER_CACHE[git_sha]
    code = subprocess.check_output(
        ["git", "show", f"{git_sha}:src/differential_expression/design.py"],
        cwd=REPO_ROOT,
    ).decode("utf-8")
    mod = types.ModuleType(f"hist_design_{git_sha[:8]}")
    sys.modules[mod.__name__] = mod
    exec(compile(code, f"{git_sha[:8]}:src/differential_expression/design.py", "exec"), mod.__dict__)
    resolver = mod.DesignResolver
    _HIST_RESOLVER_CACHE[git_sha] = resolver
    return resolver


def _inspect_historical_runner(git_sha: str | None, is_limma: bool) -> dict[str, Any]:
    """Inspect historical orchestrator/runner code at git_sha to determine how designs were invoked."""
    if not git_sha or git_sha == "unknown":
        return {"available": False, "reason": "git_commit_sha_unavailable_in_run_manifest"}
    key = (git_sha, is_limma)
    if key in _HIST_RUNNER_CACHE:
        return _HIST_RUNNER_CACHE[key]
    if is_limma:
        limma_src = subprocess.check_output(
            ["git", "show", f"{git_sha}:src/differential_expression/limma_runner.py"],
            cwd=REPO_ROOT,
        ).decode("utf-8")
        info = {
            "available": True,
            "uses_zero_intercept_condition": 'design_formula = "~ 0 + condition"' in limma_src,
            "uses_design_resolver": "DesignResolver" in limma_src,
        }
    else:
        orch_src = subprocess.check_output(
            ["git", "show", f"{git_sha}:src/pipeline/orchestrator.py"],
            cwd=REPO_ROOT,
        ).decode("utf-8")
        pipe_src = subprocess.check_output(
            ["git", "show", f"{git_sha}:src/differential_expression/pipeline.py"],
            cwd=REPO_ROOT,
        ).decode("utf-8")
        info = {
            "available": True,
            "orchestrator_passed_sample_metadata": 'sample_metadata=sanitized_metadata.get("samples", [])' in orch_src,
            "pipeline_used_design_resolver": "DesignResolver.resolve(contrast, sample_metadata)" in pipe_src,
        }
    _HIST_RUNNER_CACHE[key] = info
    return info


def _build_contrast_lookup(meta: dict[str, Any], hist_resolver: Any | None = None) -> dict[str, dict[str, Any]]:
    samples_by_id = {s["sample_id"]: s for s in meta.get("samples", []) if isinstance(s, dict) and s.get("sample_id")}
    bios_by_id = {b["biological_source_id"]: b for b in meta.get("biological_sources", []) if isinstance(b, dict)}
    orgs_by_id = {o["organoid_context_id"]: o for o in meta.get("organoid_contexts", []) if isinstance(o, dict)}

    study_id = meta.get("studies", [{}])[0].get("study_id", "")
    exp_id = meta.get("experiments", [{}])[0].get("experiment_id", "")
    key_candidates_map: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for rel in meta.get("treatment_control_relationships", []):
        rid = rel.get("relationship_id", "")
        ctx = extract_canonical_contrast_context(meta, contrast_id=rid)
        t_cids = set(rel.get("treatment_condition_ids") or [])
        c_cids = set(rel.get("matched_control_condition_ids") or [])
        t_sids = [sid for sid, s in samples_by_id.items() if s.get("condition_id") in t_cids]
        c_sids = [sid for sid, s in samples_by_id.items() if s.get("condition_id") in c_cids]
        all_bids = [samples_by_id[sid].get("biological_source_id") for sid in t_sids + c_sids]
        all_oids = [samples_by_id[sid].get("organoid_context_id") for sid in t_sids + c_sids]

        cell_types = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("cell_type") or bios_by_id.get(bid, {}).get("source_material_type")) for bid in all_bids) if x})
        donors = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("donor_id") or bios_by_id.get(bid, {}).get("donor_identifier")) for bid in all_bids) if x})
        lines = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("cell_line") or bios_by_id.get(bid, {}).get("cell_line_or_source_identifier")) for bid in all_bids) if x})
        models = sorted({x for x in (_val_str(orgs_by_id.get(oid, {}).get("organoid_type")) for oid in all_oids) if x})

        batch_vals = sorted({
            x for sid in t_sids + c_sids
            for k in ("experimental_batch_id", "batch_id", "sequencing_batch_id", "processing_batch_id", "library_prep_batch_id")
            if (x := _val_str(samples_by_id[sid].get(k)))
        })

        exposure_age = ctx.get("developmental_age_or_stage_at_exposure") or ""
        collection_age = ctx.get("treatment_collection_age_or_stage") or ""

        contrast_obj = MolecularResponseContrast(
            contrast_id=rid,
            study_id=ctx["study_id"],
            experiment_id=ctx["experiment_id"],
            cohort_id=ctx["cohort_id"],
            relationship_id=rid,
            treatment_condition_id=ctx["treatment_condition_id"],
            matched_control_condition_ids=ctx["matched_control_condition_ids"],
            treatment_sample_ids=tuple(t_sids),
            control_sample_ids=tuple(c_sids),
            treatment_biological_replicate_ids=ctx["treatment_biological_replicate_ids"],
            control_biological_replicate_ids=ctx["control_biological_replicate_ids"],
            biological_source_ids=ctx["biological_source_ids"],
            organoid_context_ids=ctx["organoid_context_ids"],
            status=ContrastStatus.ELIGIBLE,
        )
        design_res = DesignResolver.resolve(contrast_obj, sample_metadata=meta.get("samples", []))
        hist_res = hist_resolver.resolve(contrast_obj, sample_metadata=meta.get("samples", [])) if hist_resolver is not None else None

        info = {
            "relationship_id": rid,
            "compound_name": " + ".join(e.agent_name for e in ctx["treatment_exposures"]) if len(ctx["treatment_exposures"]) > 1 else (ctx.get("agent_name") or ""),
            "compound_id": " + ".join(e.agent_identifier or e.agent_name for e in ctx["treatment_exposures"]) if len(ctx["treatment_exposures"]) > 1 else (ctx.get("agent_identifier") or ctx.get("agent_name") or ""),
            "is_combination": len(ctx["treatment_exposures"]) > 1,
            "dose_value": str(ctx["concentration_or_dose"]) if ctx.get("concentration_or_dose") is not None else "",
            "dose_unit": ctx.get("concentration_or_dose_unit") or "",
            "exposure_duration": str(ctx["exposure_duration"]) if ctx.get("exposure_duration") is not None else "",
            "exposure_duration_unit": ctx.get("exposure_duration_unit") or "",
            "exposure_age": str(exposure_age),
            "collection_age": str(collection_age),
            "control_collection_age": ctx.get("control_collection_age_or_stage") or "",
            "model_type": "; ".join(models),
            "cell_type": "; ".join(cell_types),
            "donor_id": "; ".join(donors),
            "cell_line": "; ".join(lines),
            "treatment_sample_ids": sorted(t_sids),
            "control_sample_ids": sorted(c_sids),
            "treatment_bio_rep_ids": list(ctx["treatment_biological_replicate_ids"]),
            "control_bio_rep_ids": list(ctx["control_biological_replicate_ids"]),
            "treatment_replicate_count": ctx["treatment_replicate_count"],
            "control_replicate_count": ctx["control_replicate_count"],
            "biological_source_count": len(set(all_bids) - {None, ""}),
            "organoid_context_count": len(set(all_oids) - {None, ""}),
            "batch_reported": bool(batch_vals),
            "batch_values": batch_vals,
            "design_formula": design_res.formula,
            "design_status": str(design_res.status),
            "design_estimable": design_res.is_estimable,
            "design_rationale": design_res.rationale,
            "hist_design_formula": hist_res.formula if hist_res is not None else "",
            "hist_design_status": str(hist_res.status) if hist_res is not None else "",
            "hist_design_estimable": hist_res.is_estimable if hist_res is not None else None,
        }

        rid_core = rid[4:] if rid.startswith("rel_") else rid
        exact_keys = {
            rid,
            _norm_key(rid),
            _norm_key(f"contrast_{study_id}_{exp_id}_{rid_core}"),
            _norm_key(f"contrast_{study_id}_exp_sc_pseudobulk_{rid_core}"),
            _norm_key(f"contrast_pseudobulk_study_exp_sc_pseudobulk_{rid_core}"),
        }
        if t_cids and c_cids:
            t_list = sorted(t_cids)
            c_list = sorted(c_cids)
            tc_pair = f"{t_list[0]}_vs_{'_'.join(c_list)}"
            exact_keys.add(_norm_key(f"contrast_{study_id}_{exp_id}_{tc_pair}"))
            exact_keys.add(_norm_key(f"contrast_{study_id}_exp_sc_pseudobulk_{tc_pair}"))
            exact_keys.add(_norm_key(f"contrast_pseudobulk_study_exp_sc_pseudobulk_{tc_pair}"))
            exact_keys.add(_norm_key(f"rel_{tc_pair}"))
        for k in exact_keys:
            key_candidates_map[k].append(info)

    unique_lookup: dict[str, dict[str, Any]] = {}
    for k, items in key_candidates_map.items():
        if len(items) == 1:
            unique_lookup[k] = items[0]
    return unique_lookup


def _resolve_meta_exact(cid: str, lookup: dict[str, dict[str, Any]]) -> dict[str, Any]:
    if cid in lookup:
        return lookup[cid]
    nk = _norm_key(cid)
    if nk in lookup:
        return lookup[nk]
    raise ValueError(f"Exact unique contrast match not found for contrast_id='{cid}'.")


def _verify_csv_equivalence(orig_p: Path, rep_p: Path, id_cols: list[str], stat_cols: list[str]) -> dict[str, Any]:
    orig_rows = 0
    rep_rows = 0
    id_mismatches = 0
    stat_mismatches = 0
    with open(orig_p, "r", encoding="utf-8", errors="replace", newline="") as f1, open(
        rep_p, "r", encoding="utf-8", errors="replace", newline=""
    ) as f2:
        r1 = csv.reader(f1)
        r2 = csv.reader(f2)
        h1 = next(r1)
        h2 = next(r2)
        m1 = {c: i for i, c in enumerate(h1)}
        m2 = {c: i for i, c in enumerate(h2)}

        required_cols = list(dict.fromkeys(id_cols + stat_cols))
        missing_orig = [c for c in required_cols if c not in m1]
        missing_rep = [c for c in required_cols if c not in m2]
        if missing_orig or missing_rep:
            return {
                "orig_rows": 0,
                "rep_rows": 0,
                "row_count_equal": False,
                "id_mismatches": 0,
                "stat_mismatches": 0,
                "missing_orig_columns": missing_orig,
                "missing_rep_columns": missing_rep,
                "passed": False,
            }

        for row1 in r1:
            orig_rows += 1
            row2 = next(r2, None)
            if row2 is None:
                continue
            rep_rows += 1
            for c in id_cols:
                if row1[m1[c]] != row2[m2[c]]:
                    id_mismatches += 1
            for c in stat_cols:
                if row1[m1[c]] != row2[m2[c]]:
                    stat_mismatches += 1
        for _ in r2:
            rep_rows += 1
    return {
        "orig_rows": orig_rows,
        "rep_rows": rep_rows,
        "row_count_equal": orig_rows == rep_rows,
        "id_mismatches": id_mismatches,
        "stat_mismatches": stat_mismatches,
        "missing_orig_columns": [],
        "missing_rep_columns": [],
        "passed": orig_rows == rep_rows and id_mismatches == 0 and stat_mismatches == 0,
    }


def _repair_v2_metadata_columns(
    csv_path: Path,
    lookup: dict[str, dict[str, Any]],
    method: str,
    stat_type: str,
) -> int:
    """Repair metadata columns in a v2 CSV in-place (preserving all IDs and statistical values)."""
    tmp_path = csv_path.with_suffix(".csv.tmp")
    cache: dict[str, dict[str, Any]] = {}
    updated_rows = 0
    with open(csv_path, "r", encoding="utf-8", errors="replace", newline="") as fin, open(
        tmp_path, "w", encoding="utf-8", newline=""
    ) as fout:
        r = csv.reader(fin)
        w = csv.writer(fout)
        hdr = next(r)
        w.writerow(hdr)
        im = {c: i for i, c in enumerate(hdr)}
        cid_i = im["contrast_id"]
        fields = [
            ("compound_name", "compound_name"),
            ("dose_value", "dose_value"),
            ("dose_unit", "dose_unit"),
            ("exposure_duration", "exposure_duration"),
            ("exposure_duration_unit", "exposure_duration_unit"),
            ("exposure_age", "exposure_age"),
            ("collection_age", "collection_age"),
            ("developmental_stage", "developmental_stage"),
            ("model_type", "model_type"),
            ("cell_line", "cell_line"),
            ("donor_id", "donor_id"),
        ]
        col_indices = [(im[col], key) for col, key in fields if col in im]
        am_i = im.get("analysis_method")
        ts_i = im.get("test_statistic_type")
        for row in r:
            cid = row[cid_i]
            if cid not in cache:
                cache[cid] = _resolve_meta_exact(cid, lookup)
            cm = cache[cid]
            changed = False
            for idx, key in col_indices:
                expected = cm.get(key, "")
                if expected and row[idx] != expected:
                    row[idx] = expected
                    changed = True
            if am_i is not None and row[am_i] != method:
                row[am_i] = method
                changed = True
            if ts_i is not None and row[ts_i] != stat_type:
                row[ts_i] = stat_type
                changed = True
            if changed:
                updated_rows += 1
            w.writerow(row)
    if updated_rows > 0:
        tmp_path.replace(csv_path)
    else:
        tmp_path.unlink(missing_ok=True)
    return updated_rows


def _verify_all_rows_metadata(
    csv_path: Path,
    lookup: dict[str, dict[str, Any]],
    method: str,
    stat_type: str,
) -> tuple[int, int]:
    """Verify metadata integrity across EVERY row of a repaired v2 CSV."""
    rows_checked = 0
    mismatches = 0
    cache: dict[str, dict[str, Any]] = {}
    with open(csv_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        r = csv.reader(f)
        hdr = next(r)
        im = {c: i for i, c in enumerate(hdr)}
        cid_i = im["contrast_id"]
        checks = [
            ("compound_name", "compound_name"),
            ("dose_unit", "dose_unit"),
            ("exposure_duration_unit", "exposure_duration_unit"),
            ("exposure_age", "exposure_age"),
            ("collection_age", "collection_age"),
            ("model_type", "model_type"),
            ("cell_line", "cell_line"),
        ]
        am_i = im.get("analysis_method")
        ts_i = im.get("test_statistic_type")
        for row in r:
            rows_checked += 1
            cid = row[cid_i]
            if cid not in cache:
                cache[cid] = _resolve_meta_exact(cid, lookup)
            cm = cache[cid]
            for col, key in checks:
                if col in im:
                    expected = cm.get(key, "")
                    if expected and row[im[col]] != expected:
                        mismatches += 1
            if am_i is not None and row[am_i] != method:
                mismatches += 1
            if ts_i is not None and row[ts_i] != stat_type:
                mismatches += 1
    return rows_checked, mismatches


def main(design_audit_only: bool = False) -> None:
    checker = MetadataIntegrityChecker(min_biological_replicates=2)
    comparison_records: list[dict[str, Any]] = []
    dataset_summaries: list[dict[str, Any]] = []
    stage8c_verifications: list[dict[str, Any]] = []
    artifact_inventory: list[dict[str, Any]] = []

    for ds, run_id in RUNS:
        rdir = REPO_ROOT / "outputs" / "runs" / run_id
        v2_dir = REPO_ROOT / "outputs" / "repaired_v2" / run_id
        v2_dir.mkdir(parents=True, exist_ok=True)

        # Use the run's exact canonical_metadata.json first so relationship IDs match Stage 7B/8A 1:1
        run_meta_p = rdir / "canonical_metadata.json"
        if run_meta_p.exists():
            meta_p = run_meta_p
            meta_source = f"outputs/runs/{run_id}/canonical_metadata.json"
        else:
            meta_p = REPO_ROOT / "data" / "metadata" / f"{ds}_canonical_metadata.json"
            meta_source = f"data/metadata/{ds}_canonical_metadata.json"
        meta = json.loads(meta_p.read_text(encoding="utf-8"))

        rm = json.loads((rdir / "run_manifest.json").read_text(encoding="utf-8"))
        exec_log_text = (rdir / "execution.log").read_text(encoding="utf-8", errors="replace") if (rdir / "execution.log").exists() else ""
        route = rm.get("route_name", "")
        is_limma = route == "PROCESSED_EXPRESSION_PIPELINE"
        method = "limma_trend" if is_limma else "deseq2_wald"
        stat_type = "moderated_t" if is_limma else "wald"
        stage_7b_rec = next((s for s in rm.get("stages", []) if s.get("stage_id") == "stage_7b_deseq2"), {})
        raw_git_sha = rm.get("git_commit_sha")
        hist_git_sha = str(raw_git_sha) if raw_git_sha else "unavailable"
        hist_resolver = _load_historical_design_resolver(raw_git_sha)
        hist_runner = _inspect_historical_runner(raw_git_sha, is_limma)

        int_res = checker.check(meta)
        lookup = _build_contrast_lookup(meta, hist_resolver=hist_resolver)

        de_in = rdir / "deseq2_results.csv"
        de_contrasts: dict[str, dict[str, Any]] = {}
        with open(de_in, "r", encoding="utf-8", errors="replace", newline="") as f:
            dr = csv.DictReader(f)
            for row in dr:
                cid = row["contrast_id"]
                if cid not in de_contrasts:
                    de_contrasts[cid] = {
                        "raw_trt_ids": sorted(x for x in (row.get("treatment_gsm_ids") or "").split(";") if x),
                        "raw_ctrl_ids": sorted(x for x in (row.get("control_gsm_ids") or "").split(";") if x),
                        "genes_count": 0,
                    }
                de_contrasts[cid]["genes_count"] += 1

        # Stage 8C expected vs completed reconciliation
        go_cids: set[str] = set()
        kegg_cids: set[str] = set()
        go_rows = 0
        kegg_rows = 0
        if (rdir / "gsea_go_bp_results.csv").exists():
            with open(rdir / "gsea_go_bp_results.csv", "r", encoding="utf-8", errors="replace", newline="") as gf:
                for row in csv.DictReader(gf):
                    go_rows += 1
                    if row.get("contrast_id"):
                        go_cids.add(row["contrast_id"])
        if (rdir / "gsea_kegg_results.csv").exists():
            with open(rdir / "gsea_kegg_results.csv", "r", encoding="utf-8", errors="replace", newline="") as kf:
                for row in csv.DictReader(kf):
                    kegg_rows += 1
                    if row.get("contrast_id"):
                        kegg_cids.add(row["contrast_id"])

        expected_cids = set(de_contrasts.keys())
        completed_any_cids = go_cids | kegg_cids
        missing_8c = sorted(expected_cids - completed_any_cids)
        unmatched_8c = sorted(completed_any_cids - expected_cids)
        stage8c_note = ""
        if ds == "GSE129241":
            stage8c_note = "gseGO returned 0 rows inside R tryCatch; 3/3 KEGG completed (1,044 rows)"
        elif ds == "GSE213302":
            stage8c_note = f"19/20 contrasts completed; missing={missing_8c} timed out after 7200s"
        stage8c_verifications.append({
            "dataset_id": ds,
            "run_id": run_id,
            "expected_contrasts": len(expected_cids),
            "completed_go_bp_contrasts": len(go_cids),
            "completed_kegg_contrasts": len(kegg_cids),
            "completed_any_pathway_contrasts": len(completed_any_cids),
            "missing_8c_contrasts": missing_8c,
            "unmatched_8c_contrasts": unmatched_8c,
            "go_rows": go_rows,
            "kegg_rows": kegg_rows,
            "exception_note": stage8c_note,
        })

        ds_class_counts: dict[str, int] = defaultdict(int)
        for cid, de_info in de_contrasts.items():
            cmeta = _resolve_meta_exact(cid, lookup)
            traced_trt = sorted(_extract_gsm_from_sample_id(x) for x in de_info["raw_trt_ids"])
            traced_ctrl = sorted(_extract_gsm_from_sample_id(x) for x in de_info["raw_ctrl_ids"])
            gsm_match = (traced_trt == cmeta["treatment_sample_ids"] and traced_ctrl == cmeta["control_sample_ids"])

            # Distinguish directly verified runtime evidence, historically reconstructed design, and unavailable evidence
            directly_verified: list[str] = [
                f"run_manifest.route_name={route}",
                f"run_manifest.stage_7b_deseq2={stage_7b_rec.get('status', 'UNKNOWN')}",
                f"deseq2_results.gsm_pairing_exact_match={gsm_match}",
            ]
            if raw_git_sha:
                directly_verified.append(f"run_manifest.git_commit_sha={hist_git_sha}")
            if "Invoking official Bioconductor DESeq2 runner" in exec_log_text:
                directly_verified.append("execution.log:Invoking_official_Bioconductor_DESeq2_runner")
            elif "limma" in exec_log_text.lower():
                directly_verified.append("execution.log:limma_runner_invoked")

            unavailable_evidence: list[str] = ["runtime_per_contrast_design_formula_not_logged_in_manifest_or_csv"]
            if not raw_git_sha:
                unavailable_evidence.append("git_commit_sha_missing_in_run_manifest")
            if not run_meta_p.exists():
                unavailable_evidence.append("run_dir_canonical_metadata_missing_fell_back_to_repo_data_metadata")

            if is_limma:
                hist_engine = "limma-trend"
                if hist_runner.get("available"):
                    hist_formula = "~ 0 + condition" if hist_runner.get("uses_zero_intercept_condition") else "unknown_limma_formula"
                    recon_status = "RECONSTRUCTED_FROM_HISTORICAL_COMMIT"
                    formula_consistent = (
                        bool(hist_runner.get("uses_zero_intercept_condition"))
                        and cmeta["design_formula"] == "~ condition"
                        and stage_7b_rec.get("status") == "PASSED"
                    )
                else:
                    hist_formula = "UNAVAILABLE_MISSING_GIT_SHA"
                    recon_status = "UNAVAILABLE_MISSING_GIT_SHA"
                    formula_consistent = None
            else:
                hist_engine = "DESeq2"
                if hist_runner.get("available") and cmeta["hist_design_formula"]:
                    hist_formula = f"DESeq2({cmeta['hist_design_formula']})"
                    recon_status = "RECONSTRUCTED_FROM_HISTORICAL_COMMIT"
                    formula_consistent = (
                        bool(hist_runner.get("orchestrator_passed_sample_metadata"))
                        and bool(hist_runner.get("pipeline_used_design_resolver"))
                        and cmeta["hist_design_formula"] == cmeta["design_formula"]
                        and cmeta["hist_design_status"] == cmeta["design_status"]
                        and ("Invoking official Bioconductor DESeq2 runner" in exec_log_text)
                        and stage_7b_rec.get("status") == "PASSED"
                    )
                else:
                    hist_formula = "UNAVAILABLE_MISSING_GIT_SHA"
                    recon_status = "UNAVAILABLE_MISSING_GIT_SHA"
                    formula_consistent = None

            low_rep = cmeta["treatment_replicate_count"] <= 2 or cmeta["control_replicate_count"] <= 2
            under_rep = cmeta["treatment_replicate_count"] < 2 or cmeta["control_replicate_count"] < 2
            age_mismatch = bool(
                cmeta["collection_age"]
                and cmeta["control_collection_age"]
                and cmeta["collection_age"] != cmeta["control_collection_age"]
            )

            limitations: list[str] = []
            if ds in SC_PSEUDOBULK_DATASETS:
                limitations.append("sc_pseudobulk_pb_traced_to_gsm")
            if low_rep:
                limitations.append(f"low_replication_{cmeta['treatment_replicate_count']}v{cmeta['control_replicate_count']}")
            if not cmeta["batch_reported"]:
                limitations.append("unreported_batch_cannot_exclude_batch_effect")
            if ds in FRACTIONAL_DATASETS:
                limitations.append("fractional_or_estimated_counts_rounded_sensitivity_recommended")
            if cmeta["is_combination"]:
                limitations.append("combination_mixture_excluded_from_single_chemical_pooling")
            if not cmeta["exposure_duration"]:
                limitations.append("exposure_duration_unavailable_in_source")
            if age_mismatch:
                limitations.append(f"collection_age_difference({cmeta['collection_age']}_vs_{cmeta['control_collection_age']})")
            if not raw_git_sha:
                limitations.append("historical_git_commit_sha_unavailable_in_manifest")

            if not gsm_match or under_rep or not cmeta["design_estimable"] or cmeta["design_status"] != "ELIGIBLE" or (formula_consistent is False):
                classification = "STATISTICAL_RECALCULATION_REQUIRED" if gsm_match else "INSUFFICIENT_EVIDENCE"
            elif limitations:
                classification = "VALID_WITH_DOCUMENTED_LIMITATIONS"
            else:
                classification = "OUTPUT_METADATA_REPAIR_ONLY"

            ds_class_counts[classification] += 1
            comparison_records.append({
                "dataset_id": ds,
                "run_id": run_id,
                "contrast_id": cid,
                "relationship_id": cmeta["relationship_id"],
                "analysis_method": method,
                "compound_name": cmeta["compound_name"],
                "dose_value": cmeta["dose_value"],
                "dose_unit": cmeta["dose_unit"],
                "exposure_duration": cmeta["exposure_duration"],
                "exposure_duration_unit": cmeta["exposure_duration_unit"],
                "exposure_age": cmeta["exposure_age"],
                "collection_age": cmeta["collection_age"],
                "model_type": cmeta["model_type"],
                "cell_line": cmeta["cell_line"],
                "donor_id": cmeta["donor_id"],
                "treatment_n": cmeta["treatment_replicate_count"],
                "control_n": cmeta["control_replicate_count"],
                "gsm_pairing_exact_match": gsm_match,
                "traced_pb_to_gsm": ds in SC_PSEUDOBULK_DATASETS,
                "historical_git_sha": hist_git_sha,
                "effective_metadata_source": meta_source,
                "historical_engine": hist_engine,
                "historical_reconstruction_status": recon_status,
                "historically_reconstructed_formula": hist_formula,
                "reconstructed_design_formula": cmeta["design_formula"],
                "formula_consistent_with_history": formula_consistent,
                "directly_verified_execution_evidence": "; ".join(directly_verified),
                "unavailable_execution_evidence": "; ".join(unavailable_evidence),
                "design_status": cmeta["design_status"],
                "design_estimable": cmeta["design_estimable"],
                "de_genes_tested": de_info["genes_count"],
                "classification": classification,
                "limitations": "; ".join(limitations),
            })

        eq_p = v2_dir / "numerical_equivalence_report.json"
        if design_audit_only and eq_p.exists():
            eq_data = json.loads(eq_p.read_text(encoding="utf-8"))
            de_ver = eq_data["stage7b_verification"]
            reg_ver = eq_data["stage8a_verification"]
            ev_ver = eq_data.get("stage8d_verification")
            reg_rows_checked = reg_ver.get("all_rows_metadata_checked", 0)
            reg_meta_mismatches = reg_ver.get("metadata_mismatches", 0)
            ev_rows_checked = ev_ver.get("all_rows_metadata_checked", 0) if ev_ver else 0
            ev_meta_mismatches = ev_ver.get("metadata_mismatches", 0) if ev_ver else 0
            sha_de = eq_data["v2_sha256"]["deseq2_results.v2.csv"]
            sha_reg = eq_data["v2_sha256"]["condition_gene_response_registry.v2.csv"]
            sha_ev = eq_data["v2_sha256"].get("chemical_gene_pathway_evidence.v2.csv")
            de_v2 = v2_dir / "deseq2_results.v2.csv"
            reg_v2 = v2_dir / "condition_gene_response_registry.v2.csv"
            ev_v2 = v2_dir / "chemical_gene_pathway_evidence.v2.csv"
        else:
            # Verify metadata first; repair in-place only if any row mismatches canonical metadata
            de_v2 = v2_dir / "deseq2_results.v2.csv"
            reg_v2 = v2_dir / "condition_gene_response_registry.v2.csv"
            ev_v2 = v2_dir / "chemical_gene_pathway_evidence.v2.csv"
            ev_in = rdir / "chemical_gene_pathway_evidence.csv"

            reg_rows_checked, reg_meta_mismatches = _verify_all_rows_metadata(reg_v2, lookup, method, stat_type)
            if reg_meta_mismatches > 0:
                _repair_v2_metadata_columns(reg_v2, lookup, method, stat_type)
                reg_rows_checked, reg_meta_mismatches = _verify_all_rows_metadata(reg_v2, lookup, method, stat_type)

            ev_rows_checked, ev_meta_mismatches = _verify_all_rows_metadata(ev_v2, lookup, method, stat_type) if ev_v2.exists() else (0, 0)
            if ev_v2.exists() and ev_meta_mismatches > 0:
                _repair_v2_metadata_columns(ev_v2, lookup, method, stat_type)
                ev_rows_checked, ev_meta_mismatches = _verify_all_rows_metadata(ev_v2, lookup, method, stat_type)

            de_ver = _verify_csv_equivalence(
                de_in,
                de_v2,
                ["contrast_id", "canonical_gene_id"],
                ["base_mean", "log2_fold_change", "lfc_standard_error", "wald_statistic", "p_value", "adjusted_p_value_bh"],
            )
            reg_ver = _verify_csv_equivalence(
                rdir / "condition_gene_response_registry.csv",
                reg_v2,
                ["contrast_id", "canonical_ensembl_gene_id"],
                ["base_mean", "log2_fold_change", "log2_fold_change_se", "wald_statistic", "p_value", "adjusted_p_value"],
            )
            ev_ver = _verify_csv_equivalence(
                ev_in,
                ev_v2,
                ["contrast_id", "canonical_ensembl_gene_id", "pathway_id"],
                [
                    "base_mean",
                    "log2_fold_change",
                    "log2_fold_change_se",
                    "wald_statistic",
                    "p_value",
                    "adjusted_p_value",
                    "enrichment_score",
                    "pathway_normalized_enrichment_score",
                    "pathway_p_value",
                    "pathway_adjusted_p_value",
                ],
            ) if ev_in.exists() else None

            sha_de = _sha256(de_v2)
            sha_reg = _sha256(reg_v2)
            sha_ev = _sha256(ev_v2) if ev_v2.exists() else None

            eq_data = json.loads(eq_p.read_text(encoding="utf-8")) if eq_p.exists() else {}
            eq_data["stage7b_verification"] = de_ver
            eq_data["stage8a_verification"] = {**reg_ver, "all_rows_metadata_checked": reg_rows_checked, "metadata_mismatches": reg_meta_mismatches}
            eq_data["stage8d_verification"] = {**ev_ver, "all_rows_metadata_checked": ev_rows_checked, "metadata_mismatches": ev_meta_mismatches} if ev_ver else None
            eq_data["numerically_equivalent"] = bool(
                de_ver["passed"]
                and reg_ver["passed"]
                and reg_meta_mismatches == 0
                and (ev_ver is None or (ev_ver["passed"] and ev_meta_mismatches == 0))
            )
            eq_data["v2_sha256"] = {
                "deseq2_results.v2.csv": sha_de,
                "condition_gene_response_registry.v2.csv": sha_reg,
                "chemical_gene_pathway_evidence.v2.csv": sha_ev,
            }
            eq_p.write_text(json.dumps(eq_data, indent=2), encoding="utf-8")

        artifact_inventory.append({
            "dataset_id": ds,
            "run_id": run_id,
            "analysis_method": method,
            "stage7b_v2_path": f"outputs/repaired_v2/{run_id}/deseq2_results.v2.csv",
            "stage7b_rows": de_ver["rep_rows"],
            "stage7b_sha256": sha_de,
            "stage8a_v2_path": f"outputs/repaired_v2/{run_id}/condition_gene_response_registry.v2.csv",
            "stage8a_rows": reg_ver["rep_rows"],
            "stage8a_sha256": sha_reg,
            "stage8d_v2_path": f"outputs/repaired_v2/{run_id}/chemical_gene_pathway_evidence.v2.csv" if ev_v2.exists() else "",
            "stage8d_rows": ev_ver["rep_rows"] if ev_ver else 0,
            "stage8d_sha256": sha_ev or "",
            "numerically_equivalent_and_metadata_valid": eq_data["numerically_equivalent"],
        })

        dataset_summaries.append({
            "dataset_id": ds,
            "run_id": run_id,
            "analysis_method": method,
            "integrity_checker_valid": int_res.is_valid,
            "contrasts_count": len(de_contrasts),
            "classifications": dict(ds_class_counts),
            "reg_meta_mismatches": reg_meta_mismatches,
            "ev_meta_mismatches": ev_meta_mismatches,
            "numerically_equivalent": eq_data["numerically_equivalent"],
        })
        print(f"[OK] {ds}: contrasts={len(de_contrasts)} classes={dict(ds_class_counts)} meta_err=({reg_meta_mismatches},{ev_meta_mismatches})")

    out_audit_dir = REPO_ROOT / "docs" / "results" / "scientific_audit"
    out_audit_dir.mkdir(parents=True, exist_ok=True)
    (out_audit_dir / "historical_271_design_verification.json").write_text(
        json.dumps(
            {
                "total_datasets": len(dataset_summaries),
                "total_comparisons": len(comparison_records),
                "dataset_summaries": dataset_summaries,
                "stage8c_verifications": stage8c_verifications,
                "comparisons": comparison_records,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    with open(out_audit_dir / "historical_271_design_verification.csv", "w", encoding="utf-8", newline="") as cf:
        cw = csv.DictWriter(cf, fieldnames=list(comparison_records[0].keys()))
        cw.writeheader()
        cw.writerows(comparison_records)

    (out_audit_dir / "corrected_v2_artifact_inventory.json").write_text(
        json.dumps(artifact_inventory, indent=2), encoding="utf-8"
    )
    with open(out_audit_dir / "corrected_v2_artifact_inventory.csv", "w", encoding="utf-8", newline="") as af:
        aw = csv.DictWriter(af, fieldnames=list(artifact_inventory[0].keys()))
        aw.writeheader()
        aw.writerows(artifact_inventory)

    class_totals: dict[str, int] = defaultdict(int)
    for rec in comparison_records:
        class_totals[rec["classification"]] += 1
    print("\n=== FINAL 271-COMPARISON CLASSIFICATION TOTALS ===")
    print(dict(class_totals))
    print("Stage 8C expected vs completed:", sum(x["expected_contrasts"] for x in stage8c_verifications), "->", sum(x["completed_any_pathway_contrasts"] for x in stage8c_verifications))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify 26 datasets / 271 historical comparisons and v2 artifacts.")
    parser.add_argument("--design-audit-only", action="store_true", help="Reuse existing numerical_equivalence_report.json and regenerate historical design & Stage 8C audit.")
    args = parser.parse_args()
    main(design_audit_only=args.design_audit_only)
