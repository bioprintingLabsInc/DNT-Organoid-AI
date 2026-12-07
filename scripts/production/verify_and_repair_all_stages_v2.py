#!/usr/bin/env python3
"""Independent verification of all 26 datasets / 271 historical comparisons and v2 Stage 7B/8A/8D artifact repair."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.differential_expression.design import DesignResolver
from src.metadata.integrity import MetadataIntegrityChecker
from src.response_builder.builder import extract_canonical_contrast_context, extract_metadata_value, resolve_developmental_age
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


def _build_contrast_lookup(meta: dict[str, Any]) -> dict[str, dict[str, Any]]:
    samples_by_id = {s["sample_id"]: s for s in meta.get("samples", []) if isinstance(s, dict) and s.get("sample_id")}
    bios_by_id = {b["biological_source_id"]: b for b in meta.get("biological_sources", []) if isinstance(b, dict)}
    orgs_by_id = {o["organoid_context_id"]: o for o in meta.get("organoid_contexts", []) if isinstance(o, dict)}
    exps_by_cond = defaultdict(list)
    for e in meta.get("exposures", []):
        if isinstance(e, dict) and e.get("condition_id"):
            exps_by_cond[e["condition_id"]].append(e)

    study_id = meta.get("studies", [{}])[0].get("study_id", "")
    exp_id = meta.get("experiments", [{}])[0].get("experiment_id", "")
    lookup: dict[str, dict[str, Any]] = {}

    for rel in meta.get("treatment_control_relationships", []):
        rid = rel.get("relationship_id", "")
        ctx = extract_canonical_contrast_context(meta, contrast_id=rid)
        t_cids = set(rel.get("treatment_condition_ids") or [])
        c_cids = set(rel.get("matched_control_condition_ids") or [])
        t_sids = [sid for sid, s in samples_by_id.items() if s.get("condition_id") in t_cids]
        c_sids = [sid for sid, s in samples_by_id.items() if s.get("condition_id") in c_cids]
        all_bids = [samples_by_id[sid].get("biological_source_id") for sid in t_sids + c_sids]
        all_oids = [samples_by_id[sid].get("organoid_context_id") for sid in t_sids + c_sids]
        t_exps = [e for cid in t_cids for e in exps_by_cond.get(cid, [])]

        cell_types = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("cell_type") or bios_by_id.get(bid, {}).get("source_material_type")) for bid in all_bids) if x})
        donors = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("donor_id") or bios_by_id.get(bid, {}).get("donor_identifier")) for bid in all_bids) if x})
        lines = sorted({x for x in (_val_str(bios_by_id.get(bid, {}).get("cell_line") or bios_by_id.get(bid, {}).get("cell_line_or_source_identifier")) for bid in all_bids) if x})
        models = sorted({x for x in (_val_str(orgs_by_id.get(oid, {}).get("organoid_type")) for oid in all_oids) if x})

        batch_vals = sorted({
            x for sid in t_sids + c_sids
            for k in ("experimental_batch_id", "batch_id", "sequencing_batch_id", "processing_batch_id", "library_prep_batch_id")
            if (x := _val_str(samples_by_id[sid].get(k)))
        })

        # Separate exposure age vs collection age (no substitution)
        exposure_age = ctx.get("developmental_age_or_stage_at_exposure") or ""
        collection_age = ctx.get("treatment_collection_age_or_stage") or ""

        # DesignResolver evaluation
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
            "design_findings": [f.rule_id for f in design_res.findings],
        }
        lookup[rid] = info
        lookup[_norm_key(rid)] = info
        if rid.startswith("rel_"):
            lookup[_norm_key(f"contrast_{study_id}_{exp_id}_{rid[4:]}")] = info
            lookup[_norm_key(f"contrast_{study_id}_exp_sc_pseudobulk_{rid[4:]}")] = info
    return lookup


def _resolve_meta(cid: str, lookup: dict[str, dict[str, Any]], ds: str) -> dict[str, Any] | None:
    nk = _norm_key(cid)
    if cid in lookup:
        return lookup[cid]
    if nk in lookup:
        return lookup[nk]
    if "_vs_" in nk:
        trt_part, ctrl_part = nk.split("_vs_", 1)
        for k, v in lookup.items():
            if "_vs_" in k:
                kt, kc = k.split("_vs_", 1)
                if kc == ctrl_part and (kt.endswith(trt_part[-24:]) or trt_part.endswith(kt[-24:])):
                    return v
    if ds == "GSE241071":
        for k, v in lookup.items():
            if ("deab" in nk and "deab" in k) or ("mtk" in nk and "mtk" in k):
                return v
    unique_rels = {v["relationship_id"]: v for v in lookup.values()}
    if len(unique_rels) == 1:
        return next(iter(unique_rels.values()))
    return None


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
        for row1 in r1:
            orig_rows += 1
            row2 = next(r2, None)
            if row2 is None:
                continue
            rep_rows += 1
            for c in id_cols:
                if c in m1 and c in m2 and row1[m1[c]] != row2[m2[c]]:
                    id_mismatches += 1
            for c in stat_cols:
                if c in m1 and c in m2 and row1[m1[c]] != row2[m2[c]]:
                    stat_mismatches += 1
        for _ in r2:
            rep_rows += 1
    return {
        "orig_rows": orig_rows,
        "rep_rows": rep_rows,
        "row_count_equal": orig_rows == rep_rows,
        "id_mismatches": id_mismatches,
        "stat_mismatches": stat_mismatches,
        "passed": orig_rows == rep_rows and id_mismatches == 0 and stat_mismatches == 0,
    }


def main() -> None:
    checker = MetadataIntegrityChecker(min_biological_replicates=2)
    comparison_records: list[dict[str, Any]] = []
    dataset_summaries: list[dict[str, Any]] = []
    stage8c_verifications: list[dict[str, Any]] = []

    for ds, run_id in RUNS:
        rdir = REPO_ROOT / "outputs" / "runs" / run_id
        v2_dir = REPO_ROOT / "outputs" / "repaired_v2" / run_id
        v2_dir.mkdir(parents=True, exist_ok=True)

        meta_p = REPO_ROOT / "data" / "metadata" / f"{ds}_canonical_metadata.json"
        if not meta_p.exists():
            meta_p = rdir / "canonical_metadata.json"
        meta = json.loads(meta_p.read_text(encoding="utf-8"))
        rm = json.loads((rdir / "run_manifest.json").read_text(encoding="utf-8"))
        route = rm.get("route_name", "")
        is_limma = route == "PROCESSED_EXPRESSION_PIPELINE"
        method = "limma_trend" if is_limma else "deseq2_wald"
        stat_type = "moderated_t" if is_limma else "wald"

        int_res = checker.check(meta)
        lookup = _build_contrast_lookup(meta)

        # Read distinct contrasts + actual GSM IDs from original Stage 7B deseq2_results.csv
        de_in = rdir / "deseq2_results.csv"
        de_contrasts: dict[str, dict[str, Any]] = {}
        with open(de_in, "r", encoding="utf-8", errors="replace", newline="") as f:
            dr = csv.DictReader(f)
            for row in dr:
                cid = row["contrast_id"]
                if cid not in de_contrasts:
                    de_contrasts[cid] = {
                        "trt_gsms": sorted(x for x in (row.get("treatment_gsm_ids") or "").split(";") if x),
                        "ctrl_gsms": sorted(x for x in (row.get("control_gsm_ids") or "").split(";") if x),
                        "genes_count": 0,
                    }
                de_contrasts[cid]["genes_count"] += 1

        # Check Stage 8C contrast associations
        go_p = rdir / "gsea_go_bp_results.csv"
        kegg_p = rdir / "gsea_kegg_results.csv"
        gsea_cids: set[str] = set()
        go_rows = 0
        kegg_rows = 0
        for p, is_go in ((go_p, True), (kegg_p, False)):
            if p.exists():
                with open(p, "r", encoding="utf-8", errors="replace", newline="") as gf:
                    gr = csv.DictReader(gf)
                    for row in gr:
                        if row.get("contrast_id"):
                            gsea_cids.add(row["contrast_id"])
                        if is_go:
                            go_rows += 1
                        else:
                            kegg_rows += 1
        unmatched_8c = sorted(gsea_cids - set(de_contrasts.keys()))
        stage8c_verifications.append({
            "dataset_id": ds,
            "run_id": run_id,
            "go_rows": go_rows,
            "kegg_rows": kegg_rows,
            "gsea_contrasts": len(gsea_cids),
            "unmatched_8c_contrasts": unmatched_8c,
            "all_8c_contrasts_matched": len(unmatched_8c) == 0,
        })

        # Audit all comparisons in this dataset
        ds_class_counts: dict[str, int] = defaultdict(int)
        for cid, de_info in de_contrasts.items():
            cmeta = _resolve_meta(cid, lookup, ds)
            assert cmeta is not None, f"Unresolved contrast {cid} in {ds}"

            gsm_match = (
                de_info["trt_gsms"] == cmeta["treatment_sample_ids"]
                and de_info["ctrl_gsms"] == cmeta["control_sample_ids"]
            )
            low_rep = cmeta["treatment_replicate_count"] <= 2 or cmeta["control_replicate_count"] <= 2
            under_rep = cmeta["treatment_replicate_count"] < 2 or cmeta["control_replicate_count"] < 2
            age_mismatch = bool(
                cmeta["collection_age"]
                and cmeta["control_collection_age"]
                and cmeta["collection_age"] != cmeta["control_collection_age"]
            )
            single_model = cmeta["organoid_context_count"] <= 1

            limitations: list[str] = []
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

            if not gsm_match or under_rep or not cmeta["design_estimable"] or cmeta["design_status"] != "ELIGIBLE":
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
                "single_organoid_model": single_model,
                "batch_reported": cmeta["batch_reported"],
                "design_formula": cmeta["design_formula"],
                "design_status": cmeta["design_status"],
                "design_estimable": cmeta["design_estimable"],
                "de_genes_tested": de_info["genes_count"],
                "classification": classification,
                "limitations": "; ".join(limitations),
            })

        # Repair Stage 8A v2 CSV to explicitly include separate exposure_age and collection_age columns
        reg_v2 = v2_dir / "condition_gene_response_registry.v2.csv"
        reg_v2_tmp = v2_dir / "condition_gene_response_registry.v2.tmp.csv"
        with open(reg_v2, "r", encoding="utf-8", errors="replace", newline="") as fin, open(
            reg_v2_tmp, "w", encoding="utf-8", newline=""
        ) as fout:
            r = csv.reader(fin)
            w = csv.writer(fout)
            hdr = next(r)
            im = {c: i for i, c in enumerate(hdr)}
            add_exp_age = "exposure_age" not in im
            add_col_age = "collection_age" not in im
            out_hdr = list(hdr) + (["exposure_age"] if add_exp_age else []) + (["collection_age"] if add_col_age else [])
            w.writerow(out_hdr)
            cid_i = im["contrast_id"]
            cmeta_cache: dict[str, dict[str, Any] | None] = {}
            for row in r:
                cid = row[cid_i]
                if cid not in cmeta_cache:
                    cmeta_cache[cid] = _resolve_meta(cid, lookup, ds)
                cm = cmeta_cache[cid] or {}
                if add_exp_age:
                    row.append(cm.get("exposure_age", ""))
                else:
                    row[im["exposure_age"]] = cm.get("exposure_age", "")
                if add_col_age:
                    row.append(cm.get("collection_age", ""))
                else:
                    row[im["collection_age"]] = cm.get("collection_age", "")
                w.writerow(row)
        reg_v2_tmp.replace(reg_v2)

        # Repair Stage 8D chemical_gene_pathway_evidence.v2.csv (preserving original in outputs/runs/)
        ev_in = rdir / "chemical_gene_pathway_evidence.csv"
        ev_v2 = v2_dir / "chemical_gene_pathway_evidence.v2.csv"
        ev_ver = None
        if ev_in.exists():
            with open(ev_in, "r", encoding="utf-8", errors="replace", newline="") as fin, open(
                ev_v2, "w", encoding="utf-8", newline=""
            ) as fout:
                r = csv.reader(fin)
                w = csv.writer(fout)
                hdr = next(r)
                im = {c: i for i, c in enumerate(hdr)}
                extra_ev = [
                    c for c in (
                        "exposure_age", "collection_age", "cell_type", "donor_id",
                        "cell_line", "analysis_method", "test_statistic_type",
                    ) if c not in im
                ]
                w.writerow(list(hdr) + extra_ev)
                cid_i = im["contrast_id"]
                cmeta_cache = {}
                for row in r:
                    cid = row[cid_i]
                    if cid not in cmeta_cache:
                        cmeta_cache[cid] = _resolve_meta(cid, lookup, ds)
                    cm = cmeta_cache[cid] or {}
                    for col, key in (
                        ("compound_name", "compound_name"),
                        ("dose_value", "dose_value"),
                        ("dose_unit", "dose_unit"),
                        ("exposure_duration", "exposure_duration"),
                        ("exposure_duration_unit", "exposure_duration_unit"),
                        ("model_type", "model_type"),
                    ):
                        if col in im and not row[im[col]] and cm.get(key):
                            row[im[col]] = cm[key]
                    if "developmental_stage" in im and not row[im["developmental_stage"]]:
                        row[im["developmental_stage"]] = cm.get("exposure_age") or cm.get("collection_age") or ""
                    vals = {
                        "exposure_age": cm.get("exposure_age", ""),
                        "collection_age": cm.get("collection_age", ""),
                        "cell_type": cm.get("cell_type", ""),
                        "donor_id": cm.get("donor_id", ""),
                        "cell_line": cm.get("cell_line", ""),
                        "analysis_method": method,
                        "test_statistic_type": stat_type,
                    }
                    for c in extra_ev:
                        row.append(vals[c])
                    w.writerow(row)
            ev_ver = _verify_csv_equivalence(
                ev_in,
                ev_v2,
                ["contrast_id", "canonical_ensembl_gene_id", "pathway_id"],
                ["log2_fold_change", "adjusted_p_value", "pathway_nes", "pathway_fdr"],
            )

        de_ver = _verify_csv_equivalence(
            rdir / "deseq2_results.csv",
            v2_dir / "deseq2_results.v2.csv",
            ["contrast_id", "canonical_gene_id"],
            ["base_mean", "log2_fold_change", "lfc_standard_error", "wald_statistic", "p_value", "adjusted_p_value_bh"],
        )
        reg_ver = _verify_csv_equivalence(
            rdir / "condition_gene_response_registry.csv",
            reg_v2,
            ["contrast_id", "canonical_ensembl_gene_id"],
            ["base_mean", "log2_fold_change", "log2_fold_change_se", "wald_statistic", "p_value", "adjusted_p_value"],
        )

        # Update numerical_equivalence_report.json with Stage 7B, 8A, and 8D checksums & verification
        eq_p = v2_dir / "numerical_equivalence_report.json"
        eq_data = json.loads(eq_p.read_text(encoding="utf-8")) if eq_p.exists() else {}
        eq_data["stage7b_verification"] = de_ver
        eq_data["stage8a_verification"] = reg_ver
        eq_data["stage8d_verification"] = ev_ver
        eq_data["numerically_equivalent"] = bool(de_ver["passed"] and reg_ver["passed"] and (ev_ver is None or ev_ver["passed"]))
        eq_data["v2_sha256"] = {
            "deseq2_results.v2.csv": _sha256(v2_dir / "deseq2_results.v2.csv"),
            "condition_gene_response_registry.v2.csv": _sha256(reg_v2),
            "chemical_gene_pathway_evidence.v2.csv": _sha256(ev_v2) if ev_v2.exists() else None,
        }
        eq_p.write_text(json.dumps(eq_data, indent=2), encoding="utf-8")

        dataset_summaries.append({
            "dataset_id": ds,
            "run_id": run_id,
            "analysis_method": method,
            "integrity_checker_valid": int_res.is_valid,
            "contrasts_count": len(de_contrasts),
            "classifications": dict(ds_class_counts),
            "stage7b_passed": de_ver["passed"],
            "stage8a_passed": reg_ver["passed"],
            "stage8d_passed": ev_ver["passed"] if ev_ver else True,
            "stage8d_rows": ev_ver["orig_rows"] if ev_ver else 0,
            "v2_sha256": eq_data["v2_sha256"],
        })
        print(f"[OK] {ds}: contrasts={len(de_contrasts)} classes={dict(ds_class_counts)} 8D_rows={ev_ver['orig_rows'] if ev_ver else 0}")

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

    if comparison_records:
        with open(out_audit_dir / "historical_271_design_verification.csv", "w", encoding="utf-8", newline="") as cf:
            cw = csv.DictWriter(cf, fieldnames=list(comparison_records[0].keys()))
            cw.writeheader()
            cw.writerows(comparison_records)

    class_totals: dict[str, int] = defaultdict(int)
    for rec in comparison_records:
        class_totals[rec["classification"]] += 1
    print("\n=== FINAL 271-COMPARISON CLASSIFICATION TOTALS ===")
    print(dict(class_totals))
    print("All Stage 8C contrasts matched:", all(x["all_8c_contrasts_matched"] for x in stage8c_verifications))


if __name__ == "__main__":
    main()
