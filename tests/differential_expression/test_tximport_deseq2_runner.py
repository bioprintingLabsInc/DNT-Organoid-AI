"""Tests for official Bioconductor tximport + DESeq2 runner."""

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

from src.differential_expression.tximport_deseq2_runner import (
    extract_salmon_tar_by_gsm,
    run_tximport_deseq2_for_contrast,
)
from src.pipeline.orchestrator import _get_cached_gene_reference


def _dummy_contrast() -> SimpleNamespace:
    return SimpleNamespace(
        contrast_id="c_txi_test",
        study_id="GSE_TXI",
        experiment_id="exp_1",
        cohort_id="cohort_1",
        relationship_id="rel_1",
        treatment_condition_id="cond_trt",
        matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM_T1", "GSM_T2"),
        control_sample_ids=("GSM_C1", "GSM_C2"),
        treatment_biological_replicate_ids=("rep_t1", "rep_t2"),
        control_biological_replicate_ids=("rep_c1", "rep_c2"),
        treatment_replicate_count=2,
        control_replicate_count=2,
        biological_source_ids=(),
        organoid_context_ids=(),
    )


def test_tximport_deseq2_runner_contract_and_na_preservation(tmp_path: Path, monkeypatch) -> None:
    """Verify run_tximport_deseq2_for_contrast passes expected files and preserves NA p-values."""
    from src.differential_expression import tximport_deseq2_runner as mod

    qfiles = {}
    for sid in ("GSM_C1", "GSM_C2", "GSM_T1", "GSM_T2"):
        p = tmp_path / f"{sid}.sf.gz"
        with gzip.open(p, "wt", encoding="utf-8") as f:
            f.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\nENST00000379236\t1000\t800\t10.0\t100.5\n")
        qfiles[sid] = p

    tx2g = tmp_path / "tx2g.tsv"
    tx2g.write_text("Transcript stable ID\tGene stable ID\nENST00000379236\tENSG00000186827\n", encoding="utf-8")
    fake_r = tmp_path / "run_tximport_deseq2.R"
    fake_r.write_text("# mock\n", encoding="utf-8")

    monkeypatch.setattr(mod, "resolve_r_binary", lambda _b: "Rscript")

    class _Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    def _fake_run(cmd, **_kwargs):
        out_json = Path(cmd[4])
        out_json.write_text(
            json.dumps(
                {
                    "status": "OK",
                    "method": "deseq2_tximport_wald",
                    "de_version": "deseq2_tximport_v1",
                    "r_version": "4.4.3",
                    "packages": {"tximport": "1.34.0", "DESeq2": "1.46.0"},
                    "counts_summary": {"total_genes_in_txi": 2, "evaluated_genes": 2},
                    "results": [
                        {
                            "gene_id": "ENSG00000186827",
                            "baseMean": 120.5,
                            "log2FoldChange": 1.25,
                            "lfcSE": 0.3,
                            "stat": 4.1,
                            "pvalue": 0.0001,
                            "padj": 0.0002,
                            "result_status": "OK",
                        },
                        {
                            "gene_id": "ENSG00000000003",
                            "baseMean": 12.0,
                            "log2FoldChange": -0.2,
                            "lfcSE": 0.5,
                            "stat": -0.4,
                            "pvalue": 0.68,
                            "padj": None,
                            "result_status": "LOW_COUNT",
                        },
                    ],
                }
            ),
            encoding="utf-8",
        )
        return _Proc()

    monkeypatch.setattr(mod.subprocess, "run", _fake_run)

    cr, meta = run_tximport_deseq2_for_contrast(
        contrast=_dummy_contrast(),
        sample_quant_files=qfiles,
        sample_metadata=[
            {"sample_id": s, "biological_replicate_id": f"r_{s}"} for s in qfiles
        ],
        gene_reference=_get_cached_gene_reference(),
        tx2gene_path=tx2g,
        r_script_path=fake_r,
    )
    assert cr.de_version == "deseq2_tximport_v1"
    assert len(cr.gene_results) == 2
    assert cr.gene_results[0].approved_symbol == "TNFRSF4"
    assert cr.gene_results[1].adjusted_p_value_bh is None
    assert cr.gene_results[1].result_status == "LOW_COUNT"
    assert meta["packages"]["tximport"] == "1.34.0"


def test_real_r_tximport_and_deseq2_available() -> None:
    """Verify official Bioconductor tximport + DESeq2 load cleanly in host R environment."""
    import subprocess
    from src.normalization.r_bridge import resolve_r_binary

    r_bin = resolve_r_binary(r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe")
    assert r_bin is not None
    proc = subprocess.run(
        [r_bin, "-e", "library(tximport); library(DESeq2); cat(as.character(packageVersion('tximport')), as.character(packageVersion('DESeq2')))"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0
    assert "1.34.0" in proc.stdout or len(proc.stdout.strip().split()) == 2


def test_tximport_deseq2_runner_blocks_ineligible_and_omits_b1_s1_defaults(
    tmp_path: Path, monkeypatch
) -> None:
    """Verify DesignResolver eligibility gate blocks n=1 contrasts and B1/S1 defaults are removed."""
    import csv
    import pytest
    from src.differential_expression import tximport_deseq2_runner as mod

    called = {"count": 0}
    monkeypatch.setattr(mod, "resolve_r_binary", lambda _b: "Rscript")

    def _fail_if_called(*_args, **_kwargs):
        called["count"] += 1
        raise AssertionError("subprocess.run should not be called for blocked contrast")

    monkeypatch.setattr(mod.subprocess, "run", _fail_if_called)

    blocked_contrast = SimpleNamespace(
        contrast_id="c_blocked",
        study_id="GSE_TXI",
        experiment_id="exp_1",
        cohort_id="cohort_1",
        relationship_id="rel_blocked",
        treatment_condition_id="cond_trt",
        matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM_T1",),
        control_sample_ids=("GSM_C1", "GSM_C2"),
        treatment_biological_replicate_ids=("rep_t1",),
        control_biological_replicate_ids=("rep_c1", "rep_c2"),
        treatment_replicate_count=1,
        control_replicate_count=2,
        biological_source_ids=(),
        organoid_context_ids=(),
    )
    qfiles = {}
    for sid in ("GSM_C1", "GSM_C2", "GSM_T1", "GSM_T2"):
        p = tmp_path / f"{sid}.sf.gz"
        with gzip.open(p, "wt", encoding="utf-8") as f:
            f.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\nENST00000379236\t1000\t800\t10.0\t100.5\n")
        qfiles[sid] = p

    tx2g = tmp_path / "tx2g.tsv"
    tx2g.write_text("Transcript stable ID\tGene stable ID\nENST00000379236\tENSG00000186827\n", encoding="utf-8")
    fake_r = tmp_path / "run_tximport_deseq2.R"
    fake_r.write_text("# mock\n", encoding="utf-8")

    with pytest.raises(RuntimeError, match="blocked by DesignResolver"):
        run_tximport_deseq2_for_contrast(
            contrast=blocked_contrast,
            sample_quant_files={k: qfiles[k] for k in ("GSM_C1", "GSM_C2", "GSM_T1")},
            sample_metadata=[{"sample_id": s, "biological_replicate_id": f"r_{s}"} for s in ("GSM_C1", "GSM_C2", "GSM_T1")],
            gene_reference=_get_cached_gene_reference(),
            tx2gene_path=tx2g,
            r_script_path=fake_r,
        )
    assert called["count"] == 0

    observed_rows = []

    class _Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    def _capture_samples(cmd, **_kwargs):
        samples_tsv = Path(cmd[2])
        with samples_tsv.open("r", encoding="utf-8") as f:
            observed_rows.extend(list(csv.DictReader(f, delimiter="\t")))
        Path(cmd[4]).write_text(
            json.dumps(
                {
                    "status": "OK",
                    "method": "deseq2_tximport_wald",
                    "de_version": "deseq2_tximport_v1",
                    "r_version": "4.4.3",
                    "packages": {"tximport": "1.34.0", "DESeq2": "1.46.0"},
                    "counts_summary": {"total_genes_in_txi": 1, "evaluated_genes": 1},
                    "results": [],
                }
            ),
            encoding="utf-8",
        )
        return _Proc()

    monkeypatch.setattr(mod.subprocess, "run", _capture_samples)
    run_tximport_deseq2_for_contrast(
        contrast=_dummy_contrast(),
        sample_quant_files=qfiles,
        sample_metadata=[{"sample_id": s, "biological_replicate_id": f"r_{s}"} for s in qfiles],
        gene_reference=_get_cached_gene_reference(),
        tx2gene_path=tx2g,
        r_script_path=fake_r,
    )
    assert len(observed_rows) == 4
    assert all(r["batch"] == "" and r["biological_source"] == "" for r in observed_rows)


def test_stage8a_status_record_propagates_qc_failure() -> None:
    """Verify Stage 8A QC failure cannot be reported as PASSED."""
    from scripts.validation.run_gse222509_tximport_pipeline import build_stage8a_status_record

    failed = build_stage8a_status_record(24950, SimpleNamespace(is_valid=False))
    assert failed["status"] == "FAILED"
    assert failed["is_qc_valid"] is False
    assert failed["total_records"] == 24950

    passed = build_stage8a_status_record(24950, SimpleNamespace(is_valid=True))
    assert passed["status"] == "PASSED"
    assert passed["is_qc_valid"] is True


def test_r_tximport_rejects_ambiguous_tx2gene_and_audits_verified(tmp_path: Path) -> None:
    """Verify R script rejects duplicate/ambiguous tx2gene mappings and audit artifacts exist."""
    import subprocess
    from src.normalization.r_bridge import resolve_r_binary

    r_bin = resolve_r_binary(r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe")
    assert r_bin is not None

    samples_tsv = tmp_path / "samples.tsv"
    q_lines = ["sample_id\tcondition\tquant_file\tbatch\tbiological_source"]
    for sid, cond in [("C1", "control"), ("C2", "control"), ("T1", "treatment"), ("T2", "treatment")]:
        qf = tmp_path / f"{sid}.sf"
        qf.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\nENST00000379236.1\t1000\t800\t10\t100\n", encoding="utf-8")
        q_lines.append(f"{sid}\t{cond}\t{qf}\t\t")
    samples_tsv.write_text("\n".join(q_lines) + "\n", encoding="utf-8")

    ambig_tx2g = tmp_path / "ambig_tx2g.tsv"
    ambig_tx2g.write_text(
        "Transcript stable ID\tGene stable ID\n"
        "ENST00000379236\tENSG00000186827\n"
        "ENST00000379236\tENSG00000000003\n",
        encoding="utf-8",
    )
    out_json = tmp_path / "out.json"
    proc = subprocess.run(
        [r_bin, "scripts/r/run_tximport_deseq2.R", str(samples_tsv), str(ambig_tx2g), "~ condition", str(out_json)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode != 0
    assert "Ambiguous" in proc.stderr or "duplicated" in proc.stderr.lower()

    audit = json.loads(Path("docs/results/scientific_audit/evidence/gse222509_6sample_tx2gene_audit.json").read_text(encoding="utf-8"))
    assert audit["ambiguous_tx_in_reference"] == 0
    assert len(audit["per_sample"]) == 6
    assert all(row["coverage_pct"] == 100.0 for row in audit["per_sample"].values())

    supersession = json.loads(Path("docs/results/scientific_audit/evidence/gse222509_supersession_record.json").read_text(encoding="utf-8"))
    assert supersession["active_governed_run_id"] == "RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d"
    assert supersession["acceptance_decision"] == "CORRECTION_REQUIRED"
    assert supersession["universal_orchestrator_integrated"] is False
