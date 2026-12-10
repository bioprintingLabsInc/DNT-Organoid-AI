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
