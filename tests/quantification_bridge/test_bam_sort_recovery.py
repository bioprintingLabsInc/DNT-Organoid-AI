"""Tests for permanent BAM sorting, unsorted BAM Drive recovery, and backward-compatible checkpoints."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from src.quantification_bridge.colab_recovery import (
    load_sample_checkpoint,
    preserve_unsorted_bam_to_drive,
    recover_trimmed_fastqs_from_drive,
    recover_unsorted_bam_from_drive,
    save_sample_checkpoint,
    sha256_file,
    sort_bam_with_checkpoint,
    verify_sample_complete,
)


def test_backward_compatibility_with_12_completed_checkpoints(tmp_path: Path) -> None:
    """Existing 12 completed sample checkpoints (fastp, star_align, samtools_index, rseqc) remain valid."""
    drive_root = tmp_path / "gse210682"
    for sub in ("fastp", "fastq_trimmed", "star", "rseqc", "checkpoints"):
        (drive_root / sub).mkdir(parents=True, exist_ok=True)

    gsm = "GSM6435454"
    f_json = drive_root / "fastp" / f"{gsm}_fastp.json"
    f_tr1 = drive_root / "fastq_trimmed" / f"{gsm}_trimmed_R1.fastq.gz"
    f_tr2 = drive_root / "fastq_trimmed" / f"{gsm}_trimmed_R2.fastq.gz"
    f_bam = drive_root / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam"
    f_log = drive_root / "star" / f"{gsm}_Log.final.out"
    f_bai = drive_root / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam.bai"
    f_rsq = drive_root / "rseqc" / f"{gsm}_rseqc.json"
    for p in (f_json, f_tr1, f_tr2, f_bam, f_log, f_bai, f_rsq):
        p.write_bytes(b"valid-content-" + p.name.encode("utf-8"))

    ckpt_path = drive_root / "checkpoints" / f"{gsm}.json"
    ckpt = {
        "gsm_accession": gsm,
        "ops": {
            "fastp": {"status": "done", "files": {str(p): {"size_bytes": p.stat().st_size, "sha256": sha256_file(p)} for p in (f_json, f_tr1, f_tr2)}},
            "star_align": {"status": "done", "files": {str(p): {"size_bytes": p.stat().st_size, "sha256": sha256_file(p)} for p in (f_bam, f_log)}},
            "samtools_index": {"status": "done", "files": {str(f_bai): {"size_bytes": f_bai.stat().st_size, "sha256": sha256_file(f_bai)}}},
            "rseqc": {"status": "done", "files": {str(f_rsq): {"size_bytes": f_rsq.stat().st_size, "sha256": sha256_file(f_rsq)}}},
        },
    }
    save_sample_checkpoint(ckpt_path, ckpt)

    assert verify_sample_complete(
        ckpt,
        {
            "fastp": [f_json, f_tr1, f_tr2],
            "star_align": [f_bam, f_log],
            "samtools_index": [f_bai],
            "rseqc": [f_rsq],
        },
        drive_root=drive_root,
        verify_hash=True,
        bam_check_fn=lambda _: True,
    )


def test_unsorted_bam_preservation_and_interrupted_sort_recovery(tmp_path: Path) -> None:
    """Unsorted BAM survives interrupted sort & runtime reset without repeating STAR alignment."""
    drive_root = tmp_path / "drive_gse210682"
    work_dir = tmp_path / "work"
    for p in (drive_root / "star_unsorted", drive_root / "star", drive_root / "checkpoints", work_dir):
        p.mkdir(parents=True, exist_ok=True)

    gsm = "GSM6435455"
    ckpt_path = drive_root / "checkpoints" / f"{gsm}.json"
    ckpt = load_sample_checkpoint(ckpt_path, gsm)

    # 1. Preserve unsorted BAM & Log.final.out immediately after STAR
    l_unsorted = work_dir / f"{gsm}_Aligned.out.bam"
    l_log = work_dir / f"{gsm}_Log.final.out"
    l_unsorted.write_bytes(b"BAM\x01unsorted-payload")
    l_log.write_text("Uniquely mapped reads % |\t94.40%\n", encoding="utf-8")

    d_unsorted = drive_root / "star_unsorted" / f"{gsm}_Aligned.out.bam"
    d_unsorted_log = drive_root / "star_unsorted" / f"{gsm}_Log.final.out"
    preserve_unsorted_bam_to_drive(
        l_unsorted, l_log, d_unsorted, d_unsorted_log,
        ckpt=ckpt, ckpt_path=ckpt_path, drive_root=drive_root,
        bam_check_fn=lambda _: True,
    )
    assert "star_align_unsorted" in ckpt["ops"]
    assert d_unsorted.is_file() and d_unsorted_log.is_file()

    # 2. Simulate failed samtools sort -> records failed bam_sort log without losing Drive unsorted BAM
    l_sorted = work_dir / f"{gsm}_Aligned.sortedByCoord.out.bam"
    d_sorted = drive_root / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam"
    d_sorted_log = drive_root / "star" / f"{gsm}_Log.final.out"

    def _failing_runner(cmd):
        if "sort" in cmd:
            return SimpleNamespace(returncode=1, stdout="", stderr="bgzf_close error")
        return SimpleNamespace(returncode=0, stdout="samtools 1.25", stderr="")

    with pytest.raises(RuntimeError, match="samtools sort failed"):
        sort_bam_with_checkpoint(
            l_unsorted, l_sorted, l_log, work_dir / "sort_tmp",
            threads=4, mem="2G", ckpt=ckpt, ckpt_path=ckpt_path,
            drive_sorted_bam=d_sorted, drive_log_final=d_sorted_log,
            drive_root=drive_root, runner=_failing_runner, bam_check_fn=lambda _: True,
        )
    assert ckpt["ops"]["bam_sort"]["status"] == "failed"
    assert "bgzf_close error" in ckpt["ops"]["bam_sort"]["stderr"]

    # 3. Simulate Colab runtime restart (delete local files) -> recover unsorted BAM & retry sort
    l_unsorted.unlink()
    l_log.unlink()
    recovered = recover_unsorted_bam_from_drive(
        ckpt, d_unsorted, d_unsorted_log, l_unsorted, l_log,
        drive_root=drive_root, verify_hash=True, bam_check_fn=lambda _: True,
    )
    assert recovered is True
    assert l_unsorted.is_file() and l_log.is_file()

    def _passing_runner(cmd):
        if "sort" in cmd:
            assert "-T" in cmd
            out_idx = cmd.index("-o") + 1
            Path(cmd[out_idx]).write_bytes(b"BAM\x01sorted-payload")
            return SimpleNamespace(returncode=0, stdout="sorted ok", stderr="")
        return SimpleNamespace(returncode=0, stdout="samtools 1.25", stderr="")

    res = sort_bam_with_checkpoint(
        l_unsorted, l_sorted, l_log, work_dir / "sort_tmp",
        threads=4, mem="2G", ckpt=ckpt, ckpt_path=ckpt_path,
        drive_sorted_bam=d_sorted, drive_log_final=d_sorted_log,
        drive_root=drive_root, runner=_passing_runner, bam_check_fn=lambda _: True,
    )
    assert res["sort_log"]["returncode"] == 0
    assert ckpt["ops"]["bam_sort"]["status"] == "done"
    assert ckpt["ops"]["star_align"]["status"] == "done"
    assert d_sorted.is_file() and d_unsorted.is_file()  # intermediate preserved


def test_gsm6435455_resumes_directly_from_verified_trimmed_fastqs(tmp_path: Path) -> None:
    """GSM6435455 with verified trimmed FASTQs in Drive recovers them without repeating fastp."""
    drive_root = tmp_path / "gse210682"
    (drive_root / "fastq_trimmed").mkdir(parents=True, exist_ok=True)
    (drive_root / "fastp").mkdir(parents=True, exist_ok=True)
    (drive_root / "checkpoints").mkdir(parents=True, exist_ok=True)

    gsm = "GSM6435455"
    d_tr1 = drive_root / "fastq_trimmed" / f"{gsm}_trimmed_R1.fastq.gz"
    d_tr2 = drive_root / "fastq_trimmed" / f"{gsm}_trimmed_R2.fastq.gz"
    d_fjson = drive_root / "fastp" / f"{gsm}_fastp.json"
    d_tr1.write_bytes(b"trimmed-r1")
    d_tr2.write_bytes(b"trimmed-r2")
    d_fjson.write_text('{"summary": {"after_filtering": {"total_reads": 100}}}', encoding="utf-8")

    ckpt_path = drive_root / "checkpoints" / f"{gsm}.json"
    ckpt = {
        "gsm_accession": gsm,
        "ops": {
            "fastp": {
                "status": "done",
                "files": {
                    str(d_fjson): {"size_bytes": d_fjson.stat().st_size, "sha256": sha256_file(d_fjson)},
                    str(d_tr1): {"size_bytes": d_tr1.stat().st_size, "sha256": sha256_file(d_tr1)},
                    str(d_tr2): {"size_bytes": d_tr2.stat().st_size, "sha256": sha256_file(d_tr2)},
                },
            }
        },
    }
    save_sample_checkpoint(ckpt_path, ckpt)

    l_tr1 = tmp_path / "local" / f"{gsm}_trimmed_R1.fastq.gz"
    l_tr2 = tmp_path / "local" / f"{gsm}_trimmed_R2.fastq.gz"
    assert recover_trimmed_fastqs_from_drive(
        ckpt=ckpt,
        drive_root=drive_root,
        local_trimmed_r1=l_tr1,
        local_trimmed_r2=l_tr2,
        sample_id=gsm,
        ckpt_path=ckpt_path,
        verify_hash=True,
    )
    assert l_tr1.read_bytes() == b"trimmed-r1"
    assert l_tr2.read_bytes() == b"trimmed-r2"
