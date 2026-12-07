"""Comprehensive tests for permanent Colab crash-recovery, production checkpoint schema, and edge cases."""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

from src.quantification_bridge.colab_recovery import (
    STAR_REQUIRED_INDEX_FILES,
    atomic_copy_to_drive,
    atomic_write_json,
    check_drive_storage_capacity,
    load_sample_checkpoint,
    preflight_system_check,
    preserve_trimmed_fastqs_to_drive,
    recover_trimmed_fastqs_from_drive,
    save_sample_checkpoint,
    sha256_file,
    verify_drive_op,
    verify_sample_complete,
    verify_star_index_integrity,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def _make_mock_tools_dir(bin_dir: Path) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    for name in ("fastp", "STAR", "samtools", "featureCounts", "infer_experiment.py"):
        if os.name == "nt":
            target = bin_dir / f"{name}.bat"
            target.write_text("@echo off\r\necho mock %0\r\n", encoding="utf-8")
        else:
            target = bin_dir / name
            target.write_text("#!/bin/sh\necho mock $0\n", encoding="utf-8")
            target.chmod(0o755)


def _write_gz_fastq(path: Path, header: str = "@READ1", seq: str = "ACGTACGT") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write(f"{header}\n{seq}\n+\n{'I' * len(seq)}\n")


def test_preflight_checks_available_ram_and_drive_capacity(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    _make_mock_tools_dir(bin_dir)

    ok_res = preflight_system_check(
        work_path=tmp_path / "work",
        min_ram_gb=32.0,
        min_avail_ram_gb=28.0,
        min_disk_gb=10.0,
        required_tools=["fastp", "STAR", "samtools", "featureCounts", "infer_experiment.py"],
        search_dirs=[bin_dir],
        strict=True,
        ram_total_gb_override=75.0,
        ram_avail_gb_override=60.0,
        disk_free_gb_override=120.0,
    )
    assert ok_res["ok"] is True
    assert ok_res["ram_available_gb"] == 60.0

    # Total RAM >= 32 GiB, but available RAM < 28 GiB must fail!
    with pytest.raises(RuntimeError, match="Insufficient available RAM"):
        preflight_system_check(
            work_path=tmp_path / "work",
            min_ram_gb=32.0,
            min_avail_ram_gb=28.0,
            min_disk_gb=10.0,
            strict=True,
            ram_total_gb_override=75.0,
            ram_avail_gb_override=18.5,
            disk_free_gb_override=120.0,
        )

    # Cumulative Drive capacity check for 14 pending samples
    cap_ok = check_drive_storage_capacity(
        drive_path=tmp_path / "drive",
        pending_samples_count=14,
        estimated_gb_per_sample=10.0,
        reserve_gb=5.0,
        free_gb_override=200.0,
        strict=True,
    )
    assert cap_ok["ok"] is True
    assert cap_ok["projected_required_gb"] == 145.0

    with pytest.raises(RuntimeError, match="Insufficient Google Drive storage capacity"):
        check_drive_storage_capacity(
            drive_path=tmp_path / "drive",
            pending_samples_count=14,
            estimated_gb_per_sample=10.0,
            reserve_gb=5.0,
            free_gb_override=80.0,
            strict=True,
        )


def test_verify_star_index_integrity(tmp_path: Path) -> None:
    idx = tmp_path / "star_index"
    assert verify_star_index_integrity(idx)["ok"] is False

    idx.mkdir()
    for fname in STAR_REQUIRED_INDEX_FILES:
        (idx / fname).write_bytes(b"ok")
    assert verify_star_index_integrity(idx)["ok"] is True

    (idx / "SA").write_bytes(b"")
    bad = verify_star_index_integrity(idx)
    assert bad["ok"] is False
    assert bad["empty_files"] == ["SA"]


def test_verify_sample_complete_production_schema_and_bam_integrity(tmp_path: Path) -> None:
    drive = tmp_path / "drive"
    gsm = "GSM6435443"
    fp_json = drive / "fastp" / f"{gsm}_fastp.json"
    fp_html = drive / "fastp" / f"{gsm}_fastp.html"
    bam = drive / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam"
    log = drive / "star" / f"{gsm}_Log.final.out"
    bai = drive / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam.bai"
    rseqc = drive / "rseqc" / f"{gsm}_rseqc.json"

    for p, content in (
        (fp_json, b'{"ok": true}'),
        (fp_html, b"<html></html>"),
        (bam, b"VALID_BAM"),
        (log, b"Uniquely mapped reads % | 90%"),
        (bai, b"BAI"),
        (rseqc, b'{"fr_firststrand": 0.99}'),
    ):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(content)

    # Exact production checkpoint schema (ops -> op_name -> {completed_at, files})
    ckpt = {
        "gsm_accession": gsm,
        "ops": {
            op: {
                "completed_at": "2026-12-07T12:00:00+00:00",
                "files": {
                    str(p): {"size_bytes": p.stat().st_size, "sha256": sha256_file(p)}
                    for p in paths
                },
            }
            for op, paths in (
                ("fastp", [fp_json, fp_html]),
                ("star_align", [bam, log]),
                ("samtools_index", [bai]),
                ("rseqc", [rseqc]),
            )
        },
    }

    expected_by_op = {
        "fastp": [fp_json, fp_html],
        "star_align": [bam, log],
        "samtools_index": [bai],
        "rseqc": [rseqc],
    }

    ok, verified, missing = verify_sample_complete(
        ckpt, expected_by_op, drive_root=drive, verify_hash=True, bam_check_fn=lambda _: True
    )
    assert ok is True
    assert set(verified) == {"fastp", "star_align", "samtools_index", "rseqc"}
    assert missing == []

    # Corrupt BAM fails bam_check_fn even if size/hash were updated or checked
    ok_bad_bam, _, missing_bam = verify_sample_complete(
        ckpt, expected_by_op, drive_root=drive, verify_hash=True, bam_check_fn=lambda _: False
    )
    assert ok_bad_bam is False
    assert "star_align" in missing_bam

    # Corrupt file on Drive fails SHA-256 check
    rseqc.write_bytes(b'{"tampered": true}')
    ok_corrupt, _, missing_corrupt = verify_sample_complete(
        ckpt, expected_by_op, drive_root=drive, verify_hash=True, bam_check_fn=lambda _: True
    )
    assert ok_corrupt is False
    assert "rseqc" in missing_corrupt


def test_backward_compatible_legacy_trimmed_fastq_migration(tmp_path: Path) -> None:
    drive = tmp_path / "drive"
    gsm = "GSM6435443"
    legacy_dir = drive / "trimmed_fastq" / gsm
    leg_r1 = legacy_dir / f"{gsm}_R1.trimmed.fastq.gz"
    leg_r2 = legacy_dir / f"{gsm}_R2.trimmed.fastq.gz"
    _write_gz_fastq(leg_r1, "@READ1", "ACGTACGT")
    _write_gz_fastq(leg_r2, "@READ2", "TGCATGCA")

    # Missing checkpoint JSON completely
    ckpt_path = drive / "checkpoints" / f"{gsm}.json"
    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)

    local_r1 = tmp_path / "local" / f"{gsm}_R1.trimmed.fastq.gz"
    local_r2 = tmp_path / "local" / f"{gsm}_R2.trimmed.fastq.gz"

    recovered = recover_trimmed_fastqs_from_drive(
        ckpt=ckpt,
        drive_root=drive,
        local_trimmed_r1=local_r1,
        local_trimmed_r2=local_r2,
        sample_id=gsm,
        ckpt_path=ckpt_path,
        verify_hash=True,
    )
    assert recovered is True
    assert local_r1.is_file() and local_r2.is_file()
    assert sha256_file(local_r1) == sha256_file(leg_r1)
    assert sha256_file(local_r2) == sha256_file(leg_r2)

    # Checkpoint migrated automatically on Drive
    migrated_ckpt = json.loads(ckpt_path.read_text(encoding="utf-8"))
    assert migrated_ckpt["ops"]["fastp"]["status"] == "done"
    assert migrated_ckpt["ops"]["fastp"]["migrated_from_legacy"] is True
    assert str(leg_r1) in migrated_ckpt["ops"]["fastp"]["trimmed_fastq_files"]


def test_reuse_valid_local_and_reject_corrupt_and_tmp(tmp_path: Path) -> None:
    drive = tmp_path / "drive"
    gsm = "GSM6435443"
    ckpt_path = drive / "checkpoints" / f"{gsm}.json"
    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)

    local_r1 = tmp_path / "local" / f"{gsm}_R1.trimmed.fastq.gz"
    local_r2 = tmp_path / "local" / f"{gsm}_R2.trimmed.fastq.gz"
    _write_gz_fastq(local_r1, "@R1", "AAAA")
    _write_gz_fastq(local_r2, "@R2", "TTTT")

    preserve_trimmed_fastqs_to_drive(
        trimmed_r1=local_r1,
        trimmed_r2=local_r2,
        drive_trimmed_dir=drive / "fastq_trimmed",
        drive_root=drive,
        sample_id=gsm,
        ckpt=ckpt,
        ckpt_path=ckpt_path,
    )
    expected_r1_sha = sha256_file(local_r1)

    # 1. Valid local files are reused even if Drive files were temporarily removed
    drive_r1 = drive / "fastq_trimmed" / f"{gsm}_trimmed_R1.fastq.gz"
    drive_r1_bytes = drive_r1.read_bytes()
    drive_r1.unlink()
    assert recover_trimmed_fastqs_from_drive(ckpt, drive, local_r1, local_r2, sample_id=gsm, verify_hash=True) is True
    drive_r1.write_bytes(drive_r1_bytes)

    # 2. Corrupt local R1 (same length or different content) is rejected and healed from Drive
    local_r1.write_bytes(b"CORRUPT_LOCAL_DATA")
    assert recover_trimmed_fastqs_from_drive(ckpt, drive, local_r1, local_r2, sample_id=gsm, verify_hash=True) is True
    assert sha256_file(local_r1) == expected_r1_sha

    # 3. Leftover .tmp interrupted copy + corrupt Drive R1 is rejected cleanly
    (drive / "fastq_trimmed" / f"{gsm}_trimmed_R1.fastq.gz.tmp").write_bytes(b"PARTIAL")
    local_r1.unlink()
    drive_r1.write_bytes(b"CORRUPT_DRIVE_DATA")
    assert recover_trimmed_fastqs_from_drive(ckpt, drive, local_r1, local_r2, sample_id=gsm, verify_hash=True) is False
    assert not local_r1.exists()


def test_cross_process_runtime_reset_recovery_production_schema(tmp_path: Path) -> None:
    """Simulate Process 1 disconnect after fastp, full local wipe, and Process 2 production-schema resume."""
    drive_root = tmp_path / "drive_persistence"
    local_root = tmp_path / "local_runtime"
    drive_root.mkdir()
    local_root.mkdir()

    seed_mamba = tmp_path / "seed_mamba" / "bin"
    _make_mock_tools_dir(seed_mamba)
    env_dir = drive_root / "env"
    env_dir.mkdir(parents=True)
    env_archive = env_dir / "dnt_bioinfo_mamba_linux64.tar.gz"
    with tarfile.open(env_archive, "w:gz") as tf:
        tf.add(tmp_path / "seed_mamba", arcname="mamba")

    worker_script = tmp_path / "sim_worker.py"
    worker_script.write_text(
        """
import gzip
import sys
from pathlib import Path

repo_root = Path(sys.argv[1])
phase = sys.argv[2]
drive_root = Path(sys.argv[3])
local_root = Path(sys.argv[4])

sys.path.insert(0, str(repo_root))

from src.quantification_bridge.colab_recovery import (
    atomic_copy_to_drive,
    atomic_write_json,
    extract_tar_with_progress,
    load_sample_checkpoint,
    preserve_trimmed_fastqs_to_drive,
    recover_trimmed_fastqs_from_drive,
    save_sample_checkpoint,
    sha256_file,
    verify_drive_op,
    verify_required_executables,
    verify_sample_complete,
)

gsm = "GSM6435443"
ckpt_path = drive_root / "checkpoints" / f"{gsm}.json"
mamba_bin = local_root / "mamba" / "bin"
work_sample = local_root / "work" / gsm
trim_r1 = work_sample / "fastp" / f"{gsm}_R1.trimmed.fastq.gz"
trim_r2 = work_sample / "fastp" / f"{gsm}_R2.trimmed.fastq.gz"

if phase == "process1":
    progress_events = []
    extract_tar_with_progress(
        drive_root / "env" / "dnt_bioinfo_mamba_linux64.tar.gz",
        local_root,
        compression="gz",
        progress_callback=lambda n, b, name: progress_events.append((n, b, name)),
        update_interval_s=0.0,
    )
    assert progress_events
    assert verify_required_executables(search_dirs=[mamba_bin])["ok"]

    trim_r1.parent.mkdir(parents=True, exist_ok=True)
    for p, hdr in ((trim_r1, "@R1"), (trim_r2, "@R2")):
        with gzip.open(p, "wt", encoding="utf-8") as fh:
            fh.write(f"{hdr}\\nACGTACGT\\n+\\nIIIIIIII\\n")

    fp_json = work_sample / "fastp" / f"{gsm}_fastp.json"
    fp_html = work_sample / "fastp" / f"{gsm}_fastp.html"
    fp_json.write_text('{"summary": {"ok": true}}', encoding="utf-8")
    fp_html.write_text("<html>ok</html>", encoding="utf-8")

    d_fp_json = drive_root / "fastp" / f"{gsm}_fastp.json"
    d_fp_html = drive_root / "fastp" / f"{gsm}_fastp.html"
    m_json = atomic_copy_to_drive(fp_json, d_fp_json)
    m_html = atomic_copy_to_drive(fp_html, d_fp_html)

    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)
    ckpt["ops"]["fastp"] = {
        "status": "done",
        "completed_at": "2026-12-07T13:00:00+00:00",
        "files": {
            str(d_fp_json): {"size_bytes": m_json["size_bytes"], "sha256": m_json["sha256"]},
            str(d_fp_html): {"size_bytes": m_html["size_bytes"], "sha256": m_html["sha256"]},
        },
    }
    preserve_trimmed_fastqs_to_drive(
        trimmed_r1=trim_r1,
        trimmed_r2=trim_r2,
        drive_trimmed_dir=drive_root / "fastq_trimmed",
        drive_root=drive_root,
        sample_id=gsm,
        ckpt=ckpt,
        ckpt_path=ckpt_path,
    )
    print("PROCESS1_DONE_BEFORE_STAR")

elif phase == "process2":
    assert not verify_required_executables(search_dirs=[mamba_bin])["ok"]
    extract_tar_with_progress(
        drive_root / "env" / "dnt_bioinfo_mamba_linux64.tar.gz",
        local_root,
        compression="gz",
        update_interval_s=0.0,
    )
    assert verify_required_executables(search_dirs=[mamba_bin])["ok"]

    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)
    assert verify_drive_op(
        ckpt,
        "fastp",
        [drive_root / "fastp" / f"{gsm}_fastp.json", drive_root / "fastp" / f"{gsm}_fastp.html"],
        drive_root=drive_root,
        verify_hash=True,
    )
    assert not trim_r1.exists() and not trim_r2.exists()

    recovered = recover_trimmed_fastqs_from_drive(
        ckpt=ckpt,
        drive_root=drive_root,
        local_trimmed_r1=trim_r1,
        local_trimmed_r2=trim_r2,
        sample_id=gsm,
        ckpt_path=ckpt_path,
        verify_hash=True,
    )
    assert recovered is True
    assert sha256_file(trim_r1) == ckpt["ops"]["fastp"]["trimmed_fastq_files"][str(drive_root / "fastq_trimmed" / f"{gsm}_trimmed_R1.fastq.gz")]["sha256"]

    bam_local = work_sample / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam"
    log_local = work_sample / "star" / f"{gsm}_Log.final.out"
    bai_local = work_sample / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam.bai"
    bam_local.parent.mkdir(parents=True, exist_ok=True)
    bam_local.write_bytes(b"MOCK_BAM_PAYLOAD")
    log_local.write_bytes(b"MOCK_LOG")
    bai_local.write_bytes(b"MOCK_BAI")

    d_bam = drive_root / "star" / bam_local.name
    d_log = drive_root / "star" / log_local.name
    d_bai = drive_root / "star" / bai_local.name
    d_rseqc = drive_root / "rseqc" / f"{gsm}_rseqc.json"

    m_bam = atomic_copy_to_drive(bam_local, d_bam)
    m_log = atomic_copy_to_drive(log_local, d_log)
    ckpt["ops"]["star_align"] = {
        "status": "done",
        "files": {
            str(d_bam): {"size_bytes": m_bam["size_bytes"], "sha256": m_bam["sha256"]},
            str(d_log): {"size_bytes": m_log["size_bytes"], "sha256": m_log["sha256"]},
        },
    }
    m_bai = atomic_copy_to_drive(bai_local, d_bai)
    ckpt["ops"]["samtools_index"] = {
        "status": "done",
        "files": {str(d_bai): {"size_bytes": m_bai["size_bytes"], "sha256": m_bai["sha256"]}},
    }
    m_rseqc = atomic_write_json(d_rseqc, {"fr_firststrand": 0.99})
    ckpt["ops"]["rseqc"] = {
        "status": "done",
        "files": {str(d_rseqc): {"size_bytes": m_rseqc["size_bytes"], "sha256": m_rseqc["sha256"]}},
    }
    save_sample_checkpoint(ckpt_path, ckpt)

    is_complete, _, missing = verify_sample_complete(
        ckpt,
        {
            "fastp": [drive_root / "fastp" / f"{gsm}_fastp.json", drive_root / "fastp" / f"{gsm}_fastp.html"],
            "star_align": [d_bam, d_log],
            "samtools_index": [d_bai],
            "rseqc": [d_rseqc],
        },
        drive_root=drive_root,
        verify_hash=True,
        bam_check_fn=lambda _: True,
    )
    assert is_complete is True and missing == []
    print("PROCESS2_RECOVERED_AND_COMPLETED")
""",
        encoding="utf-8",
    )

    p1 = subprocess.run(
        [sys.executable, str(worker_script), str(REPO_ROOT), "process1", str(drive_root), str(local_root)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PROCESS1_DONE_BEFORE_STAR" in p1.stdout

    shutil.rmtree(local_root)
    local_root.mkdir()

    p2 = subprocess.run(
        [sys.executable, str(worker_script), str(REPO_ROOT), "process2", str(drive_root), str(local_root)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PROCESS2_RECOVERED_AND_COMPLETED" in p2.stdout
