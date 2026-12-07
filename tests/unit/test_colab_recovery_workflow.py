"""Cross-process runtime-reset recovery tests for Colab recovery helpers."""

from __future__ import annotations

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
    preflight_system_check,
    verify_required_executables,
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


def test_preflight_system_check_blocks_insufficient_resources(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    _make_mock_tools_dir(bin_dir)

    ok_res = preflight_system_check(
        work_path=tmp_path / "work",
        min_ram_gb=32.0,
        min_disk_gb=10.0,
        required_tools=["fastp", "STAR", "samtools", "featureCounts", "infer_experiment.py"],
        search_dirs=[bin_dir],
        strict=True,
        ram_total_gb_override=75.0,
        disk_free_gb_override=120.0,
    )
    assert ok_res["ok"] is True
    assert ok_res["cpu_threads"] >= 1
    assert ok_res["ram_total_gb"] == 75.0

    with pytest.raises(RuntimeError, match="Insufficient total RAM"):
        preflight_system_check(
            work_path=tmp_path / "work",
            min_ram_gb=32.0,
            min_disk_gb=10.0,
            strict=True,
            ram_total_gb_override=12.7,
            disk_free_gb_override=120.0,
        )

    with pytest.raises(RuntimeError, match="Insufficient free disk space"):
        preflight_system_check(
            work_path=tmp_path / "work",
            min_ram_gb=32.0,
            min_disk_gb=50.0,
            strict=True,
            ram_total_gb_override=75.0,
            disk_free_gb_override=15.0,
        )

    with pytest.raises(RuntimeError, match="Missing required executables"):
        preflight_system_check(
            work_path=tmp_path / "work",
            min_ram_gb=32.0,
            min_disk_gb=10.0,
            required_tools=["nonexistent_bioinfo_tool_xyz"],
            search_dirs=[tmp_path / "empty_bin"],
            strict=True,
            ram_total_gb_override=75.0,
            disk_free_gb_override=120.0,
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


def test_cross_process_runtime_reset_recovery(tmp_path: Path) -> None:
    """Simulate Process 1 crash after fastp, full local runtime wipe, and Process 2 recovery."""
    drive_root = tmp_path / "drive_persistence"
    local_root = tmp_path / "local_runtime"
    drive_root.mkdir()
    local_root.mkdir()

    # Build a cached toolchain tar.gz on Drive (simulating Cell 2 cache)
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
import json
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
    verify_drive_op,
    verify_required_executables,
)

gsm = "GSM6435443"
ckpt_path = drive_root / "checkpoints" / f"{gsm}.json"
mamba_bin = local_root / "mamba" / "bin"
work_sample = local_root / "work" / gsm
trim_r1 = work_sample / "fastp" / f"{gsm}_R1.trimmed.fastq.gz"
trim_r2 = work_sample / "fastp" / f"{gsm}_R2.trimmed.fastq.gz"

if phase == "process1":
    # Restore tools into local_root
    progress_events = []
    extract_tar_with_progress(
        drive_root / "env" / "dnt_bioinfo_mamba_linux64.tar.gz",
        local_root,
        compression="gz",
        progress_callback=lambda n, b, name: progress_events.append((n, b, name)),
        update_interval_s=0.0,
    )
    assert progress_events, "Expected progress callback events during extraction"
    assert verify_required_executables(search_dirs=[mamba_bin])["ok"]

    # Simulate fastp output locally and preserve to Drive
    trim_r1.parent.mkdir(parents=True, exist_ok=True)
    trim_r1.write_bytes(b"@SEQ1\\nACGTACGT\\n+\\nIIIIIIII\\n")
    trim_r2.write_bytes(b"@SEQ2\\nTGCATGCA\\n+\\nIIIIIIII\\n")
    fp_json = work_sample / "fastp" / f"{gsm}_fastp.json"
    fp_json.write_text('{"summary": {"ok": true}}', encoding="utf-8")

    d_fp_json = drive_root / "fastp" / f"{gsm}_fastp.json"
    m_json = atomic_copy_to_drive(fp_json, d_fp_json)
    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)
    ckpt["ops"]["fastp"] = {
        "status": "done",
        "artifacts": {
            "fastp/" + f"{gsm}_fastp.json": m_json,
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
    # Confirm tools are NOT present yet in fresh wiped runtime
    assert not verify_required_executables(search_dirs=[mamba_bin])["ok"]
    extract_tar_with_progress(
        drive_root / "env" / "dnt_bioinfo_mamba_linux64.tar.gz",
        local_root,
        compression="gz",
        update_interval_s=0.0,
    )
    assert verify_required_executables(search_dirs=[mamba_bin])["ok"]

    ckpt = load_sample_checkpoint(ckpt_path, sample_id=gsm)
    assert verify_drive_op(ckpt, "fastp", drive_root, verify_hash=True)
    assert not trim_r1.exists() and not trim_r2.exists()

    recovered = recover_trimmed_fastqs_from_drive(
        ckpt=ckpt,
        drive_root=drive_root,
        local_trimmed_r1=trim_r1,
        local_trimmed_r2=trim_r2,
        verify_hash=True,
    )
    assert recovered is True
    assert trim_r1.is_file() and trim_r2.is_file()

    # Simulate STAR -> samtools -> rseqc resuming from recovered trimmed FASTQs
    bam_local = work_sample / "star" / f"{gsm}_Aligned.sortedByCoord.out.bam"
    bam_local.parent.mkdir(parents=True, exist_ok=True)
    bam_local.write_bytes(b"MOCK_BAM_PAYLOAD")
    m_bam = atomic_copy_to_drive(bam_local, drive_root / "star" / bam_local.name)
    ckpt["ops"]["star_align"] = {
        "status": "done",
        "artifacts": {f"star/{bam_local.name}": m_bam},
    }
    m_rseqc = atomic_copy_to_drive(bam_local, drive_root / "rseqc" / f"{gsm}_rseqc.json")
    ckpt["ops"]["rseqc"] = {
        "status": "done",
        "artifacts": {f"rseqc/{gsm}_rseqc.json": m_rseqc},
    }
    save_sample_checkpoint(ckpt_path, ckpt)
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

    # Simulate complete Colab runtime reset: wipe all local runtime directories
    shutil.rmtree(local_root)
    local_root.mkdir()

    p2 = subprocess.run(
        [sys.executable, str(worker_script), str(REPO_ROOT), "process2", str(drive_root), str(local_root)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "PROCESS2_RECOVERED_AND_COMPLETED" in p2.stdout

    final_ckpt = json.loads((drive_root / "checkpoints" / "GSM6435443.json").read_text(encoding="utf-8"))
    assert final_ckpt["ops"]["fastp"]["status"] == "done"
    assert final_ckpt["ops"]["star_align"]["status"] == "done"
    assert final_ckpt["ops"]["rseqc"]["status"] == "done"
