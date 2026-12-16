"""Portable downstream-only Stage 8C GO BP and Stage 8D recovery script for GSE129241."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.stage8_recovery import run_stage8_downstream_recovery


def main() -> None:
    parser = argparse.ArgumentParser(description="Recover GSE129241 Stage 8C GO BP and Stage 8D evidence.")
    parser.add_argument(
        "--orig-run",
        type=Path,
        default=REPO_ROOT / "outputs" / "runs" / "RUN_20261204_214650_GSE129241_28d28990",
        help="Original GSE129241 run directory containing Stage 7B/8A/KEGG artifacts.",
    )
    parser.add_argument(
        "--output-base",
        type=Path,
        default=REPO_ROOT / "outputs" / "runs",
        help="Base directory for the new recovery run.",
    )
    parser.add_argument(
        "--r-binary",
        type=str,
        default=shutil.which("Rscript") or os.environ.get("RSCRIPT_PATH", "Rscript"),
        help="Path to Rscript binary (defaults to PATH or RSCRIPT_PATH).",
    )
    args = parser.parse_args()

    with tempfile.TemporaryDirectory(prefix="gse129241_src_") as td:
        tmp_src = Path(td) / args.orig_run.name
        shutil.copytree(args.orig_run, tmp_src)
        ckpt_path = tmp_src / "stage8c_checkpoints.json"
        ckpt = json.loads(ckpt_path.read_text(encoding="utf-8"))
        for c_entry in ckpt.get("contrasts", {}).values():
            c_entry["go_status"] = "PENDING"
            c_entry["status"] = "INCOMPLETE"
        ckpt_path.write_text(json.dumps(ckpt, indent=2), encoding="utf-8")

        res = run_stage8_downstream_recovery(
            source_run_dir=tmp_src,
            output_base_dir=args.output_base,
            dataset_id="GSE129241",
            retain_per_contrast_stage8d_csvs=False,
            timeout_seconds=1800,
            r_binary_path=args.r_binary,
        )
        print("Recovery Run ID:", res["recovery_run_id"])
        print("Recovery Dir:", res["recovery_run_dir"])
        print("Overall Status:", res["overall_status"])
        print("Manifest:", res["manifest_path"])


if __name__ == "__main__":
    main()
