import json
import shutil
import tempfile
from pathlib import Path

from src.pipeline.stage8_recovery import run_stage8_downstream_recovery

ORIG_RUN = Path("outputs/runs/RUN_20261204_214650_GSE129241_28d28990")
R_EXE = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"

with tempfile.TemporaryDirectory(prefix="gse129241_src_") as td:
    tmp_src = Path(td) / ORIG_RUN.name
    shutil.copytree(ORIG_RUN, tmp_src)
    ckpt_path = tmp_src / "stage8c_checkpoints.json"
    ckpt = json.loads(ckpt_path.read_text(encoding="utf-8"))
    for c_entry in ckpt.get("contrasts", {}).values():
        c_entry["go_status"] = "PENDING"
        c_entry["status"] = "INCOMPLETE"
    ckpt_path.write_text(json.dumps(ckpt, indent=2), encoding="utf-8")

    res = run_stage8_downstream_recovery(
        source_run_dir=tmp_src,
        output_base_dir=Path("outputs/runs"),
        dataset_id="GSE129241",
        retain_per_contrast_stage8d_csvs=False,
        timeout_seconds=1800,
        r_binary_path=R_EXE,
    )
    print("Recovery Run ID:", res["recovery_run_id"])
    print("Recovery Dir:", res["recovery_run_dir"])
    print("Overall Status:", res["overall_status"])
    print("Manifest:", res["manifest_path"])
