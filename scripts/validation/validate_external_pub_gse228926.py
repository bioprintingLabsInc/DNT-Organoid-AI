from __future__ import annotations

import json
import os
from pathlib import Path
import sys

os.chdir(r"C:\Projects\DNT-Organoid-AI")
sys.path.insert(0, r"C:\Projects\DNT-Organoid-AI")

import numpy as np
import pandas as pd

from src.pipeline.models import AnalysisRunConfig
from src.pipeline.orchestrator import run_governed_pipeline
from tests.pipeline.test_orchestrator import _build_mapper_metadata

SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")
OUT_BASE = SCRATCH / "ext_pub"
R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"

xl = pd.read_excel(OUT_BASE / "GSE228926_S5.xlsx", sheet_name="Sheet1")
print("External table shape:", xl.shape)

# Extract published DEG table for W_un_W_mmp9 (WT brain organoids +/- MMP-9)
deg_df = pd.DataFrame({
    "gene_symbol": xl["Unnamed: 0"].astype(str),
    "baseMean": xl["W_un_W_mmp9.baseMean"],
    "log2FoldChange": xl["W_un_W_mmp9.log2FoldChange"],
    "pvalue": xl["W_un_W_mmp9.pvalue"],
    "padj": xl["W_un_W_mmp9.padj"],
})
deg_tsv = OUT_BASE / "GSE228926_W_un_vs_W_mmp9_deg.tsv"
deg_df.to_csv(deg_tsv, sep="\t", index=False)

meta = _build_mapper_metadata(
    study_id="GSE228926_EXT",
    ctrl_ids=["W1_S56_L002", "W2_S57_L002", "W3_S58_L002", "W4_S59_L002"],
    trt_ids=["W_MMP9_1_S68_L002", "W_MMP9_3_S69_L002", "W_MMP9_4_S70_L002"],
    input_format="differential_expression_table",
    asset_path=deg_tsv,
)

cfg = AnalysisRunConfig(
    dataset_id="GSE228926_EXT",
    input_path=deg_tsv,
    canonical_metadata=meta,
    output_base_dir=OUT_BASE,
    force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
    enable_deg_execution=True,
    r_binary_path=R_BIN,
    timeout_seconds=1200,
    retain_per_contrast_stage8d_csvs=False,
)
res = run_governed_pipeline(cfg)
out = {
    "dataset_id": res.dataset_id,
    "run_id": res.run_id,
    "overall_status": str(res.manifest.overall_status),
    "canonical_output_dir": str(res.canonical_output_dir),
    "stages": {k: {"status": str(v.status), "metrics": v.metrics, "errors": list(v.errors)} for k, v in res.stage_records.items()},
    "error_message": res.error_message,
}
(OUT_BASE / "summary_gse228926_ext.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
print(json.dumps(out, indent=2, default=str))
