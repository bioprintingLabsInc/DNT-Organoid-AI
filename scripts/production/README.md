# Production Batch Launch Scripts & Execution Traceability

This directory preserves the exact, non-sensitive launch scripts and `BatchExecutionPlan` / `AnalysisRunConfig` definitions used for governed production waves in **DNT-Organoid-AI**.

## Official Execution Call Chain

Every production wave script invokes the governed batch scheduler and pipeline orchestrator with real R/Bioconductor runners (`mock_deseq2_runner=None`, `mock_gsea_runner=None`):

```text
scripts/production/run_wave*.py
  └─▶ src.pipeline.batch.execute_governed_batch(BatchExecutionPlan)
        ├─▶ src.pipeline.fingerprint.compute_analysis_fingerprint(AnalysisRunConfig)
        ├─▶ src.pipeline.preflight.run_dataset_preflight(AnalysisRunConfig, check_r_packages=True)
        └─▶ src.pipeline.orchestrator.run_governed_pipeline(AnalysisRunConfig, mock_deseq2_runner=None, mock_gsea_runner=None)
              ├─▶ Stage 1: src.routing.dispatcher.plan_route_execution()
              ├─▶ Stage 3: src.metadata.validator.MetadataValidator.validate()
              ├─▶ Stage 6A: src.qc.validator.validate_bulk_counts()
              ├─▶ Stage 6B: src.gene_harmonization.harmonizer.harmonize_bulk_counts()
              ├─▶ Stage 6C: src.normalization.normalizer.normalize_bulk_dataset() (DESeq2 median-of-ratios)
              ├─▶ Stage 7A: src.differential_expression.design.DesignResolver / build_response_contrasts()
              ├─▶ Stage 7B: src.differential_expression.r_bridge (Official Bioconductor DESeq2 via Rscript)
              ├─▶ Stage 8A: src.features.cross_study (Condition Registry)
              ├─▶ Stage 8B: src.features.coresponse (Gated BLOCKED_HETEROGENEOUS_CONDITIONS when multi-arm)
              ├─▶ Stage 8C: src.features.pathway.r_bridge (Official clusterProfiler preranked GSEA via Rscript)
              └─▶ Stage 8D: src.features.compound_pathway (Chemical–Gene–Pathway Evidence Synthesis)
```

## Wave Inventory & Commit Traceability

| Script | Execution Commit SHA | Datasets & Run IDs | Notes |
|---|---|---|---|
| `run_wave1_batch.py` | `2eb499b165af4f24977e1ad813f2c8c105ef2f1b` | `GSE274212` (`RUN_20261130_175615_GSE274212_a7c7914e`), `GSE262517` (`RUN_20261130_180441_GSE262517_9c7bc017`), `GSE157676` (halted `BLOCKED` at Stage 6C) | `~ condition`; `skip_already_passed=True`, `run_preflight=True` |
| `run_gse157676_resolved.py` | `0e89d1e770177118cafdfd6db2c3ec15a20624b8` | `GSE157676` (`RUN_20261130_200449_GSE157676_1fedf333`) | Audited `CollisionDisposition: EXCLUDE_COLLIDING_FEATURES` (65 collision groups; 99.41% retention) |
| `run_wave2_batch.py` | `0e89d1e770177118cafdfd6db2c3ec15a20624b8` | `GSE232669` (`RUN_20261201_163906_GSE232669_d99c3eae`), `GSE324518` (`RUN_20261201_165827_GSE324518_5f08fb57`), `GSE315127` (`RUN_20261201_171200_GSE315127_d926c7cd`) | `approved_datasets=("GSE315127",)` for donor-stratified `~ condition`; `CollisionDisposition` for 61 symbol collisions |
| `run_wave3_batch.py` | `797f0fe2150bbceb22d1d7d53e2db3923a5c6e5a` | `GSE234766` (`RUN_20261201_175845_GSE234766_bf7087a4`), `GSE234767` (`RUN_20261201_180953_GSE234767_c7be6e34`), `GSE348515` (`RUN_20261201_183130_GSE348515_4fbbc616`) | `approved_datasets=("GSE234766",)` for donor-stratified `~ condition`; `CollisionDisposition` for 83 symbol collisions |
