# Fractional-Count 44-Comparison Individual Review & Final Method Recommendation

**Source Registers:** [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv), [fractional_sensitivity_62_comparisons.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/evidence/fractional_sensitivity_62_comparisons.csv), [FRACTIONAL_COUNT_44_COMPARISON_REVIEW.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FRACTIONAL_COUNT_44_COMPARISON_REVIEW.csv)  
**Scope:** `44` active `ACCEPT_WITH_LIMITATIONS` comparisons with gene-level fractional counts lacking transcript `EffectiveLength` in GEO (`GSE166297` `10`, `GSE171566` `14`, `GSE324518` `2`, `GSE335920` `18`). (`GSE222509` is excluded because it had raw Salmon `quant.sf` with `EffectiveLength` and was re-analyzed via `deseq2_tximport_wald`.)

## 1. Final Primary Statistical Method Recommendations (`44` Comparisons)

| Disposition | Count | Datasets | Recommended Primary Method | Downstream Stage 8A/8C/8D Action | Training Eligibility Recommendation |
|---|---:|---|---|---|---|
| **`ACCEPTABLE_CONCORDANT_OR_NULL`** | **10** | `GSE166297` (7), `GSE171566` (2), `GSE324518` (1) | **`RETAIN_DESEQ2_WALD_CONCORDANT`** | Preserve stored `deseq2_wald` and all downstream outputs unchanged (`Jaccard = 0.8639–1.0000` vs `limma_voom_mor_v1`). | `ACCEPT_WITH_LIMITATIONS` (pending team sign-off) |
| **`REQUIRES_PRIMARY_METHOD_APPROVAL_ONE_SIDED_DEGS`** | **5** | `GSE166297` (1), `GSE171566` (3), `GSE335920` (1) | **`RECOMMEND_LIMMA_VOOM_MOR_V1_PENDING_APPROVAL`** | **Do not regenerate yet.** Regenerate Stage 7B/8A/8C/8D only if team approves switching primary method to `limma_voom_mor_v1`. | `ELIGIBLE_WITH_LIMITATIONS_PENDING_STATISTICAL_APPROVAL` |
| **`REQUIRES_PRIMARY_METHOD_APPROVAL_LOW_JACCARD`** | **29** | `GSE166297` (2), `GSE171566` (9), `GSE324518` (1), `GSE335920` (17) | **`RECOMMEND_LIMMA_VOOM_MOR_V1_PENDING_APPROVAL`** | **Do not regenerate yet.** Regenerate Stage 7B/8A/8C/8D only if team approves switching primary method to `limma_voom_mor_v1`. | `ELIGIBLE_WITH_LIMITATIONS_PENDING_STATISTICAL_APPROVAL` |

- **Scientific Rationale:** All `44` comparisons show strong fold-change correlation (`r_lfc = 0.8621–0.9859`) and `1.0000` shared-DEG directional concordance, so **0** require blind exclusion. However, for the `34` DEG-divergent comparisons (`5` one-sided + `29` low-Jaccard), `limma_voom_mor_v1` is statistically native for unrounded gene-level fractional counts without `EffectiveLength`, avoiding integer-rounding artifacts in `DESeq2`.
