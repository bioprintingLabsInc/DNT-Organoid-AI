# Fractional-Count 44-Comparison Individual Review

**Source Registers:** [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv), [fractional_sensitivity_62_comparisons.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/evidence/fractional_sensitivity_62_comparisons.csv), [FRACTIONAL_COUNT_44_COMPARISON_REVIEW.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FRACTIONAL_COUNT_44_COMPARISON_REVIEW.csv)  
**Scope:** The `44` active `ACCEPT_WITH_LIMITATIONS` comparisons with gene-level fractional counts lacking transcript `EffectiveLength` in GEO (`GSE166297` `10`, `GSE171566` `14`, `GSE324518` `2`, `GSE335920` `18`). (`GSE222509` is excluded from this 44-comparison set because it had raw Salmon `quant.sf` with `EffectiveLength` and was re-analyzed via `deseq2_tximport_wald`.)

## 1. Summary Dispositions (`44` Comparisons)

| Disposition | Count | Datasets | Scientific Rationale |
|---|---:|---|---|
| **`ACCEPTABLE_CONCORDANT_OR_NULL`** | **10** | `GSE166297` (7), `GSE171566` (2), `GSE324518` (1) | Both `deseq2_wald` and `limma_voom_mor_v1` yield `0` DEGs or DEG Jaccard `>= 0.70` with `r_lfc >= 0.86` and `dir_concordance = 1.0`. |
| **`REQUIRES_PRIMARY_METHOD_APPROVAL_ONE_SIDED_DEGS`** | **5** | `GSE166297` (1: Acrylamide 6.5 uM `19` vs `0`), `GSE171566` (3, incl. Bisphenol A `1,218` vs `0`), `GSE335920` (1) | One method calls significant DEGs while the other calls `0`. Requires formal selection of `limma_voom_mor_v1` (native for unrounded fractional counts without `EffectiveLength`) vs stored `deseq2_wald`. |
| **`REQUIRES_PRIMARY_METHOD_APPROVAL_LOW_JACCARD`** | **29** | `GSE166297` (2), `GSE171566` (9), `GSE324518` (1), `GSE335920` (17) | Both methods call DEGs with `r_lfc >= 0.86` and `dir_concordance = 1.0`, but DEG Jaccard `< 0.70`. Requires formal primary-method approval (`limma_voom_mor_v1` vs `deseq2_wald`) before training freeze. |

- **Exclusion Decision:** **0** of the `44` comparisons require blind exclusion solely due to fractional counts (`r_lfc = 0.8621–0.9859`, `dir_concordance = 1.0000` across all `44`), **provided** the `34` DEG-divergent comparisons (`5` one-sided + `29` low-Jaccard) receive explicit statistical sign-off on primary method (`limma_voom_mor_v1` vs `deseq2_wald`).
