# Task 4F — Independent Validation Feasibility & Proposed Allocations

**Status:** Pending Dr. Lee & Dr. Pranav approval. Baseline (`26` datasets, `242` comparisons, `112` chemicals, `756` GSMs) preserved separately from expanded candidate totals (`28` datasets, `254` comparisons, `113` chemicals, `832` GSMs).

## 1. Distribution of the 20 Proposed Negative Chemicals
- **Exclusively in `GSE63935` (`16`):** Glyphosate, Amoxicillin, Aspirin, Glucosamine, Glycerol, Ibuprofen, Lactose, Saccharin, Sorbitol, Cefepime, Doxycycline, Glycogen, Meropenem, Naproxen sodium, Oleic acid, Sucrose
- **Exclusively outside `GSE63935` (`2`):** L-ascorbic acid (vitamin C), Metformin (`L-ascorbic acid` in `GSE171566`; `Metformin` in `GSE164788` & `GSE247159`)
- **Across multiple independent studies (`2`):** Acetaminophen, Resveratrol (`Acetaminophen` in `GSE335920` & `GSE63935`; `Resveratrol` in `GSE164788` & `GSE63935`)

## 2. Strict (`Tier 1 + Tier 2`) vs. Broader (`Tier 1 + Tier 2 + Tier 3`) Allocations
| Criterion | Binary Cohort | Proposed 75:25 Dev (+ OOF Cal) | Proposed 75:25 Test | Test 95% Wilson CI (at ~80% acc) | Scientific Rationale & Limitations |
|---|---:|---|---|---|---|
| **Strict Authoritative (`Tier 1 + 2`)** | `39` (`27P / 12N`) | `29` (`20P / 9N`) | `10` (`7P / 3N`) | Sens (6/7): `[0.487, 0.974]` · Spec (2/3): `[0.208, 0.939]` | Highest label certainty (regulatory/OECD/NTP/Aschner/Martin only), but `n=3` test negatives yields wide specificity uncertainty. |
| **Broader Provisional (`Tier 1 + 2 + 3`)** | `63` (`43P / 20N`) | `47` (`32P / 15N`) | `16` (`11P / 5N`) | Sens (9/11): `[0.523, 0.949]` · Spec (4/5): `[0.376, 0.964]` | Better statistical power and `5` test negatives, but includes `24` Tier 3 publication-only chemicals (`16P`, `8N`). |
