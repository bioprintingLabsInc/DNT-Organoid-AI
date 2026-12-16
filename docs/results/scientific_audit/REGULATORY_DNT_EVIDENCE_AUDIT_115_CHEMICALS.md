# Regulatory DNT Evidence Audit — 115 Unique Chemicals (250-Comparison Cohort)

**Date (UTC):** 2026-12-16  
**Cohort Scope:** `250` scientifically accepted comparisons across `26` datasets (including `GSE222509` `tximport`–`DESeq2`, excluding `19` mixtures/biologics, `2` `NEEDS_REVIEW` `GSE63935` Day 16 comparisons, and `1` pending `GSE210682` dataset).

---

## 1. DNT Classification & Evidence Tier Summary (`115` Unique Chemicals)

| Category | Count | Details |
|---|---:|---|
| **Total Unique Chemicals** | **115** | `100%` of `250` accepted comparisons (`REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.csv`) |
| `POSITIVE` | **41** | Literature/EPA DNT/OECD 377 positive calls |
| `NEGATIVE` | **29** | Literature/EPA DNT/OECD 377 negative calls |
| `AMBIGUOUS` | **5** | Conflicting or inconclusive DNT evidence |
| `UNLABELED` | **40** | No DNT outcome label assigned (`NONE - unlabeled` [30] / `SEE LEGACY COLUMN - U` [10]) |

### Confidence Breakdown
- **`HIGH` (`12`):** `7` Tier A + `4` OECD 377 reference + `1` HIGH
- **`MEDIUM` (`23`):** `20` Tier A + `2` Tier B + `1` NTP library
- **`LOW` (`40`):** `30` Tier C + `9` Tier B + `1` NTP library
- **`UNLABELED / LEGACY` (`40`):** `30` `NONE - unlabeled` + `10` `SEE LEGACY COLUMN - U`
- **Clickable Literature/Regulatory URLs Present:** `54 / 115` (`61` lack a direct URL and require manual citation verification before formal training-label freeze).

---

## 2. Governance & Separation from Training Eligibility
- Existing DNT classifications and confidence ratings are preserved unchanged without fabrication or inference.
- `40` `UNLABELED`, `5` `AMBIGUOUS`, and `40` `LOW`-confidence chemicals remain flagged for independent review by Dr. Lee and Dr. Pranav before any supervised AI/ML training split.
