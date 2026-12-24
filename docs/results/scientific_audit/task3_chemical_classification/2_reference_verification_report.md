# Task 3 — Reference Verification & Chemical Classification Report

## 1. Cohort & Evidence Tier Summary
- **Active Datasets:** 26
- **Active Accepted Comparisons:** 242
- **Active Unique Chemicals:** 112
- **Task 3 Classification Counts:** Positive = 43, Negative = 17, Ambiguous = 20, Unlabeled = 32
- **Evidence Tier Totals (112 Chemicals):** Regulatory-Confirmed = 18, Authoritative Benchmark-Supported = 29, Weak/Provisional Literature-Supported = 33, Insufficient / No Established DNT Classification = 32

| Classification | Regulatory-Confirmed | Authoritative Benchmark-Supported | Weak/Provisional Literature-Supported | Insufficient / No DNT Classification | Total |
|---|---:|---:|---:|---:|---:|
| POSITIVE | 7 | 20 | 16 | 0 | 43 |
| NEGATIVE | 1 | 6 | 10 | 0 | 17 |
| AMBIGUOUS | 10 | 3 | 7 | 0 | 20 |
| UNLABELED | 0 | 0 | 0 | 32 | 32 |

## 2. Task 3B Reassessment of 32 Unlabeled Chemicals (Pending Team Approval)
- **Proposed Reclassifications (Weak/Provisional):** `5` chemicals proposed as `AMBIGUOUS` (`Tri-n-butyl phosphate`, `Triethyl phosphate`, `BHT-COOH`, `BHT-quinol`, `GBR 12909`); `27` retained as `UNLABELED`.
- **Post-Approval Totals (if approved):** Positive = 43, Negative = 17, Ambiguous = 25, Unlabeled = 27.
- **Identity Resolutions (`PMC13504553`):** `DG` verified as **Dodecyl gallate** (CAS `1166-52-5`); `DTBP` corrected from `2,6-Di-tert-butylphenol` to **2,4-Di-tert-butylphenol** (CAS `96-76-4`).
- **Circularity & Misattribution Fixes:** Excluded `PMID:42456843` (`Jung et al. 2026`, human neurospheres + RNA-seq) for `Dipropyl phthalate` due to direct overlap with `GSE274212`; excluded `PMID:32909836` from `TBHQ` (tests BHA).
- **Potential Negatives (`Arabinose`, `Maltose`, `Ficoll 400`, `PEG 3350`, `PVP`, `Carbenicillin`, `GBR 12909`):** None meet DNT-negative criteria (`GBR 12909` proposed `AMBIGUOUS`; others remain `UNLABELED`).