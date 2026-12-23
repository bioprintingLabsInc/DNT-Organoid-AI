# Task 2 — Statistical Threshold Validation (`FDR < 0.05` vs. `FDR < 0.01`)

**Baseline Commit:** `88eea0143dc079c4067369d26d226fb836eae35f`  
**Scope:** `26` accepted datasets, `242` accepted comparisons (`135` `limma_trend`, `72` `deseq2_wald`, `20` `limma_voom_mor_v1`, `14` `edger_tmm_qlf`, `1` `deseq2_tximport_wald`), `112` unique chemicals (`44` Positive, `24` Negative, `20` Ambiguous, `24` Unlabeled), `756` unique active GSMs. All `31` excluded/pending comparisons remain excluded.

---

## 1. Gene-Level & Pathway Threshold Comparison

| Metric | `FDR < 0.05` | `FDR < 0.01` | Retention / Change |
|---|---:|---:|---|
| **Total Significant DEGs (`242` comps)** | `300,286` | `180,818` | `60.22%` retained (`100%` strict subset) |
| **Median DEGs / Comparison** | `140.5` | `17.0` | `-87.9%` median shift |
| **Comparisons with `0` DEGs** | `7` | `15` | `+8` comparisons lose all DEGs (`4` Positive, `1` Negative, `3` Unlabeled) |
| **GO BP Significant Hits** | `95,402` | `50,289` | `52.71%` retained (`8,665 -> 4,724` brain-dev hits) |
| **KEGG Significant Hits** | `11,583` | `6,595` | `56.94%` retained (`546 -> 335` brain-dev hits) |
| **`GSE210682` Line A (`3v3`)** | `10,145` | `8,061` | `79.46%` retained |
| **`GSE210682` Line B (`4v4`)** | `6,373` | `4,227` | `66.33%` retained |

---

## 2. Signature & DNT-Class Implications

| DNT Class | Chemicals | Comparisons | Total DEGs (`0.05 -> 0.01`) | Median DEGs (`0.05 -> 0.01`) | Retained % |
|---|---:|---:|---|---:|---:|
| **Positive** | `44` | `98` | `130,924 -> 72,852` | `184.5 -> 16.0` | `55.64%` |
| **Negative** | `24` | `68` | `66,297 -> 34,981` | `74.0 -> 16.0` | `52.76%` |
| **Ambiguous** | `20` | `29` | `16,101 -> 8,921` | `59.0 -> 16.0` | `55.41%` |
| **Unlabeled** | `24` | `47` | `86,964 -> 64,064` | `143.0 -> 37.0` | `73.67%` |

- **Recurrent Genes Across DNT-Positive Chemicals:** Genes significant in `>= 10` distinct DNT-positive chemicals drop from **`1,150`** (`FDR < 0.05`) to **`23`** (`FDR < 0.01`, a `98.0%` loss); at `>= 15` chemicals, they drop from **`349`** to **`0`**.

---

## 3. Evidence-Based Recommendation

**Use both thresholds for distinct purposes: retain `FDR < 0.05` as the primary discovery and feature-engineering threshold, and use `FDR < 0.01` as a Tier-1 high-stringency prioritization layer.**

- **Rationale:** `FDR < 0.01` controls the expected proportion of false discoveries among rejected hypotheses at `1%` (not a literal `99%` confidence level), but in `n = 2–3` organoid studies it collapses median DEGs per comparison from `140.5` to `17.0`, eliminates all DEGs in `4` DNT-positive comparisons, and reduces cross-chemical recurrent positive genes (`>= 10` chemicals) from `1,150` to `23`. Preserving `FDR < 0.05` (and full ranked lists for GSEA) protects sensitivity to genuine moderate-effect neurodevelopmental signals, while `FDR < 0.01` cleanly highlights high-priority biomarker candidates.
