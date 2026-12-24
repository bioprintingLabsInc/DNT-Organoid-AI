# Task 4D — Final Publication-Based Validation Report (28 Datasets, 254 Comparisons)

Agreement is classified **only** when supported by an identifiable published finding (never inferred from DEG/pathway counts alone).

- **Comparison-Level Outcomes (`254`):** `QUANTITATIVE_REPRODUCTION` = 0, `QUALITATIVE_BIOLOGICAL_AGREEMENT` = 24, `CONFLICTING_FINDINGS` = 0, `UNAVAILABLE_EVIDENCE` = 230
- **Dataset-Level Rollup (`28`):** `QUANTITATIVE_REPRODUCTION` = 0, `QUALITATIVE_BIOLOGICAL_AGREEMENT` = 8, `CONFLICTING_FINDINGS` = 0, `UNAVAILABLE_EVIDENCE` = 20
- **`GSE252522` Reassessment:** Nonsignificant bulk whole-organoid DESeq2 changes (`padj = 0.28–0.99`) are **not** treated as proof of disagreement with Dony et al. 2025 (`PMID:39951527`) cell-type-specific scRNA-seq findings (`UNAVAILABLE_EVIDENCE` due to cell-type vs whole-organoid resolution difference).
- **`GSE129241` Method:** Executed via **`limma-trend`** (`limma_trend`), with Day 1 `MARCKSL1` (`LFC=-0.61, padj=1.48e-03`) in `QUALITATIVE_BIOLOGICAL_AGREEMENT` with Chanda et al. 2019 (`PMID:31155484`).

| Dataset | Method | Comps | Quant | Qual | Conflict | Unavail | Publication |
|---|---|---:|---:|---:|---:|---:|---|
| GSE129241 | limma_trend | 3 | 0 | 1 | 0 | 2 | [Chanda 2019 (PMID:31155484)](https://pubmed.ncbi.nlm.nih.gov/31155484/) |
| GSE157676 | deseq2_wald | 1 | 0 | 0 | 0 | 1 | [Lee 2020 (PMID:33311479)](https://pubmed.ncbi.nlm.nih.gov/33311479/) |
| GSE164788 | deseq2_wald | 8 | 0 | 5 | 0 | 3 | [Rodriguez 2021 (PMID:33589615)](https://pubmed.ncbi.nlm.nih.gov/33589615/) |
| GSE171566 | edger_tmm_qlf | 14 | 0 | 0 | 0 | 14 | [Caporale 2022 (PMID:35175820)](https://pubmed.ncbi.nlm.nih.gov/35175820/) |
| GSE186814 | deseq2_wald | 1 | 0 | 0 | 0 | 1 | [Meng 2022 (PMID:35351869)](https://pubmed.ncbi.nlm.nih.gov/35351869/) |
| GSE187006 | limma_trend | 2 | 0 | 0 | 0 | 2 | [Meng 2022 (PMID:35351869)](https://pubmed.ncbi.nlm.nih.gov/35351869/) |
| GSE210682 | deseq2_wald | 2 | 0 | 2 | 0 | 0 | [Dwivedi 2023 (PMID:37147277)](https://pubmed.ncbi.nlm.nih.gov/37147277/) |
| GSE213302 | deseq2_wald | 20 | 0 | 0 | 0 | 20 | [No linked PMID in GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213302) |
| GSE222509 | deseq2_tximport_wald | 1 | 0 | 1 | 0 | 0 | [Leung 2023 (PMID:36621967)](https://pubmed.ncbi.nlm.nih.gov/36621967/) |
| GSE232218 | deseq2_wald | 3 | 0 | 2 | 0 | 1 | [Takla 2023 (PMID:37443734)](https://pubmed.ncbi.nlm.nih.gov/37443734/) |
| GSE232669 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Hao 2026 (PMID:42230569)](https://pubmed.ncbi.nlm.nih.gov/42230569/) |
| GSE234766 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Rudibaugh 2023 (PMID:37398046)](https://pubmed.ncbi.nlm.nih.gov/37398046/) |
| GSE234767 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Rudibaugh 2023 (PMID:37398046)](https://pubmed.ncbi.nlm.nih.gov/37398046/) |
| GSE241071 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Hao 2026 (PMID:42230569)](https://pubmed.ncbi.nlm.nih.gov/42230569/) |
| GSE247159 | deseq2_wald | 4 | 0 | 0 | 0 | 4 | [Mohammadnia 2024 (PMID:38601917)](https://pubmed.ncbi.nlm.nih.gov/38601917/) |
| GSE252522 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Dony 2025 (PMID:39951527)](https://pubmed.ncbi.nlm.nih.gov/39951527/) |
| GSE262517 | deseq2_wald | 2 | 0 | 1 | 0 | 1 | [No linked PMID in GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262517) |
| GSE274212 | deseq2_wald | 3 | 0 | 3 | 0 | 0 | [No linked PMID in GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274212) |
| GSE275931 | deseq2_wald | 1 | 0 | 0 | 0 | 1 | [LaNoce 2024 (PMID:39569018)](https://pubmed.ncbi.nlm.nih.gov/39569018/) |
| GSE286054 | deseq2_wald | 1 | 0 | 0 | 0 | 1 | [Dang 2021 (PMID:32051547)](https://pubmed.ncbi.nlm.nih.gov/32051547/) |
| GSE294524 | deseq2_wald | 2 | 0 | 0 | 0 | 2 | [Wang 2026 (PMID:41586936)](https://pubmed.ncbi.nlm.nih.gov/41586936/) |
| GSE304103 | deseq2_wald | 12 | 0 | 0 | 0 | 12 | [Lopez-Rodriguez 2025 (PMID:41106325)](https://pubmed.ncbi.nlm.nih.gov/41106325/) |
| GSE315127 | deseq2_wald | 9 | 0 | 9 | 0 | 0 | [Zhang 2026 (PMID:42808816)](https://pubmed.ncbi.nlm.nih.gov/42808816/) |
| GSE316010 | deseq2_wald | 1 | 0 | 0 | 0 | 1 | [Mendez-Vazquez 2026 (PMID:42167917)](https://pubmed.ncbi.nlm.nih.gov/42167917/) |
| GSE324518 | limma_voom_mor_v1 | 2 | 0 | 0 | 0 | 2 | [Yu 2026 (PMID:42805933)](https://pubmed.ncbi.nlm.nih.gov/42805933/) |
| GSE335920 | limma_voom_mor_v1 | 18 | 0 | 0 | 0 | 18 | [No linked PMID in GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335920) |
| GSE348515 | deseq2_wald | 4 | 0 | 0 | 0 | 4 | [No linked PMID in GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348515) |
| GSE63935 | limma_trend | 130 | 0 | 0 | 0 | 130 | [Schwartz 2015 (PMID:26392547)](https://pubmed.ncbi.nlm.nih.gov/26392547/) |