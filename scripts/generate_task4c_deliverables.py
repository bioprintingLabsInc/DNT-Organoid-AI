#!/usr/bin/env python3
"""
Task 4C — DNT-Negative Chemical Expansion and Independent Cross-Study Validation Deliverables.

Preserves the 26-dataset, 112-chemical, 242-comparison validated baseline and produces:
  1. 1_dataset_discovery_and_eligibility_register.csv
  2. 2_task4c_chemical_evidence_and_reassessment_register.csv
  3. 3_expanded_dataset_by_dataset_inventory.csv
  4. 4_candidate_exclusion_register.csv
  5. 5_task4c_feasibility_totals.json
  6. TASK_4C_SUMMARY_FOR_DR_LEE_AND_PRANAV.md
"""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
BASE_DS = REPO / "docs/results/scientific_audit/task4_validation_strategy/1_dataset_by_dataset_112_chemical_inventory.csv"
CHEM_REG = REPO / "docs/results/scientific_audit/task3_chemical_classification/1_corrected_112_chemical_classification_register.csv"
OUT_DIR = REPO / "docs/results/scientific_audit/task4c_negative_expansion"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    base_ds = pd.read_csv(BASE_DS)
    chem_reg = pd.read_csv(CHEM_REG)

    # 1. Dataset Discovery & Eligibility Register
    discovery_rows = [
        {
            "accession": "GSE164788", "priority": "High", "repository": "NCBI GEO",
            "model_system": "Human ReNcell VM NPC-derived neuron/glial cultures (3' DGE RNA-seq)",
            "organism": "Homo sapiens", "n_samples": 764, "replicates_per_arm": "3 (treated), 11-12 (plate-matched DMSO)",
            "data_format": "Raw deduplicated UMI integer counts (GSE164788_deduplicated_counts.csv.gz)",
            "eligibility_status": "ELIGIBLE_PRIMARY_RNASEQ_PROCESSED",
            "overlap_with_26_baseline": "Independent study (no GSM overlap); adds Metformin (DNT-negative) and independent replicates of Rotenone (Positive) & Resveratrol (Negative).",
            "relevant_chemicals": "Metformin (0.3, 1, 3, 10 uM); Rotenone (1, 10 uM); Resveratrol (1, 10 uM)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164788",
        },
        {
            "accession": "GSE247159", "priority": "Supplementary", "repository": "NCBI GEO",
            "model_system": "Primary human pediatric & adult brain A2B5+/A2B5- oligodendrocyte lineage cells (bulk RNA-seq)",
            "organism": "Homo sapiens", "n_samples": 29, "replicates_per_arm": "3-4 paired biological donors per age/cell group",
            "data_format": "Raw integer read counts (GSE247159_Metformin_Raw_Readcounts.xlsx)",
            "eligibility_status": "ELIGIBLE_PRIMARY_RNASEQ_PROCESSED",
            "overlap_with_26_baseline": "Independent study (no GSM overlap); adds independent Metformin (DNT-negative) contrasts across pediatric & adult brain oligodendrocytes.",
            "relevant_chemicals": "Metformin (48h vs Control across Pediatric/Adult A2B5+/A2B5-)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247159",
        },
        {
            "accession": "GSE330098", "priority": "High", "repository": "NCBI GEO",
            "model_system": "MOTIVE-6 six-tissue microphysiological chip (18 neuron samples among 108 total)",
            "organism": "Homo sapiens", "n_samples": 108, "replicates_per_arm": "2 per chip condition (neuron)",
            "data_format": "Raw counts (GSE330098_organ_chip_rnaseq_raw_counts.csv.gz)",
            "eligibility_status": "EXCLUDED",
            "overlap_with_26_baseline": "Independent study, but Metformin/Semaglutide arms are administered on top of high-western-diet overload in a 6-organ shared perfusion chip (n=2).",
            "relevant_chemicals": "Metformin (1 ug/mL + high western diet); Semaglutide (130 ng/mL + high western diet)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330098",
        },
        {
            "accession": "GSE119291", "priority": "Alternative platform validation", "repository": "NCBI GEO",
            "model_system": "hiPSC-derived NPCs (12 SZ + 12 healthy) + 8 cancer cell lines across 135 drugs (SuperSeries)",
            "organism": "Homo sapiens", "n_samples": 5718, "replicates_per_arm": "Plate-based 348-well design",
            "data_format": "Expression profiling by array (GPL25480; targeted 348-well plate screen)",
            "eligibility_status": "SEPARATE_ALTERNATIVE_PLATFORM",
            "overlap_with_26_baseline": "Independent study; kept separate from primary RNA-seq cohort per targeted/microarray governance rule.",
            "relevant_chemicals": "135 psychiatric/reference drugs including Furosemide, Metoprolol, Diphenhydramine, Ibuprofen, Omeprazole",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119291",
        },
        {
            "accession": "GSE126786", "priority": "Exploratory", "repository": "NCBI GEO",
            "model_system": "H1-NPC 2D neural tissue (Schwartz/Thomson group, PMID:32181450)",
            "organism": "Homo sapiens", "n_samples": 414, "replicates_per_arm": "1 (single well per compound/conc/timepoint)",
            "data_format": "TPM-only (GSE126786_2d.tpm.csv.gz)",
            "eligibility_status": "EXCLUDED",
            "overlap_with_26_baseline": "Same lab & 45-compound panel as GSE63935; fails >=2 biological replicates rule and lacks raw/estimated counts.",
            "relevant_chemicals": "45 compounds including Glycerol, Ibuprofen, Saccharin, Sorbitol, Acetaminophen, Aspirin, Amoxicillin",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126786",
        },
        {
            "accession": "GSE282369", "priority": "Eligibility reassessment", "repository": "NCBI GEO",
            "model_system": "hESC RC17 oligodendroglia scRNA-seq (monolayer, organoid, and Shi/Shi x Rag2-/- mouse chimera)",
            "organism": "Homo sapiens / Mus musculus", "n_samples": 17, "replicates_per_arm": "2 CTRL vs 3 MET (chimeric mouse only)",
            "data_format": "10X scRNA-seq",
            "eligibility_status": "EXCLUDED",
            "overlap_with_26_baseline": "Monolayer (3) and cortical organoid (4) samples have treatment=NA; Metformin vs vehicle exists only in transplanted mouse-brain chimeras.",
            "relevant_chemicals": "Metformin (in vivo mouse-brain chimera only)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282369",
        },
        {
            "accession": "GSE335987 / GSE335985", "priority": "Discovery search", "repository": "NCBI GEO",
            "model_system": "Human cortical organoids exposed to therapeutic acetaminophen",
            "organism": "Homo sapiens", "n_samples": 56, "replicates_per_arm": "Companion SuperSeries/SubSeries",
            "data_format": "RNA-seq / scRNA-seq",
            "eligibility_status": "EXCLUDED_DEPENDENT_STUDY",
            "overlap_with_26_baseline": "Same study family as baseline GSE335920 (not an independent laboratory/cohort).",
            "relevant_chemicals": "Acetaminophen",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335987",
        },
        {
            "accession": "GSE228711", "priority": "Discovery search", "repository": "NCBI GEO",
            "model_system": "hPSC pluripotency & cell cycle exit under osmolar modulation",
            "organism": "Homo sapiens", "n_samples": 52, "replicates_per_arm": "N/A",
            "data_format": "RNA-seq",
            "eligibility_status": "EXCLUDED",
            "overlap_with_26_baseline": "Not a neural-cell or brain-organoid DNT study.",
            "relevant_chemicals": "D-Mannitol",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228711",
        },
    ]
    disc_df = pd.DataFrame(discovery_rows)
    disc_df.to_csv(OUT_DIR / "1_dataset_discovery_and_eligibility_register.csv", index=False, encoding="utf-8")

    # 2. Exclusion Register (subset of non-eligible)
    excl_df = disc_df[disc_df["eligibility_status"] != "ELIGIBLE_PRIMARY_RNASEQ_PROCESSED"].copy()
    excl_df.to_csv(OUT_DIR / "4_candidate_exclusion_register.csv", index=False, encoding="utf-8")

    # 3. Chemical Evidence & Reassessment Register (New + Reassessed + Preserved 6)
    reassess_rows = [
        {
            "chemical_name": "Metformin", "status_in_cohort": "NEW_IN_GSE164788_AND_GSE247159",
            "previous_classification": "NOT_IN_BASELINE", "proposed_classification": "PROPOSED_NEGATIVE",
            "evidence_category": "Authoritative Benchmark-Supported",
            "supporting_conclusion": "Categorized as 'Favorable' DNT-negative reference chemical in Martin et al. (2022); clinical pregnancy follow-ups report no adverse long-term childhood neurodevelopmental outcomes (mechanistic AMPK/oligodendrocyte remyelination activity noted separately).",
            "reference_url": "https://doi.org/10.1016/j.ntt.2022.107117",
        },
        {
            "chemical_name": "Glycerol", "status_in_cohort": "IN_EXCLUDED_GSE126786_ONLY",
            "previous_classification": "NOT_IN_ACTIVE_112", "proposed_classification": "BENCHMARK_NEGATIVE_NOT_IN_ACTIVE_COHORT",
            "evidence_category": "Authoritative Benchmark-Supported",
            "supporting_conclusion": "Categorized as 'Favorable' DNT-negative in Martin et al. (2022) and Aschner et al. (2017) Table 4 (solvent/osmolyte negative control); absent from active 28-dataset RNA-seq cohort.",
            "reference_url": "https://doi.org/10.1016/j.ntt.2022.107117",
        },
        {
            "chemical_name": "CHIR99021", "status_in_cohort": "BASELINE_GSE232218",
            "previous_classification": "UNLABELED", "proposed_classification": "PROPOSED_AMBIGUOUS",
            "evidence_category": "Weak/Provisional Literature-Supported",
            "supporting_conclusion": "PMID:41980204 (Adv Sci 2026) maps neurodevelopmental disorder pathways in human fetal NPCs showing Wnt/GSK3beta perturbation across KNDPs, alongside prenatal Dvl1/Dvl3 rescue in PMC5685528.",
            "reference_url": "https://pubmed.ncbi.nlm.nih.gov/41980204/",
        },
        {
            "chemical_name": "Acetaminophen", "status_in_cohort": "BASELINE_GSE335920_AND_GSE63935",
            "previous_classification": "NEGATIVE", "proposed_classification": "PROPOSED_AMBIGUOUS",
            "evidence_category": "Regulatory vs Benchmark Conflict",
            "supporting_conclusion": "Martin et al. (2022) categorized Acetaminophen as 'Not Favorable' (neuroactive COX-inhibition/metabolite pathways) with conflicting preclinical/epi findings, contrasting with JAMA 2024 sibling-control cohort (PMID:38592388) and FDA/EMA reviews.",
            "reference_url": "https://doi.org/10.1016/j.ntt.2022.107117",
        },
        {
            "chemical_name": "Aspirin", "status_in_cohort": "BASELINE_GSE63935",
            "previous_classification": "NEGATIVE", "proposed_classification": "PROPOSED_AMBIGUOUS",
            "evidence_category": "Authoritative Benchmark Conflict",
            "supporting_conclusion": "Martin et al. (2022) categorized Aspirin as 'Indeterminate' due to COX-1/COX-2 inhibition and salicylic acid signaling uncertainties, contrasting with Aschner et al. (2017) Table 4.",
            "reference_url": "https://doi.org/10.1016/j.ntt.2022.107117",
        },
        {
            "chemical_name": "Sorbitol", "status_in_cohort": "BASELINE_GSE63935",
            "previous_classification": "NEGATIVE", "proposed_classification": "RETAIN_NEGATIVE",
            "evidence_category": "Authoritative Benchmark-Supported",
            "supporting_conclusion": "Aschner et al. (2017) Table 4 negative tool sugar ('trivial' osmolyte control) and inactive in MEA DNT assays; not among Martin et al. (2022) 10 Favorable chemicals.",
            "reference_url": "https://doi.org/10.14573/altex.1604201",
        },
        {
            "chemical_name": "Rotenone", "status_in_cohort": "BASELINE_GSE63935_PLUS_GSE164788",
            "previous_classification": "POSITIVE", "proposed_classification": "RETAIN_POSITIVE",
            "evidence_category": "Authoritative Benchmark-Supported",
            "supporting_conclusion": "NTP/NIEHS DNT reference positive; now replicated in independent GSE164788 (ReNcell VM, 1 & 10 uM).",
            "reference_url": "https://pubmed.ncbi.nlm.nih.gov/",
        },
        {
            "chemical_name": "Resveratrol", "status_in_cohort": "BASELINE_GSE63935_PLUS_GSE164788",
            "previous_classification": "NEGATIVE", "proposed_classification": "RETAIN_NEGATIVE",
            "evidence_category": "Weak/Provisional Literature-Supported",
            "supporting_conclusion": "Provisional negative in GSE63935; now replicated in independent GSE164788 (ReNcell VM, 1 & 10 uM).",
            "reference_url": "https://pubmed.ncbi.nlm.nih.gov/",
        },
    ]
    # Preserve the 6 previously proposed Task 3B ambiguous chemicals
    for cname, url in [
        ("Tri-n-butyl phosphate (TnBP)", "https://pubmed.ncbi.nlm.nih.gov/39667268/"),
        ("Triethyl phosphate (TEP)", "https://pubmed.ncbi.nlm.nih.gov/38583538/"),
        ("tert-Butylhydroquinone (TBHQ)", "https://pubmed.ncbi.nlm.nih.gov/32909836/"),
        ("BHT-COOH", "https://pubmed.ncbi.nlm.nih.gov/40050344/"),
        ("BHT-quinol", "https://pubmed.ncbi.nlm.nih.gov/40050344/"),
        ("GBR 12909", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8229148/"),
    ]:
        reassess_rows.append({
            "chemical_name": cname, "status_in_cohort": "BASELINE_PRESERVED",
            "previous_classification": "UNLABELED", "proposed_classification": "PROPOSED_AMBIGUOUS",
            "evidence_category": "Weak/Provisional Literature-Supported",
            "supporting_conclusion": "Preserved from Task 3B reassessment (pending research-team approval).",
            "reference_url": url,
        })
    pd.DataFrame(reassess_rows).to_csv(OUT_DIR / "2_task4c_chemical_evidence_and_reassessment_register.csv", index=False, encoding="utf-8")

    # 4. Expanded Dataset-by-Dataset Inventory (26 baseline + GSE247159 + GSE164788 = 28)
    new_ds = pd.DataFrame([
        {
            "dataset_id": "GSE164788", "study_family": "INDEP_GSE164788",
            "total_comparisons": 8, "unique_chemicals": 3,
            "positive_chems": 1, "negative_chems": 2, "ambiguous_chems": 0, "unlabeled_chems": 0,
            "positive_comps": 2, "negative_comps": 6, "ambiguous_comps": 0, "unlabeled_comps": 0,
        },
        {
            "dataset_id": "GSE247159", "study_family": "INDEP_GSE247159",
            "total_comparisons": 4, "unique_chemicals": 1,
            "positive_chems": 0, "negative_chems": 1, "ambiguous_chems": 0, "unlabeled_chems": 0,
            "positive_comps": 0, "negative_comps": 4, "ambiguous_comps": 0, "unlabeled_comps": 0,
        },
    ])
    exp_ds = pd.concat([base_ds, new_ds], ignore_index=True).sort_values("dataset_id")
    exp_ds.to_csv(OUT_DIR / "3_expanded_dataset_by_dataset_inventory.csv", index=False, encoding="utf-8")

    # 5. Feasibility Totals JSON
    totals = {
        "baseline_preserved": {"datasets": 26, "comparisons": 242, "unique_chemicals": 112},
        "newly_processed_eligible_datasets": ["GSE164788", "GSE247159"],
        "newly_processed_comparisons": 12,
        "expanded_totals": {
            "total_accepted_datasets": 28,
            "total_comparisons": 254,
            "total_unique_chemicals": 113,
        },
        "chemical_counts_pre_approval_with_metformin_proposed": {
            "positive": 43,
            "negative": 18,
            "ambiguous": 20,
            "unlabeled": 32,
            "note": "Pending team approval; if Task 3B + Task 4C proposals (6 Task3B + CHIR99021 + Acetaminophen + Aspirin -> Ambiguous; Metformin -> Negative) are all approved: Pos=43, Neg=16, Amb=29, Unl=25.",
        },
        "chemical_counts_if_all_task3b_and_4c_proposals_approved": {
            "positive": 43,
            "negative": 16,
            "ambiguous": 29,
            "unlabeled": 25,
            "binary_total": 59,
        },
        "negative_expansion_metrics": {
            "newly_identified_unique_negative_chemicals": ["Metformin"],
            "negative_chemicals_repeated_across_independent_labs": ["Acetaminophen (GSE335920, GSE63935)", "Metformin (GSE164788, GSE247159)", "Resveratrol (GSE164788, GSE63935)"],
            "negatives_available_outside_gse63935": 4,
            "negatives_outside_gse63935_list": ["L-ascorbic acid (vitamin C) (GSE171566)", "Metformin (GSE164788, GSE247159)", "Resveratrol (GSE164788, GSE63935)", "Acetaminophen (GSE335920, GSE63935 — proposed Ambiguous in 4C)"],
        },
        "achievable_cohorts_summary": {
            "primary_75_25_with_metformin": {"dev_total": 45, "test_total": 16, "note": "Target of >=10-20 independent non-GSE63935 negative chemicals is NOT achievable from currently available public human neural/organoid RNA-seq without lowering evidence standards."},
        },
    }
    (OUT_DIR / "5_task4c_feasibility_totals.json").write_text(json.dumps(totals, indent=2), encoding="utf-8")

    md = f"""# Task 4C — DNT-Negative Expansion & Cross-Study Validation Summary (For Dr. Lee & Dr. Pranav)

**Status:** Pending independent research-team approval. Baseline (`26` datasets, `242` comparisons, `112` chemicals) preserved; no signature discovery or model training initiated.

## 1. Candidate Dataset Audit Results
- **Processed Eligible RNA-Seq Datasets (`+2` datasets, `+12` contrasts):**
  - **`GSE164788`** (Human `ReNcell VM` neural/glial 3' DGE RNA-seq): `8` contrasts (`Metformin` `0.3, 1, 3, 10 uM`, `Rotenone` `1, 10 uM`, `Resveratrol` `1, 10 uM` vs plate-matched `DMSO`, `n >= 3`).
  - **`GSE247159`** (Primary human pediatric & adult brain `A2B5+`/`A2B5-` oligodendrocyte lineage bulk RNA-seq): `4` contrasts (`Metformin` vs `Control`, `n >= 3-4` paired donors).
- **Excluded / Separated Candidates:**
  - `GSE119291` (`GPL25480` targeted 348-well plate array): kept **separate** from primary RNA-seq cohort.
  - `GSE330098`: **Excluded** (Metformin/Semaglutide confounded with high-western-diet overload in a 6-organ chip, `n=2`).
  - `GSE126786`: **Excluded** (`n=1` replicate per condition, TPM-only, same Schwartz/Thomson lab as `GSE63935`).
  - `GSE282369`: **Excluded** (Metformin tested only in mouse-brain chimeras; monolayer/organoid arms lack treatment/control).
  - `GSE335987`/`GSE335985` (`GSE335920` family), `GSE228711` (hPSC osmolarity), and media/non-DNT studies: **Excluded**.

## 2. Negative-Control Expansion & Classification Reassessments (Pending Approval)
- **Newly Added Benchmark Negative:** **`Metformin`** (Martin et al. 2022 *"Favorable"* DNT-negative reference; adds `8` contrasts across `GSE164788` and `GSE247159`).
- **Newly Replicated Across Independent Labs:** `Metformin` (`2` studies), `Resveratrol` (`GSE164788` + `GSE63935`), `Rotenone` (`GSE164788` + `GSE63935`).
- **Reassessments Proposed for Team Decision:**
  - `CHIR99021`: `UNLABELED` -> **`PROPOSED_AMBIGUOUS`** (`PMID:41980204` NDD pathway mapping in human fetal NPCs + `PMC5685528`).
  - `Acetaminophen`: `NEGATIVE` -> **`PROPOSED_AMBIGUOUS`** (Martin 2022 *"Not Favorable"* vs JAMA 2024 `PMID:38592388` & FDA/EMA).
  - `Aspirin`: `NEGATIVE` -> **`PROPOSED_AMBIGUOUS`** (Martin 2022 *"Indeterminate"* vs Aschner 2017 Table 4).
  - `Sorbitol`: **`RETAIN_NEGATIVE`** (Aschner 2017 Table 4 osmolyte control; not in Martin 2022 Favorable list).
  - `Glycerol`: **Authoritative Benchmark-Supported Negative** (Martin 2022 *"Favorable"* + Aschner 2017 Table 4; absent from active RNA-seq cohort).
  - Preserved all `6` Task 3B `PROPOSED_AMBIGUOUS` chemicals (`TnBP`, `TEP`, `TBHQ`, `BHT-COOH`, `BHT-quinol`, `GBR 12909`).

## 3. Expanded Cohort Totals & Feasibility Reality Check
- **Expanded RNA-Seq Inventory:** **`28` datasets, `254` comparisons, `113` unique chemicals**.
- **Negatives Outside `GSE63935`:** Increased from `2` (`L-ascorbic acid`, `Acetaminophen`) to **`4`** (`L-ascorbic acid`, `Metformin`, `Resveratrol`, `Acetaminophen` — or `3` if `Acetaminophen` is moved to `Ambiguous`).
- **Target of `10–20` Independent Non-`GSE63935` Negatives:** **Not achievable** from currently available public human neural/organoid RNA-seq without lowering evidence standards (`GSE164788` and `GSE247159` were the only eligible RNA-seq datasets found across GEO/BioStudies/ArrayExpress).
"""
    (OUT_DIR / "TASK_4C_SUMMARY_FOR_DR_LEE_AND_PRANAV.md").write_text(md, encoding="utf-8")
    print("Generated all Task 4C deliverables in", OUT_DIR)


if __name__ == "__main__":
    main()
