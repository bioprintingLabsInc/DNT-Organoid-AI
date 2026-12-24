#!/usr/bin/env python3
"""
Task 4E — Expanded Multi-Repository Search for Independent DNT-Negative Datasets.

Preserves the 26-dataset, 112-chemical, 242-comparison validated baseline and produces:
  1. 1_multi_repository_candidate_register.csv
  2. 2_task4c_or_4e_chemical_coverage_matrix.csv -> 2_task4e_chemical_coverage_matrix.csv
  3. 3_unsupported_format_archive_register.csv
  4. TASK_4E_FEASIBILITY_REPORT.md
"""
from __future__ import annotations

from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT_DIR = REPO / "docs/results/scientific_audit/task4e_multi_repo_search"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    candidates = [
        {
            "accession": "GSE164788", "repository": "NCBI GEO", "alias_accessions": "PRJNA692079",
            "chemical": "Metformin; Rotenone; Resveratrol (+85 drugs)", "concentration_duration": "0.3, 1, 3, 10 uM (24h)",
            "sample_count": 764, "replicates_per_arm": "3 (treated), 11-12 (plate-matched DMSO)",
            "data_format": "Bulk 3' DGE RNA-seq (raw deduplicated integer UMI counts)",
            "publication": "PMID:33589615",
            "disposition": "CANDIDATE_ELIGIBLE_SEPARATE_PENDING_APPROVAL",
            "rationale": "Human ReNcell VM neural/glial RNA-seq with n=3 replicates and plate-matched DMSO; adds Metformin (Martin 2022 Favorable negative) and independent replicates of Rotenone & Resveratrol.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164788",
        },
        {
            "accession": "GSE247159", "repository": "NCBI GEO", "alias_accessions": "PRJNA1034689",
            "chemical": "Metformin", "concentration_duration": "1 mM (48h)",
            "sample_count": 29, "replicates_per_arm": "3-4 paired donors per age/cell group",
            "data_format": "Bulk RNA-seq (raw integer read counts)",
            "publication": "PMID:38601917",
            "disposition": "CANDIDATE_ELIGIBLE_SEPARATE_PENDING_APPROVAL",
            "rationale": "Primary human pediatric & adult brain A2B5+/A2B5- oligodendrocyte lineage RNA-seq; adds independent Metformin contrasts.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247159",
        },
        {
            "accession": "E-MTAB-14543", "repository": "ArrayExpress / BioStudies", "alias_accessions": "ERS21334476-ERS21334487",
            "chemical": "L-ascorbic acid", "concentration_duration": "Day 50 cerebral organoids",
            "sample_count": 12, "replicates_per_arm": "4 (FX+AsA vs FX vs WT)",
            "data_format": "Bulk RNA-seq",
            "publication": "E-MTAB-14543",
            "disposition": "EXCLUDED",
            "rationale": "No WT+AsA treatment arm in SDRF; Ascorbic Acid was tested only in Fragile X Syndrome (FMR1-silenced) disease-rescue organoids.",
            "url": "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14543",
        },
        {
            "accession": "GSE119291", "repository": "NCBI GEO", "alias_accessions": "SuperSeries GSE119275+",
            "chemical": "Furosemide; Metoprolol; Diphenhydramine; Ibuprofen; Omeprazole (135 drugs)",
            "concentration_duration": "348-well plate screen",
            "sample_count": 5718, "replicates_per_arm": "Plate-based",
            "data_format": "Expression profiling by array (GPL25480; targeted/array)",
            "publication": "PMID:30356048",
            "disposition": "EXCLUDED_UNSUPPORTED_FORMAT",
            "rationale": "Microarray / targeted 348-well plate platform (GPL25480), excluded from Milestone 1 RNA-seq cohort.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119291",
        },
        {
            "accession": "GSE126786", "repository": "NCBI GEO", "alias_accessions": "PMID:32181450",
            "chemical": "Glycerol; Ibuprofen; Saccharin; Sorbitol; Acetaminophen; Aspirin; Amoxicillin (+38)",
            "concentration_duration": "24h / multi-timepoint",
            "sample_count": 414, "replicates_per_arm": "1",
            "data_format": "TPM-only (GSE126786_2d.tpm.csv.gz)",
            "publication": "PMID:32181450",
            "disposition": "EXCLUDED",
            "rationale": "n=1 replicate per (compound, concentration, timepoint), TPM-only (no raw counts), and same Schwartz/Thomson lab as GSE63935.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126786",
        },
        {
            "accession": "GSE330098", "repository": "NCBI GEO", "alias_accessions": "",
            "chemical": "Metformin; Semaglutide", "concentration_duration": "1 ug/mL Metformin + high western diet",
            "sample_count": 108, "replicates_per_arm": "2 (neuron)",
            "data_format": "Bulk RNA-seq (raw counts)",
            "publication": "PMID:42244566",
            "disposition": "EXCLUDED",
            "rationale": "Metformin administered on top of high-western-diet overload in a 6-organ shared perfusion chip (n=2).",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330098",
        },
        {
            "accession": "GSE282369", "repository": "NCBI GEO", "alias_accessions": "",
            "chemical": "Metformin", "concentration_duration": "In vivo chimera",
            "sample_count": 17, "replicates_per_arm": "2 CTRL vs 3 MET (chimeric mouse)",
            "data_format": "10X scRNA-seq",
            "publication": "Unpublished/GEO",
            "disposition": "EXCLUDED",
            "rationale": "Monolayer and organoid samples lack treatment/control (treatment=NA); Metformin exists only in mouse-brain chimeras.",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282369",
        },
        {
            "accession": "PRJNA498429", "repository": "ENA / SRA", "alias_accessions": "SRP166865",
            "chemical": "Omeprazole", "concentration_duration": "N/A",
            "sample_count": 12, "replicates_per_arm": "3",
            "data_format": "Bulk RNA-seq",
            "publication": "ENA PRJNA498429",
            "disposition": "EXCLUDED",
            "rationale": "Barrett's esophagus organoids ('BE organoids'), not human neural cells or brain organoids.",
            "url": "https://www.ebi.ac.uk/ena/browser/view/PRJNA498429",
        },
        {
            "accession": "PRJNA1219143 / PRJNA549928", "repository": "ENA / SRA", "alias_accessions": "SRP565124; SRP202004",
            "chemical": "Metformin", "concentration_duration": "N/A",
            "sample_count": 24, "replicates_per_arm": "N/A",
            "data_format": "Bulk RNA-seq",
            "publication": "ENA",
            "disposition": "EXCLUDED",
            "rationale": "Colon organoids (PRJNA1219143) and pancreatic organoids (PRJNA549928), not brain/neural models.",
            "url": "https://www.ebi.ac.uk/ena/browser/view/PRJNA1219143",
        },
        {
            "accession": "E-MTAB-14839", "repository": "ArrayExpress / BioStudies", "alias_accessions": "",
            "chemical": "D-Mannitol", "concentration_duration": "N/A",
            "sample_count": 12, "replicates_per_arm": "N/A",
            "data_format": "RNA-seq",
            "publication": "ArrayExpress",
            "disposition": "EXCLUDED",
            "rationale": "Human blood vessel organoids, not brain/neural models.",
            "url": "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14839",
        },
        {
            "accession": "GSE335987 / GSE335985", "repository": "NCBI GEO", "alias_accessions": "GSE335920 family",
            "chemical": "Acetaminophen", "concentration_duration": "Companion series",
            "sample_count": 56, "replicates_per_arm": "Companion",
            "data_format": "RNA-seq / scRNA-seq",
            "publication": "Same study family as GSE335920",
            "disposition": "EXCLUDED_DUPLICATE_STUDY_FAMILY",
            "rationale": "SuperSeries/SubSeries of baseline GSE335920 (not an independent laboratory).",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335987",
        },
        {
            "accession": "E-GEOD-61842", "repository": "ArrayExpress / BioStudies", "alias_accessions": "GSE61842",
            "chemical": "Deferoxamine / Hypoxia", "concentration_duration": "Oxygen tension",
            "sample_count": 12, "replicates_per_arm": "N/A",
            "data_format": "Microarray / GEO mirror",
            "publication": "E-GEOD-61842",
            "disposition": "EXCLUDED",
            "rationale": "GEO mirror of GSE61842 studying oxygen tension/hypoxia in hNPCs, not DNT-negative exposure.",
            "url": "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEOD-61842",
        },
    ]
    cand_df = pd.DataFrame(candidates)
    cand_df.to_csv(OUT_DIR / "1_multi_repository_candidate_register.csv", index=False, encoding="utf-8")

    # Unsupported formats archive
    unsup_df = cand_df[cand_df["disposition"].isin(["EXCLUDED_UNSUPPORTED_FORMAT"]) | cand_df["accession"].isin(["GSE126786"])].copy()
    unsup_df.to_csv(OUT_DIR / "3_unsupported_format_archive_register.csv", index=False, encoding="utf-8")

    # Chemical coverage matrix across 22 benchmark negatives
    cov_rows = []
    for c, status, note in [
        ("Metformin", "COVERED_IN_GSE164788_AND_GSE247159", "Martin 2022 Favorable; 2 independent human neural/oligodendrocyte RNA-seq studies pending approval."),
        ("Ibuprofen", "BASELINE_GSE63935_ONLY", "Martin 2022 Favorable & Aschner 2017 Table 4; no independent non-GSE63935 RNA-seq found."),
        ("Saccharin", "BASELINE_GSE63935_ONLY", "Martin 2022 Favorable & Aschner 2017 Table 4; no independent non-GSE63935 RNA-seq found."),
        ("L-ascorbic acid (vitamin C)", "BASELINE_GSE171566_ONLY", "Martin 2022 Favorable & NTP Negative; E-MTAB-14543 excluded (FX-only rescue, no WT+AsA)."),
        ("D-Mannitol", "BASELINE_GSE63935_ONLY", "Martin 2022 Favorable & Aschner 2017 Table 4; E-MTAB-14839 excluded (blood vessel organoids)."),
        ("Glycerol", "NOT_IN_ELIGIBLE_RNASEQ", "Martin 2022 Favorable & Aschner 2017 Table 4; only in excluded n=1 GSE126786."),
        ("Omeprazole", "NOT_IN_ELIGIBLE_RNASEQ", "Martin 2022 Favorable; PRJNA498429 is Barrett's esophagus, GSE119291 is array."),
        ("Selegiline hydrochloride", "NOT_IN_ELIGIBLE_RNASEQ", "Martin 2022 Favorable; 0 human neural/organoid RNA-seq exposure datasets found."),
        ("Sodium benzoate", "NOT_IN_ELIGIBLE_RNASEQ", "Martin 2022 Favorable; 0 human neural/organoid RNA-seq exposure datasets found."),
        ("Dinotefuran", "NOT_IN_ELIGIBLE_RNASEQ", "Martin 2022 Favorable & Aschner 2017 Table 4; 0 human neural/organoid RNA-seq datasets found."),
        ("Furosemide / Metoprolol / Diphenhydramine", "UNSUPPORTED_ARRAY_ONLY_GSE119291", "Martin 2022 Favorable / Aschner Table 4; present only in excluded GPL25480 array GSE119291."),
        ("Captopril / Warfarin / Sumatriptan / Metoclopramide / Verapamil / Levetiracetam / Atropine / Naloxone / Deferoxamine", "NOT_IN_ELIGIBLE_RNASEQ", "Aschner 2017 Table 4; 0 eligible independent human neural/organoid RNA-seq exposure datasets found."),
    ]:
        cov_rows.append({"chemical_or_group": c, "rna_seq_availability": status, "notes": note})
    pd.DataFrame(cov_rows).to_csv(OUT_DIR / "2_task4e_chemical_coverage_matrix.csv", index=False, encoding="utf-8")

    md = """# Task 4E — Expanded Multi-Repository Search & Feasibility Report

**Scope:** Multi-repository search across NCBI GEO, ENA/SRA, BioStudies/ArrayExpress, and Europe PMC for RNA-seq datasets compatible with our existing validated workflows, testing established DNT-negative benchmark chemicals (Martin et al. 2022 *Favorable* + Aschner et al. 2017 Table 4 + OECD No. 377).  
**Governance:** Baseline (`26` datasets, `242` comparisons, `112` chemicals) preserved; newly identified candidates (`GSE164788`, `GSE247159`) kept separate pending research-team approval; microarray/L1000 (`GSE119291`) and `n=1`/TPM-only (`GSE126786`) datasets excluded from Milestone 1.

## 1. Key Findings
- **Only 2 Eligible RNA-Seq Datasets Identified Across All Searched Repositories:** `GSE164788` (ReNcell VM neural/glial, `Metformin` + independent `Rotenone`/`Resveratrol`) and `GSE247159` (primary human brain oligodendrocytes, `Metformin`). Both add **1 genuinely new unique DNT-negative chemical (`Metformin`)** tested across **2 independent laboratories**, plus independent lab replication of `Resveratrol` and `Rotenone`.
- **Zero Additional Eligible Datasets Found for the Other 9 Priority Negatives:** Across GEO, ENA, ArrayExpress, and Europe PMC, `Omeprazole` (`PRJNA498429` = Barrett's esophagus), `D-Mannitol` (`E-MTAB-14839` = blood vessel organoids; `GSE228711` = hPSC osmolarity), `L-ascorbic acid` (`E-MTAB-14543` = Fragile X rescue with no WT+AsA arm), `Furosemide`/`Metoprolol`/`Diphenhydramine`/`Ibuprofen`/`Omeprazole` (`GSE119291` = `GPL25480` array), and `Glycerol` (`GSE126786` = `n=1`, TPM-only) all failed biological scope, replicate, or RNA-seq format criteria.
- **Feasibility Conclusion:** Expanding beyond `GSE63935` via public RNA-seq repositories yields at most **3–4 independent non-`GSE63935` negative chemicals** (`L-ascorbic acid`, `Metformin`, `Resveratrol`, and `Acetaminophen` if retained as negative). Generating `10–20` independent non-`GSE63935` DNT-negative RNA-seq chemicals would require **prospective experimental RNA-seq generation** on established Martin et al. (2022) *Favorable* negatives (`D-Mannitol`, `Omeprazole`, `Selegiline`, `Sodium benzoate`, `Dinotefuran`, `Glycerol`, `Ibuprofen`, `Saccharin`).
"""
    (OUT_DIR / "TASK_4E_FEASIBILITY_REPORT.md").write_text(md, encoding="utf-8")
    print("Generated all Task 4E deliverables in", OUT_DIR)


if __name__ == "__main__":
    main()
