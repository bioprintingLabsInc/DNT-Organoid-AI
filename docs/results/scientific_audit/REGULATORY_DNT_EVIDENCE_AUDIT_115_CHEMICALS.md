# Weight-of-Evidence (WoE) Regulatory & Literature DNT Audit — 115 Chemicals

**Cohort Scope:** `250` accepted comparisons across `26` datasets (`115` unique chemicals).  
**Methodology:** Evidence strength and proposed classifications are determined by **Weight-of-Evidence (WoE)** evaluation of developmental exposure, DNT endpoints, model quality, regulatory consensus, contradictory/null studies, and COI disclosures — **never** by raw publication hit counts. Historical `dnt_label` and `label_confidence` are preserved 100% unchanged.

## 1. WoE Distribution (`115` Chemicals)

- `WOE_CONTRADICTORY`: **23**
- `WOE_CONTRADICTORY_COI_DISCLOSED`: **1**
- `WOE_CONTRADICTORY_REGULATORY_REASSESSMENT`: **1**
- `WOE_CONTRADICTORY_SPECIES_CONCORDANCE`: **2**
- `WOE_HIGH`: **3**
- `WOE_HIGH_NULL`: **1**
- `WOE_INSUFFICIENT`: **33**
- `WOE_LOW`: **20**
- `WOE_MODERATE`: **30**
- `WOE_MODERATE_NAMS_ONLY`: **1**

## 2. Proposed Classification Updates (`21` Chemicals, `PENDING_SCIENTIFIC_APPROVAL`)

| Chemical | Prior Label | Proposed Label | WoE Category | Direct Reference | Contradictory / Key Evidence |
|---|---|---|---|---|---|
| Acetamiprid (ACE) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY_REGULATORY_REASSESSMENT` | https://doi.org/10.2903/j.efsa.2025.9639 | EFSA 2025 (doi:10.2903/j.efsa.2025.9639) notes ongoing DNT testing strategy & unresolved EU renewal data requirements under Reg (EC) 1107/2009. |
| Amoxicillin | NEGATIVE | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/40767573/ | None identified in retrieved abstracts. |
| Antioxidant 2246 (AO2246) | UNLABELED | **PROPOSED_POSITIVE** | `WOE_LOW` | https://pubmed.ncbi.nlm.nih.gov/37586501/ | Zebrafish-only evidence; no mammalian OECD TG 426 DNT study or regulatory DNT dossier identified. |
| Butylated hydroxytoluene (BHT) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/7191588/ | Rat 500 mg/kg/day (PMID:7191588) caused body-weight loss and lactation neurobehavioral deficits; mouse 3-gen (PMID:8475510) showed inconsistent accele |
| Cycloxaprid (CYC) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_LOW` | https://pubmed.ncbi.nlm.nih.gov/38462195/ | Single screening publication; no regulatory DNT dossier or independent mammalian replication. |
| DEAB (N,N-diethylaminobenzaldehyde) | UNLABELED | **PROPOSED_POSITIVE** | `WOE_LOW` | https://pubmed.ncbi.nlm.nih.gov/23013828/ | Ocular/retinal neurodevelopmental model using tool compound DEAB in zebrafish; lacks mammalian systemic DNT guideline data. PMC13438623 & PMID:1113315 |
| Diethyl phthalate (DEP) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/32045779/ | EPA inert reassessment found no overt animal neurotoxicity; human systematic review (PMID:32045779) found slight/indeterminate consistency. |
| Dipentyl phthalate (DPP) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_LOW` | https://pubmed.ncbi.nlm.nih.gov/42456843/ | ECHA SVHC classification is driven by reproductive toxicity; direct mammalian guideline DNT studies are sparse. |
| Fructose | NEGATIVE | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/19860886/ | None identified in retrieved abstracts. |
| Glyphosate | NEGATIVE | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/30894343/ | EPA/EFSA regulatory reviews conclude low DNT concern at dietary exposures, whereas case-control study (PMID:30894343) reports elevated ASD odds with p |
| Imidacloprid (IMI) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY_COI_DISCLOSED` | https://pubmed.ncbi.nlm.nih.gov/41610907/ | PMID:41610907 (2026) re-evaluates Bayer (2001) & JRF guideline DNT studies and concludes imidacloprid is NOT a developmental neurotoxicant; however, a |
| Imidaclothiz (IMZ) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_LOW` | https://pubmed.ncbi.nlm.nih.gov/38462195/ | Single screening publication; no regulatory DNT dossier or independent mammalian replication. |
| Manganese | UNLABELED | **PROPOSED_POSITIVE** | `WOE_HIGH` | https://pubmed.ncbi.nlm.nih.gov/24556010/ | Essential nutrient at physiological levels (U-shaped dose-response); excess early-life exposure is consistently neurotoxic. |
| Methamphetamine | UNLABELED | **PROPOSED_POSITIVE** | `WOE_HIGH` | https://pubmed.ncbi.nlm.nih.gov/16167346/ | Confounding by polysubstance use in some human cohorts noted in NTP-CERHR, corroborated by controlled animal studies. |
| Methotrexate | UNLABELED | **PROPOSED_POSITIVE** | `WOE_HIGH` | https://pubmed.ncbi.nlm.nih.gov/24550419/ | None for high-dose/intrathecal or gestational exposure; low-dose oral exposure risk depends on timing/folate rescue. |
| Montelukast | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/22178932/ | FDA Boxed Warning documents pediatric neuropsychiatric adverse events, whereas preclinical data (PMID:22178932) show boosted neural progenitor prolife |
| Tamoxifen | NEGATIVE | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/25583694/ | None identified in retrieved abstracts. |
| Triphenyl phosphate (TPHP) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_MODERATE_NAMS_ONLY` | https://pubmed.ncbi.nlm.nih.gov/30096480/ | Dedicated mammalian guideline (OECD TG 426) DNT data remain limited compared to zebrafish/in vitro NAMs. |
| Tris(1,3-dichloro-2-propyl) phosphate (TDCIPP) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY_SPECIES_CONCORDANCE` | https://pubmed.ncbi.nlm.nih.gov/26300399/ | PMID:26300399 (Long-Evans rats, 15/50/150 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, or AChE alterations (only high-dose pu |
| Tris(2-chloroethyl) phosphate (TCEP) | UNLABELED | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY_SPECIES_CONCORDANCE` | https://pubmed.ncbi.nlm.nih.gov/26300399/ | PMID:26300399 (Long-Evans rats, 12/40/90 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, brain weight, or AChE effects, contradi |
| β-Estradiol | NEGATIVE | **PROPOSED_AMBIGUOUS** | `WOE_CONTRADICTORY` | https://pubmed.ncbi.nlm.nih.gov/35293284/ | None identified in retrieved abstracts. |
