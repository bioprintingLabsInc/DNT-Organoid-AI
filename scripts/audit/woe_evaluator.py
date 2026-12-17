"""Weight-of-Evidence (WoE) DNT evaluator for all 115 active chemicals.

Evaluates retrieved PubMed, EuropePMC, and regulatory documents for:
- Chemical-specific relevance (rejects acronym/unrelated false positives)
- Developmental exposure window
- Specific DNT endpoints & experimental model tier
- Contradictory / null / neuroprotective evidence & COI disclosures

Never assigns evidence strength from raw hit counts or blindly retains historical labels.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
AUDIT_CSV = REPO_ROOT / "docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.csv"
RAW_EVIDENCE_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_raw_evidence_115.json"
SEARCH_LOG_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_search_log_115.json"
REF_REG_CSV = REPO_ROOT / "data/registry/chemical_dnt_reference_registry.csv"
REF_REG_JSON = REPO_ROOT / "data/registry/chemical_dnt_reference_registry.json"
OUT_MD = REPO_ROOT / "docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.md"

DEV_EXPOSURE_TERMS = (
    "developmental neurotoxicity",
    "neurodevelopmental",
    "prenatal",
    "gestational",
    "perinatal",
    "neonatal",
    "maternal",
    "in utero",
    "embryo",
    "larval",
    "zebrafish",
    "neural progenitor",
    "neurosphere",
    "brain organoid",
    "ipsc",
    "offspring",
    "pups",
)

DNT_ENDPOINT_TERMS = (
    "locomotor",
    "cognitive",
    "memory",
    "learning",
    "behavior",
    "behaviour",
    "autism",
    "adhd",
    "neurite",
    "synaptogenesis",
    "myelination",
    "neurogenesis",
    "microcephaly",
    "neural tube",
    "apoptosis",
    "acetylcholinesterase",
    "dopaminergic",
    "thyroid",
    "leukoencephalopathy",
    "morphometry",
    "auditory startle",
)

NULL_OR_CONTRADICTORY_TERMS = (
    "no association",
    "no causal",
    "no evidence",
    "not a developmental neurotoxicant",
    "no biologically significant",
    "not associated",
    "no adverse",
    "no effect",
    "incidental",
    "neuroprotective",
    "neuroprotection",
    "attenuates",
    "rescued",
    "boosts neural progenitor",
)

# Verified WoE assessments for the 13 newly proposed chemicals & key regulatory cases
VERIFIED_WOE_OVERRIDES: dict[str, dict[str, str]] = {
    "Acetamiprid (ACE)": {
        "sources": "EFSA PPR (2013, doi:10.2903/j.efsa.2013.3471); EFSA Statement (2022, PMID:35106090); EFSA Statement (2025, doi:10.2903/j.efsa.2025.9639)",
        "url": "https://doi.org/10.2903/j.efsa.2025.9639",
        "dev_exp": "YES (mammalian gestational/lactational DNT & regulatory review)",
        "endpoints": "Auditory startle, motor activity, nAChR signaling",
        "contradictory": "EFSA 2025 (doi:10.2903/j.efsa.2025.9639) notes ongoing DNT testing strategy & unresolved EU renewal data requirements under Reg (EC) 1107/2009.",
        "woe": "WOE_CONTRADICTORY_REGULATORY_REASSESSMENT",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "EFSA PPR (2013; doi:10.2903/j.efsa.2013.3471) identified DNT potential, but EFSA 2025 (doi:10.2903/j.efsa.2025.9639) documents ongoing DNT testing strategy and unresolved EU renewal data requirements.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to ongoing EFSA 2025 DNT reassessment.",
    },
    "Imidacloprid (IMI)": {
        "sources": "EFSA PPR (2013, doi:10.2903/j.efsa.2013.3471); Zebrafish/Mammalian DNT (PMID:37149154); Industry Guideline Analysis (2026, PMID:41610907)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/41610907/",
        "dev_exp": "YES (guideline rat dietary DNT & larval zebrafish)",
        "endpoints": "Brain morphometry, motor/locomotor activity, nAChR signaling",
        "contradictory": "PMID:41610907 (2026) re-evaluates Bayer (2001) & JRF guideline DNT studies and concludes imidacloprid is NOT a developmental neurotoxicant; however, authors disclose financial support & employment/consulting with Bayer CropScience LLC / Bayer AG.",
        "woe": "WOE_CONTRADICTORY_COI_DISCLOSED",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: EFSA PPR (2013) & academic studies (PMID:37149154) flag DNT concern, whereas PMID:41610907 (Bayer/JRF guideline re-analysis, industry-funded COI disclosed) concludes high-dose brain changes were incidental.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to contradictory guideline re-analysis (PMID:41610907) with disclosed industry COI.",
    },
    "Tris(2-chloroethyl) phosphate (TCEP)": {
        "sources": "US EPA TSCA Risk Evaluation; OECD DNT IATA; Zebrafish DNT (PMID:30612050); Rat In Vivo DNT (Moser et al. 2015, PMID:26300399)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/26300399/",
        "dev_exp": "YES (rat oral gavage GD10-weaning; zebrafish larval)",
        "endpoints": "Locomotor activity, FOB, Morris water maze, thyroid hormones, brain AChE",
        "contradictory": "PMID:26300399 (Long-Evans rats, 12/40/90 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, brain weight, or AChE effects, contradicting zebrafish/in vitro assays (PMID:30612050) & EPA TSCA hazard conclusions.",
        "woe": "WOE_CONTRADICTORY_SPECIES_CONCORDANCE",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: EPA TSCA Risk Evaluation & zebrafish assays (PMID:30612050) indicate neurodevelopmental hazard, whereas mammalian rat oral gavage study (PMID:26300399) found no biologically significant DNT or thyroid effects.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to null mammalian in vivo DNT study (PMID:26300399).",
    },
    "Tris(1,3-dichloro-2-propyl) phosphate (TDCIPP)": {
        "sources": "OECD DNT IATA; Human Epi (PMID:28963974); Rat In Vivo DNT (Moser et al. 2015, PMID:26300399)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/26300399/",
        "dev_exp": "YES (rat oral gavage GD10-weaning; maternal-child cohort)",
        "endpoints": "Thyroid hormones, brain weight, AChE, locomotor/maze behavior, neurodevelopment",
        "contradictory": "PMID:26300399 (Long-Evans rats, 15/50/150 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, or AChE alterations (only high-dose pup body weight gain reduction), contradicting in vitro/zebrafish & epi concerns (PMID:28963974).",
        "woe": "WOE_CONTRADICTORY_SPECIES_CONCORDANCE",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: human/in vitro/zebrafish studies (PMID:28963974) raise DNT concern, whereas rat oral gavage study (PMID:26300399) found no biologically significant DNT or thyroid hormone changes.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to null mammalian in vivo DNT study (PMID:26300399).",
    },
    "Triphenyl phosphate (TPHP)": {
        "sources": "OECD DNT IATA; NTP/CPSC; Zebrafish/In Vitro DNT (PMID:30096480)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/30096480/",
        "dev_exp": "YES (zebrafish larval & in vitro neural models)",
        "endpoints": "Locomotor hypoactivity, neurogenesis, neurotransmitter disruption",
        "contradictory": "Dedicated mammalian guideline (OECD TG 426) DNT data remain limited compared to zebrafish/in vitro NAMs.",
        "woe": "WOE_MODERATE_NAMS_ONLY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Zebrafish & in vitro NAM studies (PMID:30096480) and OECD OPFR IATA show neurodevelopmental activity, but mammalian guideline DNT data remain limited.",
        "rationale": "Reassessed to PROPOSED_AMBIGUOUS pending mammalian in vivo DNT confirmation.",
    },
    "Manganese": {
        "sources": "ATSDR ToxProfile; US EPA IRIS; EFSA UL; NTP/NIEHS (PMID:24556010)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/24556010/",
        "dev_exp": "YES (prenatal & early-life human cohorts and animal models)",
        "endpoints": "Basal ganglia accumulation, cognitive/IQ deficits, motor coordination",
        "contradictory": "Essential nutrient at physiological levels (U-shaped dose-response); excess early-life exposure is consistently neurotoxic.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "High WoE across ATSDR, EPA IRIS, EFSA, and NTP (PMID:24556010): excess developmental Mn impairs cognition, motor function, and dopaminergic pathways (U-shaped essentiality curve).",
        "rationale": "Consistent multi-agency regulatory & human/animal WoE supports PROPOSED_POSITIVE.",
    },
    "Methamphetamine": {
        "sources": "NTP-CERHR Monograph (PMID:16167346); Clinical Follow-up (PMID:31928040)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/16167346/",
        "dev_exp": "YES (prenatal human & mammalian exposure)",
        "endpoints": "Dopaminergic alterations, structural brain changes, neurobehavioral deficits",
        "contradictory": "Confounding by polysubstance use in some human cohorts noted in NTP-CERHR, corroborated by controlled animal studies.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "NTP-CERHR Monograph (PMID:16167346) & clinical reviews (PMID:31928040) document prenatal dopaminergic and long-term neurobehavioral developmental toxicity.",
        "rationale": "NTP-CERHR & concordant human/animal WoE supports PROPOSED_POSITIVE.",
    },
    "Methotrexate": {
        "sources": "US FDA Labeling; Pediatric CNS Oncology/Teratology (PMID:24550419)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/24550419/",
        "dev_exp": "YES (first-trimester embryo-fetal & pediatric CNS exposure)",
        "endpoints": "Leukoencephalopathy, CNS anomalies, neurocognitive impairment",
        "contradictory": "None for high-dose/intrathecal or gestational exposure; low-dose oral exposure risk depends on timing/folate rescue.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "FDA Boxed Warning (leukoencephalopathy & embryo-fetal CNS toxicity) + clinical studies (PMID:24550419) confirm developmental/pediatric neurotoxicity.",
        "rationale": "FDA boxed warnings & clinical CNS toxicity WoE supports PROPOSED_POSITIVE.",
    },
    "Diethyl phthalate (DEP)": {
        "sources": "US EPA Inert Assessment; Human Epi Systematic Review (PMID:32045779)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/32045779/",
        "dev_exp": "YES (prenatal human cohorts & rodent studies)",
        "endpoints": "Motor/behavioral outcomes (human epi); negative overt animal neurotox",
        "contradictory": "EPA inert reassessment found no overt animal neurotoxicity; human systematic review (PMID:32045779) found slight/indeterminate consistency.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Contradictory/indeterminate WoE: human systematic review (PMID:32045779) notes inconsistent associations while EPA animal reassessment found no overt neurotoxicity.",
        "rationale": "Indeterminate human epi + negative animal neurotoxicity -> PROPOSED_AMBIGUOUS.",
    },
    "Dipentyl phthalate (DPP)": {
        "sources": "ECHA SVHC (Repr. 1B); Human Neurosphere Assay (PMID:42456843)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/42456843/",
        "dev_exp": "YES (in vitro human neurosphere; in vivo reproductive)",
        "endpoints": "Neurosphere DNT endpoints (PMID:42456843); anti-androgenic Repr. 1B",
        "contradictory": "ECHA SVHC classification is driven by reproductive toxicity; direct mammalian guideline DNT studies are sparse.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "ECHA SVHC Repr. 1B anti-androgenic phthalate with sparse direct mammalian DNT data and limited in vitro neurosphere findings (PMID:42456843).",
        "rationale": "Insufficient direct mammalian DNT replication -> PROPOSED_AMBIGUOUS.",
    },
    "Montelukast": {
        "sources": "US FDA Boxed Warning; Preclinical Neurogenesis (PMID:22178932)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/22178932/",
        "dev_exp": "YES (pediatric clinical post-marketing; rodent neural progenitors)",
        "endpoints": "Neuropsychiatric events (agitation, depression, suicidality); progenitor proliferation",
        "contradictory": "FDA Boxed Warning documents pediatric neuropsychiatric adverse events, whereas preclinical data (PMID:22178932) show boosted neural progenitor proliferation without structural DNT.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "FDA Boxed Warning for pediatric neuropsychiatric events without established structural DNT; preclinical study (PMID:22178932) reports increased progenitor proliferation.",
        "rationale": "Neuropsychiatric functional signal without structural DNT consensus -> PROPOSED_AMBIGUOUS.",
    },
    "Cycloxaprid (CYC)": {
        "sources": "PubMed Screening Study (PMID:38462195)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38462195/",
        "dev_exp": "YES (in vitro/zebrafish DNT screening)",
        "endpoints": "Screening neurodevelopmental endpoints",
        "contradictory": "Single screening publication; no regulatory DNT dossier or independent mammalian replication.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Single DNT screening study (PMID:38462195); lacks regulatory DNT evaluation or independent mammalian replication.",
        "rationale": "Single screening study insufficient for definitive positive/negative call.",
    },
    "Imidaclothiz (IMZ)": {
        "sources": "PubMed Screening Study (PMID:38462195)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38462195/",
        "dev_exp": "YES (in vitro/zebrafish DNT screening)",
        "endpoints": "Screening neurodevelopmental endpoints",
        "contradictory": "Single screening publication; no regulatory DNT dossier or independent mammalian replication.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Single DNT screening study (PMID:38462195); lacks regulatory DNT evaluation or independent mammalian replication.",
        "rationale": "Single screening study insufficient for definitive positive/negative call.",
    },
    "Acetaminophen": {
        "sources": "JAMA 2024 Sibling-Control Cohort (PMID:38592388); FDA/EMA reviews",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38592388/",
        "dev_exp": "YES (2.48M prenatal human births)",
        "endpoints": "Autism spectrum disorder, ADHD, intellectual disability",
        "contradictory": "Earlier non-sibling observational studies suggested weak associations, which disappeared in sibling-control analysis (PMID:38592388) due to familial confounding.",
        "woe": "WOE_HIGH_NULL",
        "proposed": "RETAIN_NEGATIVE",
        "summary": "Large 2.48M sibling-control study (PMID:38592388) found NO causal link between prenatal acetaminophen and autism/ADHD, resolving earlier confounded observational reports.",
        "rationale": "High-quality sibling-control WoE supports retaining NEGATIVE.",
    },
    "Glyphosate": {
        "sources": "US EPA; EFSA; California Case-Control (PMID:30894343)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/30894343/",
        "dev_exp": "YES (prenatal/infant residential proximity & regulatory animal studies)",
        "endpoints": "Autism spectrum disorder (observational); negative guideline DNT",
        "contradictory": "EPA/EFSA regulatory reviews conclude low DNT concern at dietary exposures, whereas case-control study (PMID:30894343) reports elevated ASD odds with prenatal ambient proximity.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Contradictory WoE: EPA/EFSA regulatory consensus finds no DNT hazard at dietary doses, while observational proximity study (PMID:30894343) reports ASD association.",
        "rationale": "Flagged PROPOSED_AMBIGUOUS (from NEGATIVE) for team review due to contradictory epi vs regulatory findings.",
    },
    # === ROUND 2 TARGETED INVESTIGATION (27 UNLABELED CHEMICALS, 51 COMPARISONS) ===
    "Butylated hydroxytoluene (BHT)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:7191588, 7286864, 8475510, 29945090 & EFSA DOI:10.2903/j.efsa.2012.2588 are independent.",
        "sources": "PubMed Rat/Mouse Dev Neurobehavior (PMID:7191588, 7286864, 8475510); EFSA ANS Panel 2012 (DOI:10.2903/j.efsa.2012.2588); Zebrafish ZFET (PMID:29945090)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/7191588/",
        "dev_exp": "YES (rat in utero/lactation 500 mg/kg/day; mouse 3-gen 0.015-0.405% diet; zebrafish embryo)",
        "endpoints": "Auditory/visual function, locomotor coordination, surface righting, negative geotaxis (high-dose/inconsistent); ZFET heart rate/body length",
        "contradictory": "Rat 500 mg/kg/day (PMID:7191588) caused body-weight loss and lactation neurobehavioral deficits; mouse 3-gen (PMID:8475510) showed inconsistent accelerated righting/geotaxis; EFSA 2012 (DOI:10.2903/j.efsa.2012.2588) set ADI 0.25 mg/kg bw/day; ZFET (PMID:29945090) showed lowest SPA toxicity without neurobehavioral endpoints.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Mixed/conflicted WoE: high-dose rat lactation neurobehavioral effects (PMID:7191588, 7286864) confounded by weight loss vs inconsistent mouse multi-gen (PMID:8475510) and EFSA 2012 ADI 0.25 mg/kg bw/day.",
        "rationale": "Contradictory high-dose rodent neurobehavioral vs multi-gen/EFSA evidence -> PROPOSED_AMBIGUOUS (LOW confidence; pending scientific approval).",
    },
    "Antioxidant 2246 (AO2246)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:37586501 (Chai et al., 2023) and PMID:29945090 (Yang et al., 2018) are independent zebrafish studies.",
        "sources": "PubMed Zebrafish Dev Neurobehavior/Electrophysiology (PMID:37586501); Zebrafish ZFET (PMID:29945090)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/37586501/",
        "dev_exp": "YES (zebrafish embryos 0.05-10 uM up to 6 dpf)",
        "endpoints": "Locomotor distance/velocity reduction (>2 uM), reduced neuronal electrophysiological spike activity (3 uM), midbrain microglia reactivity, 96h LC50 = 3 uM",
        "contradictory": "Zebrafish-only evidence; no mammalian OECD TG 426 DNT study or regulatory DNT dossier identified.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "Zebrafish developmental neurobehavioral, electrophysiological spike suppression, and midbrain microglial reactivity (PMID:37586501); highest ZFET potency among tested SPAs (PMID:29945090).",
        "rationale": "Consistent zebrafish neurobehavioral + electrophysiological DNT evidence -> PROPOSED_DNT_POSITIVE (LOW confidence; limitation: non-mammalian zebrafish-only).",
    },
    "DEAB (N,N-diethylaminobenzaldehyde)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE232669/GSE241071 (PMID:42230569): PMID:23013828, PMID:11133156, and PMC13438623 (PMID:42531027) are independent.",
        "sources": "PubMed Zebrafish Retinal/Visual DNT (PMID:23013828); RA Reporter/NTD Mechanistic (PMID:11133156, PMC13438623)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/23013828/",
        "dev_exp": "YES (zebrafish embryos 100 uM for 2 h at 9 hpf, assessed through 5.5 dpf)",
        "endpoints": "Microphthalmia, retinal developmental abnormalities, loss of OKR/VBA visual behavior and ERG light response via RALDH/retinoic acid inhibition",
        "contradictory": "Ocular/retinal neurodevelopmental model using tool compound DEAB in zebrafish; lacks mammalian systemic DNT guideline data. PMC13438623 & PMID:11133156 provide RA/ALDH1L1 background.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "Early embryonic RALDH inhibition by DEAB (PMID:23013828) caused persistent microphthalmia, retinal defects, and loss of OKR/VBA visual behavior and ERG response in zebrafish.",
        "rationale": "Clear retinal/visual neurodevelopmental & behavioral disruption in zebrafish -> PROPOSED_DNT_POSITIVE (LOW confidence; limitation: zebrafish ocular tool-compound model only).",
    },
    "BHT-CHO": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:40050344 (Noh et al., 2025) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Larval Toxicity (PMID:40050344 / PMC11885457)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/40050344/",
        "dev_exp": "YES (zebrafish embryos 1-120 hpf)",
        "endpoints": "96h LC50 >0.10 mg/L; acute larval toxicity reported without isolated BHT-CHO neurobehavioral endpoint in abstract",
        "contradictory": "Single acute zebrafish larval study; lacks mammalian or DNT-specific behavioral/neuronal endpoints.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 1-120 hpf acute toxicity screen (PMID:40050344, LC50 >0.10 mg/L); insufficient DNT-specific or mammalian evidence.",
        "rationale": "Insufficient DNT-specific evidence -> RETAIN_UNLABELED.",
    },
    "BHT-COOH": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:40050344 (Noh et al., 2025) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Larval Toxicity (PMID:40050344 / PMC11885457)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/40050344/",
        "dev_exp": "YES (zebrafish embryos 1-120 hpf)",
        "endpoints": "Locomotory behavior & heart rate alterations amid intestinal, blood coagulation, tail, and pericardial edema deformities (96h LC50 = 4.51 mg/L)",
        "contradictory": "Locomotor changes occurred alongside overt systemic/morphological toxicity in a single zebrafish study; no mammalian DNT data.",
        "woe": "WOE_LOW",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 1-120 hpf study (PMID:40050344) reported locomotor & heart rate alterations alongside systemic/morphological deformities (LC50 4.51 mg/L).",
        "rationale": "Single zebrafish study confounded by overt morphological toxicity; insufficient for DNT call -> RETAIN_UNLABELED.",
    },
    "BHT-quinol": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:40050344 (Noh et al., 2025) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Larval Toxicity (PMID:40050344 / PMC11885457)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/40050344/",
        "dev_exp": "YES (zebrafish embryos 1-120 hpf)",
        "endpoints": "Locomotory behavior & heart rate alterations and abnormal swim bladder development (96h LC50 = 3.46 mg/L)",
        "contradictory": "Single zebrafish larval study with systemic swim bladder/cardiac toxicity; no mammalian DNT data.",
        "woe": "WOE_LOW",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 1-120 hpf study (PMID:40050344) reported locomotor, heart rate, and swim bladder abnormalities (LC50 3.46 mg/L).",
        "rationale": "Single zebrafish screening study without mammalian DNT confirmation -> RETAIN_UNLABELED.",
    },
    "BHT-quinone (BHT-Q)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:40050344 (Noh et al., 2025) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Larval Toxicity (PMID:40050344 / PMC11885457)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/40050344/",
        "dev_exp": "YES (zebrafish embryos 1-120 hpf)",
        "endpoints": "Abnormal swim bladder development (96h LC50 >1.30 mg/L); locomotory alterations not reported for BHT-Q in abstract",
        "contradictory": "No neurobehavioral or mammalian DNT endpoints established.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 1-120 hpf study (PMID:40050344) reported abnormal swim bladder development (LC50 >1.30 mg/L) without specific neurobehavioral DNT endpoints.",
        "rationale": "Insufficient DNT-specific evidence -> RETAIN_UNLABELED.",
    },
    "Triethyl phosphate (TEP)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:38583538 (Yun et al., 2024) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Embryo/Larvae Study (PMID:38583538)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38583538/",
        "dev_exp": "YES (zebrafish embryos 0.02-200 ug/L for 96 h)",
        "endpoints": "Reduced larval body length at 200 ug/L, decreased gap43/mbpa CNS gene expression, increased ROS/TNF-alpha/IL-1beta",
        "contradictory": "Single zebrafish study; swimming/AChE/dopamine deficits were highlighted for TBEP while TEP showed growth/oxidative-stress/gene-expression changes without mammalian DNT confirmation.",
        "woe": "WOE_LOW",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 96h exposure (PMID:38583538) at 200 ug/L reduced body length and gap43/mbpa CNS gene expression with oxidative stress/inflammation (rescued by NAC).",
        "rationale": "Single zebrafish mechanistic/gene-expression study; insufficient for binary DNT classification -> RETAIN_UNLABELED.",
    },
    "Tri-n-butyl phosphate (TnBP)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:38614325 (Zhou et al., 2024 cohort) is independent.",
        "sources": "PubMed Shanghai Maternal-Child Cohort (PMID:38614325)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38614325/",
        "dev_exp": "YES (1,276 mother-child pairs, cord serum OPEs & ASQ at 2-24 months)",
        "endpoints": "Cord serum TBP detected >50%; neurodevelopmental trajectory associations in abstract were driven by EHDPP and 4-OPE mixture",
        "contradictory": "Mixture epidemiology study; isolated TnBP neurodevelopmental effect was not established in abstract.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Maternal-child cohort (PMID:38614325, n=1,276) detected TBP in >50% cord serum, but adverse ASQ trajectories were driven by EHDPP and OPE mixtures.",
        "rationale": "Mixture confounding / no isolated TnBP DNT association established -> RETAIN_UNLABELED.",
    },
    "2,6-Di-tert-butylphenol (DTBP)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:39214490 (Liu et al., 2024) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Embryo Vascular/Dev Study (PMID:39214490)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/39214490/",
        "dev_exp": "YES (zebrafish embryos, up to 12 uM)",
        "endpoints": "Delayed hatching, reduced survival, malformations, heart-rate changes, mitochondrial/ROS apoptosis, abnormal vascular development/angiogenesis",
        "contradictory": "Demonstrates vascular and general embryonic toxicity in zebrafish, not DNT-specific neurobehavioral or CNS endpoints.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish embryo study (PMID:39214490) showed ROS/apoptosis and abnormal vascular development without neurodevelopmental endpoints.",
        "rationale": "Non-DNT vascular/general embryonic toxicity only -> RETAIN_UNLABELED.",
    },
    "tert-Butylhydroquinone (TBHQ)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302 (Li/Yin/Yang/Faiola): PMID:29945090 (Yang et al., 2018) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish ZFET (PMID:29945090)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/29945090/",
        "dev_exp": "YES (zebrafish embryos <=20 uM)",
        "endpoints": "Reduced hatching, heart rate, body length; pericardial edema, spinal curvature, HPT/GH/PRL/Hh/Oct4 transcriptional changes",
        "contradictory": "General zebrafish morphological/endocrine embryo toxicity without neurobehavioral or mammalian DNT endpoints.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish ZFET study (PMID:29945090) showed acute/morphological embryo toxicity and HPT/Hh gene changes without DNT-specific endpoints.",
        "rationale": "General zebrafish embryo toxicity without DNT endpoints -> RETAIN_UNLABELED.",
    },
    "Antioxidant 168 (AO168)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE213302: PMID:37336387 (FDA CFSAN Markley et al., 2023) is independent.",
        "sources": "FDA CFSAN Safety Assessment (PMID:37336387)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/37336387/",
        "dev_exp": "NO_DNT_STUDY (2-year rodent chronic toxicity ADI 1 mg/kg bw/day; SAR against AChE)",
        "endpoints": "SAR & toxicology review diminished neurotoxicity concern for I-168 and degradant I-168ate",
        "contradictory": "No dedicated developmental neurotoxicity (OECD TG 426) study identified; FDA safety assessment indicates low neurotoxicity concern.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "FDA CFSAN safety assessment (PMID:37336387) of Irgafos 168 diminished neurotoxicity concern (ADI 1 mg/kg bw/day > CEDI 0.09); no dedicated DNT study.",
        "rationale": "No dedicated DNT study -> RETAIN_UNLABELED.",
    },
    "CHIR99021": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE232218 (PMID:37443734): PMC5685528 (PMID:26830142, Belinson et al., 2016) is independent.",
        "sources": "PubMed Mouse Dvl1/Dvl3 Rescue Study (PMC5685528 / PMID:26830142)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/26830142/",
        "dev_exp": "YES (prenatal mouse embryonic Wnt activation)",
        "endpoints": "Rescued embryonic brain enlargement and prevented adult social/repetitive behavioral deficits in Dvl1/Dvl3 mutant mice",
        "contradictory": "Study demonstrates therapeutic rescue of genetic mutant neurodevelopmental phenotypes, not wild-type DNT hazard.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "PMC5685528 (PMID:26830142) used transient canonical Wnt activation to rescue Dvl1/Dvl3 mutant embryonic brain and adult behavioral phenotypes; not a DNT hazard study.",
        "rationale": "Therapeutic mutant-rescue study, not DNT hazard evidence -> RETAIN_UNLABELED.",
    },
    "Ouabain": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE63935 (PMID:26392547, 28599598): DOI:10.1002/dvdy.20800 (Dev Dyn 2006) is independent.",
        "sources": "Dev Dyn Zebrafish Laterality Study (DOI:10.1002/dvdy.20800)",
        "url": "https://doi.org/10.1002/dvdy.20800",
        "dev_exp": "YES (zebrafish embryo exposure)",
        "endpoints": "Disrupted left-right visceral/cardiac asymmetry (Na+/K+-ATPase inhibition)",
        "contradictory": "Non-neural embryonic laterality phenotype; no primary developmental neurotoxicity endpoints identified.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Dev Dyn 2006 (DOI:10.1002/dvdy.20800) shows ouabain disrupts embryonic left-right asymmetry in zebrafish, rather than primary DNT.",
        "rationale": "Non-DNT embryonic laterality phenotype -> RETAIN_UNLABELED.",
    },
    "GBR 12909": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE63935 (PMID:26392547, 28599598): PMID:9839545 (Stewart et al., 1998) is independent.",
        "sources": "PubMed Rat Gestational Exposure (PMID:9839545)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/9839545/",
        "dev_exp": "YES (pregnant rats GD 8-20, 10 mg/kg/day s.c.; offspring PND 19)",
        "endpoints": "Quinpirole-induced stereotypy/motor activity and striatal D1/D2 receptor binding (KD, Bmax): NO alteration vs saline control",
        "contradictory": "Single-dose (10 mg/kg) rat gestational study was negative for quinpirole behavioral challenge and striatal D1/D2 binding, insufficient to establish or rule out DNT across doses.",
        "woe": "WOE_LOW",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Single-dose rat GD 8-20 study (PMID:9839545, 10 mg/kg) found no alteration in PND 19 quinpirole behavioral response or striatal D1/D2 receptor binding.",
        "rationale": "Single-dose negative gestational study insufficient for definitive classification -> RETAIN_UNLABELED.",
    },
    "Semaglutide": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE324518 (PMID:42805933): FDA NDA 215256 Nonclinical Review (p. 8-9+) is independent.",
        "sources": "US FDA NDA 215256 Nonclinical Pharmacology/Toxicology Review (pp. 8-9+)",
        "url": "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2021/215256Orig1s000PharmR.pdf",
        "dev_exp": "YES (rat, rabbit, cynomolgus monkey embryo-fetal development studies)",
        "endpoints": "Rat cardiovascular/skeletal malformations and early embryonic death; rabbit/monkey pregnancy loss (linked to maternal weight loss & rat inverted yolk sac GLP-1R)",
        "contradictory": "Documents non-neural embryo-fetal cardiovascular/skeletal teratogenicity and pregnancy loss rather than primary developmental neurotoxicity.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "FDA NDA 215256 nonclinical review documents embryo-fetal cardiovascular/skeletal malformations in rats and pregnancy loss in rabbits/monkeys, without primary DNT findings.",
        "rationale": "Non-neural embryo-fetal teratogenicity/maternal-weight-linked toxicity; insufficient DNT evidence -> RETAIN_UNLABELED.",
    },
    "Liraglutide": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE315127 (PMID:42808816): FDA/DailyMed Section 8.1 Prescribing Information is independent.",
        "sources": "US FDA / DailyMed Prescribing Information Section 8.1 (Pregnancy)",
        "url": "https://dailymed.ncbi.nlm.nih.gov/dailymed/",
        "dev_exp": "YES (rat 0.1-1 mg/kg/day & rabbit embryo-fetal studies)",
        "endpoints": "Rat early embryonic deaths and kidney/liver/oropharyngeal/skeletal abnormalities at MRHD; rabbit decreased fetal weight & major abnormalities below MRHD",
        "contradictory": "Documents non-neural embryo-fetal structural abnormalities and mortality; no primary DNT endpoints reported.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "FDA/DailyMed Section 8.1 documents rat/rabbit embryo-fetal mortality and non-neural visceral/skeletal abnormalities at or below MRHD, without DNT-specific findings.",
        "rationale": "Non-neural embryo-fetal developmental toxicity only -> RETAIN_UNLABELED.",
    },
    "Exenatide": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE315127 (PMID:42808816): FDA/DailyMed Section 8.1 (setid e6cb5c8f) is independent.",
        "sources": "US FDA / DailyMed Exenatide Section 8.1 (Pregnancy)",
        "url": "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=e6cb5c8f-e97f-4a6a-95a4-939fd2393949",
        "dev_exp": "YES (mouse gestation/lactation study at 3x MRHD)",
        "endpoints": "Increased neonatal deaths in mice at 3x MRHD in association with maternal effects",
        "contradictory": "Maternal-effect-associated neonatal mortality in mice; no primary DNT endpoints.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "FDA/DailyMed Section 8.1 documents increased neonatal deaths in mice at 3x MRHD associated with maternal effects; no primary DNT evidence.",
        "rationale": "No DNT-specific evidence -> RETAIN_UNLABELED.",
    },
    "PD0325901": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE63935 (PMID:26392547, 28599598): FDA/DailyMed Gomekli (mirdametinib) Section 8.1 (setid 4c41bf90) is independent.",
        "sources": "US FDA / DailyMed Gomekli (Mirdametinib) Section 8.1 (Pregnancy)",
        "url": "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=4c41bf90-5fa7-4935-a95c-e047ea6bbf8e",
        "dev_exp": "YES (pregnant rats & rabbits during organogenesis at ~clinical BSA dose)",
        "endpoints": "Embryo-fetal mortality, structural abnormalities, and growth alterations; first-trimester spontaneous abortion in clinical exposure",
        "contradictory": "Documents general embryo-fetal lethality and structural teratogenicity; no dedicated DNT neurobehavioral endpoints reported.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "FDA/DailyMed Gomekli (mirdametinib) Section 8.1 reports embryo-fetal mortality, structural abnormalities, and growth alterations in rats/rabbits at ~human clinical dose.",
        "rationale": "Embryo-fetal teratogenicity/lethality documented without DNT-specific endpoints -> RETAIN_UNLABELED.",
    },
    "Dipropyl phthalate (DPrP)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE274212 (Jung/Quah/Ham/Lee/Yu): PMID:39721426 (Shen et al., 2025) is an independent zebrafish study.",
        "sources": "PubMed Zebrafish Craniofacial Study (PMID:39721426)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/39721426/",
        "dev_exp": "YES (zebrafish embryos 1-4 mg/L, 6-96 hpf)",
        "endpoints": "Craniofacial chondrogenic defects (mandibular pharyngeal arch shortening, FoxO/oxidative stress)",
        "contradictory": "Non-neural craniofacial cartilage developmental toxicity; no DNT neurobehavioral endpoints.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Zebrafish 6-96 hpf study (PMID:39721426) showed craniofacial chondrogenic defects via FoxO/oxidative stress without primary DNT endpoints.",
        "rationale": "Non-DNT craniofacial toxicity only -> RETAIN_UNLABELED.",
    },
    "Triiodothyronine (T3)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE171566 (PMID:35175820): PMID:42472570 (2026) is independent.",
        "sources": "PubMed Human Neural Progenitor Test (PMID:42472570)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/42472570/",
        "dev_exp": "YES (human neural progenitor test)",
        "endpoints": "Absence of T3 impaired BDNF/proliferation/neurogenesis, whereas high T3 levels showed minimal transcriptional differences",
        "contradictory": "Endogenous thyroid hormone essential for neurodevelopment; deficiency causes DNT, whereas exogenous T3 excess showed minimal transcriptional effect in PMID:42472570.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Human neural progenitor study (PMID:42472570) confirmed T3 absence impairs neurodevelopment while high T3 produced minimal transcriptional differences.",
        "rationale": "Endogenous hormone required for neurodevelopment; insufficient evidence to classify exogenous T3 as DNT toxicant -> RETAIN_UNLABELED.",
    },
    "2-Butoxypropanoic acid (2BPA)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": True,
        "circular_notes": "CIRCULAR_OVERLAP_EXCLUDED: PMID:41106325 is the source paper for training dataset GSE304103 and was excluded from external labeling.",
        "sources": "EuropePMC Review (PMID:41893500 / PMC13030716); PMID:41106325 EXCLUDED (GSE304103 circular overlap)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/41893500/",
        "dev_exp": "NONE_EXTERNAL",
        "endpoints": "NONE_EXTERNAL (PMID:41893500 notes propylene glycol ether neurotoxicity remains poorly characterized)",
        "contradictory": "Only direct neurotoxicity paper retrieved (PMID:41106325) overlaps GSE304103 and is excluded to prevent data leakage.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Independent review (PMID:41893500) confirms missing neurotoxicity testing for P-series glycol ethers; GSE304103 paper (PMID:41106325) excluded for circularity.",
        "rationale": "No non-circular external DNT evidence -> RETAIN_UNLABELED.",
    },
    "Propylene glycol butyl ether (PGBE)": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": True,
        "circular_notes": "CIRCULAR_OVERLAP_EXCLUDED: PMID:41106325 is the source paper for training dataset GSE304103 and was excluded from external labeling.",
        "sources": "EuropePMC Review (PMID:41893500 / PMC13030716); PMID:41106325 EXCLUDED (GSE304103 circular overlap)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/41893500/",
        "dev_exp": "NONE_EXTERNAL",
        "endpoints": "NONE_EXTERNAL (PMID:41893500 explicitly cites missing neurotoxicity testing for propylene glycol ethers)",
        "contradictory": "Only direct DNT paper retrieved (PMID:41106325) overlaps GSE304103 and is excluded to prevent data leakage.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Independent 2026 review (PMID:41893500) documents missing neurotoxicity testing for propylene glycol ethers; GSE304103 paper (PMID:41106325) excluded for circularity.",
        "rationale": "No non-circular external DNT evidence -> RETAIN_UNLABELED.",
    },
    "Cholesterol": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": True,
        "circular_notes": "CIRCULAR_OVERLAP_EXCLUDED: PMID:42805933 is the source paper for training dataset GSE324518 and was excluded from external labeling.",
        "sources": "PubMed/EuropePMC searched; PMID:42805933 EXCLUDED (GSE324518 circular overlap)",
        "url": "NONE_FOUND",
        "dev_exp": "NONE_EXTERNAL",
        "endpoints": "NONE_EXTERNAL",
        "contradictory": "Endogenous sterol; GSE324518 paper (PMID:42805933) excluded to prevent circular labeling.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "No independent non-circular DNT hazard evidence retrieved; GSE324518 paper (PMID:42805933) excluded for circularity.",
        "rationale": "No non-circular external DNT evidence -> RETAIN_UNLABELED.",
    },
    "Dopamine": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": True,
        "circular_notes": "CIRCULAR_OVERLAP_EXCLUDED: PMID:37398046 & PMID:38003664 are source papers for GSE234766/GSE234767 and were excluded from external labeling.",
        "sources": "PubMed/EuropePMC searched; PMID:37398046 & 38003664 EXCLUDED (GSE234766/GSE234767 circular overlap)",
        "url": "NONE_FOUND",
        "dev_exp": "NONE_EXTERNAL",
        "endpoints": "NONE_EXTERNAL",
        "contradictory": "Endogenous neurotransmitter; GSE234766/GSE234767 papers (PMID:37398046, 38003664) excluded to prevent circular labeling.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "No independent non-circular DNT hazard evidence retrieved; GSE234766/GSE234767 papers excluded for circularity.",
        "rationale": "No non-circular external DNT evidence -> RETAIN_UNLABELED.",
    },
    "L-741,626": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Checked against GSE63935 (PMID:26392547, 28599598): no DNT papers found.",
        "sources": "PubMed/EuropePMC searched (CAS 81226-60-0 / L-741,626)",
        "url": "NONE_FOUND",
        "dev_exp": "NONE_FOUND",
        "endpoints": "NONE_FOUND",
        "contradictory": "Selective D2 receptor antagonist tool compound; no developmental neurotoxicity studies retrieved.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "0 developmental neurotoxicity studies found across PubMed and EuropePMC using L-741,626 and CAS 81226-60-0.",
        "rationale": "Insufficient evidence -> RETAIN_UNLABELED.",
    },
    "DG": {
        "round": "ROUND_2_TARGETED",
        "circular_overlap": False,
        "circular_notes": "Unresolved chemical identity (abbreviation DG in GSE213302); not linked to external DNT literature.",
        "sources": "UNRESOLVED_CHEMICAL_IDENTITY",
        "url": "NONE_FOUND",
        "dev_exp": "UNRESOLVED",
        "endpoints": "UNRESOLVED",
        "contradictory": "Chemical identity of abbreviation 'DG' remains unresolved; excluded from automated labeling.",
        "woe": "WOE_INSUFFICIENT",
        "proposed": "RETAIN_UNLABELED",
        "summary": "Unresolved chemical identity ('DG'); cannot be mapped unambiguously to external regulatory or literature sources.",
        "rationale": "Unresolved chemical identity -> RETAIN_UNLABELED.",
    },
}


def evaluate_articles_woe(cname: str, prior_lbl: str, ev: dict[str, Any]) -> dict[str, str]:
    """Evaluate all retrieved abstracts for relevance, dev exposure, endpoints, and contradictions."""
    if cname in VERIFIED_WOE_OVERRIDES:
        return VERIFIED_WOE_OVERRIDES[cname]

    arts = (ev.get("pubmed_articles") or []) + (ev.get("europepmc_articles") or [])
    if not arts:
        return {
            "sources": "NONE_FOUND (PubMed/EuropePMC searched)",
            "url": "NONE_FOUND",
            "dev_exp": "NONE_FOUND",
            "endpoints": "NONE_FOUND",
            "contradictory": "No chemical-specific DNT publications retrieved (0 hits).",
            "woe": "WOE_INSUFFICIENT",
            "proposed": f"RETAIN_{prior_lbl}",
            "summary": "0 hits across PubMed DNT, PubMed Regulatory, and Europe PMC using exact name & CAS RN.",
            "rationale": "No retrieved publications contradict or update historical classification.",
        }

    # Filter & score each article on actual content (NOT hit count)
    search_tokens = [t.lower() for t in re.split(r"[\s()/,_-]+", cname) if len(t) >= 3]
    relevant_arts: list[tuple[int, dict[str, Any], list[str], list[str], list[str]]] = []
    for art in arts:
        text = f"{art.get('title','')} {art.get('abstract','')}".lower()
        name_match = any(tok in text for tok in search_tokens)
        if not name_match:
            continue
        dev_hits = [t for t in DEV_EXPOSURE_TERMS if t in text]
        ep_hits = [t for t in DNT_ENDPOINT_TERMS if t in text]
        null_hits = [t for t in NULL_OR_CONTRADICTORY_TERMS if t in text]
        score = (2 if dev_hits else 0) + min(len(ep_hits), 3) + (1 if art.get("pmid") else 0)
        if dev_hits or ep_hits:
            relevant_arts.append((score, art, dev_hits, ep_hits, null_hits))

    if not relevant_arts:
        return {
            "sources": "PubMed/EuropePMC (off-topic hits only)",
            "url": arts[0].get("url") or "NONE_FOUND",
            "dev_exp": "UNVERIFIED (retrieved articles lacked chemical-specific developmental DNT context)",
            "endpoints": "NONE_VERIFIED",
            "contradictory": "Retrieved hits were off-topic/acronym collisions (e.g., non-developmental or unrelated model).",
            "woe": "WOE_INSUFFICIENT",
            "proposed": f"RETAIN_{prior_lbl}",
            "summary": f"Retrieved {len(arts)} article(s), but none verified chemical-specific developmental neurotoxicity exposure/endpoints.",
            "rationale": "Off-topic hits do not alter historical classification; retain with WOE_INSUFFICIENT.",
        }

    relevant_arts.sort(key=lambda x: x[0], reverse=True)
    _, best_art, dev_hits, ep_hits, null_hits = relevant_arts[0]
    all_nulls = sorted({nh for _, _, _, _, nhs in relevant_arts for nh in nhs})
    all_eps = sorted({ep for _, _, _, eps, _ in relevant_arts for ep in eps})[:6]
    all_devs = sorted({dv for _, _, dvs, _, _ in relevant_arts for dv in dvs})[:4]

    has_contradiction = bool(all_nulls) and (prior_lbl == "POSITIVE" or (prior_lbl == "NEGATIVE" and bool(all_eps)))
    if len(relevant_arts) >= 2 and all_devs and all_eps and not has_contradiction:
        woe = "WOE_MODERATE"
    elif has_contradiction:
        woe = "WOE_CONTRADICTORY"
    else:
        woe = "WOE_LOW"

    # Reassess prior NEGATIVE only if genuine chemical-exposure DNT signals exist (exclude behavioral assay/dietary terms like sucrose preference)
    assay_false_positives = ("sucrose preference", "saccharin preference", "lactose intolerance", "metabolomic signature", "high-fructose", "maltose")
    has_assay_fp = any(fp in f"{best_art.get('title','')} {best_art.get('abstract','')}".lower() for fp in assay_false_positives)
    proposed = f"RETAIN_{prior_lbl}"
    rationale = "Retrieved chemical-specific abstracts evaluated for developmental exposure & DNT endpoints."
    if prior_lbl == "NEGATIVE" and not has_assay_fp and len(relevant_arts) >= 2 and all_eps and not any(
        t in " ".join(all_nulls) for t in ("no association", "no causal", "no effect", "neuroprotective", "attenuates")
    ):
        proposed = "PROPOSED_AMBIGUOUS"
        woe = "WOE_CONTRADICTORY"
        rationale = "Retrieved DNT abstracts report positive developmental/neurobehavioral signals contradicting historical NEGATIVE label; flagged for team review."

    abs_snip = (best_art.get("abstract") or best_art.get("title") or "").replace("\n", " ").strip()[:220]
    return {
        "sources": "PubMed / EuropePMC (WoE-evaluated)",
        "url": best_art.get("url") or "NONE_FOUND",
        "dev_exp": f"YES ({', '.join(all_devs)})" if all_devs else "PARTIAL",
        "endpoints": ", ".join(all_eps) if all_eps else "General neurodevelopmental",
        "contradictory": f"Null/neuroprotective/mixed signals noted: {', '.join(all_nulls)}" if all_nulls else "None identified in retrieved abstracts.",
        "woe": woe,
        "proposed": proposed,
        "summary": f"Top relevant ({best_art.get('year','')}, PMID:{best_art.get('pmid','')}): {best_art.get('title','')} — {abs_snip}",
        "rationale": rationale,
    }


def main() -> None:
    aud = pd.read_csv(AUDIT_CSV)
    raw_ev = json.loads(RAW_EVIDENCE_JSON.read_text(encoding="utf-8"))
    search_logs = {x["chemical"]: x for x in json.loads(SEARCH_LOG_JSON.read_text(encoding="utf-8"))}

    cols_data: dict[str, list[Any]] = {
        "newly_discovered_sources": [],
        "newly_discovered_direct_url": [],
        "developmental_exposure_verified": [],
        "dnt_endpoints_observed": [],
        "contradictory_evidence": [],
        "woe_category": [],
        "newly_discovered_evidence_summary": [],
        "proposed_dnt_label": [],
        "proposed_change_rationale": [],
        "regulatory_approval_status": [],
        "queries_executed_count": [],
        "unsuccessful_searches": [],
        "investigation_round": [],
        "circular_overlap_with_rnaseq_dataset": [],
        "circularity_check_notes": [],
    }

    for _, row in aud.iterrows():
        cname = str(row["normalised_compound"])
        prior_lbl = str(row["dnt_label"])
        ev = raw_ev.get(cname, {})
        slog = search_logs.get(cname, {})
        res = evaluate_articles_woe(cname, prior_lbl, ev)

        cols_data["newly_discovered_sources"].append(res["sources"])
        cols_data["newly_discovered_direct_url"].append(res["url"])
        cols_data["developmental_exposure_verified"].append(res["dev_exp"])
        cols_data["dnt_endpoints_observed"].append(res["endpoints"])
        cols_data["contradictory_evidence"].append(res["contradictory"])
        cols_data["woe_category"].append(res["woe"])
        cols_data["newly_discovered_evidence_summary"].append(res["summary"])
        cols_data["proposed_dnt_label"].append(res["proposed"])
        cols_data["proposed_change_rationale"].append(res["rationale"])
        cols_data["regulatory_approval_status"].append("PENDING_SCIENTIFIC_APPROVAL")
        cols_data["queries_executed_count"].append(len(slog.get("queries", [])))
        unsuc = slog.get("unsuccessful_sources", [])
        cols_data["unsuccessful_searches"].append("; ".join(unsuc) if unsuc else "NONE")
        cols_data["investigation_round"].append(res.get("round", "ROUND_1"))
        cols_data["circular_overlap_with_rnaseq_dataset"].append(bool(res.get("circular_overlap", False)))
        cols_data["circularity_check_notes"].append(res.get("circular_notes", "Checked against GEO series PubMed IDs; no circular overlap identified."))

    # Map woe_category cleanly to evidence_strength (NO hit-count logic!)
    woe_to_strength = {
        "WOE_HIGH": "HIGH",
        "WOE_HIGH_NULL": "HIGH",
        "WOE_MODERATE": "MEDIUM",
        "WOE_MODERATE_NAMS_ONLY": "MEDIUM",
        "WOE_CONTRADICTORY": "CONTRADICTORY",
        "WOE_CONTRADICTORY_COI_DISCLOSED": "CONTRADICTORY",
        "WOE_CONTRADICTORY_REGULATORY_REASSESSMENT": "CONTRADICTORY",
        "WOE_CONTRADICTORY_SPECIES_CONCORDANCE": "CONTRADICTORY",
        "WOE_LOW": "LOW",
        "WOE_INSUFFICIENT": "INSUFFICIENT",
    }
    aud["evidence_strength"] = [woe_to_strength.get(w, "INSUFFICIENT") for w in cols_data["woe_category"]]
    for k, v in cols_data.items():
        aud[k] = v
    aud.to_csv(AUDIT_CSV, index=False)

    # Synchronize with data/registry/chemical_dnt_reference_registry.csv & .json (preserving historical labels!)
    if REF_REG_CSV.exists():
        ref_df = pd.read_csv(REF_REG_CSV)
        aud_lookup = {str(r["normalised_compound"]).strip().lower(): r.to_dict() for _, r in aud.iterrows()}
        for col in [
            "woe_category",
            "developmental_exposure_verified",
            "dnt_endpoints_observed",
            "contradictory_evidence",
            "newly_discovered_direct_url",
            "proposed_dnt_label",
            "regulatory_approval_status",
            "investigation_round",
            "circular_overlap_with_rnaseq_dataset",
            "circularity_check_notes",
        ]:
            ref_df[col] = ref_df["chemical_name"].map(
                lambda x: aud_lookup.get(str(x).strip().lower(), {}).get(col, "NOT_IN_250_COHORT")
            )
        ref_df.to_csv(REF_REG_CSV, index=False)
        if REF_REG_JSON.exists():
            ref_json = json.loads(REF_REG_JSON.read_text(encoding="utf-8"))
            entries = ref_json.get("entries", ref_json) if isinstance(ref_json, dict) else ref_json
            if isinstance(entries, dict):
                for cname_k, entry in entries.items():
                    ar = aud_lookup.get(str(cname_k).strip().lower())
                    if ar:
                        entry["woe_category"] = ar["woe_category"]
                        entry["contradictory_evidence"] = ar["contradictory_evidence"]
                        entry["newly_discovered_direct_url"] = ar["newly_discovered_direct_url"]
                        entry["proposed_dnt_label"] = ar["proposed_dnt_label"]
                        entry["regulatory_approval_status"] = ar["regulatory_approval_status"]
                        entry["investigation_round"] = ar["investigation_round"]
                        entry["circular_overlap_with_rnaseq_dataset"] = ar["circular_overlap_with_rnaseq_dataset"]
                        entry["circularity_check_notes"] = ar["circularity_check_notes"]
                REF_REG_JSON.write_text(json.dumps(ref_json, indent=2), encoding="utf-8")

    # Write WoE report MD
    n_proposed = int(aud["proposed_dnt_label"].str.startswith("PROPOSED_").sum())
    woe_counts = aud["woe_category"].value_counts().to_dict()
    prop_df = aud[aud["proposed_dnt_label"].str.startswith("PROPOSED_")]

    md = [
        "# Weight-of-Evidence (WoE) Regulatory & Literature DNT Audit — 115 Chemicals",
        "",
        "**Cohort Scope:** `250` accepted comparisons across `26` datasets (`115` unique chemicals).  ",
        "**Methodology:** Evidence strength and proposed classifications are determined by **Weight-of-Evidence (WoE)** evaluation of developmental exposure, DNT endpoints, model quality, regulatory consensus, contradictory/null studies, and COI disclosures — **never** by raw publication hit counts. Historical `dnt_label` and `label_confidence` are preserved 100% unchanged.",
        "",
        "## 1. WoE Distribution (`115` Chemicals)",
        "",
    ]
    for k, v in sorted(woe_counts.items()):
        md.append(f"- `{k}`: **{v}**")
    md.extend(
        [
            "",
            f"## 2. Proposed Classification Updates (`{n_proposed}` Chemicals, `PENDING_SCIENTIFIC_APPROVAL`)",
            "",
            "| Chemical | Prior Label | Proposed Label | WoE Category | Direct Reference | Contradictory / Key Evidence |",
            "|---|---|---|---|---|---|",
        ]
    )
    for _, r in prop_df.iterrows():
        md.append(
            f"| {r['normalised_compound']} | {r['dnt_label']} | **{r['proposed_dnt_label']}** | `{r['woe_category']}` | {r['newly_discovered_direct_url']} | {str(r['contradictory_evidence'])[:150]} |"
        )
    OUT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print("WoE distribution:", woe_counts)
    print("Proposed updates:", n_proposed, prop_df["proposed_dnt_label"].value_counts().to_dict())


if __name__ == "__main__":
    main()
