"""Curated, versioned DNT Adverse Outcome Pathway (AOP) database from OECD AOP-Wiki."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from src.aop.governance import flag_cohort_study_overlap
from src.aop.models import (
    AOPGenePathwayMapping,
    AOPKeyEvent,
    AOPKeyEventRelationship,
    AOPRecord,
    EvidenceDirectness,
    OECDEndorsementStatus,
    SpeciesContext,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_AOP_CACHE_DIR = REPO_ROOT / "data" / "cache" / "aop" / "raw_aopwiki"
DATABASE_VERSION = "AOP-Wiki-API-2026-12-28"
RETRIEVAL_DATE_UTC = "2026-12-28T18:03:18Z"

# Verified against live https://aopwiki.org/aops/<id> pages on 2026-12-28.
CURATED_DNT_AOP_METADATA: dict[int, dict[str, Any]] = {
    3: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed)",
        "dnt_processes": ("Mitochondrial dysfunction", "Oxidative stress", "Neuroinflammation", "Apoptosis"),
    },
    12: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed)",
        "dnt_processes": ("Synapse formation", "Apoptosis", "Neuroinflammation", "Neural network formation and function"),
    },
    13: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed; OECD No. 377 DNT)",
        "dnt_processes": ("Synapse formation", "Neuronal differentiation", "Apoptosis", "Neural network formation and function"),
    },
    17: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed; OECD No. 377 DNT)",
        "dnt_processes": ("Oxidative stress", "Neuroinflammation", "Apoptosis", "Neurite outgrowth"),
    },
    42: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed; OECD No. 377 DNT)",
        "dnt_processes": ("Thyroid hormone signaling", "Neuronal migration", "Neural stem cell proliferation", "Myelination"),
    },
    48: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed)",
        "dnt_processes": ("Synapse formation", "Apoptosis", "Mitochondrial dysfunction"),
    },
    54: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed; OECD No. 377 DNT)",
        "dnt_processes": ("Thyroid hormone signaling", "Neuronal migration", "Synapse formation", "Neural network formation and function"),
    },
    134: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.NON_HUMAN_MAMMALIAN,
        "evidence_strength": "MODERATE (Under Development; mammalian rodent/human T4 homology)",
        "dnt_processes": ("Thyroid hormone signaling", "Neuronal migration", "Myelination"),
    },
    152: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "MODERATE (Under Development; human TTR serum binding)",
        "dnt_processes": ("Thyroid hormone signaling", "Neuronal differentiation", "Myelination"),
    },
    260: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "MODERATE (Under Development)",
        "dnt_processes": ("Oxidative stress", "Mitochondrial dysfunction", "Apoptosis"),
    },
    281: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "MODERATE (Under Development)",
        "dnt_processes": ("Synapse formation", "Neural network formation and function", "Apoptosis"),
    },
    300: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "MODERATE (Under Development; OECD No. 377 DNT)",
        "dnt_processes": ("Thyroid hormone signaling", "Neurite outgrowth", "Neuronal differentiation", "Myelination"),
    },
    405: {
        "oecd_status": OECDEndorsementStatus.UNDER_DEVELOPMENT,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "LOW_TO_MODERATE (Under Development)",
        "dnt_processes": ("Synapse formation", "Neural network formation and function"),
    },
    442: {
        "oecd_status": OECDEndorsementStatus.WPHA_WNT_ENDORSED,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_strength": "HIGH (OECD WPHA/WNT Endorsed)",
        "dnt_processes": ("Neural network formation and function", "Synapse formation", "Neuronal differentiation"),
    },
}

# Curated process-level gene / GO BP / KEGG biological anchors (never using DNT labels or chemical names).
PROCESS_BIOLOGICAL_ANCHORS: dict[str, dict[str, Any]] = {
    "Neural stem cell proliferation": {
        "genes": ("SOX2", "NES", "PAX6", "MKI67", "TOP2A", "CCND1", "HES1", "NOTCH1"),
        "go_ids": ("GO:0007417", "GO:0021537", "GO:0061351"),
        "go_keywords": ("neural precursor cell proliferation", "neurogenesis", "cell cycle", "mitotic"),
        "kegg_ids": ("hsa04110", "hsa04330", "hsa04550"),
        "kegg_keywords": ("cell cycle", "notch signaling", "signaling pathways regulating pluripotency"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD No. 377 (2023) DNT In Vitro Battery; AOP-Wiki",
        "reference_url": "https://doi.org/10.1787/91964ef3-en",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Neuronal differentiation": {
        "genes": ("NEUROD1", "NEUROG2", "ASCL1", "TUBB3", "DCX", "RBFOX3", "MAP2", "BDNF"),
        "go_ids": ("GO:0030182", "GO:0048699", "GO:0021953"),
        "go_keywords": ("neuron differentiation", "generation of neurons", "neurogenesis"),
        "kegg_ids": ("hsa04360", "hsa04722"),
        "kegg_keywords": ("axon guidance", "neurotrophin signaling"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD No. 377 (2023); AOP-Wiki Event:385/386",
        "reference_url": "https://doi.org/10.1787/91964ef3-en",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Neuronal migration": {
        "genes": ("RELN", "DCX", "LIS1", "PAFAH1B1", "CDK5", "DAB1", "CXCL12", "CXCR4"),
        "go_ids": ("GO:0001764", "GO:0021795", "GO:0016477"),
        "go_keywords": ("neuron migration", "cerebral cortex cell migration", "cell migration"),
        "kegg_ids": ("hsa04360", "hsa04810"),
        "kegg_keywords": ("axon guidance", "regulation of actin cytoskeleton"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:42 / AOP:54 & OECD No. 377 Neurosphere Migration Assay",
        "reference_url": "https://aopwiki.org/aops/42",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Neurite outgrowth": {
        "genes": ("GAP43", "MAPT", "NEFL", "NEFM", "RAC1", "CDC42", "RHOA", "NGF"),
        "go_ids": ("GO:0031175", "GO:0007409", "GO:0048666"),
        "go_keywords": ("neuron projection development", "axonogenesis", "neurite", "axon guidance"),
        "kegg_ids": ("hsa04360", "hsa04722"),
        "kegg_keywords": ("axon guidance", "neurotrophin signaling"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:17 / AOP:300 & OECD No. 377 Neurite Outgrowth Assay",
        "reference_url": "https://aopwiki.org/aops/300",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Synapse formation": {
        "genes": ("SYN1", "SYP", "DLG4", "GRIN1", "GRIN2A", "GRIN2B", "SHANK3", "NRXN1"),
        "go_ids": ("GO:0007416", "GO:0050808", "GO:0099536"),
        "go_keywords": ("synapse assembly", "synapse organization", "synaptic signaling", "synaptic"),
        "kegg_ids": ("hsa04724", "hsa04727", "hsa04720"),
        "kegg_keywords": ("glutamatergic synapse", "gabaergic synapse", "long-term potentiation"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:13 / AOP:54 / AOP:442",
        "reference_url": "https://aopwiki.org/aops/13",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Neural network formation and function": {
        "genes": ("SCN1A", "SCN2A", "CACNA1C", "GRIA1", "GABRA1", "SLC17A7", "FOS", "ARC"),
        "go_ids": ("GO:0019226", "GO:0050877", "GO:0099537"),
        "go_keywords": ("transmission of nerve impulse", "nervous system process", "trans-synaptic signaling", "action potential"),
        "kegg_ids": ("hsa04724", "hsa04725", "hsa04020"),
        "kegg_keywords": ("glutamatergic synapse", "cholinergic synapse", "calcium signaling"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:13 / AOP:442 & OECD No. 377 MEA Network Formation Assay",
        "reference_url": "https://aopwiki.org/aops/442",
        "reference_pmid": None,
        "conflicting_note": "Transcriptomic ion-channel/IEG changes do not directly measure electrophysiological firing without MEA.",
    },
    "Thyroid hormone signaling": {
        "genes": ("DIO2", "DIO3", "THRA", "THRB", "SLC16A2", "TTR", "TPO", "SLC5A5"),
        "go_ids": ("GO:0006590", "GO:0042403", "GO:0002155"),
        "go_keywords": ("thyroid hormone", "thyroid gland development"),
        "kegg_ids": ("hsa04919", "hsa04918"),
        "kegg_keywords": ("thyroid hormone signaling", "thyroid hormone synthesis"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:42 / AOP:54 / AOP:134 / AOP:152 / AOP:300",
        "reference_url": "https://aopwiki.org/aops/54",
        "reference_pmid": None,
        "conflicting_note": "Systemic TPO/NIS inhibition occurs in thyroid tissue; brain organoids reflect downstream TH-responsive gene changes only.",
    },
    "Mitochondrial dysfunction": {
        "genes": ("NDUFS1", "NDUFA9", "COX4I1", "ATP5F1A", "PPARGC1A", "PINK1", "PRKN", "TFAM"),
        "go_ids": ("GO:0006119", "GO:0042775", "GO:0007005"),
        "go_keywords": ("oxidative phosphorylation", "mitochondrial atp synthesis", "mitochondrion organization"),
        "kegg_ids": ("hsa00190", "hsa05012"),
        "kegg_keywords": ("oxidative phosphorylation", "parkinson disease"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:3 (Mitochondrial Complex I inhibition)",
        "reference_url": "https://aopwiki.org/aops/3",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Oxidative stress": {
        "genes": ("NFE2L2", "HMOX1", "NQO1", "GCLC", "GCLM", "SOD1", "SOD2", "CAT"),
        "go_ids": ("GO:0006979", "GO:0034599", "GO:0000302"),
        "go_keywords": ("response to oxidative stress", "cellular response to oxidative stress", "reactive oxygen species"),
        "kegg_ids": ("hsa04141", "hsa00480", "hsa04216"),
        "kegg_keywords": ("glutathione metabolism", "ferroptosis"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:17 & AOP:260",
        "reference_url": "https://aopwiki.org/aops/17",
        "reference_pmid": None,
        "conflicting_note": "",
    },
    "Neuroinflammation": {
        "genes": ("GFAP", "AIF1", "TNF", "IL1B", "IL6", "CCL2", "NFKB1", "TLR4"),
        "go_ids": ("GO:0006954", "GO:0150076", "GO:0048143"),
        "go_keywords": ("inflammatory response", "neuroinflammatory response", "astrocyte activation", "microglial"),
        "kegg_ids": ("hsa04064", "hsa04668"),
        "kegg_keywords": ("nf-kappa b signaling", "tnf signaling", "cytokine-cytokine receptor"),
        "directness": EvidenceDirectness.INDIRECT_ASSOCIATION,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:12 / AOP:17 (Neuroinflammation KE:188)",
        "reference_url": "https://aopwiki.org/aops/17",
        "reference_pmid": None,
        "conflicting_note": "Standard unvascularized brain organoids may lack resident microglia unless co-cultured.",
    },
    "Apoptosis": {
        "genes": ("CASP3", "CASP9", "BAX", "BCL2", "BBC3", "PMAIP1", "TP53", "CYCS"),
        "go_ids": ("GO:0006915", "GO:0043065", "GO:0097190"),
        "go_keywords": ("apoptotic process", "positive regulation of apoptotic", "programmed cell death"),
        "kegg_ids": ("hsa04210", "hsa04115"),
        "kegg_keywords": ("apoptosis", "p53 signaling"),
        "directness": EvidenceDirectness.DIRECT_EVIDENCE,
        "species_context": SpeciesContext.HUMAN_AND_NON_HUMAN,
        "evidence_source": "OECD AOP:3 / AOP:12 / AOP:13 / AOP:48 (Cell death KE:55)",
        "reference_url": "https://aopwiki.org/aops/13",
        "reference_pmid": None,
        "conflicting_note": "High-dose cytotoxicity vs. specific developmental neuroapoptosis requires dose-response context.",
    },
    "Myelination": {
        "genes": ("MBP", "PLP1", "MOG", "MAG", "OLIG2", "SOX10", "CNP", "CLDN11"),
        "go_ids": ("GO:0042552", "GO:0008366", "GO:0048709"),
        "go_keywords": ("myelination", "axon ensheathment", "oligodendrocyte differentiation"),
        "kegg_ids": ("hsa04060",),
        "kegg_keywords": ("axon ensheathment", "oligodendrocyte"),
        "directness": EvidenceDirectness.INDIRECT_ASSOCIATION,
        "species_context": SpeciesContext.NON_HUMAN_MAMMALIAN,
        "evidence_source": "OECD AOP:42 / AOP:134 / AOP:152 / AOP:300 (Altered myelination)",
        "reference_url": "https://aopwiki.org/aops/42",
        "reference_pmid": None,
        "conflicting_note": "Early-stage neural organoids (<Day 60) have limited mature oligodendrocyte myelination.",
    },
}


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _infer_event_dnt_process(title: str, default_processes: tuple[str, ...]) -> str:
    low = title.lower()
    if any(k in low for k in ("thyroid", "thyroperoxidase", "nis", "transthyretin", "t4", "t3")):
        return "Thyroid hormone signaling"
    if any(k in low for k in ("mitochondri", "complex i", "atp")):
        return "Mitochondrial dysfunction"
    if any(k in low for k in ("oxidative", "thiol", "ros", "glutathione")):
        return "Oxidative stress"
    if any(k in low for k in ("neuroinflam", "microglia", "astrocyt")):
        return "Neuroinflammation"
    if any(k in low for k in ("apoptosis", "cell death", "neurodegenerat", "cell injury")):
        return "Apoptosis"
    if any(k in low for k in ("myelin", "oligodendrocyte")):
        return "Myelination"
    if any(k in low for k in ("migrat",)):
        return "Neuronal migration"
    if any(k in low for k in ("neurite", "axon", "dendrit")):
        return "Neurite outgrowth"
    if any(k in low for k in ("synap", "nmdar", "glutamate", "ache", "acetylcholinesterase")):
        return "Synapse formation"
    if any(k in low for k in ("network", "sodium channel", "learning and memory", "cognitive")):
        return "Neural network formation and function"
    if any(k in low for k in ("proliferat", "stem cell")):
        return "Neural stem cell proliferation"
    if any(k in low for k in ("differentiat", "neurogenesis", "interneuron", "bdnf")):
        return "Neuronal differentiation"
    if any(k in low for k in ("anatomy", "heterotopia", "migrat")):
        return "Neuronal migration"
    return default_processes[0] if default_processes else "Neuronal differentiation"


def load_curated_aop_database(
    cache_dir: Path = DEFAULT_AOP_CACHE_DIR,
) -> tuple[list[AOPRecord], list[AOPGenePathwayMapping], dict[str, Any]]:
    """Load, deduplicate, and version the curated DNT AOP database from cached AOP-Wiki JSONs."""
    cache_path = Path(cache_dir)
    events_dir = cache_path / "events"
    aop_records: list[AOPRecord] = []
    mappings: list[AOPGenePathwayMapping] = []
    seen_aop_ids: set[int] = set()
    seen_mapping_keys: set[tuple[int, int, str]] = set()
    duplicate_events_collapsed = 0

    for aop_id in sorted(CURATED_DNT_AOP_METADATA):
        if aop_id in seen_aop_ids:
            continue
        aop_file = cache_path / f"aop_{aop_id}.json"
        if not aop_file.exists():
            raise FileNotFoundError(f"Cached AOP-Wiki file missing: {aop_file}")
        raw = json.loads(aop_file.read_text(encoding="utf-8"))
        meta = CURATED_DNT_AOP_METADATA[aop_id]
        raw_sha = _sha256_file(aop_file)
        seen_aop_ids.add(aop_id)

        def _build_events(raw_items: list[dict[str, Any]], ev_type: str) -> tuple[AOPKeyEvent, ...]:
            nonlocal duplicate_events_collapsed
            out: list[AOPKeyEvent] = []
            seen_ev: set[int] = set()
            for item in raw_items:
                eid = int(item["event_id"])
                if eid in seen_ev:
                    duplicate_events_collapsed += 1
                    continue
                seen_ev.add(eid)
                ev_file = events_dir / f"event_{eid}.json"
                ev_json = json.loads(ev_file.read_text(encoding="utf-8")) if ev_file.exists() else {}
                title = str(ev_json.get("title") or item.get("event") or f"Event:{eid}").strip()
                bio_level = str(ev_json.get("biological_organization_level") or "Cellular/Organ").strip()
                proc = _infer_event_dnt_process(title, meta["dnt_processes"])
                anchor = PROCESS_BIOLOGICAL_ANCHORS[proc]
                out.append(
                    AOPKeyEvent(
                        event_id=eid,
                        event_type=ev_type,
                        title=title,
                        biological_level=bio_level,
                        dnt_process=proc,
                        species_context=anchor["species_context"],
                        evidence_strength=meta["evidence_strength"],
                        source_url=f"https://aopwiki.org/events/{eid}",
                    )
                )
            return tuple(out)

        mies = _build_events(raw.get("aop_mies", []), "MIE")
        kes = _build_events(raw.get("aop_kes", []), "KE")
        aos = _build_events(raw.get("aop_aos", []), "AO")

        seen_ker: set[int] = set()
        kers: list[AOPKeyEventRelationship] = []
        for rel in raw.get("relationships", []):
            kid = int(rel.get("id", 0))
            if kid in seen_ker:
                continue
            seen_ker.add(kid)
            kers.append(
                AOPKeyEventRelationship(
                    ker_id=kid,
                    aop_id=aop_id,
                    upstream_event_id=int(rel.get("upstream_event_id", 0)),
                    downstream_event_id=int(rel.get("downstream_event_id", 0)),
                    adjacency=str(rel.get("adjacency") or "adjacent"),
                    weight_of_evidence=str(rel.get("weight_of_evidence") or meta["evidence_strength"]),
                    quantitative_understanding=str(rel.get("quantitative_understanding") or "Low/Moderate"),
                    source_url=f"https://aopwiki.org/relationships/{kid}",
                )
            )

        record = AOPRecord(
            aop_id=aop_id,
            title=str(raw.get("title", f"AOP:{aop_id}")).strip(),
            short_name=str(raw.get("short_name") or f"AOP {aop_id}").strip(),
            oecd_status=meta["oecd_status"],
            mies=mies,
            key_events=kes,
            adverse_outcomes=aos,
            relationships=tuple(kers),
            dnt_processes=meta["dnt_processes"],
            species_context=meta["species_context"],
            evidence_strength=meta["evidence_strength"],
            source_name="OECD AOP-Wiki",
            source_url=f"https://aopwiki.org/aops/{aop_id}",
            database_version=DATABASE_VERSION,
            retrieval_date_utc=RETRIEVAL_DATE_UTC,
            raw_cache_sha256=raw_sha,
        )
        aop_records.append(record)

        for ev in (*mies, *kes, *aos):
            key = (aop_id, ev.event_id, ev.event_type)
            if key in seen_mapping_keys:
                continue
            seen_mapping_keys.add(key)
            anchor = PROCESS_BIOLOGICAL_ANCHORS[ev.dnt_process]
            # AO-level cognitive/motor outcomes cannot be directly equated to transcriptomics alone.
            directness = (
                EvidenceDirectness.INDIRECT_ASSOCIATION
                if ev.event_type == "AO"
                else anchor["directness"]
            )
            human_verified = anchor["species_context"] in (
                SpeciesContext.HUMAN,
                SpeciesContext.HUMAN_AND_NON_HUMAN,
            )
            mappings.append(
                AOPGenePathwayMapping(
                    mapping_id=f"AOP{aop_id}_EV{ev.event_id}_{ev.event_type}",
                    aop_id=aop_id,
                    event_id=ev.event_id,
                    event_type=ev.event_type,
                    event_title=ev.title,
                    dnt_process=ev.dnt_process,
                    gene_symbols=anchor["genes"],
                    go_bp_ids=anchor["go_ids"],
                    go_bp_keywords=anchor["go_keywords"],
                    kegg_ids=anchor["kegg_ids"],
                    kegg_keywords=anchor["kegg_keywords"],
                    evidence_directness=directness,
                    species_context=anchor["species_context"],
                    human_relevance_verified=human_verified,
                    evidence_source=anchor["evidence_source"],
                    reference_url=anchor["reference_url"],
                    reference_pmid=anchor["reference_pmid"],
                    study_overlap_flag=flag_cohort_study_overlap(anchor["reference_pmid"]),
                    conflicting_evidence_note=anchor["conflicting_note"],
                )
            )

        covered_in_aop = {m.dnt_process for m in mappings if m.aop_id == aop_id}
        anchor_ev_id = (kes[-1].event_id if kes else (mies[0].event_id if mies else 0))
        for proc in meta["dnt_processes"]:
            if proc in covered_in_aop:
                continue
            anchor = PROCESS_BIOLOGICAL_ANCHORS[proc]
            proc_slug = proc.upper().replace(" ", "_")
            mappings.append(
                AOPGenePathwayMapping(
                    mapping_id=f"AOP{aop_id}_PROC_{proc_slug}",
                    aop_id=aop_id,
                    event_id=anchor_ev_id,
                    event_type=f"KE_PROCESS:{proc_slug}",
                    event_title=f"{proc} (downstream DNT process in AOP:{aop_id})",
                    dnt_process=proc,
                    gene_symbols=anchor["genes"],
                    go_bp_ids=anchor["go_ids"],
                    go_bp_keywords=anchor["go_keywords"],
                    kegg_ids=anchor["kegg_ids"],
                    kegg_keywords=anchor["kegg_keywords"],
                    evidence_directness=EvidenceDirectness.INDIRECT_ASSOCIATION,
                    species_context=anchor["species_context"],
                    human_relevance_verified=anchor["species_context"]
                    in (SpeciesContext.HUMAN, SpeciesContext.HUMAN_AND_NON_HUMAN),
                    evidence_source=anchor["evidence_source"],
                    reference_url=anchor["reference_url"],
                    reference_pmid=anchor["reference_pmid"],
                    study_overlap_flag=flag_cohort_study_overlap(anchor["reference_pmid"]),
                    conflicting_evidence_note=anchor["conflicting_note"],
                )
            )

    provenance = {
        "database_version": DATABASE_VERSION,
        "retrieval_date_utc": RETRIEVAL_DATE_UTC,
        "n_aops": len(aop_records),
        "n_oecd_endorsed": sum(
            1 for r in aop_records if r.oecd_status == OECDEndorsementStatus.WPHA_WNT_ENDORSED
        ),
        "n_under_development": sum(
            1 for r in aop_records if r.oecd_status != OECDEndorsementStatus.WPHA_WNT_ENDORSED
        ),
        "n_mappings": len(mappings),
        "duplicate_events_collapsed": duplicate_events_collapsed,
        "dnt_processes_covered": sorted({m.dnt_process for m in mappings}),
    }
    return aop_records, mappings, provenance
