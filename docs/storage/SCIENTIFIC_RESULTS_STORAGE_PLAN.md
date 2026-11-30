# DNT-Organoid-AI — Scientific Results Storage & Archival Plan

**Document ID:** `STOR-PLAN-20261130`  
**Governing Branch:** `integration/consolidated-pipeline`  
**Author:** DNT-Organoid-AI Architecture Team  
**Date:** November 30, 2026  
**Status:** **ACTIVE / PRODUCTION-READY**

---

## 1. Storage Challenge & Constraints

The DNT-Organoid-AI pipeline generates multi-gigabyte scientific outputs per study:
- **GSE232218 Pilot Run (`RUN_20261129_182654_GSE232218_3bf07923`):** 18 artifacts, 150 MB.
- **GSE166297 Controlled Run (`RUN_20261130_003542_GSE166297_dc34efac`):** 39 artifacts, 2.50 GB (`chemical_gene_pathway_evidence.csv`: 1.40 GB, `condition_gene_response_registry.csv`: 355 MB, `deseq2_results.csv`: 245 MB).
- **Projected Cohort (10–20 Studies):** 30–60 GB of dense differential expression, pathway GSEA, and evidence tables.

### Non-Negotiable Operational Constraints:
1. **No Multi-GB Blobs in Ordinary Git:** Committing large CSVs to Git permanently bloats clone times, risks hitting repository size limits (1 GB / 2 GB push thresholds on GitHub), and degrades developer velocity.
2. **Absolute Privacy:** The repository is private; zero data or URLs may be made public.
3. **No Unapproved Paid Cloud Storage:** No large files may be uploaded to AWS S3, Google Cloud Storage, or Azure Blob without explicit budget approval.
4. **Lossless Reproducibility & Traceability:** Every saved result must be permanently cryptographically bound to its Dataset ID, Run ID, Git commit SHA, input asset hashes, and output asset hashes.
5. **Cross-Machine Verifiability:** Saved results must be retrievable and cryptographically verifiable on another computer using SHA-256 signatures.

---

## 2. Evaluation of Storage Architectural Options

| Storage Architecture | Capacity & Size Limits | Security & Privacy | Estimated Cost | Versioning & Immutability | Retrieval Reliability | Recommended Role |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Option 1: Git LFS (GitHub)** | 2 GB free total per account; 2 GB max single file. | Private within repo permissions. | $5/month per 50 GB storage pack + $5/month per 50 GB bandwidth pack. | Tracked by Git pointer commit; strict versioning. | Moderate: prone to bandwidth throttling or bill lockouts if limits exceeded. | **NOT RECOMMENDED** for bulk scientific matrices (>2.5 GB exceeds free tier instantly). |
| **Option 2: GitHub Releases (Private Assets)** | 2 GB max per individual asset file. | Inherits private repository access tokens. | Free within GitHub storage allowances. | Tagged to Git release tags; immutable once published. | High: accessible via GitHub CLI (`gh release download`) or REST API. | **RECOMMENDED FOR INTERMEDIATE ARCHIVES** (compressed `.tar.gz` bundles). |
| **Option 3: Private Cloud Object Storage (GCS / S3 / Azure)** | Unlimited (TB/PB scale); 5 TB max single file. | Enterprise IAM, client-side encryption (SSE-KMS), private VPC endpoints. | ~$0.020–$0.026 / GB / month standard; ~$0.004 / GB / month coldline/archive. | S3/GCS Object Versioning, retention locks, lifecycle policies. | Extremely high: industry-standard `aws s3 sync` or `gcloud storage rsync`. | **RECOMMENDED PRODUCTION ARCHITECTURE** (once budget approved). |
| **Option 4: Cryptographic Tiered Local/Network Archive** | Limited only by local/NAS volume disk space. | Fully air-gapped or restricted to internal network / local drives. | $0.00 marginal cloud cost. | Bound via git-tracked SHA-256 manifests (`checksums.sha256`, `run_manifest.json`). | 100% deterministic via local hash verification. | **ADOPTED BASELINE ARCHITECTURE**. |

---

## 3. Recommended Tiered Storage Architecture

We implement a **Two-Tier Cryptographic Hybrid Architecture**:

```
┌─────────────────────────────────────────────────────────────────────────────┐
│ TIER 1: Lightweight Governance Layer (COMMITTED TO GITHUB REPOSITORY)        │
│                                                                             │
│ - Validated pipeline code, orchestrator, and test suites                    │
│ - Lightweight Run Manifests: outputs/runs/<RUN_ID>/run_manifest.json        │
│ - Cryptographic Checksums:   outputs/runs/<RUN_ID>/checksums.sha256         │
│ - Artifact Catalogs:         outputs/runs/<RUN_ID>/artifact_catalog.json    │
│ - Master Run Index:          outputs/runs/run_index.json                    │
│ - Validation & Audit Reports: docs/validation/*.md                          │
└──────────────────────────────────────┬──────────────────────────────────────┘
                                       │ SHA-256 Cryptographic Verification
                                       ▼
┌─────────────────────────────────────────────────────────────────────────────┐
│ TIER 2: Bulk Scientific Artifact Layer (MANAGED OUT-OF-TREE / OBJECT STORE) │
│                                                                             │
│ - Multi-GB Scientific Data:                                                 │
│   • deseq2_results.csv (245 MB)                                             │
│   • condition_gene_response_registry.csv (355 MB)                           │
│   • chemical_gene_pathway_evidence.csv (1.40 GB)                            │
│   • Per-contrast GSEA tables (10 GO BP + 10 KEGG CSVs)                      │
│ - Packaged Cryptographic Archives: outputs/archives/<RUN_ID>.tar.gz         │
│ - Backed up to Local Secure Volume, Private Releases, or Approved GCS/S3    │
└─────────────────────────────────────────────────────────────────────────────┘
```

---

## 4. Verification and Cross-Machine Retrieval Tooling

We provide a dedicated, verified cryptographic manifest tool:
- Implementation: [src/storage/manifest.py](file:///C:/Projects/DNT-Organoid-AI/src/storage/manifest.py)
- Command-Line Utility: [scripts/storage/verify_run_artifacts.py](file:///C:/Projects/DNT-Organoid-AI/scripts/storage/verify_run_artifacts.py)

### 1. Generating Authoritative Checksums for a Run:
```bash
python scripts/storage/verify_run_artifacts.py generate outputs/runs/RUN_20261130_003542_GSE166297_dc34efac
```
Outputs:
- `outputs/runs/<RUN_ID>/checksums.sha256`: Standard Linux `sha256sum`-compatible file.
- `outputs/runs/<RUN_ID>/artifact_catalog.json`: Structured JSON catalog with file sizes, timestamps, and hashes.

### 2. Verifying Output Integrity on Any Computer:
```bash
python scripts/storage/verify_run_artifacts.py verify outputs/runs/RUN_20261130_003542_GSE166297_dc34efac
```
Returns exit code 0 and:
```text
VERIFICATION SUCCESS: All files match cryptographic SHA-256 signatures.
```
If any file is modified, truncated, corrupted, or deleted, the tool identifies the exact filename and calculated vs expected hash.

### 3. Packaging and Unpacking for Remote Verification:
```bash
# On origin machine: Package into tar.gz with embedded checksums
python scripts/storage/verify_run_artifacts.py package outputs/runs/RUN_20261130_003542_GSE166297_dc34efac outputs/archives/GSE166297_dc34efac.tar.gz

# On target machine: Extract and automatically verify all files
python scripts/storage/verify_run_artifacts.py unpack outputs/archives/GSE166297_dc34efac.tar.gz /data/runs/
```

---

## 5. Status of Production Pilot Runs & Remote Storage Authorization Gate

Both production runs have been preserved untouched in their canonical directories, and their authoritative SHA-256 manifests have been generated and cryptographically verified:

| Dataset ID | Canonical Run ID | Artifact Count | Raw Size | Compressed Archive Size (`.tar.gz`) | Checksum Manifest | Local Manifest Status | Remote Backup Status |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| **GSE232218** | `RUN_20261129_182654_GSE232218_3bf07923` | 18 | 150 MB | **69.8 MB** (53.5% reduction) | [checksums.sha256](file:///C:/Projects/DNT-Organoid-AI/outputs/runs/RUN_20261129_182654_GSE232218_3bf07923/checksums.sha256) | **VERIFIED INTACT** | **PENDING DESTINATION AUTHORIZATION** |
| **GSE166297** | `RUN_20261130_003542_GSE166297_dc34efac` | 39 | 2.50 GB | **233.8 MB** (90.6% reduction) | [checksums.sha256](file:///C:/Projects/DNT-Organoid-AI/outputs/runs/RUN_20261130_003542_GSE166297_dc34efac/checksums.sha256) | **VERIFIED INTACT** | **PENDING DESTINATION AUTHORIZATION** |

> [!IMPORTANT]
> **Strict Policy Enforced:** Permanent scientific results storage is NOT labeled complete at this stage. Complete status strictly requires that compressed archive bundles have been uploaded to an approved destination, retrieved independently on a target environment, unpacked, and verified against SHA-256 checksums with zero errors.

---

## 6. Recommended Practical Storage Option (Zero Cost / Private)

To store full scientific archives permanently without recurring cloud bills or exposing private data:

### Recommendation: Private GitHub Releases (Asset Attachments)
- **Repository:** `bioprintingLabsInc/DNT-Organoid-AI` (Private)
- **Mechanism:** Attach compressed `.tar.gz` archive packages directly to a tagged private release (e.g. tag `v2026.11-pilot-runs`).
- **Cost:** **$0.00** (Free within GitHub private repository allowances).
- **File Size Limits:** GitHub allows up to **2.0 GB per individual asset file**.
  - GSE232218 archive: **69.8 MB** (well within 2 GB limit).
  - GSE166297 archive: **233.8 MB** (well within 2 GB limit).
  - Combined storage: **303.6 MB** total.
- **Security & Privacy:** Release assets inherit private repository authentication (`GH_TOKEN`). No public URLs, no repo visibility modifications.
- **Verification Protocol Prior to Declaring Remote Storage Complete:**
  1. Upload archives via GitHub CLI:
     ```bash
     gh release create v2026.11-pilot-runs outputs/archives/RUN_20261129_182654_GSE232218_3bf07923.tar.gz outputs/archives/RUN_20261130_003542_GSE166297_dc34efac.tar.gz --title "Pilot Production Runs: GSE232218 & GSE166297" --notes "Authoritative production runs with embedded checksums.sha256"
     ```
  2. Download to a separate target machine / temporary directory:
     ```bash
     gh release download v2026.11-pilot-runs --dir /tmp/verify_remote/
     ```
  3. Execute automated unpack and cryptographic verification:
     ```bash
     python scripts/storage/verify_run_artifacts.py unpack /tmp/verify_remote/RUN_20261129_182654_GSE232218_3bf07923.tar.gz /tmp/restored/
     python scripts/storage/verify_run_artifacts.py unpack /tmp/verify_remote/RUN_20261130_003542_GSE166297_dc34efac.tar.gz /tmp/restored/
     ```
  4. Only upon obtaining exit code 0 (`VERIFICATION SUCCESS: All files match cryptographic SHA-256 signatures`) for both archives will remote storage be officially signed off as complete.

