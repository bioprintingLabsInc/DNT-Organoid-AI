# DNT Organoid AI — Streamlit Community Cloud Deployment & Access Guide

## 1. Architecture & Memory Profile
- **Repository:** `bioprintingLabsInc/DNT-Organoid-AI` (**Private** GitHub repository — do **not** make public).
- **Entrypoint:** `app.py` (default view: **Governed Cloud Explorer & Workbook**).
- **Python Dependencies:** [requirements.txt](file:///C:/Projects/DNT-Organoid-AI/requirements.txt) (`PyYAML`, `streamlit`, `pandas`, `numpy`, `plotly`, `openpyxl` — no heavy R/Bioconductor or local `G:\` dependencies).
- **Lightweight Data Footprint:** Reads only [DNT_Master_Consolidated_Review_Workbook.xlsx](file:///C:/Projects/DNT-Organoid-AI/outputs/DNT_Master_Consolidated_Review_Workbook.xlsx) (`~0.85 MB`) and `docs/results/scientific_audit/` markdown/CSV registers. All large Stage 7B–8D scientific files (`19.921 GiB` compressed on Google Drive) are accessed **on demand** via verified `https://drive.google.com/file/d/<ID>/view` hyperlinks — never bulk-loaded into Streamlit RAM.

## 2. Step-by-Step Deployment on Streamlit Community Cloud (Free Tier)
1. Sign in to [share.streamlit.io](https://share.streamlit.io/) with the authorized GitHub account (`bioprintingLabsInc`) that has access to the **private** repository `bioprintingLabsInc/DNT-Organoid-AI`.
2. Click **Create app** -> **Yup, I have an app**:
   - **Repository:** `bioprintingLabsInc/DNT-Organoid-AI`
   - **Branch:** `feat/gse222509-tximport-correction` (or `main` once merged)
   - **Main file path:** `app.py`
3. Before clicking **Deploy**, open **Advanced settings -> Secrets** and paste PBKDF2-HMAC-SHA256 team credentials (see `.streamlit/secrets.toml.example`):
   - Generate each password hash locally without storing plaintext passwords in Git:
     ```bash
     python -c "from src.collaboration.auth import hash_password; h, s = hash_password('REPLACE_WITH_STRONG_PASSWORD'); print('password_hash =', h); print('salt =', s)"
     ```
   - Set `DNT_REQUIRE_AUTH = "1"` and `[auth_users.<username>]` entries for `manav`, `dr_lee`, and `dr_pranav`.
4. Click **Deploy**.
5. Once deployed, open **App Settings -> Sharing**:
   - Ensure the app remains **Private** (Only invited viewers).
   - Invite **Dr. Lee** and **Dr. Pranav** by their email addresses so both Streamlit Community Cloud Viewer Auth **and** in-app PBKDF2-HMAC-SHA256 login protect the portal.

## 3. Google Drive Sharing for Linked Scientific Files
- All `1,356` Stage 6–8D links in the dashboard and consolidated workbook point to `https://drive.google.com/file/d/<ID>/view` inside Google Drive folder `DNT_Organoid_AI` (`https://drive.google.com/drive/folders/1-yznMG_ufKBIgqAyKOucoL8H1w4k6Eae`).
- Share `DNT_Organoid_AI` with **Dr. Lee** and **Dr. Pranav** (Viewer or Editor access) in Google Drive so clicking any Stage 7B–8D link in the deployed dashboard opens directly in their browser.
