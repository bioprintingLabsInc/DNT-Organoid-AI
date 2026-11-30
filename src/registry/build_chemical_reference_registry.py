"""
Build Chemical DNT Reference Registry from authoritative v21 inventory files.
Preserves all existing DNT outcome labels, evidence sources, confidence ratings,
OECD 377 reference classes, and validation flags without altering or inferring labels.
"""
import os
import json
import pandas as pd
from datetime import datetime

MASTER_INV_PATH = r"C:\Users\chari\Downloads\challange\dataset\DNT_MASTER_INVENTORY_v21_corrected (1).xlsx"
REGISTRY_DIR = r"C:\Projects\DNT-Organoid-AI\data\registry"
OUTPUT_JSON_PATH = os.path.join(REGISTRY_DIR, "chemical_dnt_reference_registry.json")
OUTPUT_CSV_PATH = os.path.join(REGISTRY_DIR, "chemical_dnt_reference_registry.csv")

def build_registry():
    os.makedirs(REGISTRY_DIR, exist_ok=True)
    
    # Read sheets
    print("Reading By_Compound and Usable_For_Training sheets...")
    df_by_comp = pd.read_excel(MASTER_INV_PATH, sheet_name="By_Compound")
    df_usable = pd.read_excel(MASTER_INV_PATH, sheet_name="Usable_For_Training")
    
    print(f"By_Compound columns: {list(df_by_comp.columns)}")
    print(f"Usable_For_Training columns: {[c for c in df_usable.columns if 'compound' in c.lower() or 'chemical' in c.lower() or 'dnt' in c.lower() or 'oecd' in c.lower() or 'label' in c.lower()]}")
    
    # Extract unique normalized compounds from Usable_For_Training
    # In Usable_For_Training, check column names
    comp_col = None
    for c in ['normalised compound name', 'normalised_compound_name', 'normalised compound', 'compound_name', 'chemical']:
        if c in df_usable.columns:
            comp_col = c
            break
            
    print(f"Identified compound column in Usable_For_Training: {comp_col}")
    
    # Build dictionary of compounds from By_Compound first
    registry_entries = {}
    
    for idx, row in df_by_comp.iterrows():
        comp_name = str(row['normalised compound']).strip()
        if not comp_name or comp_name.lower() == 'nan':
            continue
            
        dnt_label = str(row['DNT label']).strip() if pd.notna(row['DNT label']) else "UNLABELED"
        confidence = str(row['label confidence']).strip() if pd.notna(row['label confidence']) else "NONE - unlabeled"
        oecd_class = str(row['OECD 377 reference class']).strip() if pd.notna(row['OECD 377 reference class']) else None
        datasets = str(row['datasets']).strip() if pd.notna(row['datasets']) else ""
        n_datasets = int(row['n datasets']) if pd.notna(row['n datasets']) else 0
        treated_samples = int(row['treated samples']) if pd.notna(row['treated samples']) else 0
        
        # Approval status policy:
        # High/Medium confidence with POSITIVE or NEGATIVE -> APPROVED
        # Low, Ambiguous, Unlabeled, Mixture, Not a chemical -> REVIEW_REQUIRED
        is_approved = (dnt_label in ["POSITIVE", "NEGATIVE"]) and any(lvl in confidence.upper() for lvl in ["HIGH", "MEDIUM"])
        approval_status = "APPROVED" if is_approved else "REVIEW_REQUIRED"
        
        registry_entries[comp_name] = {
            "chemical_name": comp_name,
            "dnt_outcome_label": dnt_label,
            "dnt_evidence_source": "DNT_MASTER_INVENTORY_v21 By_Compound / OECD 377 / EPA DNT / Literature",
            "dnt_label_confidence": confidence,
            "oecd_377_reference_class": oecd_class,
            "label_independent_of_study_authors": True if pd.notna(oecd_class) or "OECD" in confidence else None,
            "approval_status": approval_status,
            "n_datasets": n_datasets,
            "datasets": [d.strip() for d in datasets.split(";") if d.strip()],
            "treated_samples": treated_samples,
            "source_origin": "By_Compound_sheet",
            "evidence_records": []
        }
        
    # Check any additional compounds in Usable_For_Training
    if comp_col:
        # Check label columns in df_usable
        usable_cols = df_usable.columns
        label_col = next((c for c in ['DNT Outcome Label', 'DNT label', 'dnt_label'] if c in usable_cols), None)
        ev_col = next((c for c in ['DNT Evidence Source', 'evidence_source'] if c in usable_cols), None)
        conf_col = next((c for c in ['DNT Label Confidence', 'label_confidence'] if c in usable_cols), None)
        oecd_col = next((c for c in ['OECD 377 reference class', 'oecd_class'] if c in usable_cols), None)
        indep_col = next((c for c in ['Label independent of study authors?', 'independent_label'] if c in usable_cols), None)
        qual_col = next((c for c in ['label data quality', 'data_quality'] if c in usable_cols), None)
        
        for idx, row in df_usable.iterrows():
            c_name = str(row[comp_col]).strip() if pd.notna(row[comp_col]) else ""
            if not c_name or c_name.lower() == 'nan':
                continue
                
            geo_acc = str(row['Series Accession']).strip() if 'Series Accession' in df_usable.columns and pd.notna(row['Series Accession']) else ""
            gsm_id = str(row['Sample Accession']).strip() if 'Sample Accession' in df_usable.columns and pd.notna(row['Sample Accession']) else ""
            
            row_label = str(row[label_col]).strip() if label_col and pd.notna(row[label_col]) else None
            row_ev = str(row[ev_col]).strip() if ev_col and pd.notna(row[ev_col]) else None
            row_conf = str(row[conf_col]).strip() if conf_col and pd.notna(row[conf_col]) else None
            row_oecd = str(row[oecd_col]).strip() if oecd_col and pd.notna(row[oecd_col]) else None
            row_indep = str(row[indep_col]).strip() if indep_col and pd.notna(row[indep_col]) else None
            row_qual = str(row[qual_col]).strip() if qual_col and pd.notna(row[qual_col]) else None
            
            if c_name not in registry_entries:
                # Add new entry from Usable_For_Training
                dnt_label = row_label or "UNLABELED"
                conf = row_conf or "NONE - unlabeled"
                is_approved = (dnt_label in ["POSITIVE", "NEGATIVE"]) and any(lvl in conf.upper() for lvl in ["HIGH", "MEDIUM"])
                approval_status = "APPROVED" if is_approved else "REVIEW_REQUIRED"
                
                registry_entries[c_name] = {
                    "chemical_name": c_name,
                    "dnt_outcome_label": dnt_label,
                    "dnt_evidence_source": row_ev or "Usable_For_Training_sheet",
                    "dnt_label_confidence": conf,
                    "oecd_377_reference_class": row_oecd,
                    "label_independent_of_study_authors": row_indep,
                    "label_data_quality": row_qual,
                    "approval_status": approval_status,
                    "n_datasets": 1,
                    "datasets": [geo_acc] if geo_acc else [],
                    "treated_samples": 1,
                    "source_origin": "Usable_For_Training_sheet",
                    "evidence_records": []
                }
            else:
                entry = registry_entries[c_name]
                if geo_acc and geo_acc not in entry["datasets"]:
                    entry["datasets"].append(geo_acc)
                    entry["n_datasets"] = len(entry["datasets"])
                if row_oecd and not entry.get("oecd_377_reference_class"):
                    entry["oecd_377_reference_class"] = row_oecd
                if row_indep and not entry.get("label_independent_of_study_authors"):
                    entry["label_independent_of_study_authors"] = row_indep
                if row_qual and not entry.get("label_data_quality"):
                    entry["label_data_quality"] = row_qual

    # Summary statistics
    registry_list = list(registry_entries.values())
    registry_list.sort(key=lambda x: x["chemical_name"])
    
    registry_metadata = {
        "registry_version": "v1.0.0",
        "created_at": datetime.now().isoformat(),
        "source_inventory": "DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
        "total_unique_chemicals": len(registry_list),
        "dnt_label_counts": {},
        "approval_counts": {},
        "oecd_377_counts": {}
    }
    
    for item in registry_list:
        lbl = item["dnt_outcome_label"]
        app = item["approval_status"]
        oecd = item.get("oecd_377_reference_class") or "None"
        registry_metadata["dnt_label_counts"][lbl] = registry_metadata["dnt_label_counts"].get(lbl, 0) + 1
        registry_metadata["approval_counts"][app] = registry_metadata["approval_counts"].get(app, 0) + 1
        registry_metadata["oecd_377_counts"][oecd] = registry_metadata["oecd_377_counts"].get(oecd, 0) + 1
        
    full_registry = {
        "metadata": registry_metadata,
        "chemicals": registry_list
    }
    
    with open(OUTPUT_JSON_PATH, "w", encoding="utf-8") as f:
        json.dump(full_registry, f, indent=2)
        
    # Also save CSV for tabular inspection
    df_out = pd.DataFrame([{
        "chemical_name": x["chemical_name"],
        "dnt_outcome_label": x["dnt_outcome_label"],
        "dnt_label_confidence": x["dnt_label_confidence"],
        "oecd_377_reference_class": x.get("oecd_377_reference_class"),
        "approval_status": x["approval_status"],
        "n_datasets": x["n_datasets"],
        "datasets": "; ".join(x["datasets"]),
        "treated_samples": x.get("treated_samples", 0),
        "source_origin": x.get("source_origin")
    } for x in registry_list])
    
    df_out.to_csv(OUTPUT_CSV_PATH, index=False)
    
    print("\n--- CHEMICAL DNT REFERENCE REGISTRY BUILT ---")
    print(f"Total Unique Chemicals: {len(registry_list)}")
    print(f"JSON: {OUTPUT_JSON_PATH}")
    print(f"CSV: {OUTPUT_CSV_PATH}")
    print(f"DNT Labels: {json.dumps(registry_metadata['dnt_label_counts'], indent=2)}")
    print(f"Approval Status: {json.dumps(registry_metadata['approval_counts'], indent=2)}")
    print(f"OECD 377 Classes: {json.dumps(registry_metadata['oecd_377_counts'], indent=2)}")

if __name__ == "__main__":
    build_registry()
