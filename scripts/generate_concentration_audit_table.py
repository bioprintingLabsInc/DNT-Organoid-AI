import json
import pandas as pd
from pathlib import Path

run_dir = Path('outputs/runs/RUN_20261129_205951_GSE166297_d364ac86')

# 1. Canonical metadata
with open(run_dir / 'canonical_metadata.json') as f:
    cm = json.load(f)

cond_map = {c['condition_id']: c for c in cm.get('conditions', [])}

# 2. Stage 8A Registry
df_reg = pd.read_csv(run_dir / 'condition_gene_response_registry.csv', usecols=['contrast_id', 'compound_name', 'dose_value', 'dose_unit']).drop_duplicates()
reg_map = {r['contrast_id']: r for _, r in df_reg.iterrows()}

# 3. Stage 8D Evidence
df_ev = pd.read_csv(run_dir / 'chemical_gene_pathway_evidence.csv', usecols=['contrast_id', 'compound_name', 'dose_value', 'dose_unit']).drop_duplicates()
ev_map = {r['contrast_id']: r for _, r in df_ev.iterrows()}

# 4. Verified concentrations from v21 and paper
verified = {
    'Acrylamide_IC20_100': ('Acrylamide', '6.5', 'uM', 'IC20/100 (Low)', 'GSM5067992..GSM5067999', '6.5'),
    'Acrylamide_IC5': ('Acrylamide', '450.0', 'uM', 'IC5 (High)', 'GSM5068000..GSM5068007', '450.0'),
    'Chlorpyrifos_IC20_100': ('Chlorpyrifos', '0.3', 'uM', 'IC20/100 (Low)', 'GSM5068008..GSM5068015', '0.3'),
    'Chlorpyrifos_IC5': ('Chlorpyrifos', '15.0', 'uM', 'IC5 (High)', 'GSM5068016..GSM5068023', '50.0'),
    'Fluoxetine_IC20_100': ('Fluoxetine', '0.12', 'uM', 'IC20/100 (Low)', 'GSM5068024..GSM5068031', '0.04'),
    'Fluoxetine_IC5': ('Fluoxetine', '10.0', 'uM', 'IC5 (High)', 'GSM5068032..GSM5068039', '2.5'),
    'MeHg_IC20_100': ('Methylmercury', '0.0015', 'uM', 'IC20/100 (Low)', 'GSM5068040..GSM5068047', '0.005'),
    'MeHg_IC5': ('Methylmercury', '0.1', 'uM', 'IC5 (High)', 'GSM5068048..GSM5068055', '0.35'),
    'Valproic_acid_IC20_100': ('Valproic acid', '6.0', 'uM', 'IC20/100 (Low)', 'GSM5068056..GSM5068063', '10.0'),
    'Valproic_acid_IC5': ('Valproic acid', '250.0', 'uM', 'IC5 (High)', 'GSM5068064..GSM5068071', '700.0'),
}

print('=== 10-CONTRAST CONCENTRATION AUDIT ===')
rows = []
for k, v in verified.items():
    cmpd, pub_dose, pub_unit, tier, gsm_range, run_dose = v
    # find contrast_id
    matched_cid = [c for c in reg_map.keys() if cmpd.lower().replace(' ', '_') in c and (f"_{run_dose.replace('.', '_')}uM" in c or f"_{run_dose.replace('.', '_')}_" in c)]
    cid = matched_cid[0] if matched_cid else 'N/A'
    st8a_val = reg_map[cid]['dose_value'] if cid in reg_map else 'N/A'
    st8d_val = ev_map[cid]['dose_value'] if cid in ev_map else 'N/A'
    is_match = (float(pub_dose) == float(run_dose))
    rows.append({
        'Prefix': k,
        'Chemical': cmpd,
        'Tier': tier,
        'GSM Range': gsm_range,
        'Verified Published Conc': f"{pub_dose} {pub_unit}",
        'Run Canonical Metadata Dose': f"{run_dose} {pub_unit}",
        'Stage 8A Saved Dose': f"{st8a_val} {pub_unit}",
        'Stage 8D Saved Dose': f"{st8d_val} {pub_unit}",
        'Discrepancy?': 'NO (MATCH)' if is_match else f"MISMATCH ({run_dose} vs {pub_dose})"
    })

audit_df = pd.DataFrame(rows)
print(audit_df.to_string(index=False))
