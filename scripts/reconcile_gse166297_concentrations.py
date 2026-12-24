import pandas as pd

inv_path = 'C:/Users/chari/Downloads/challange/dataset/DNT_MASTER_INVENTORY_v21_corrected (1).xlsx'
df = pd.read_excel(inv_path, sheet_name='Usable_For_Training')
gse = df[df['Dataset ID'] == 'GSE166297']

prefixes = [
    'Acrylamide_IC20_100', 'Acrylamide_IC5',
    'Chlorpyrifos_IC20_100', 'Chlorpyrifos_IC5',
    'Fluoxetine_IC20_100', 'Fluoxetine_IC5',
    'MeHg_IC20_100', 'MeHg_IC5',
    'Valproic_acid_IC20_100', 'Valproic_acid_IC5'
]

summary = []
for p in prefixes:
    sub = gse[gse['Sample ID'].str.contains(p)]
    if len(sub) == 0:
        continue
    r = sub.iloc[0]
    first_gsm = sub['Sample ID'].iloc[0].split()[0]
    last_gsm = sub['Sample ID'].iloc[-1].split()[0]
    summary.append({
        'title_prefix': p,
        'count': len(sub),
        'gsm_range': f"{first_gsm}..{last_gsm}",
        'compound': r['Compound   Name'],
        'v21_conc': r['Compound    Concentration'],
        'v21_pair': r['contrast (PAIR key)'],
    })

res_df = pd.DataFrame(summary)
print(res_df.to_string(index=False))
