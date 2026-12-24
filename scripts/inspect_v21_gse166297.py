import pandas as pd

inv_path = 'C:/Users/chari/Downloads/challange/dataset/DNT_MASTER_INVENTORY_v21_corrected (1).xlsx'
df = pd.read_excel(inv_path, sheet_name='Usable_For_Training')
gse = df[df['Dataset ID'] == 'GSE166297']
print('Total GSE166297 rows in Usable_For_Training:', len(gse))

cols = ['Sample ID', 'Compound   Name', 'Compound    Concentration', 'Treatment / Control Group', 'Study / Batch ID', 'contrast (PAIR key)']
unique_conds = gse.drop_duplicates(subset=['Compound   Name', 'Compound    Concentration', 'Treatment / Control Group'])
for _, r in unique_conds.iterrows():
    sid = r['Sample ID']
    cname = r['Compound   Name']
    conc = r['Compound    Concentration']
    tc = r['Treatment / Control Group']
    batch = r['Study / Batch ID']
    pair = r['contrast (PAIR key)']
    print(f"{sid} | {cname} | {conc} | {tc} | {batch} | {pair}")

# Also check Not_Usable sheet
df_nu = pd.read_excel(inv_path, sheet_name='Not_Usable')
gse_nu = df_nu[df_nu['Dataset ID'] == 'GSE166297']
print('\nTotal GSE166297 rows in Not_Usable:', len(gse_nu))
for _, r in gse_nu.iterrows():
    print(f"{r.get('Sample ID')} | {r.get('Compound   Name')} | {r.get('Compound    Concentration')} | {r.get('Reason for Exclusion / Not Usable')}")
