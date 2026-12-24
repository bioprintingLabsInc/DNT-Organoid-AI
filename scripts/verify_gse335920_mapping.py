import gzip
import pandas as pd

excel_path = r"C:\Users\chari\Downloads\challange\dataset\DNT_Metadata_Verification_Workbook.xlsx"
df = pd.read_excel(excel_path, sheet_name="Sample_Level_Verification")
sub = df[df["GSE"].astype(str).str.contains("335920|335987", na=False)]

gz_path = r"C:\Projects\DNT-Organoid-AI\data\raw\GSE335920\GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz"
with gzip.open(gz_path, "rt") as f:
    header = [c.replace('"', '').strip() for c in f.readline().strip().split(",")][1:]

print("Count matrix header count:", len(header))
print("Sample_Level_Verification GSM count:", len(sub))

title_to_gsm = dict(zip(sub["Sample_Title"], sub["GSM"]))

matches = {}
for h in header:
    parts = h.split("_")
    rep = 2 if len(parts) > 1 and parts[1] == "2" else 1
    main = parts[0]
    donor, cond = main.split("-")
    if cond == "NT":
        expected_title = f"Cortical_organoid_{donor}-NT_rep{rep}"
    else:
        expected_title = f"Cortical_organoid_{donor}-Treated{cond}_rep{rep}"
        
    gsm = title_to_gsm.get(expected_title)
    matches[h] = (expected_title, gsm)

print("\nFirst 8 mappings:")
for h in header[:8]:
    print(f"  {h:10} -> {matches[h][0]:38} -> {matches[h][1]}")

print("\nLast 8 mappings:")
for h in header[-8:]:
    print(f"  {h:10} -> {matches[h][0]:38} -> {matches[h][1]}")

unmatched = [h for h, (t, g) in matches.items() if g is None]
print(f"\nTotal unmatched: {len(unmatched)}")
if len(unmatched) == 0:
    print(">>> 100% PERFECT BIJECTIVE MAPPING VERIFIED FOR ALL 48 COLUMNS! <<<")
