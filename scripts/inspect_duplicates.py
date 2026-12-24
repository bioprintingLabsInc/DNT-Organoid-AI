import gzip
from collections import defaultdict

rows_by_gene = defaultdict(list)
with gzip.open("data/raw/GSE335920/GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz", "rt") as f:
    f.readline()
    for line in f:
        gene = line.split(",")[0].replace('"', '')
        rows_by_gene[gene].append(line.strip())

identical_count = 0
differing_count = 0
for gene, lines in rows_by_gene.items():
    if len(lines) > 1:
        if len(set(lines)) == 1:
            identical_count += 1
        else:
            differing_count += 1
            print(f"Differing duplicate: {gene}")

print(f"Identical duplicate genes: {identical_count}")
print(f"Differing duplicate genes: {differing_count}")
