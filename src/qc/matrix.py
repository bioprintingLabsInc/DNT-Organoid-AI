"""Non-mutating bulk count-matrix parsing and structural QC."""
from collections import Counter
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path
from .result import Finding, Severity

@dataclass(frozen=True, slots=True)
class CountMatrix:
    gene_ids: tuple[str,...]; sample_ids: tuple[str,...]; columns: tuple[tuple[int,...],...]

KNOWN_ANNOTATION_COLUMNS = {
    "entrezgene_id", "entrez_id", "entrez", "ncbi_gene_id", "external_gene_name", "gene_name",
    "symbol", "gene_symbol", "approved_symbol", "display_name", "description", "desc", "definition",
    "gene_biotype", "biotype", "transcript_biotype", "type", "feature_type", "chromosome", "chrom",
    "chr", "seqname", "start", "end", "strand", "length", "gene_length", "exon_length", "gc_content", "version"
}

def read_matrix(path: str|Path, rules: dict, allow_fractional_counts: bool = False) -> tuple[CountMatrix|None,list[Finding]]:
    findings=[]; path=Path(path)
    if path.suffix.lower() == ".xlsx":
        from src.ingestion.xlsx_reader import read_xlsx_count_matrix
        matrix, xlsx_findings, _ = read_xlsx_count_matrix(path, rules)
        return matrix, xlsx_findings

    is_gz = path.suffix.lower() == ".gz"
    is_csv = path.name.lower().endswith(".csv.gz") or path.suffix.lower() == ".csv"
    try:
        if is_gz:
            with gzip.open(path, mode="rt", encoding="utf-8-sig", newline="") as stream:
                rows = list(csv.reader(stream, delimiter="," if is_csv else "\t"))
        else:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                rows = list(csv.reader(stream, delimiter="," if is_csv else "\t"))
    except (OSError,UnicodeError,csv.Error) as e: return None,[Finding(Severity.ERROR,"malformed_matrix","dataset",None,"matrix",str(e))]
    if not rows or not any(rows): return None,[Finding(Severity.ERROR,"malformed_matrix","dataset",None,"matrix","Matrix is empty.")]
    header=rows[0]
    if not header or not header[0].strip(): findings.append(Finding(Severity.ERROR,"gene_identifier_column_required","dataset",None,"header[0]","Gene identifier column is missing."))
    
    sample_indices = [i for i, h in enumerate(header[1:], 1) if h.lower().strip() not in KNOWN_ANNOTATION_COLUMNS]
    samples=tuple(header[i] for i in sample_indices)
    if not samples: findings.append(Finding(Severity.ERROR,"sample_columns_required","dataset",None,"header","At least one sample column is required."))
    sample_counts = Counter(samples)
    for s in sorted([x for x, c in sample_counts.items() if c > 1]): findings.append(Finding(Severity.ERROR,"unique_sample_identifiers_required","sample",s,"header","Duplicate sample identifier."))
    genes=[]; values=[[] for _ in samples]
    for i,row in enumerate(rows[1:],1):
        if not row or not any(cell.strip() for cell in row): findings.append(Finding(Severity.ERROR,"empty_row","gene",None,f"row[{i}]","Empty row.")); continue
        if len(row)!=len(header): findings.append(Finding(Severity.ERROR,"malformed_row","gene",row[0] if row else None,f"row[{i}]","Row width differs from header.")); continue
        gene=row[0].strip(); genes.append(gene)
        if not gene: findings.append(Finding(Severity.ERROR,"empty_gene_identifiers","gene",None,f"row[{i}].gene_id","Empty gene identifier."))
        for j, col_idx in enumerate(sample_indices):
            text = row[col_idx]
            if text.strip()=="": findings.append(Finding(Severity.ERROR,"missing_counts_forbidden","sample",samples[j],f"row[{i}].{samples[j]}","Missing count value.")); continue
            try: number=float(text)
            except ValueError: findings.append(Finding(Severity.ERROR,"numeric_counts_required","sample",samples[j],f"row[{i}].{samples[j]}","Count must be numeric.")); continue
            if number<0: findings.append(Finding(Severity.ERROR,"non_negative_counts_required","sample",samples[j],f"row[{i}].{samples[j]}","Count must be non-negative."))
            if not allow_fractional_counts and not number.is_integer():
                findings.append(Finding(Severity.ERROR,"integer_like_counts_required","sample",samples[j],f"row[{i}].{samples[j]}","Count must be integer-like."))
            values[j].append(int(number) if (not allow_fractional_counts or number.is_integer()) else float(number))
    if any(f.severity==Severity.ERROR for f in findings): return None,findings
    gene_counts = Counter(genes)
    for gene in sorted([x for x, c in gene_counts.items() if c > 1]): findings.append(Finding(Severity.REVIEW,"duplicate_gene_identifiers","gene",gene,"gene_id","Duplicate gene identifier; no aggregation performed."))
    for i,gene in enumerate(genes):
        if values and all(col[i]==0 for col in values): findings.append(Finding(Severity.INFO,"zero_only_genes","gene",gene,f"gene[{i}]","Gene has zero counts in every sample."))
    for sample,col in zip(samples,values):
        if col and not any(col): findings.append(Finding(Severity.REVIEW,"zero_only_samples","sample",sample,f"sample[{sample}]","Sample has zero counts for every gene."))
    return CountMatrix(tuple(genes),samples,tuple(tuple(v) for v in values)),findings
