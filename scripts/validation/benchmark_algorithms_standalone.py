from __future__ import annotations

import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

os.chdir(r"C:\Projects\DNT-Organoid-AI")
sys.path.insert(0, r"C:\Projects\DNT-Organoid-AI")

import numpy as np
import pandas as pd
from scipy import stats

from src.features.coresponse.within_study import analyze_within_study_coexpression
from src.pipeline.stage8_recovery import load_de_contrasts_from_csv
from src.pipeline.orchestrator import _get_cached_gene_reference
from src.features.pathway.mapping import EnsemblToEntrezAdapter
from src.features.pathway.ranking import GeneRankingBuilder

R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"
SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")
OUT_DIR = SCRATCH / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _compare_de(df_pipe: pd.DataFrame, df_ref: pd.DataFrame, id_col_pipe="canonical_gene_id", id_col_ref="gene_id") -> dict:
    m = df_pipe.merge(df_ref, left_on=id_col_pipe, right_on=id_col_ref, how="inner")
    m = m.dropna(subset=["log2_fold_change", "logFC", "wald_statistic", "t", "p_value", "P.Value", "adjusted_p_value_bh", "adj.P.Val"])
    sig_p = set(m.loc[m["adjusted_p_value_bh"] < 0.05, id_col_pipe])
    sig_r = set(m.loc[m["adj.P.Val"] < 0.05, id_col_pipe])
    shared_sig = sig_p & sig_r
    jacc = len(shared_sig) / len(sig_p | sig_r) if (sig_p | sig_r) else 1.0
    if shared_sig:
        sub = m[m[id_col_pipe].isin(shared_sig)]
        dir_conc = float(((sub["log2_fold_change"] > 0) == (sub["logFC"] > 0)).mean())
    else:
        dir_conc = 1.0
    return {
        "n_shared": int(len(m)),
        "r_log2fc": float(stats.pearsonr(m["log2_fold_change"], m["logFC"]).statistic),
        "rho_log2fc": float(stats.spearmanr(m["log2_fold_change"], m["logFC"]).statistic),
        "max_abs_diff_log2fc": float(np.max(np.abs(m["log2_fold_change"] - m["logFC"]))),
        "r_stat": float(stats.pearsonr(m["wald_statistic"], m["t"]).statistic),
        "max_abs_diff_stat": float(np.max(np.abs(m["wald_statistic"] - m["t"]))),
        "max_abs_diff_padj": float(np.max(np.abs(m["adjusted_p_value_bh"] - m["adj.P.Val"]))),
        "sig_pipe": int(len(sig_p)),
        "sig_ref": int(len(sig_r)),
        "jaccard_fdr05": float(jacc),
        "dir_concordance": dir_conc,
    }


def benchmark_l2_02_voom_and_effective_length() -> dict:
    # Pipeline GSE222509 limma_voom_mor_v1
    pipe_csv = SCRATCH / "e2e_runs/RUN_20261208_205334_GSE222509_d0d5bb6b/deseq2_results.csv"
    pipe_df = pd.read_csv(pipe_csv)
    ctrl_sids = str(pipe_df["control_gsm_ids"].iloc[0]).split(";")
    trt_sids = str(pipe_df["treatment_gsm_ids"].iloc[0]).split(";")

    # Build unrounded NumReads + lengthScaledTPM from GSE222509_RAW.tar
    tx2g = {}
    with open("data/references/ensembl_transcript_to_gene.tsv", encoding="utf-8") as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                tx2g[parts[0].split(".", 1)[0]] = parts[1].split(".", 1)[0]

    numreads_dict, tpm_dict, efflen_dict = {}, {}, {}
    with tarfile.open("data/raw/GSE222509/GSE222509_RAW.tar", "r") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            gsm = Path(m.name).name.split("_", 1)[0]
            with gzip.open(tf.extractfile(m), "rt", encoding="utf-8") as gf:
                qdf = pd.read_csv(gf, sep="\t", usecols=["Name", "EffectiveLength", "TPM", "NumReads"])
            qdf["gene_id"] = qdf["Name"].astype(str).str.split(".").str[0].map(tx2g)
            qdf = qdf.dropna(subset=["gene_id"])
            g = qdf.groupby("gene_id")
            nr = g["NumReads"].sum()
            tp = g["TPM"].sum()
            # Abundance-weighted gene effective length (tximport formula)
            qdf["ab_len"] = qdf["TPM"] * qdf["EffectiveLength"]
            el = g["ab_len"].sum() / tp.replace(0, np.nan)
            numreads_dict[gsm] = nr
            tpm_dict[gsm] = tp
            efflen_dict[gsm] = el

    nr_df = pd.DataFrame(numreads_dict).fillna(0.0)
    tp_df = pd.DataFrame(tpm_dict).fillna(0.0)
    el_df = pd.DataFrame(efflen_dict)
    mean_el = el_df.mean(axis=1).fillna(1000.0)
    # tximport lengthScaledTPM: gene abundance * mean_effective_length, scaled so sample sums match total NumReads
    raw_ls = tp_df.multiply(mean_el, axis=0)
    ls_df = raw_ls.multiply(nr_df.sum(axis=0) / raw_ls.sum(axis=0), axis=1).fillna(0.0)

    nr_path = OUT_DIR / "gse222509_numreads.tsv"
    ls_path = OUT_DIR / "gse222509_length_scaled_tpm.tsv"
    nr_df[ctrl_sids + trt_sids].to_csv(nr_path, sep="\t")
    ls_df[ctrl_sids + trt_sids].to_csv(ls_path, sep="\t")

    r_code = OUT_DIR / "bench_voom.R"
    ref_nr_csv = OUT_DIR / "ref_gse222509_nr.csv"
    ref_ls_csv = OUT_DIR / "ref_gse222509_ls.csv"
    r_code.write_text(f"""
suppressPackageStartupMessages({{ library(limma); library(DESeq2) }})
run_voom <- function(in_tsv, out_csv) {{
  df <- read.delim(in_tsv, row.names=1, check.names=FALSE)
  mat <- as.matrix(df)
  storage.mode(mat) <- "numeric"
  cond <- factor(c(rep("control", {len(ctrl_sids)}), rep("treatment", {len(trt_sids)})), levels=c("control","treatment"))
  design <- model.matrix(~ 0 + cond)
  colnames(design) <- c("control","treatment")
  keep <- rowSums(mat >= 10) >= {min(len(ctrl_sids), len(trt_sids))}
  mat_sub <- mat[keep, , drop=FALSE]
  sf <- tryCatch(DESeq2::estimateSizeFactorsForMatrix(mat_sub, type="ratio"), error=function(e) DESeq2::estimateSizeFactorsForMatrix(mat_sub, type="poscounts"))
  eff <- sf * mean(colSums(mat_sub))
  v <- limma::voom(counts=mat_sub, design=design, lib.size=eff, plot=FALSE)
  fit <- limma::lmFit(v, design)
  cont <- limma::makeContrasts(treatment_vs_control = treatment - control, levels=design)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, cont))
  tt <- limma::topTable(fit2, coef="treatment_vs_control", number=Inf, sort.by="none")
  tt$gene_id <- rownames(tt)
  write.csv(tt[, c("gene_id","logFC","t","P.Value","adj.P.Val")], out_csv, row.names=FALSE)
}}
run_voom("{nr_path.as_posix()}", "{ref_nr_csv.as_posix()}")
run_voom("{ls_path.as_posix()}", "{ref_ls_csv.as_posix()}")
""", encoding="utf-8")
    subprocess.run([R_BIN, str(r_code)], check=True)

    ref_nr = pd.read_csv(ref_nr_csv)
    ref_ls = pd.read_csv(ref_ls_csv)
    exact_comp = _compare_de(pipe_df, ref_nr)
    efflen_comp = _compare_de(pipe_df, ref_ls)
    # Save merged table for plotting
    pipe_df.merge(ref_ls, left_on="canonical_gene_id", right_on="gene_id").to_csv(OUT_DIR / "gse222509_numreads_vs_lengthscaled.csv", index=False)
    return {"exact_standalone_vs_pipeline": exact_comp, "numreads_vs_length_scaled_tpm": efflen_comp}


def benchmark_l2_03_limma_trend() -> dict:
    pipe_csv = SCRATCH / "e2e_runs/RUN_20261208_203201_GSE187006_5074b571/deseq2_results.csv"
    pipe_df = pd.read_csv(pipe_csv)
    raw_df = pd.read_csv("data/raw/GSE187006/GSE187006_Processed_data_justified.tsv.gz", sep="\t", index_col=0)
    raw_tsv = OUT_DIR / "gse187006_expr.tsv"
    raw_df.to_csv(raw_tsv, sep="\t")

    results = {}
    for cid, grp in pipe_df.groupby("contrast_id", sort=False):
        ctrl_sids = str(grp["control_gsm_ids"].iloc[0]).split(";")
        trt_sids = str(grp["treatment_gsm_ids"].iloc[0]).split(";")
        out_csv = OUT_DIR / f"ref_limma_trend_{len(results)}.csv"
        r_code = OUT_DIR / f"bench_limma_trend_{len(results)}.R"
        cols_r = ",".join(f'"{s}"' for s in (ctrl_sids + trt_sids))
        r_code.write_text(f"""
suppressPackageStartupMessages({{ library(limma) }})
df <- read.delim("{raw_tsv.as_posix()}", row.names=1, check.names=FALSE)
mat <- as.matrix(df[, c({cols_r}), drop=FALSE])
storage.mode(mat) <- "numeric"
cond <- factor(c(rep("control", {len(ctrl_sids)}), rep("treatment", {len(trt_sids)})), levels=c("control","treatment"))
design <- model.matrix(~ 0 + cond)
colnames(design) <- c("control","treatment")
fit <- limma::lmFit(mat, design)
cont <- limma::makeContrasts(treatment_vs_control = treatment - control, levels=design)
fit2 <- limma::eBayes(limma::contrasts.fit(fit, cont), trend=TRUE, robust=TRUE)
tt <- limma::topTable(fit2, coef="treatment_vs_control", number=Inf, sort.by="none")
tt$gene_id <- rownames(tt)
write.csv(tt[, c("gene_id","logFC","t","P.Value","adj.P.Val")], "{out_csv.as_posix()}", row.names=FALSE)
""", encoding="utf-8")
        subprocess.run([R_BIN, str(r_code)], check=True)
        ref_df = pd.read_csv(out_csv)
        results[cid] = _compare_de(grp, ref_df, id_col_pipe="approved_symbol", id_col_ref="gene_id")
        if len(results) == 1:
            grp.merge(ref_df, left_on="approved_symbol", right_on="gene_id").to_csv(OUT_DIR / "gse187006_c0_pipe_vs_ref.csv", index=False)
    return results


def benchmark_l2_04_stage8b_coresponse() -> dict:
    rng = np.random.default_rng(42)
    n_genes, n_samples = 60, 14
    latent = rng.normal(size=(1, n_samples))
    mat = np.vstack([
        10.0 + 3.0 * latent + rng.normal(scale=0.3, size=(15, n_samples)),
        10.0 - 3.0 * latent + rng.normal(scale=0.3, size=(15, n_samples)),
        10.0 + rng.normal(scale=1.0, size=(30, n_samples)),
    ])
    mat = np.clip(mat, 0.01, None)
    genes = [f"ENSG_TEST_{i:03d}" for i in range(n_genes)]
    samples = [f"GSM_S{j:02d}" for j in range(n_samples)]
    df = pd.DataFrame(mat, index=genes, columns=samples)
    meta = pd.DataFrame({"condition_id": ["cond_trt"] * n_samples, "biological_replicate_id": [f"rep_{j}" for j in range(n_samples)]}, index=samples)

    network, summary = analyze_within_study_coexpression(
        expression_matrix=df,
        study_id="BENCH_8B",
        sample_metadata=meta,
        min_independent_samples=10,
        method="spearman",
        min_abs_correlation=0.70,
        max_fdr=0.05,
    )
    edges = network.edges
    # Standalone scipy spearmanr reference
    rho_mat, p_mat = stats.spearmanr(df.values.T)
    iu = np.triu_indices(n_genes, k=1)
    rhos = rho_mat[iu]
    pvals = p_mat[iu]
    # BH FDR
    order = np.argsort(pvals)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(pvals) + 1)
    fdrs = np.minimum(1.0, np.minimum.accumulate((pvals * len(pvals) / ranks)[order[::-1]])[::-1])
    # Map back to original order
    fdr_orig = np.empty_like(fdrs)
    fdr_orig[order] = np.minimum(1.0, np.maximum.accumulate(fdrs[np.argsort(order)]) if False else fdrs)
    # Simpler exact BH using statsmodels or scipy false_discovery_control
    fdr_ref = stats.false_discovery_control(pvals, method="bh")
    ref_sig = int(np.sum((np.abs(rhos) >= 0.70) & (fdr_ref <= 0.05)))
    pipe_edge_r = {tuple(sorted((e.gene_a_canonical_id, e.gene_b_canonical_id))): e.statistical_estimate for e in edges}
    max_diff = 0.0
    for idx_k, (i, j) in enumerate(zip(*iu)):
        pair = tuple(sorted((genes[i], genes[j])))
        if pair in pipe_edge_r:
            max_diff = max(max_diff, abs(pipe_edge_r[pair] - float(rhos[idx_k])))
    return {
        "qc_status": str(summary.status),
        "pipe_edges": len(edges),
        "ref_edges_scipy_bh": ref_sig,
        "max_abs_diff_spearman_r": float(max_diff),
    }


def benchmark_l2_05_gsea() -> dict:
    run_dir = SCRATCH / "e2e_runs/RUN_20261208_202544_GSE275931_afaf8ff6"
    pipe_go = pd.read_csv(run_dir / "gsea_go_bp_results.csv")
    pipe_kegg = pd.read_csv(run_dir / "gsea_kegg_results.csv")
    contrasts = load_de_contrasts_from_csv(run_dir / "deseq2_results.csv", "GSE275931")
    ref = _get_cached_gene_reference()
    r_res = GeneRankingBuilder(EnsemblToEntrezAdapter(ref)).build_ranking(contrasts[0])
    ranks_tsv = OUT_DIR / "gse275931_ranks.tsv"
    with open(ranks_tsv, "w", encoding="utf-8", newline="\n") as f:
        f.write("entrez_gene_id\tranking_value\n")
        for g in r_res.ranked_gene_set.ranked_genes:
            f.write(f"{g.entrez_gene_id}\t{g.ranking_value}\n")
    ref_go_csv = OUT_DIR / "ref_gse275931_go.csv"
    ref_kegg_csv = OUT_DIR / "ref_gse275931_kegg.csv"
    r_code = OUT_DIR / "bench_gsea.R"
    r_code.write_text(f"""
suppressPackageStartupMessages({{ library(clusterProfiler); library(org.Hs.eg.db) }})
df <- read.delim("{ranks_tsv.as_posix()}", colClasses=c("character","numeric"))
gl <- sort(setNames(df$ranking_value, df$entrez_gene_id), decreasing=TRUE)
set.seed(42)
go <- gseGO(geneList=gl, OrgDb=org.Hs.eg.db, ont="BP", keyType="ENTREZID", minGSSize=15, maxGSSize=500, pvalueCutoff=1.0, pAdjustMethod="BH", exponent=1.0, nPermSimple=1000, eps=0, seed=TRUE, by="fgsea", verbose=FALSE)
write.csv(as.data.frame(go)[, c("ID","enrichmentScore","NES","pvalue","p.adjust","setSize")], "{ref_go_csv.as_posix()}", row.names=FALSE)
kegg_obj <- readRDS("data/references/kegg_hsa_pathways.rds")
set.seed(42)
kg <- GSEA(geneList=gl, TERM2GENE=kegg_obj$KEGGPATHID2EXTID, TERM2NAME=kegg_obj$KEGGPATHID2NAME, minGSSize=15, maxGSSize=500, pvalueCutoff=1.0, pAdjustMethod="BH", exponent=1.0, nPermSimple=1000, eps=0, seed=TRUE, by="fgsea", verbose=FALSE)
write.csv(as.data.frame(kg)[, c("ID","enrichmentScore","NES","pvalue","p.adjust","setSize")], "{ref_kegg_csv.as_posix()}", row.names=FALSE)
""", encoding="utf-8")
    subprocess.run([R_BIN, str(r_code)], check=True)
    ref_go = pd.read_csv(ref_go_csv)
    ref_kg = pd.read_csv(ref_kegg_csv)
    mg = pipe_go.merge(ref_go, left_on="pathway_id", right_on="ID")
    mk = pipe_kegg.merge(ref_kg, left_on="pathway_id", right_on="ID")
    mg.to_csv(OUT_DIR / "gse275931_go_pipe_vs_ref.csv", index=False)
    return {
        "go": {
            "pipe_rows": int(len(pipe_go)),
            "ref_rows": int(len(ref_go)),
            "shared": int(len(mg)),
            "r_nes": float(stats.pearsonr(mg["normalized_enrichment_score"], mg["NES"]).statistic),
            "max_abs_diff_nes": float(np.max(np.abs(mg["normalized_enrichment_score"] - mg["NES"]))),
        },
        "kegg": {
            "pipe_rows": int(len(pipe_kegg)),
            "ref_rows": int(len(ref_kg)),
            "shared": int(len(mk)),
            "r_nes": float(stats.pearsonr(mk["normalized_enrichment_score"], mk["NES"]).statistic),
            "max_abs_diff_nes": float(np.max(np.abs(mk["normalized_enrichment_score"] - mk["NES"]))),
        },
    }


if __name__ == "__main__":
    out = {
        "L2-02_voom_and_effective_length": benchmark_l2_02_voom_and_effective_length(),
        "L2-03_limma_trend": benchmark_l2_03_limma_trend(),
        "L2-04_stage8b_coresponse": benchmark_l2_04_stage8b_coresponse(),
        "L2-05_gsea": benchmark_l2_05_gsea(),
    }
    (SCRATCH / "benchmark_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
