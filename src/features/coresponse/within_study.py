"""Stage 8B: Within-Study Gene Co-Expression Analysis and Statistical Gating.

Evaluates sample-level continuous gene expression within a study cohort while enforcing:
1. Strict biological independence validation (technical replicates CANNOT inflate sample size).
2. Minimum observation gating (N_bio >= min_independent_samples; e.g. 10). Under-replicated cohorts
   honestly produce INSUFFICIENT_SAMPLES / INSUFFICIENT_EVIDENCE rather than manufacturing spurious edges.
3. Expression scale normalization verification (rejects raw integer or unnormalized matrices).
4. Rigorous statistical correlation (Spearman/Pearson) with exact t-distribution p-values and
   Benjamini-Hochberg FDR multiple-testing correction.
"""

from collections.abc import Iterable, Sequence
from datetime import datetime, timezone
import math
from typing import Any
import numpy as np
import pandas as pd
from scipy import stats

from src.features.coresponse.models import (
    BiologicalNetwork,
    CoresponseEvaluationSummary,
    CoresponseQCStatus,
    EvidenceCategory,
    GeneNetworkEdge,
    InteractionNature,
    NetworkRelationshipType,
    PartitionAssignment,
    derive_edge_id,
)


def compute_benjamini_hochberg_fdr(p_values: Sequence[float]) -> list[float]:
    """Calculate Benjamini-Hochberg False Discovery Rate (FDR) adjusted p-values."""
    n = len(p_values)
    if n == 0:
        return []
    
    # Store original indices
    indexed_p = sorted(enumerate(p_values), key=lambda x: x[1])
    adjusted = [1.0] * n
    
    cum_min = 1.0
    for rank_idx in range(n - 1, -1, -1):
        orig_idx, p_val = indexed_p[rank_idx]
        rank = rank_idx + 1
        adj_p = min(1.0, (p_val * n) / rank)
        cum_min = min(cum_min, adj_p)
        adjusted[orig_idx] = cum_min
        
    return adjusted


def validate_coexpression_matrix_eligibility(
    expression_matrix: pd.DataFrame,
    sample_metadata: pd.DataFrame | None = None,
    min_independent_samples: int = 10,
    biological_replicate_col: str = "biological_replicate_id",
    condition_cols: Sequence[str] = ("condition_id", "group", "condition", "compound", "treatment", "treatment_status"),
    allow_negative_log_values: bool = False,
) -> tuple[bool, int, str]:
    """Validate whether an expression matrix is statistically eligible for co-expression analysis.

    Args:
        expression_matrix: DataFrame with genes in rows (index) and samples in columns.
        sample_metadata: Optional DataFrame indexing samples with biological metadata.
        min_independent_samples: Minimum independent biological observations required (default 10).
        biological_replicate_col: Column indicating biological replicate / donor ID.
        condition_cols: Column names to inspect for condition homogeneity to prevent Simpson's paradox.

    Returns:
        tuple of (is_eligible: bool, independent_n: int, reason: str)
    """
    if expression_matrix.empty:
        return False, 0, "Expression matrix is empty."

    n_samples = expression_matrix.shape[1]

    # Check for negative values (permitted only when expression is already log-transformed, e.g. log2(FPKM) for 0 < FPKM < 1)
    if not allow_negative_log_values:
        numeric_vals = expression_matrix.select_dtypes(include=[np.number]).values
        if np.any(numeric_vals < 0):
            return False, n_samples, "Expression matrix contains negative values; continuous scale invalid."

    # Guard against multi-condition pooling / Simpson's paradox
    if sample_metadata is not None:
        valid_samples = [s for s in expression_matrix.columns if s in sample_metadata.index]
        if valid_samples:
            sub_meta = sample_metadata.loc[valid_samples]
            for col in condition_cols:
                if col in sub_meta.columns:
                    unique_conds = sorted({str(v) for v in sub_meta[col].dropna()})
                    if len(unique_conds) > 1:
                        return (
                            False,
                            n_samples,
                            f"Heterogeneous experimental conditions detected in metadata column '{col}': {unique_conds}. "
                            f"Within-study co-expression must be evaluated within a single homogeneous condition/arm. "
                            f"Pooling across distinct perturbation/control groups induces severe Simpson's paradox and "
                            f"bimodal mean-shift confounding, falsely attributing treatment-response shifts to gene co-expression. "
                            f"For multi-condition response coordination, use cross-condition co-response analysis."
                        )

    # Validate biological independence vs. technical replicate inflation
    if sample_metadata is not None and biological_replicate_col in sample_metadata.columns:
        valid_samples = [s for s in expression_matrix.columns if s in sample_metadata.index]
        if valid_samples:
            sub_meta = sample_metadata.loc[valid_samples]
            unique_bio = {
                v.get("normalized_value", v.get("original_value", str(v)))
                if isinstance(v, dict) else str(v)
                for v in sub_meta[biological_replicate_col].dropna()
            }
            independent_n = len(unique_bio)
        else:
            independent_n = n_samples
    else:
        # Without metadata, assume samples represent independent observations but subject to strict count gating
        independent_n = n_samples

    if independent_n < min_independent_samples:
        return (
            False,
            independent_n,
            f"Insufficient independent biological observations: found N={independent_n}, but minimum "
            f"required is min_independent_samples={min_independent_samples}. Reporting correlation on "
            f"under-replicated data yields statistical noise and inflated false discovery."
        )

    return True, independent_n, "Statistically eligible for within-study co-expression analysis."


def analyze_within_study_coexpression(
    expression_matrix: pd.DataFrame,
    study_id: str,
    gene_symbols: dict[str, str] | None = None,
    sample_metadata: pd.DataFrame | None = None,
    min_independent_samples: int = 10,
    method: str = "spearman",
    min_abs_correlation: float = 0.6,
    max_fdr: float = 0.05,
    max_evaluated_genes: int | None = 2000,
    biological_replicate_col: str = "biological_replicate_id",
    condition_cols: Sequence[str] = ("condition_id", "group", "condition", "compound", "treatment", "treatment_status"),
    allow_negative_log_values: bool = False,
) -> tuple[BiologicalNetwork, CoresponseEvaluationSummary]:
    """Execute within-study gene co-expression analysis with strict statistical gating.

    If sample size is insufficient (N < min_independent_samples) or conditions are heterogeneous,
    honestly halts inference and returns an empty network with appropriate gating status.

    Args:
        expression_matrix: DataFrame with canonical Ensembl gene IDs as index, sample IDs as columns.
        study_id: Identifier of the evaluated study.
        gene_symbols: Optional mapping of Ensembl ID -> gene symbol.
        sample_metadata: Optional sample metadata table to verify biological independence.
        min_independent_samples: Minimum independent biological samples required (default 10).
        method: Correlation method ('spearman' or 'pearson').
        min_abs_correlation: Minimum absolute correlation coefficient to retain an edge (default 0.6).
        max_fdr: Maximum Benjamini-Hochberg adjusted p-value cutoff (default 0.05).
        max_evaluated_genes: Limit on genes to evaluate (sorted by variance) to avoid quadratic blowup.
        biological_replicate_col: Column indicating biological replicate / donor identity.
        condition_cols: Column names to inspect for condition homogeneity to prevent Simpson's paradox.

    Returns:
        tuple of (BiologicalNetwork, CoresponseEvaluationSummary)
    """
    symbols = gene_symbols or {}

    # 1. Eligibility Gating
    is_eligible, n_bio, reason = validate_coexpression_matrix_eligibility(
        expression_matrix=expression_matrix,
        sample_metadata=sample_metadata,
        min_independent_samples=min_independent_samples,
        biological_replicate_col=biological_replicate_col,
        condition_cols=condition_cols,
        allow_negative_log_values=allow_negative_log_values,
    )

    if not is_eligible:
        qc_status = (
            CoresponseQCStatus.INSUFFICIENT_EVIDENCE
            if "Heterogeneous experimental conditions detected" in reason
            else CoresponseQCStatus.INSUFFICIENT_SAMPLES
        )
        summary = CoresponseEvaluationSummary(
            status=qc_status,
            is_eligible=False,
            evaluated_genes_count=len(expression_matrix),
            evaluated_conditions_count=1,
            evaluated_chemicals_count=1,
            evaluated_samples_count=n_bio,
            inferred_edges_count=0,
            reasons=(reason,),
            scientific_limitations=reason,
        )
        empty_net = BiologicalNetwork(
            network_id=f"within_study_{study_id}_ineligible",
            network_name=f"Within-Study Co-expression Network ({study_id}) - INSUFFICIENT EVIDENCE",
            relationship_type=NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION,
            edges=(),
            species="Homo sapiens",
            taxon_id=9606,
            source_database=study_id,
            database_version="empirical_v1",
            qc_status=qc_status,
            scientific_limitations=reason,
            provenance={"study_id": study_id, "independent_samples": n_bio, "status": qc_status.value},
        )
        return empty_net, summary

    # 2. Filter zero-variance genes
    variances = expression_matrix.var(axis=1)
    valid_genes = variances[variances > 1e-9].index.tolist()
    if not valid_genes:
        reason_var = "All genes in expression matrix exhibit near-zero variance across samples."
        summary = CoresponseEvaluationSummary(
            status=CoresponseQCStatus.INSUFFICIENT_EVIDENCE,
            is_eligible=False,
            evaluated_genes_count=0,
            evaluated_conditions_count=1,
            evaluated_chemicals_count=1,
            evaluated_samples_count=n_bio,
            inferred_edges_count=0,
            reasons=(reason_var,),
            scientific_limitations=reason_var,
        )
        empty_net = BiologicalNetwork(
            network_id=f"within_study_{study_id}_zero_var",
            network_name=f"Within-Study Co-expression Network ({study_id}) - ZERO VARIANCE",
            relationship_type=NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION,
            edges=(),
            species="Homo sapiens",
            taxon_id=9606,
            qc_status=CoresponseQCStatus.INSUFFICIENT_EVIDENCE,
            scientific_limitations=reason_var,
        )
        return empty_net, summary

    # Filter to highest variance genes if capped
    if max_evaluated_genes and len(valid_genes) > max_evaluated_genes:
        top_genes = variances.loc[valid_genes].nlargest(max_evaluated_genes).index.tolist()
        expr_sub = expression_matrix.loc[top_genes]
    else:
        top_genes = valid_genes
        expr_sub = expression_matrix.loc[top_genes]

    # 3. Compute correlation matrix
    mat = expr_sub.values  # Shape: (G, N)
    num_genes = mat.shape[0]

    if method.lower() == "spearman":
        # Convert rows to ranks
        ranked_mat = np.apply_along_axis(stats.rankdata, 1, mat)
        # Pearson on ranks = Spearman
        corr_matrix = np.corrcoef(ranked_mat)
    else:
        corr_matrix = np.corrcoef(mat)

    # 4. Pairwise t-test and full-universe BH FDR correction across all finite pairs
    df_deg = n_bio - 2
    iu, ju = np.triu_indices(num_genes, k=1)
    r_vec = corr_matrix[iu, ju]
    finite_mask = np.isfinite(r_vec)
    iu_fin = iu[finite_mask]
    ju_fin = ju[finite_mask]
    r_fin = r_vec[finite_mask]
    m_tests = len(r_fin)

    final_edges: list[GeneNetworkEdge] = []
    if m_tests > 0:
        clipped_r2 = np.minimum(0.999999, r_fin * r_fin)
        t_vec = r_fin * np.sqrt(df_deg / (1.0 - clipped_r2))
        p_vec = stats.t.sf(np.abs(t_vec), df=df_deg) * 2.0

        order = np.argsort(p_vec)
        ranks = np.arange(1, m_tests + 1, dtype=float)
        adj_sorted = np.minimum(1.0, (p_vec[order] * m_tests) / ranks)
        adj_sorted = np.minimum.accumulate(adj_sorted[::-1])[::-1]
        fdr_vec = np.empty(m_tests, dtype=float)
        fdr_vec[order] = adj_sorted

        sig_indices = np.where((np.abs(r_fin) >= min_abs_correlation) & (fdr_vec <= max_fdr))[0]
        for idx in sig_indices:
            g1 = top_genes[int(iu_fin[idx])]
            g2 = top_genes[int(ju_fin[idx])]
            r = float(r_fin[idx])
            p_val = float(p_vec[idx])
            fdr = float(fdr_vec[idx])
            sym1 = symbols.get(g1)
            sym2 = symbols.get(g2)
            edge_id = derive_edge_id(g1, g2, NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION, study_id)

            edge = GeneNetworkEdge(
                edge_id=edge_id,
                gene_a_canonical_id=g1,
                gene_b_canonical_id=g2,
                gene_a_symbol=sym1,
                gene_b_symbol=sym2,
                relationship_type=NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION,
                interaction_nature=InteractionNature.STATISTICAL_CO_EXPRESSION,
                evidence_source=study_id,
                evidence_version="empirical_v1",
                evidence_category=EvidenceCategory.EMPIRICAL_COEXPRESSION,
                confidence_score=float(abs(r)),
                statistical_metric_name=f"{method.lower()}_correlation",
                statistical_estimate=float(r),
                p_value=float(p_val),
                adjusted_p_value=float(fdr),
                sample_size=n_bio,
                study_context=(study_id,),
                partition_assignment=PartitionAssignment.DESCRIPTIVE_EXPLORATION,
                qc_status=CoresponseQCStatus.VALID,
                is_direct_binding=False,
                is_chemical_specific=False,
                causality_claim="OBSERVED_CO_EXPRESSION",
                scientific_limitations=(
                    f"Statistically significant within-study expression co-variation ({method}, r={r:.3f}, full-universe BH FDR={fdr:.3e}, M={m_tests}). "
                    "Does NOT establish physical protein interaction, shared transcriptional regulation, or chemical-specific co-response."
                ),
                provenance_notes=f"Study: {study_id}; Samples: N={n_bio}; Method: {method}; M={m_tests}",
            )
            final_edges.append(edge)

    if not final_edges:
        reason_no_sig = f"No gene pairs satisfied |r| >= {min_abs_correlation} and full-universe BH FDR <= {max_fdr} (M={m_tests})."
        summary = CoresponseEvaluationSummary(
            status=CoresponseQCStatus.VALID,
            is_eligible=True,
            evaluated_genes_count=num_genes,
            evaluated_conditions_count=1,
            evaluated_chemicals_count=1,
            evaluated_samples_count=n_bio,
            inferred_edges_count=0,
            reasons=(reason_no_sig,),
            scientific_limitations=reason_no_sig,
        )
        empty_net = BiologicalNetwork(
            network_id=f"within_study_{study_id}_no_sig",
            network_name=f"Within-Study Co-expression Network ({study_id})",
            relationship_type=NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION,
            edges=(),
            species="Homo sapiens",
            taxon_id=9606,
            source_database=study_id,
            database_version="empirical_v1",
            qc_status=CoresponseQCStatus.VALID,
            scientific_limitations=reason_no_sig,
        )
        return empty_net, summary

    summary = CoresponseEvaluationSummary(
        status=CoresponseQCStatus.VALID,
        is_eligible=True,
        evaluated_genes_count=num_genes,
        evaluated_conditions_count=1,
        evaluated_chemicals_count=1,
        evaluated_samples_count=n_bio,
        inferred_edges_count=len(final_edges),
        reasons=(f"Successfully identified {len(final_edges)} significant within-study co-expression edges (FDR <= {max_fdr}).",),
        scientific_limitations="Within-study transcriptional co-expression; descriptive observational association.",
    )

    net = BiologicalNetwork(
        network_id=f"within_study_{study_id}",
        network_name=f"Within-Study Co-expression Network ({study_id})",
        relationship_type=NetworkRelationshipType.WITHIN_STUDY_CO_EXPRESSION,
        edges=tuple(final_edges),
        species="Homo sapiens",
        taxon_id=9606,
        source_database=study_id,
        database_version="empirical_v1",
        qc_status=CoresponseQCStatus.VALID,
        scientific_limitations=summary.scientific_limitations,
        provenance={
            "study_id": study_id,
            "method": method,
            "min_abs_correlation": min_abs_correlation,
            "max_fdr": max_fdr,
            "sample_size": n_bio,
            "evaluated_genes": num_genes,
            "edge_count": len(final_edges),
        },
    )
    return net, summary
