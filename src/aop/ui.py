"""Disabled-by-default Streamlit UI components for Milestone 2 AOP visualization."""

from __future__ import annotations

from typing import Any

from src.aop.config import AOPConfig, ENABLE_AOP_UI


def build_aop_ui_payload(
    aop_records: list[dict[str, Any]],
    mapping_records: list[dict[str, Any]],
    key_event_scores: list[dict[str, Any]],
    config: AOPConfig | None = None,
) -> dict[str, Any] | None:
    """Prepare structured UI payload; returns None when AOP UI is disabled (Milestone 1)."""
    cfg = config or AOPConfig()
    if not (ENABLE_AOP_UI and cfg.is_ui_allowed()):
        return None
    return {
        "response_classification_banner": (
            "PREDICTED BIOLOGICAL RESPONSE (TRANSCRIPTOMIC PERTURBATION) — "
            "NOT EXPERIMENTALLY DEMONSTRATED AOP ACTIVATION OR ADVERSE OUTCOME"
        ),
        "aops": aop_records,
        "mappings": mapping_records,
        "key_event_scores": key_event_scores,
    }


def render_aop_explorer_tab(
    aop_records: list[dict[str, Any]] | None = None,
    mapping_records: list[dict[str, Any]] | None = None,
    key_event_scores: list[dict[str, Any]] | None = None,
    config: AOPConfig | None = None,
) -> bool:
    """Render Milestone 2 AOP Explorer in Streamlit ONLY when ENABLE_AOP_UI is True.

    Returns True if rendered, False if suppressed by Milestone 1 controls.
    """
    cfg = config or AOPConfig()
    if not (ENABLE_AOP_UI and cfg.is_ui_allowed()):
        return False

    import pandas as pd
    import streamlit as st

    st.warning(
        "Predicted transcriptomic biological responses only — gene expression and pathway "
        "changes do NOT prove experimental AOP activation or an adverse outcome."
    )
    st.subheader("Adverse Outcome Pathway (AOP) Evidence Explorer (Milestone 2)")
    if aop_records:
        st.markdown("#### Curated OECD AOPs (MIE → Key Events → Adverse Outcomes)")
        st.dataframe(pd.DataFrame(aop_records), use_container_width=True)
    if mapping_records:
        st.markdown("#### Gene, GO BP, and KEGG Pathway Mappings & Evidence Strength")
        st.dataframe(pd.DataFrame(mapping_records), use_container_width=True)
    if key_event_scores:
        st.markdown("#### Predicted Key-Event Perturbation Scores & Uncertainty")
        st.dataframe(pd.DataFrame(key_event_scores), use_container_width=True)
    return True
