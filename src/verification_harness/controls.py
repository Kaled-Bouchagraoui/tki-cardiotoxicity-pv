"""Positive and negative control definitions for Milestone 1 calibration.

All MedDRA Preferred Term strings here are investigator-curated groupings based on
public clinical/regulatory literature and verified directly against the extracted
FAERS REAC.pt values. They are NOT proprietary Standardised MedDRA Queries (SMQs).
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ControlSpec:
    control_id: str
    control_type: str  # "positive" | "negative"
    drug: str
    outcome_key: str
    expected_direction: str  # "elevated" | "null_or_non_elevated"
    rationale: str


MILESTONE1_CONTROLS: tuple[ControlSpec, ...] = (
    ControlSpec(
        control_id="POS_DASATINIB_PLEURAL_EFFUSION",
        control_type="positive",
        drug="DASATINIB",
        outcome_key="pos_ctrl_pleural_effusion",
        expected_direction="elevated",
        rationale=(
            "Non-cardiac benchmark adverse event prominently described in FDA SPRYCEL "
            "(dasatinib) prescribing information (Warnings and Precautions: Fluid Retention)."
        ),
    ),
    ControlSpec(
        control_id="POS_NILOTINIB_QT_TDP",
        control_type="positive",
        drug="NILOTINIB",
        outcome_key="primary_qt_tdp",
        expected_direction="elevated",
        rationale=(
            "FDA TASIGNA (nilotinib) boxed warning for QT prolongation and sudden deaths."
        ),
    ),
    ControlSpec(
        control_id="POS_PONATINIB_ARTERIAL_OCCLUSION",
        control_type="positive",
        drug="PONATINIB",
        outcome_key="secondary_arterial_occlusive",
        expected_direction="elevated",
        rationale=(
            "FDA ICLUSIG (ponatinib) boxed warning for arterial occlusive events."
        ),
    ),
    ControlSpec(
        control_id="NEG_INGUINAL_HERNIA",
        control_type="negative",
        drug="ALL_TKIS",
        outcome_key="neg_ctrl_inguinal_hernia",
        expected_direction="null_or_non_elevated",
        rationale=(
            "Proposed anatomical/mechanical negative control with no established direct "
            "ABL1/VEGFR2/hERG-mediated pharmacological mechanism."
        ),
    ),
    ControlSpec(
        control_id="NEG_HALLUX_VALGUS",
        control_type="negative",
        drug="ALL_TKIS",
        outcome_key="neg_ctrl_hallux_valgus",
        expected_direction="null_or_non_elevated",
        rationale=(
            "Proposed structural/orthopedic negative control with no plausible acute "
            "tyrosine kinase inhibitor mechanism; subject to single-quarter sparsity check."
        ),
    ),
)
