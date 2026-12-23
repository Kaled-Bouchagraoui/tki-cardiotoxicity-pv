"""Drug normalization and investigator-curated MedDRA Preferred Term definitions.

IMPORTANT:
- Outcome PT lists below were verified directly against actual REAC.pt strings present
  in FDA FAERS 2026Q3.
- They are investigator-curated groupings, NOT proprietary Standardised MedDRA Queries
  (SMQs). No proprietary MedDRA dictionary is embedded or redistributed.
"""

from __future__ import annotations

# Verified against RxNorm, PubChem, openFDA drug labels, and actual FAERS 2026Q3 DRUG table
TKI_SYNONYMS: dict[str, tuple[str, ...]] = {
    "IMATINIB": (
        "IMATINIB",
        "IMATINIB.",
        "IMATINIB MESYLATE",
        "IMATINIB MESILATE",
        "GLEEVEC",
        "GLIVEC",
        "IMKELDI",
    ),
    "DASATINIB": (
        "DASATINIB",
        "DASATINIB ANHYDROUS",
        "SPRYCEL",
    ),
    "NILOTINIB": (
        "NILOTINIB",
        "NILOTINIB HYDROCHLORIDE",
        "NILOTINIB HYDROCHLORIDE MONOHYDRATE",
        "NILOTINIB HYDROCHLORIDE HYDRATE",
        "TASIGNA",
        "DANZITEN",
    ),
    "PONATINIB": (
        "PONATINIB",
        "PONATINIB HYDROCHLORIDE",
        "ICLUSIG",
    ),
}

# Reverse lookup map (uppercased trimmed token -> canonical active ingredient)
SYNONYM_TO_TKI: dict[str, str] = {
    syn.upper(): canonical for canonical, syns in TKI_SYNONYMS.items() for syn in syns
}

# Exact verified MedDRA PT strings observed in FAERS 2026Q3 (stored uppercase for matching)
OUTCOME_PTS: dict[str, dict[str, object]] = {
    "primary_qt_tdp": {
        "label": "QT prolongation and Torsade de Pointes (Primary)",
        "domain": "primary",
        "is_smq": False,
        "pts": (
            "ELECTROCARDIOGRAM QT PROLONGED",
            "TORSADE DE POINTES",
            "LONG QT SYNDROME",
            "ELECTROCARDIOGRAM QT INTERVAL ABNORMAL",
        ),
    },
    "secondary_heart_failure": {
        "label": "Heart failure and LV dysfunction (Secondary)",
        "domain": "secondary",
        "is_smq": False,
        "pts": (
            "CARDIAC FAILURE",
            "CARDIAC FAILURE CONGESTIVE",
            "CARDIAC FAILURE ACUTE",
            "CARDIAC FAILURE CHRONIC",
            "EJECTION FRACTION DECREASED",
            "LEFT VENTRICULAR DYSFUNCTION",
            "LEFT VENTRICULAR FAILURE",
            "CHRONIC LEFT VENTRICULAR FAILURE",
            "HEART FAILURE WITH REDUCED EJECTION FRACTION",
            "HEART FAILURE WITH PRESERVED EJECTION FRACTION",
            "VENTRICULAR DYSFUNCTION",
            "CARDIOMYOPATHY",
            "DILATED CARDIOMYOPATHY",
            "TOXIC CARDIOMYOPATHY",
        ),
    },
    "secondary_arterial_occlusive": {
        "label": "Arterial occlusive and ischemic events (Secondary)",
        "domain": "secondary",
        "is_smq": False,
        "pts": (
            "MYOCARDIAL INFARCTION",
            "ACUTE MYOCARDIAL INFARCTION",
            "ACUTE CORONARY SYNDROME",
            "MYOCARDIAL ISCHAEMIA",
            "ANGINA PECTORIS",
            "CORONARY ARTERY OCCLUSION",
            "CORONARY ARTERY STENOSIS",
            "CORONARY ARTERY DISEASE",
            "ARTERIOSCLEROSIS CORONARY ARTERY",
            "ARTERIAL OCCLUSIVE DISEASE",
            "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
            "PERIPHERAL ARTERY OCCLUSION",
            "PERIPHERAL ARTERY THROMBOSIS",
            "PERIPHERAL ARTERY STENOSIS",
            "CEREBROVASCULAR ACCIDENT",
            "ISCHAEMIC STROKE",
            "CEREBRAL INFARCTION",
            "ISCHAEMIC CEREBRAL INFARCTION",
            "THROMBOTIC CEREBRAL INFARCTION",
            "EMBOLIC STROKE",
            "EMBOLIC CEREBRAL INFARCTION",
            "TRANSIENT ISCHAEMIC ATTACK",
        ),
    },
    "pos_ctrl_pleural_effusion": {
        "label": "Pleural effusion (Positive control benchmark)",
        "domain": "positive_control",
        "is_smq": False,
        "pts": ("PLEURAL EFFUSION",),
    },
    "neg_ctrl_inguinal_hernia": {
        "label": "Inguinal hernia (Proposed negative control)",
        "domain": "negative_control",
        "is_smq": False,
        "pts": ("INGUINAL HERNIA",),
    },
    "neg_ctrl_hallux_valgus": {
        "label": "Hallux valgus (Proposed negative control)",
        "domain": "negative_control",
        "is_smq": False,
        "pts": ("HALLUX VALGUS",),
    },
    "neg_ctrl_umbilical_hernia_eval": {
        "label": "Umbilical hernia (Supplemental negative control candidate)",
        "domain": "negative_control_supplemental",
        "is_smq": False,
        "pts": ("UMBILICAL HERNIA",),
    },
    "neg_ctrl_lipoma_eval": {
        "label": "Lipoma (Supplemental negative control candidate)",
        "domain": "negative_control_supplemental",
        "is_smq": False,
        "pts": ("LIPOMA",),
    },
}


def build_drug_normalization_case_sql(ai_expr: str, name_expr: str) -> str:
    """Build deterministic SQL CASE expression checking prod_ai first, then drugname fallback."""
    branches = []
    for canonical, syns in TKI_SYNONYMS.items():
        quoted = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        branches.append(f"WHEN UPPER(TRIM(COALESCE({ai_expr}, ''))) IN ({quoted}) THEN '{canonical}'")
    # Fallback strictly when prod_ai is null or blank
    for canonical, syns in TKI_SYNONYMS.items():
        quoted = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        branches.append(
            f"WHEN NULLIF(TRIM(COALESCE({ai_expr}, '')), '') IS NULL "
            f"AND UPPER(TRIM(COALESCE({name_expr}, ''))) IN ({quoted}) THEN '{canonical}'"
        )
    return "CASE " + " ".join(branches) + " ELSE NULL END"
