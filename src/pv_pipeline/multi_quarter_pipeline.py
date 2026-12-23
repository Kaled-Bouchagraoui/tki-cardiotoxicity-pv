"""Multi-quarter FAERS/AEMS pooled pipeline (2023Q4-2026Q3, or verified subset).

Executes:
- Cross-quarter cumulative DELETE union + global caseid deduplication
- Schema-drift audit across all verified quarters
- 8-compound TKI cohort normalization (including verified brand/salt variants)
- Narrow vs. broad curated non-SMQ MedDRA PT sets
- Retired Hallux valgus documented; primary negative controls: Inguinal hernia,
  Appendicitis, Carpal tunnel syndrome (+ Umbilical hernia & Lipoma exploratory)
- Stratified analyses:
    1. pooled_primary_ps_full_faers
    2. pooled_sens_ps_ss_full_faers
    3. pooled_sens_ps_all8_tki (within-class all 8 TKIs)
    4. pooled_sens_ps_cml_6tki (CML/BCR-ABL 6-TKI comparator)
    5. pooled_sens_ps_rcc_2tki (RCC/VEGFR 2-TKI comparator)
    6. pooled_sens_ps_cml_indi_restricted (INDI restricted to CML terms)
    7. pooled_sens_ps_rcc_indi_restricted (INDI restricted to RCC terms)
- Cohort characteristics table (READUS-PV Item 8b) and CONSORT retention counts (Item 8a)
"""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb

from pv_pipeline.stats import compute_disproportionality
from verification_harness.integrity import collect_software_versions

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"
POOLED_DIR = PROCESSED_DIR / "pooled_m2"
STATE_PATH = RAW_DIR / "download_state.json"
ARTIFACTS_DIR = ROOT / "artifacts"

TKI_SYNONYMS_8: dict[str, tuple[str, ...]] = {
    "IMATINIB": ("IMATINIB", "IMATINIB.", "IMATINIB MESYLATE", "IMATINIB MESILATE", "GLEEVEC", "GLIVEC", "IMKELDI"),
    "DASATINIB": ("DASATINIB", "DASATINIB ANHYDROUS", "SPRYCEL"),
    "NILOTINIB": (
        "NILOTINIB", "NILOTINIB HYDROCHLORIDE", "NILOTINIB HYDROCHLORIDE MONOHYDRATE",
        "NILOTINIB HYDROCHLORIDE HYDRATE", "NILOTINIB HYDROCHLORIDE ANHYDROUS", "TASIGNA", "DANZITEN",
    ),
    "PONATINIB": ("PONATINIB", "PONATINIB HYDROCHLORIDE", "PONATINIB\\PONATINIB HYDROCHLORIDE", "ICLUSIG"),
    "BOSUTINIB": ("BOSUTINIB", "BOSUTINIB MONOHYDRATE", "BOSULIF"),
    "ASCIMINIB": ("ASCIMINIB", "ASCIMINIB HYDROCHLORIDE", "SCEMBLIX"),
    "SUNITINIB": ("SUNITINIB", "SUNITINIB MALATE", "SUNITINIB MALEATE", "SUTENT"),
    "AXITINIB": ("AXITINIB", "INLYTA"),
}

CML_6_TKIS = ["IMATINIB", "DASATINIB", "NILOTINIB", "PONATINIB", "BOSUTINIB", "ASCIMINIB"]
RCC_2_TKIS = ["SUNITINIB", "AXITINIB"]

OUTCOME_PTS_M2: dict[str, dict[str, Any]] = {
    "primary_qt_tdp_broad": {
        "label": "QT prolongation / TdP (Broad, 4 PTs)",
        "domain": "primary_broad",
        "pts": ("ELECTROCARDIOGRAM QT PROLONGED", "TORSADE DE POINTES", "LONG QT SYNDROME", "ELECTROCARDIOGRAM QT INTERVAL ABNORMAL"),
    },
    "primary_qt_tdp_narrow": {
        "label": "QT prolongation / TdP (Narrow, 2 PTs)",
        "domain": "primary_narrow",
        "pts": ("ELECTROCARDIOGRAM QT PROLONGED", "TORSADE DE POINTES"),
    },
    "secondary_heart_failure_broad": {
        "label": "Heart failure / LVD (Broad, 14 PTs)",
        "domain": "secondary_broad",
        "pts": (
            "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE", "CARDIAC FAILURE CHRONIC",
            "EJECTION FRACTION DECREASED", "LEFT VENTRICULAR DYSFUNCTION", "LEFT VENTRICULAR FAILURE",
            "CHRONIC LEFT VENTRICULAR FAILURE", "HEART FAILURE WITH REDUCED EJECTION FRACTION",
            "HEART FAILURE WITH PRESERVED EJECTION FRACTION", "VENTRICULAR DYSFUNCTION",
            "CARDIOMYOPATHY", "DILATED CARDIOMYOPATHY", "TOXIC CARDIOMYOPATHY",
        ),
    },
    "secondary_heart_failure_narrow": {
        "label": "Heart failure / LVD (Narrow, 4 PTs)",
        "domain": "secondary_narrow",
        "pts": ("CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "LEFT VENTRICULAR DYSFUNCTION", "EJECTION FRACTION DECREASED"),
    },
    "secondary_arterial_occlusive_broad": {
        "label": "Arterial occlusive / ischemic (Broad, 22 PTs)",
        "domain": "secondary_broad",
        "pts": (
            "MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION", "ACUTE CORONARY SYNDROME", "MYOCARDIAL ISCHAEMIA",
            "ANGINA PECTORIS", "CORONARY ARTERY OCCLUSION", "CORONARY ARTERY STENOSIS", "CORONARY ARTERY DISEASE",
            "ARTERIOSCLEROSIS CORONARY ARTERY", "ARTERIAL OCCLUSIVE DISEASE", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
            "PERIPHERAL ARTERY OCCLUSION", "PERIPHERAL ARTERY THROMBOSIS", "PERIPHERAL ARTERY STENOSIS",
            "CEREBROVASCULAR ACCIDENT", "ISCHAEMIC STROKE", "CEREBRAL INFARCTION", "ISCHAEMIC CEREBRAL INFARCTION",
            "THROMBOTIC CEREBRAL INFARCTION", "EMBOLIC STROKE", "EMBOLIC CEREBRAL INFARCTION", "TRANSIENT ISCHAEMIC ATTACK",
        ),
    },
    "secondary_arterial_occlusive_narrow": {
        "label": "Arterial occlusive / ischemic (Narrow, 5 PTs)",
        "domain": "secondary_narrow",
        "pts": (
            "MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION", "ISCHAEMIC STROKE",
            "ARTERIAL OCCLUSIVE DISEASE", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
        ),
    },
    "pos_ctrl_pleural_effusion": {
        "label": "Pleural effusion (Positive benchmark)",
        "domain": "positive_control",
        "pts": ("PLEURAL EFFUSION",),
    },
    "neg_ctrl_inguinal_hernia": {
        "label": "Inguinal hernia (Primary negative control)",
        "domain": "negative_control",
        "pts": ("INGUINAL HERNIA",),
    },
    "neg_ctrl_appendicitis": {
        "label": "Appendicitis (Primary negative control)",
        "domain": "negative_control",
        "pts": ("APPENDICITIS",),
    },
    "neg_ctrl_carpal_tunnel": {
        "label": "Carpal tunnel syndrome (Primary negative control)",
        "domain": "negative_control",
        "pts": ("CARPAL TUNNEL SYNDROME",),
    },
    "neg_ctrl_umbilical_hernia_eval": {
        "label": "Umbilical hernia (Exploratory negative control)",
        "domain": "negative_control_exploratory",
        "pts": ("UMBILICAL HERNIA",),
    },
    "neg_ctrl_lipoma_eval": {
        "label": "Lipoma (Exploratory negative control)",
        "domain": "negative_control_exploratory",
        "pts": ("LIPOMA",),
    },
}

CML_INDI_PAT = "(CHRONIC MYELOID LEUKAEMIA|PHILADELPHIA POSITIVE CHRONIC MYELOID|BCR-ABL)"
RCC_INDI_PAT = "(RENAL CELL CARCINOMA|RENAL CANCER|KIDNEY CANCER|METASTATIC RENAL)"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _sql_p(p: Path) -> str:
    return p.resolve().as_posix().replace("'", "''")


def _build_norm_sql(ai_expr: str, name_expr: str) -> str:
    branches = []
    for canonical, syns in TKI_SYNONYMS_8.items():
        q = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        branches.append(f"WHEN UPPER(TRIM(COALESCE({ai_expr}, ''))) IN ({q}) THEN '{canonical}'")
    for canonical, syns in TKI_SYNONYMS_8.items():
        q = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        branches.append(
            f"WHEN NULLIF(TRIM(COALESCE({ai_expr}, '')), '') IS NULL "
            f"AND UPPER(TRIM(COALESCE({name_expr}, ''))) IN ({q}) THEN '{canonical}'"
        )
    return "CASE " + " ".join(branches) + " ELSE NULL END"


def run_multi_quarter_pipeline() -> dict[str, Any]:
    state = json.loads(STATE_PATH.read_text(encoding="utf-8"))
    all_quarters = list(state["quarters"].keys())
    verified_quarters = [
        q for q in all_quarters
        if state["quarters"][q]["status"] == "parquet_verified"
        and all((PROCESSED_DIR / q.lower() / f"{k}.parquet").is_file() for k in ("demo", "drug", "reac", "outc", "indi", "deleted"))
    ]
    missing_quarters = [q for q in all_quarters if q not in verified_quarters]
    if not verified_quarters:
        raise RuntimeError("No parquet_verified quarters available in download_state.json")

    is_partial = len(missing_quarters) > 0
    window_label = (
        f"{verified_quarters[0]}-{verified_quarters[-1]} ({len(verified_quarters)}/12 quarters)"
        if not is_partial
        else f"PROVISIONAL_PARTIAL_WINDOW: {len(verified_quarters)}/12 quarters; missing {','.join(missing_quarters)}"
    )

    POOLED_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)

    # Schema-drift audit across all verified quarters
    schema_drift: dict[str, Any] = {"quarters_checked": verified_quarters, "tables": {}}
    for tbl in ("demo", "drug", "reac", "outc", "indi"):
        col_sets: dict[str, list[str]] = {}
        for q in verified_quarters:
            sa = state["quarters"][q].get("schema_audit", {})
            cols = sa.get(tbl, [])
            sig = "|".join(c.lower() for c in cols)
            col_sets.setdefault(sig, []).append(q)
        schema_drift["tables"][tbl] = {
            "distinct_schemas": len(col_sets),
            "drift_detected": len(col_sets) > 1,
            "by_quarters": list(col_sets.values()),
        }
    (ARTIFACTS_DIR / "schema_drift_audit.json").write_text(json.dumps(schema_drift, indent=2), encoding="utf-8")

    con = duckdb.connect()
    try:
        # 1. Cumulative DELETE union
        del_unions = [
            f"SELECT TRIM(caseid) AS caseid FROM read_parquet('{_sql_p(PROCESSED_DIR / q.lower() / 'deleted.parquet')}')"
            for q in verified_quarters
        ]
        del_all_pq = POOLED_DIR / "deleted_all.parquet"
        con.execute(
            f"COPY (SELECT DISTINCT caseid FROM ({' UNION ALL '.join(del_unions)}) ORDER BY caseid) "
            f"TO '{_sql_p(del_all_pq)}' (FORMAT PARQUET, COMPRESSION ZSTD);"
        )
        deleted_distinct = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{_sql_p(del_all_pq)}')").fetchone()[0])

        # 2. Cross-quarter DEMO union + global deduplication (strictly intersecting common columns if drift exists)
        common_demo_cols = set(state["quarters"][verified_quarters[0]]["schema_audit"]["demo"])
        for q in verified_quarters[1:]:
            common_demo_cols &= set(state["quarters"][q]["schema_audit"]["demo"])
        demo_cols_ordered = [c for c in state["quarters"][verified_quarters[0]]["schema_audit"]["demo"] if c in common_demo_cols]
        demo_select = ", ".join(demo_cols_ordered)
        demo_unions = [
            f"SELECT {demo_select}, '{q}' AS source_quarter FROM read_parquet('{_sql_p(PROCESSED_DIR / q.lower() / 'demo.parquet')}')"
            for q in verified_quarters
        ]
        demo_dedup_pq = POOLED_DIR / "demo_dedup_all.parquet"

        raw_demo_total = int(con.execute(f"SELECT COUNT(*) FROM ({' UNION ALL '.join(demo_unions)})").fetchone()[0])
        matched_deleted = int(
            con.execute(
                f"SELECT COUNT(*) FROM ({' UNION ALL '.join(demo_unions)}) d "
                f"INNER JOIN read_parquet('{_sql_p(del_all_pq)}') x ON TRIM(d.caseid) = x.caseid"
            ).fetchone()[0]
        )

        con.execute(
            f"""
            COPY (
                WITH all_demo AS ({' UNION ALL '.join(demo_unions)}),
                filtered AS (
                    SELECT d.* FROM all_demo d
                    LEFT JOIN read_parquet('{_sql_p(del_all_pq)}') x ON TRIM(d.caseid) = x.caseid
                    WHERE x.caseid IS NULL
                ),
                ranked AS (
                    SELECT *, ROW_NUMBER() OVER (
                        PARTITION BY TRIM(caseid)
                        ORDER BY
                            TRY_CAST(TRIM(caseversion) AS BIGINT) DESC NULLS LAST,
                            TRIM(fda_dt) DESC NULLS LAST,
                            TRY_CAST(TRIM(primaryid) AS BIGINT) DESC NULLS LAST,
                            source_quarter DESC
                    ) AS rn
                    FROM filtered
                )
                SELECT * EXCLUDE (rn) FROM ranked WHERE rn = 1
            ) TO '{_sql_p(demo_dedup_pq)}' (FORMAT PARQUET, COMPRESSION ZSTD);
            """
        )
        dedup_demo_rows = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{_sql_p(demo_dedup_pq)}')").fetchone()[0])
        dup_removed = (raw_demo_total - matched_deleted) - dedup_demo_rows

        con.execute(
            f"CREATE OR REPLACE TEMP TABLE demo_ids AS "
            f"SELECT TRIM(primaryid) AS primaryid, TRIM(caseid) AS caseid, source_quarter, "
            f"UPPER(TRIM(COALESCE(sex, ''))) AS sex, TRY_CAST(TRIM(age) AS DOUBLE) AS age, "
            f"UPPER(TRIM(COALESCE(age_cod, ''))) AS age_cod, UPPER(TRIM(COALESCE(occp_cod, ''))) AS occp_cod, "
            f"UPPER(TRIM(COALESCE(reporter_country, ''))) AS reporter_country "
            f"FROM read_parquet('{_sql_p(demo_dedup_pq)}');"
        )

        # 3. Union DRUG, REAC, OUTC, INDI restricted strictly to retained (primaryid, source_quarter)
        def _union_filtered(tbl: str, cols_sql: str, extra_where: str = "") -> str:
            parts = [
                f"SELECT {cols_sql}, '{q}' AS source_quarter FROM read_parquet('{_sql_p(PROCESSED_DIR / q.lower() / f'{tbl}.parquet')}')"
                for q in verified_quarters
            ]
            where_clause = f"WHERE {extra_where}" if extra_where else ""
            return f"({' UNION ALL '.join(parts)}) t INNER JOIN demo_ids m ON TRIM(t.primaryid)=m.primaryid AND t.source_quarter=m.source_quarter {where_clause}"

        norm_sql = _build_norm_sql("t.prod_ai", "t.drugname")
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE drug_norm AS
            SELECT
                TRIM(t.primaryid) AS primaryid,
                TRIM(t.drug_seq) AS drug_seq,
                UPPER(TRIM(COALESCE(t.role_cod, ''))) AS role_cod,
                CASE WHEN NULLIF(TRIM(COALESCE(t.prod_ai, '')), '') IS NULL THEN 1 ELSE 0 END AS prod_ai_missing,
                {norm_sql} AS tki_name
            FROM {_union_filtered('drug', 'primaryid, drug_seq, role_cod, prod_ai, drugname')};
            """
        )
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE reac_clean AS
            SELECT DISTINCT TRIM(t.primaryid) AS primaryid, UPPER(TRIM(COALESCE(t.pt, ''))) AS pt_upper
            FROM {_union_filtered('reac', 'primaryid, pt')}
            WHERE t.pt IS NOT NULL AND TRIM(t.pt) <> '';
            """
        )
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE indi_clean AS
            SELECT DISTINCT TRIM(t.primaryid) AS primaryid, TRIM(t.indi_drug_seq) AS indi_drug_seq,
                UPPER(TRIM(COALESCE(t.indi_pt, ''))) AS indi_pt_upper
            FROM {_union_filtered('indi', 'primaryid, indi_drug_seq, indi_pt')};
            """
        )
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE outc_clean AS
            SELECT DISTINCT TRIM(t.primaryid) AS primaryid, UPPER(TRIM(COALESCE(t.outc_cod, ''))) AS outc_cod
            FROM {_union_filtered('outc', 'primaryid, outc_cod')};
            """
        )

        # Build outcome tables
        outcome_totals: dict[str, int] = {}
        for ok, spec in OUTCOME_PTS_M2.items():
            pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for p in spec["pts"])
            con.execute(f"CREATE OR REPLACE TEMP TABLE out_{ok} AS SELECT DISTINCT primaryid FROM reac_clean WHERE pt_upper IN ({pts_sql});")
            outcome_totals[ok] = int(con.execute(f"SELECT COUNT(*) FROM out_{ok}").fetchone()[0])

        # Cohort baseline characteristics (READUS-PV Item 8b)
        cohort_chars: dict[str, Any] = {"window_label": window_label, "per_tki_ps": {}}
        for tki in TKI_SYNONYMS_8:
            ps_n = int(con.execute("SELECT COUNT(DISTINCT primaryid) FROM drug_norm WHERE tki_name=? AND role_cod='PS'", [tki]).fetchone()[0])
            sex_dist = {r[0] or "MISSING": int(r[1]) for r in con.execute(
                "SELECT m.sex, COUNT(DISTINCT m.primaryid) FROM demo_ids m INNER JOIN (SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name=? AND role_cod='PS') d ON m.primaryid=d.primaryid GROUP BY 1",
                [tki],
            ).fetchall()}
            age_stats = con.execute(
                "SELECT COUNT(m.age), MEDIAN(m.age), QUANTILE_CONT(m.age, 0.25), QUANTILE_CONT(m.age, 0.75) "
                "FROM demo_ids m INNER JOIN (SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name=? AND role_cod='PS') d ON m.primaryid=d.primaryid "
                "WHERE m.age_cod='YR' AND m.age BETWEEN 0 AND 120",
                [tki],
            ).fetchone()
            outc_dist = {r[0] or "MISSING": int(r[1]) for r in con.execute(
                "SELECT o.outc_cod, COUNT(DISTINCT o.primaryid) FROM outc_clean o INNER JOIN (SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name=? AND role_cod='PS') d ON o.primaryid=d.primaryid GROUP BY 1",
                [tki],
            ).fetchall()}
            indi_known = int(con.execute(
                "SELECT COUNT(DISTINCT d.primaryid) FROM drug_norm d INNER JOIN indi_clean i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq "
                "WHERE d.tki_name=? AND d.role_cod='PS' AND i.indi_pt_upper NOT IN ('', 'PRODUCT USED FOR UNKNOWN INDICATION')",
                [tki],
            ).fetchone()[0])
            indi_unk = int(con.execute(
                "SELECT COUNT(DISTINCT d.primaryid) FROM drug_norm d INNER JOIN indi_clean i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq "
                "WHERE d.tki_name=? AND d.role_cod='PS' AND i.indi_pt_upper='PRODUCT USED FOR UNKNOWN INDICATION'",
                [tki],
            ).fetchone()[0])
            cohort_chars["per_tki_ps"][tki] = {
                "ps_cases": ps_n,
                "sex_distribution": sex_dist,
                "age_yr_n": int(age_stats[0] or 0),
                "age_yr_median": round(float(age_stats[1]), 1) if age_stats[1] is not None else None,
                "age_yr_iqr": [round(float(age_stats[2]), 1), round(float(age_stats[3]), 1)] if age_stats[2] is not None else None,
                "serious_outcomes": outc_dist,
                "indi_known_cases": indi_known,
                "indi_known_pct": round(100.0 * indi_known / ps_n, 2) if ps_n else 0.0,
                "indi_unknown_label_cases": indi_unk,
                "indi_unknown_label_pct": round(100.0 * indi_unk / ps_n, 2) if ps_n else 0.0,
            }

        # Run all prespecified analyses
        results: list[dict[str, Any]] = []

        def run_stratum(analysis_id: str, desc: str, cohort_sql: str, exp_sql: str, drugs: list[str]) -> None:
            con.execute(f"CREATE OR REPLACE TEMP TABLE s_cohort AS {cohort_sql};")
            con.execute(f"CREATE OR REPLACE TEMP TABLE s_exp AS {exp_sql};")
            n_coh = int(con.execute("SELECT COUNT(*) FROM s_cohort").fetchone()[0])
            if n_coh == 0:
                return
            for ok, spec in OUTCOME_PTS_M2.items():
                n_ev = int(con.execute(f"SELECT COUNT(*) FROM s_cohort c INNER JOIN out_{ok} o ON c.primaryid=o.primaryid").fetchone()[0])
                for d_lbl in drugs:
                    n_dr = int(con.execute("SELECT COUNT(DISTINCT c.primaryid) FROM s_cohort c INNER JOIN s_exp e ON c.primaryid=e.primaryid WHERE e.tki_name=?", [d_lbl]).fetchone()[0])
                    a = int(con.execute(f"SELECT COUNT(DISTINCT c.primaryid) FROM s_cohort c INNER JOIN s_exp e ON c.primaryid=e.primaryid INNER JOIN out_{ok} o ON c.primaryid=o.primaryid WHERE e.tki_name=?", [d_lbl]).fetchone()[0])
                    b = n_dr - a
                    c = n_ev - a
                    d = n_coh - n_dr - n_ev + a
                    st = compute_disproportionality(a, b, c, d)
                    results.append({
                        "analysis": analysis_id,
                        "analysis_description": desc,
                        "window_label": window_label,
                        "drug": d_lbl,
                        "outcome_key": ok,
                        "outcome_label": spec["label"],
                        "outcome_domain": spec["domain"],
                        "is_smq": False,
                        **st.to_dict(),
                    })

        all_8 = list(TKI_SYNONYMS_8.keys())
        cml_sql = ", ".join(f"'{x}'" for x in CML_6_TKIS)
        rcc_sql = ", ".join(f"'{x}'" for x in RCC_2_TKIS)

        run_stratum("pooled_primary_ps_full_faers", "PS only vs full pooled FAERS/AEMS", "SELECT primaryid FROM demo_ids",
                    "SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod='PS'", all_8)
        run_stratum("pooled_sens_ps_ss_full_faers", "PS+SS vs full pooled FAERS/AEMS", "SELECT primaryid FROM demo_ids",
                    "SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod IN ('PS','SS')", all_8)
        run_stratum("pooled_sens_ps_all8_tki", "Within-class all-8 TKI comparator (PS)",
                    "SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod='PS'",
                    "SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod='PS'", all_8)
        run_stratum("pooled_sens_ps_cml_6tki", "CML/BCR-ABL 6-TKI comparator (PS)",
                    f"SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name IN ({cml_sql}) AND role_cod='PS'",
                    f"SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IN ({cml_sql}) AND role_cod='PS'", CML_6_TKIS)
        run_stratum("pooled_sens_ps_rcc_2tki", "RCC/VEGFR 2-TKI comparator (PS)",
                    f"SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'",
                    f"SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'", RCC_2_TKIS)
        run_stratum("pooled_sens_ps_cml_indi_restricted", "CML INDI-restricted subset (PS, 6 BCR-ABL TKIs)",
                    f"SELECT DISTINCT d.primaryid FROM drug_norm d INNER JOIN indi_clean i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq WHERE d.tki_name IN ({cml_sql}) AND d.role_cod='PS' AND REGEXP_MATCHES(i.indi_pt_upper, '{CML_INDI_PAT}')",
                    f"SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IN ({cml_sql}) AND role_cod='PS'", CML_6_TKIS)
        run_stratum("pooled_sens_ps_rcc_indi_restricted", "RCC INDI-restricted subset (PS, 2 VEGFR TKIs)",
                    f"SELECT DISTINCT d.primaryid FROM drug_norm d INNER JOIN indi_clean i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq WHERE d.tki_name IN ({rcc_sql}) AND d.role_cod='PS' AND REGEXP_MATCHES(i.indi_pt_upper, '{RCC_INDI_PAT}')",
                    f"SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'", RCC_2_TKIS)

        lineage = {
            "generated_utc": utc_now(),
            "window_label": window_label,
            "is_partial_window": is_partial,
            "verified_quarters": verified_quarters,
            "missing_quarters": missing_quarters,
            "quarter_checksums": {q: state["quarters"][q]["sha256"] for q in verified_quarters},
            "deduplication": {
                "raw_demo_rows_sum": raw_demo_total,
                "deleted_all_distinct_caseids": deleted_distinct,
                "demo_rows_excluded_by_deleted": matched_deleted,
                "cross_quarter_duplicates_removed": dup_removed,
                "dedup_demo_rows": dedup_demo_rows,
                "dedup_parquet_path": demo_dedup_pq.relative_to(ROOT).as_posix() if demo_dedup_pq.is_relative_to(ROOT) else str(demo_dedup_pq),
            },
            "outcome_total_cases_pooled": outcome_totals,
            "retired_negative_control": "Hallux valgus (retired per D018: n=0 in 2026Q3)",
            "software_version": collect_software_versions(),
        }
        (ARTIFACTS_DIR / "multi_quarter_lineage_v2_1.json").write_text(json.dumps(lineage, indent=2), encoding="utf-8")
        (ARTIFACTS_DIR / "cohort_characteristics_v2_1.json").write_text(json.dumps(cohort_chars, indent=2), encoding="utf-8")

        res_payload = {
            "generated_utc": utc_now(),
            "protocol_version": "2.1",
            "window_label": window_label,
            "is_partial_window": is_partial,
            "verified_quarters": verified_quarters,
            "missing_quarters": missing_quarters,
            "disclaimer": "Spontaneous reporting disproportionality only; does NOT establish causality, incidence, or clinical risk.",
            "results": results,
        }
        (ARTIFACTS_DIR / "multi_quarter_results_v2_1.json").write_text(json.dumps(res_payload, indent=2), encoding="utf-8")
        if results:
            with (ARTIFACTS_DIR / "multi_quarter_results_v2_1.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
                w.writeheader()
                w.writerows(results)
        print(f"[mq_done] {window_label} dedup_cases={dedup_demo_rows} result_rows={len(results)}", flush=True)
        return res_payload
    finally:
        con.close()


if __name__ == "__main__":
    run_multi_quarter_pipeline()
