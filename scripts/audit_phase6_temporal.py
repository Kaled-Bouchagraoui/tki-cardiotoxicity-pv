"""Phase 6 Exploratory Temporal Signal Stability Analysis (2023Q4-2026Q3).

Strictly exploratory descriptive analysis of quarterly and annual signal stability
across the globally deduplicated, DELETE-excluded FAERS/AEMS cohort (N = 4,224,973).
Uses retained `source_quarter` (quarter of latest retained version per caseid) so
period totals partition the exact pooled deduplicated cohort without double counting.

Outputs: artifacts/temporal_stability.json
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb
from scipy.stats import gamma

ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = ROOT / "data" / "processed"
POOLED_DIR = PROCESSED_DIR / "pooled_m2"
# v2.1: synonyms updated with the three Phase 2 salt/combination strings; the historical
# artifacts/temporal_stability.json is preserved and never overwritten.
OUT_PATH = ROOT / "artifacts" / "temporal_stability_v2_1.json"

QUARTERS = [
    "2023Q4",
    "2024Q1", "2024Q2", "2024Q3", "2024Q4",
    "2025Q1", "2025Q2", "2025Q3", "2025Q4",
    "2026Q1", "2026Q2", "2026Q3",
]

ANNUAL_BUCKETS: dict[str, dict[str, Any]] = {
    "2023Q4_standalone": {"quarters": ["2023Q4"], "completeness": "standalone_single_quarter"},
    "2024_full": {"quarters": ["2024Q1", "2024Q2", "2024Q3", "2024Q4"], "completeness": "full_year_4_quarters"},
    "2025_full": {"quarters": ["2025Q1", "2025Q2", "2025Q3", "2025Q4"], "completeness": "full_year_4_quarters"},
    "2026_Q1_Q3_partial": {"quarters": ["2026Q1", "2026Q2", "2026Q3"], "completeness": "partial_year_3_quarters"},
}

TKI_SYNONYMS: dict[str, tuple[str, ...]] = {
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
ALL_8 = list(TKI_SYNONYMS.keys())

OUTCOMES: dict[str, dict[str, Any]] = {
    "primary_qt_tdp_broad": {
        "label": "QT prolongation / TdP (Broad, 4 PTs)",
        "domain": "primary_broad",
        "pts": ("ELECTROCARDIOGRAM QT PROLONGED", "TORSADE DE POINTES", "LONG QT SYNDROME", "ELECTROCARDIOGRAM QT INTERVAL ABNORMAL"),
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
}


def _p(path: Path) -> str:
    return path.resolve().as_posix().replace("'", "''")


def _tki_case_sql(ai_col: str, name_col: str) -> str:
    parts = []
    for tki, syns in TKI_SYNONYMS.items():
        lst = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        parts.append(f"WHEN UPPER(TRIM(COALESCE({ai_col}, ''))) IN ({lst}) THEN '{tki}'")
    for tki, syns in TKI_SYNONYMS.items():
        lst = ", ".join("'" + s.upper().replace("'", "''") + "'" for s in syns)
        parts.append(
            f"WHEN NULLIF(TRIM(COALESCE({ai_col}, '')), '') IS NULL "
            f"AND UPPER(TRIM(COALESCE({name_col}, ''))) IN ({lst}) THEN '{tki}'"
        )
    return "CASE " + " ".join(parts) + " ELSE NULL END"


def _stats(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    n = a + b + c + d
    if n <= 0:
        raise ValueError("Empty table")
    expected = ((a + b) * (a + c)) / n
    zero_cell = min(a, b, c, d) == 0
    sparse_cell = min(a, b, c, d) < 5
    z = 1.959963984540054

    def _wald_ror(aa: float, bb: float, cc: float, dd: float) -> tuple[float, float, float]:
        val = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
        return val, math.exp(math.log(val) - z * se), math.exp(math.log(val) + z * se)

    ror = ror_lo = ror_hi = None
    ror_ha = ror_ha_lo = ror_ha_hi = None
    if not zero_cell:
        ror, ror_lo, ror_hi = _wald_ror(float(a), float(b), float(c), float(d))
    else:
        ror_ha, ror_ha_lo, ror_ha_hi = _wald_ror(a + 0.5, b + 0.5, c + 0.5, d + 0.5)

    a_adj = a + 0.5
    e_adj = expected + 0.5
    ic = math.log2(a_adj / e_adj)
    ic025 = ic - 3.3 * (a_adj ** -0.5) - 2.0 * (a_adj ** -1.5)
    ic975 = ic + 2.4 * (a_adj ** -0.5) - 0.5 * (a_adj ** -1.5)
    ic025_gamma = math.log2(float(gamma.ppf(0.025, a=a_adj, scale=1.0 / e_adj)))

    return {
        "a": a, "b": b, "c": c, "d": d, "n_total": n,
        "expected_count": round(expected, 6),
        "zero_cell": zero_cell,
        "sparse_cell": sparse_cell,
        "ror": round(ror, 6) if ror is not None else None,
        "ror_ci_low": round(ror_lo, 6) if ror_lo is not None else None,
        "ror_ci_high": round(ror_hi, 6) if ror_hi is not None else None,
        "ha_applied": zero_cell,
        "ror_ha": round(ror_ha, 6) if ror_ha is not None else None,
        "ror_ha_ci_low": round(ror_ha_lo, 6) if ror_ha_lo is not None else None,
        "ror_ha_ci_high": round(ror_ha_hi, 6) if ror_ha_hi is not None else None,
        "ic": round(ic, 6),
        "ic025": round(ic025, 6),
        "ic975": round(ic975, 6),
        "ic025_gamma_exact": round(ic025_gamma, 6),
    }


def main() -> None:
    con = duckdb.connect()
    try:
        con.execute("PRAGMA memory_limit='4GB';")
        con.execute("PRAGMA threads=4;")
        print("[p6] loading demo_dedup_all.parquet", flush=True)
        dedup_pq = POOLED_DIR / "demo_dedup_all.parquet"
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE demo_q AS
            SELECT TRIM(primaryid) AS primaryid, TRIM(caseid) AS caseid, source_quarter,
                   SUBSTR(TRIM(COALESCE(fda_dt, '')), 1, 4) AS fda_yr,
                   SUBSTR(TRIM(COALESCE(init_fda_dt, '')), 1, 4) AS init_fda_yr
            FROM read_parquet('{_p(dedup_pq)}');
        """)

        # Check retained source_quarter vs fda_dt year concordance
        q_counts_raw = con.execute("""
            SELECT source_quarter, COUNT(*) AS n_cases,
                   SUM(CASE WHEN fda_yr = SUBSTR(source_quarter, 1, 4) THEN 1 ELSE 0 END) AS same_fda_year_n,
                   SUM(CASE WHEN init_fda_yr = SUBSTR(source_quarter, 1, 4) THEN 1 ELSE 0 END) AS same_init_fda_year_n
            FROM demo_q
            GROUP BY 1 ORDER BY 1
        """).fetchall()
        quarter_totals = {
            r[0]: {
                "n_cases": int(r[1]),
                "same_fda_dt_year_cases": int(r[2]),
                "same_init_fda_dt_year_cases": int(r[3]),
            }
            for r in q_counts_raw
        }
        pooled_n = int(con.execute("SELECT COUNT(*) FROM demo_q").fetchone()[0])

        # Load PS TKI exposures keyed strictly by (primaryid, source_quarter)
        norm_sql = _tki_case_sql("t.prod_ai", "t.drugname")
        drug_un = " UNION ALL ".join(
            f"SELECT primaryid, role_cod, prod_ai, drugname, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / 'drug.parquet')}')"
            for q in QUARTERS
        )
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE ps_exp AS
            SELECT DISTINCT m.source_quarter, m.primaryid, {norm_sql} AS tki_name
            FROM ({drug_un}) t
            INNER JOIN demo_q m ON TRIM(t.primaryid) = m.primaryid AND t.source_quarter = m.source_quarter
            WHERE UPPER(TRIM(COALESCE(t.role_cod, ''))) = 'PS'
              AND ({norm_sql}) IS NOT NULL;
        """)

        # Load REAC PTs of interest keyed strictly by (primaryid, source_quarter)
        all_pts = sorted({pt for spec in OUTCOMES.values() for pt in spec["pts"]})
        all_pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for p in all_pts)
        reac_un = " UNION ALL ".join(
            f"SELECT primaryid, pt, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / 'reac.parquet')}')"
            for q in QUARTERS
        )
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE reac_sub AS
            SELECT DISTINCT m.source_quarter, m.primaryid, UPPER(TRIM(COALESCE(t.pt, ''))) AS pt_upper
            FROM ({reac_un}) t
            INNER JOIN demo_q m ON TRIM(t.primaryid) = m.primaryid AND t.source_quarter = m.source_quarter
            WHERE UPPER(TRIM(COALESCE(t.pt, ''))) IN ({all_pts_sql});
        """)

        # Precompute per-quarter totals for denominator, drug, event, and joint counts
        q_drug_counts: dict[tuple[str, str], int] = {}
        for q, tki, cnt in con.execute("SELECT source_quarter, tki_name, COUNT(DISTINCT primaryid) FROM ps_exp GROUP BY 1, 2").fetchall():
            q_drug_counts[(q, tki)] = int(cnt)

        q_event_counts: dict[tuple[str, str], int] = {}
        q_joint_counts: dict[tuple[str, str, str], int] = {}
        for ok, spec in OUTCOMES.items():
            pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for p in spec["pts"])
            con.execute(f"CREATE OR REPLACE TEMP TABLE ev_tmp AS SELECT DISTINCT source_quarter, primaryid FROM reac_sub WHERE pt_upper IN ({pts_sql});")
            for q, cnt in con.execute("SELECT source_quarter, COUNT(*) FROM ev_tmp GROUP BY 1").fetchall():
                q_event_counts[(q, ok)] = int(cnt)
            for q, tki, cnt in con.execute(
                "SELECT e.source_quarter, d.tki_name, COUNT(DISTINCT d.primaryid) "
                "FROM ps_exp d INNER JOIN ev_tmp e ON d.source_quarter=e.source_quarter AND d.primaryid=e.primaryid "
                "GROUP BY 1, 2"
            ).fetchall():
                q_joint_counts[(q, ok, tki)] = int(cnt)

        # Build quarterly rows
        quarterly_rows: list[dict[str, Any]] = []
        for q in QUARTERS:
            n_q = quarter_totals[q]["n_cases"]
            for ok, spec in OUTCOMES.items():
                n_ev = q_event_counts.get((q, ok), 0)
                for tki in ALL_8:
                    n_dr = q_drug_counts.get((q, tki), 0)
                    a = q_joint_counts.get((q, ok, tki), 0)
                    b = n_dr - a
                    c = n_ev - a
                    d = n_q - n_dr - n_ev + a
                    quarterly_rows.append({
                        "analysis_status": "EXPLORATORY",
                        "period_type": "quarterly",
                        "period": q,
                        "drug": tki,
                        "outcome_key": ok,
                        "outcome_label": spec["label"],
                        "outcome_domain": spec["domain"],
                        **_stats(a, b, c, d),
                    })

        # Build annual buckets by exact summation of mutually exclusive retained quarters
        annual_rows: list[dict[str, Any]] = []
        annual_totals: dict[str, dict[str, Any]] = {}
        for bucket_name, meta in ANNUAL_BUCKETS.items():
            qs = meta["quarters"]
            n_b = sum(quarter_totals[q]["n_cases"] for q in qs)
            annual_totals[bucket_name] = {
                "quarters": qs,
                "completeness": meta["completeness"],
                "n_cases": n_b,
            }
            for ok, spec in OUTCOMES.items():
                n_ev = sum(q_event_counts.get((q, ok), 0) for q in qs)
                for tki in ALL_8:
                    n_dr = sum(q_drug_counts.get((q, tki), 0) for q in qs)
                    a = sum(q_joint_counts.get((q, ok, tki), 0) for q in qs)
                    b = n_dr - a
                    c = n_ev - a
                    d = n_b - n_dr - n_ev + a
                    annual_rows.append({
                        "analysis_status": "EXPLORATORY",
                        "period_type": "annual",
                        "period": bucket_name,
                        "completeness": meta["completeness"],
                        "drug": tki,
                        "outcome_key": ok,
                        "outcome_label": spec["label"],
                        "outcome_domain": spec["domain"],
                        **_stats(a, b, c, d),
                    })

        # Verify additive reconciliation across all 12 quarters and 4 annual buckets vs pooled
        sum_q_n = sum(quarter_totals[q]["n_cases"] for q in QUARTERS)
        sum_a_n = sum(annual_totals[k]["n_cases"] for k in ANNUAL_BUCKETS)

        # Compact annual stability summary for key drug-outcome pairs (IC025 > 0 persistence)
        signal_persistence_annual: list[dict[str, Any]] = []
        for ok in OUTCOMES:
            for tki in ALL_8:
                b_map = {
                    r["period"]: r for r in annual_rows
                    if r["outcome_key"] == ok and r["drug"] == tki
                }
                q_list = [
                    r for r in quarterly_rows
                    if r["outcome_key"] == ok and r["drug"] == tki
                ]
                pooled_a = sum(r["a"] for r in q_list)
                q_pos = sum(1 for r in q_list if r["ic025"] > 0)
                q_zero = sum(1 for r in q_list if r["a"] == 0)
                q_sparse = sum(1 for r in q_list if r["a"] < 5)
                a_pos = sum(1 for k in ANNUAL_BUCKETS if b_map[k]["ic025"] > 0)
                signal_persistence_annual.append({
                    "analysis_status": "EXPLORATORY",
                    "drug": tki,
                    "outcome_key": ok,
                    "pooled_a": pooled_a,
                    "quarters_ic025_gt_0": f"{q_pos}/12",
                    "quarters_a_eq_0": q_zero,
                    "quarters_a_lt_5": q_sparse,
                    "annual_buckets_ic025_gt_0": f"{a_pos}/4",
                    "annual_ic025": {k: b_map[k]["ic025"] for k in ANNUAL_BUCKETS},
                    "annual_a": {k: b_map[k]["a"] for k in ANNUAL_BUCKETS},
                    "annual_ror": {k: b_map[k]["ror"] for k in ANNUAL_BUCKETS},
                })

        payload = {
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "phase": "Phase 6 — Exploratory Temporal Signal Stability",
            "analysis_status": "EXPLORATORY",
            "disclaimer": (
                "EXPLORATORY descriptive spontaneous-reporting analysis only. Preserves original pooled "
                "primary analysis (N=4,224,973). Does NOT establish causality, temporal trends in clinical "
                "incidence, or regulatory safety conclusions."
            ),
            "period_assignment_method": (
                "Each globally deduplicated, DELETE-excluded case is assigned to its retained `source_quarter` "
                "(quarter of its latest retained version). Period counts partition the exact pooled cohort "
                "without cross-quarter double counting, though `source_quarter` reflects latest FDA release "
                "quarter rather than initial event onset or initial receipt date (`init_fda_dt`)."
            ),
            "reconciliation": {
                "pooled_dedup_n": pooled_n,
                "sum_12_quarters_n": sum_q_n,
                "sum_4_annual_buckets_n": sum_a_n,
                "exact_partition": (pooled_n == sum_q_n == sum_a_n),
            },
            "quarter_totals": quarter_totals,
            "annual_totals": annual_totals,
            "outcomes_evaluated": list(OUTCOMES.keys()),
            "drugs_evaluated": ALL_8,
            "quarterly_row_count": len(quarterly_rows),
            "annual_row_count": len(annual_rows),
            "signal_persistence_summary": signal_persistence_annual,
            "annual_results": annual_rows,
            "quarterly_results": quarterly_rows,
        }
        OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(
            f"[phase6_done] pooled_n={pooled_n} sum_q={sum_q_n} sum_a={sum_a_n} "
            f"quarterly_rows={len(quarterly_rows)} annual_rows={len(annual_rows)}",
            flush=True,
        )
    finally:
        con.close()


if __name__ == "__main__":
    main()
