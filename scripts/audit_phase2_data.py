"""Independent Phase 2 Critical Data Audit over raw quarterly Parquet extracts.

Strictly standalone: does NOT import src/pv_pipeline/* or src/verification_harness/*.
Uses fresh DuckDB SQL directly against data/processed/<q>/*.parquet and compares
every reproduced count and disproportionality statistic against:
- artifacts/multi_quarter_lineage.json
- artifacts/multi_quarter_results.json
- artifacts/cohort_characteristics.json

Outputs: artifacts/audit_phase2_data.json
"""

from __future__ import annotations

import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb
from scipy.stats import chi2, gamma

ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = ROOT / "data" / "processed"
POOLED_DIR = PROCESSED_DIR / "pooled_m2"
ARTIFACTS_DIR = ROOT / "artifacts"
# v2.1 re-execution (independent SQL with the three added salt strings); the historical
# audit_phase2_data.json is preserved.
OUT_PATH = ARTIFACTS_DIR / "audit_phase2_data_v2_1.json"

QUARTERS = [
    "2023Q4",
    "2024Q1", "2024Q2", "2024Q3", "2024Q4",
    "2025Q1", "2025Q2", "2025Q3", "2025Q4",
    "2026Q1", "2026Q2", "2026Q3",
]

# Independently copied protocol definitions from PROTOCOL.md / multi_quarter_pipeline.py
# for verification without importing pipeline code.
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
CML_6 = ["IMATINIB", "DASATINIB", "NILOTINIB", "PONATINIB", "BOSUTINIB", "ASCIMINIB"]
RCC_2 = ["SUNITINIB", "AXITINIB"]
ALL_8 = list(TKI_SYNONYMS.keys())

OUTCOME_PTS: dict[str, tuple[str, ...]] = {
    "primary_qt_tdp_broad": (
        "ELECTROCARDIOGRAM QT PROLONGED", "TORSADE DE POINTES",
        "LONG QT SYNDROME", "ELECTROCARDIOGRAM QT INTERVAL ABNORMAL",
    ),
    "primary_qt_tdp_narrow": (
        "ELECTROCARDIOGRAM QT PROLONGED", "TORSADE DE POINTES",
    ),
    "secondary_heart_failure_broad": (
        "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE",
        "CARDIAC FAILURE CHRONIC", "EJECTION FRACTION DECREASED",
        "LEFT VENTRICULAR DYSFUNCTION", "LEFT VENTRICULAR FAILURE",
        "CHRONIC LEFT VENTRICULAR FAILURE", "HEART FAILURE WITH REDUCED EJECTION FRACTION",
        "HEART FAILURE WITH PRESERVED EJECTION FRACTION", "VENTRICULAR DYSFUNCTION",
        "CARDIOMYOPATHY", "DILATED CARDIOMYOPATHY", "TOXIC CARDIOMYOPATHY",
    ),
    "secondary_heart_failure_narrow": (
        "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE",
        "LEFT VENTRICULAR DYSFUNCTION", "EJECTION FRACTION DECREASED",
    ),
    "secondary_arterial_occlusive_broad": (
        "MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION", "ACUTE CORONARY SYNDROME",
        "MYOCARDIAL ISCHAEMIA", "ANGINA PECTORIS", "CORONARY ARTERY OCCLUSION",
        "CORONARY ARTERY STENOSIS", "CORONARY ARTERY DISEASE", "ARTERIOSCLEROSIS CORONARY ARTERY",
        "ARTERIAL OCCLUSIVE DISEASE", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
        "PERIPHERAL ARTERY OCCLUSION", "PERIPHERAL ARTERY THROMBOSIS",
        "PERIPHERAL ARTERY STENOSIS", "CEREBROVASCULAR ACCIDENT", "ISCHAEMIC STROKE",
        "CEREBRAL INFARCTION", "ISCHAEMIC CEREBRAL INFARCTION",
        "THROMBOTIC CEREBRAL INFARCTION", "EMBOLIC STROKE",
        "EMBOLIC CEREBRAL INFARCTION", "TRANSIENT ISCHAEMIC ATTACK",
    ),
    "secondary_arterial_occlusive_narrow": (
        "MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION", "ISCHAEMIC STROKE",
        "ARTERIAL OCCLUSIVE DISEASE", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASE",
    ),
    "pos_ctrl_pleural_effusion": ("PLEURAL EFFUSION",),
    "neg_ctrl_inguinal_hernia": ("INGUINAL HERNIA",),
    "neg_ctrl_appendicitis": ("APPENDICITIS",),
    "neg_ctrl_carpal_tunnel": ("CARPAL TUNNEL SYNDROME",),
    "neg_ctrl_umbilical_hernia_eval": ("UMBILICAL HERNIA",),
    "neg_ctrl_lipoma_eval": ("LIPOMA",),
}

CML_INDI_PAT = "(CHRONIC MYELOID LEUKAEMIA|PHILADELPHIA POSITIVE CHRONIC MYELOID|BCR-ABL)"
RCC_INDI_PAT = "(RENAL CELL CARCINOMA|RENAL CANCER|KIDNEY CANCER|METASTATIC RENAL)"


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


def _calc_stats(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    n = a + b + c + d
    r1, r0, c1, c0 = a + b, c + d, a + c, b + d
    expected = (r1 * c1) / n
    zero_cell = min(a, b, c, d) == 0
    sparse_cell = min(a, b, c, d) < 5
    z = 1.959963984540054

    def _ror_wald(aa: float, bb: float, cc: float, dd: float) -> tuple[float, float, float]:
        val = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
        return val, math.exp(math.log(val) - z * se), math.exp(math.log(val) + z * se)

    def _prr_wald(aa: float, bb: float, cc: float, dd: float) -> tuple[float, float, float]:
        val = (aa / (aa + bb)) / (cc / (cc + dd))
        se = math.sqrt(1.0 / aa - 1.0 / (aa + bb) + 1.0 / cc - 1.0 / (cc + dd))
        return val, math.exp(math.log(val) - z * se), math.exp(math.log(val) + z * se)

    ror = ror_lo = ror_hi = None
    prr = prr_lo = prr_hi = None
    chi2_val = chi2_p = None
    ror_ha = ror_ha_lo = ror_ha_hi = None
    prr_ha = prr_ha_lo = prr_ha_hi = None

    if not zero_cell:
        ror, ror_lo, ror_hi = _ror_wald(float(a), float(b), float(c), float(d))
        prr, prr_lo, prr_hi = _prr_wald(float(a), float(b), float(c), float(d))
    else:
        ror_ha, ror_ha_lo, ror_ha_hi = _ror_wald(a + 0.5, b + 0.5, c + 0.5, d + 0.5)
        prr_ha, prr_ha_lo, prr_ha_hi = _prr_wald(a + 0.5, b + 0.5, c + 0.5, d + 0.5)

    if r1 > 0 and r0 > 0 and c1 > 0 and c0 > 0:
        chi2_val = (float(n) * ((float(a) * float(d) - float(b) * float(c)) ** 2)) / (
            float(r1) * float(r0) * float(c1) * float(c0)
        )
        chi2_p = float(chi2.sf(chi2_val, df=1))

    a_adj = a + 0.5
    e_adj = expected + 0.5
    ic = math.log2(a_adj / e_adj)
    ic025 = ic - 3.3 * (a_adj ** -0.5) - 2.0 * (a_adj ** -1.5)
    ic975 = ic + 2.4 * (a_adj ** -0.5) - 0.5 * (a_adj ** -1.5)
    ic025_gamma = math.log2(float(gamma.ppf(0.025, a=a_adj, scale=1.0 / e_adj)))

    return {
        "a": a, "b": b, "c": c, "d": d, "n_total": n,
        "expected_count": expected,
        "zero_cell": zero_cell, "sparse_cell": sparse_cell,
        "ror": ror, "ror_ci_low": ror_lo, "ror_ci_high": ror_hi,
        "prr": prr, "prr_ci_low": prr_lo, "prr_ci_high": prr_hi,
        "chi2_pearson": chi2_val, "chi2_p_value": chi2_p,
        "ha_applied": zero_cell,
        "ror_ha": ror_ha, "ror_ha_ci_low": ror_ha_lo, "ror_ha_ci_high": ror_ha_hi,
        "prr_ha": prr_ha, "prr_ha_ci_low": prr_ha_lo, "prr_ha_ci_high": prr_ha_hi,
        "ic": ic, "ic025": ic025, "ic975": ic975, "ic025_gamma_exact": ic025_gamma,
    }


def _close(x: float | None, y: float | None, rtol: float = 1e-10, atol: float = 1e-12) -> bool:
    if x is None and y is None:
        return True
    if x is None or y is None:
        return False
    return math.isclose(x, y, rel_tol=rtol, abs_tol=atol)


def main() -> None:
    lineage = json.loads((ARTIFACTS_DIR / "multi_quarter_lineage_v2_1.json").read_text(encoding="utf-8"))
    mq_results = json.loads((ARTIFACTS_DIR / "multi_quarter_results_v2_1.json").read_text(encoding="utf-8"))
    cohort_ref = json.loads((ARTIFACTS_DIR / "cohort_characteristics_v2_1.json").read_text(encoding="utf-8"))

    checks: list[dict[str, Any]] = []

    def record(check_id: str, category: str, description: str, status: str,
               expected: Any = None, observed: Any = None, notes: str = "") -> None:
        assert status in {"PASS", "FAIL", "NOT VERIFIED"}
        checks.append({
            "check_id": check_id,
            "category": category,
            "description": description,
            "status": status,
            "expected": expected,
            "observed": observed,
            "notes": notes,
        })

    con = duckdb.connect()
    try:
        con.execute("PRAGMA memory_limit='4GB';")
        con.execute("PRAGMA threads=4;")
        print("[p2] step 1: schema & raw row counts", flush=True)
        # 1. Verify all 12 quarterly directories and parquet files + schema consistency
        quarterly_raw_counts: dict[str, dict[str, int]] = {}
        schemas_seen: dict[str, dict[str, list[str]]] = {t: {} for t in ("demo", "drug", "reac", "outc", "indi", "deleted")}
        missing_files: list[str] = []
        for q in QUARTERS:
            qdir = PROCESSED_DIR / q.lower()
            quarterly_raw_counts[q] = {}
            for tbl in ("demo", "drug", "reac", "outc", "indi", "deleted"):
                fp = qdir / f"{tbl}.parquet"
                if not fp.is_file():
                    missing_files.append(f"{q}/{tbl}.parquet")
                    continue
                cnt = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{_p(fp)}')").fetchone()[0])
                quarterly_raw_counts[q][tbl] = cnt
                cols = [r[0].lower() for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{_p(fp)}')").fetchall()]
                sig = "|".join(cols)
                schemas_seen[tbl].setdefault(sig, []).append(q)

        record(
            "P2-01_parquet_presence",
            "completeness",
            "All 12 quarterly folders (2023Q4-2026Q3) contain demo, drug, reac, outc, indi, deleted Parquet files",
            "PASS" if not missing_files else "FAIL",
            expected=72,
            observed=72 - len(missing_files),
            notes="" if not missing_files else f"Missing: {missing_files}",
        )
        drift_tables = {t: len(v) for t, v in schemas_seen.items() if len(v) > 1}
        record(
            "P2-02_schema_consistency",
            "schema",
            "Schema columns identical across all 12 quarters for all 6 tables",
            "PASS" if not drift_tables else "FAIL",
            expected={},
            observed=drift_tables,
        )

        # 2. Raw totals & cumulative DELETE union
        del_union = " UNION ALL ".join(
            f"SELECT TRIM(caseid) AS caseid, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / 'deleted.parquet')}')"
            for q in QUARTERS
        )
        con.execute(f"CREATE OR REPLACE TEMP TABLE audit_del_raw AS {del_union};")
        con.execute("CREATE OR REPLACE TEMP TABLE audit_del_distinct AS SELECT DISTINCT caseid FROM audit_del_raw WHERE caseid IS NOT NULL AND caseid <> '';")
        del_raw_rows = int(con.execute("SELECT COUNT(*) FROM audit_del_raw").fetchone()[0])
        del_distinct = int(con.execute("SELECT COUNT(*) FROM audit_del_distinct").fetchone()[0])
        del_blank = int(con.execute("SELECT COUNT(*) FROM audit_del_raw WHERE caseid IS NULL OR caseid = ''").fetchone()[0])

        record(
            "P2-03_deleted_union_count",
            "deduplication",
            "Cumulative union of distinct caseids across all 12 deleted.parquet tables matches lineage",
            "PASS" if del_distinct == lineage["deduplication"]["deleted_all_distinct_caseids"] else "FAIL",
            expected=lineage["deduplication"]["deleted_all_distinct_caseids"],
            observed=del_distinct,
            notes=f"raw_deleted_rows={del_raw_rows}, blank_or_null_caseids={del_blank}",
        )

        # 3. Cross-quarter DEMO union (only required columns to minimize RAM) + null/blank check + DELETE exclusion + global dedup
        print("[p2] step 2: demo union & dedup", flush=True)
        demo_union = " UNION ALL ".join(
            f"SELECT primaryid, caseid, caseversion, fda_dt, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / 'demo.parquet')}')"
            for q in QUARTERS
        )
        con.execute(f"CREATE OR REPLACE TEMP TABLE audit_demo_raw AS {demo_union};")
        raw_demo_total = int(con.execute("SELECT COUNT(*) FROM audit_demo_raw").fetchone()[0])
        null_caseid_raw = int(con.execute("SELECT COUNT(*) FROM audit_demo_raw WHERE caseid IS NULL OR TRIM(caseid) = ''").fetchone()[0])
        null_pid_raw = int(con.execute("SELECT COUNT(*) FROM audit_demo_raw WHERE primaryid IS NULL OR TRIM(primaryid) = ''").fetchone()[0])

        matched_deleted = int(con.execute(
            "SELECT COUNT(*) FROM audit_demo_raw d INNER JOIN audit_del_distinct x ON TRIM(d.caseid) = x.caseid"
        ).fetchone()[0])

        # Within-quarter duplicate check (primaryid & caseid)
        within_q_pid_dups = int(con.execute(
            "SELECT COUNT(*) FROM (SELECT source_quarter, TRIM(primaryid) AS pid, COUNT(*) AS n FROM audit_demo_raw GROUP BY 1, 2 HAVING COUNT(*) > 1)"
        ).fetchone()[0])
        within_q_caseid_dups = int(con.execute(
            "SELECT COUNT(*) FROM (SELECT source_quarter, TRIM(caseid) AS cid, COUNT(*) AS n FROM audit_demo_raw GROUP BY 1, 2 HAVING COUNT(*) > 1)"
        ).fetchone()[0])

        # Cross-quarter primaryid collision check in RAW demo
        cross_q_pid_collisions_raw = int(con.execute(
            "SELECT COUNT(*) FROM (SELECT TRIM(primaryid) AS pid, COUNT(DISTINCT source_quarter) AS nq FROM audit_demo_raw GROUP BY 1 HAVING COUNT(DISTINCT source_quarter) > 1)"
        ).fetchone()[0])
        cross_q_pid_diff_caseid_raw = int(con.execute(
            "SELECT COUNT(*) FROM (SELECT TRIM(primaryid) AS pid, COUNT(DISTINCT TRIM(caseid)) AS nc FROM audit_demo_raw GROUP BY 1 HAVING COUNT(DISTINCT TRIM(caseid)) > 1)"
        ).fetchone()[0])

        # Fresh global deduplication matching prespecified rule
        con.execute("""
            CREATE OR REPLACE TEMP TABLE audit_demo_dedup AS
            WITH filtered AS (
                SELECT d.* FROM audit_demo_raw d
                LEFT JOIN audit_del_distinct x ON TRIM(d.caseid) = x.caseid
                WHERE x.caseid IS NULL
            ),
            ranked AS (
                SELECT *,
                    ROW_NUMBER() OVER (
                        PARTITION BY TRIM(caseid)
                        ORDER BY
                            TRY_CAST(TRIM(caseversion) AS BIGINT) DESC NULLS LAST,
                            TRIM(fda_dt) DESC NULLS LAST,
                            TRY_CAST(TRIM(primaryid) AS BIGINT) DESC NULLS LAST,
                            source_quarter DESC
                    ) AS rn
                FROM filtered
            )
            SELECT * EXCLUDE (rn) FROM ranked WHERE rn = 1;
        """)
        dedup_total = int(con.execute("SELECT COUNT(*) FROM audit_demo_dedup").fetchone()[0])
        dedup_distinct_caseid = int(con.execute("SELECT COUNT(DISTINCT TRIM(caseid)) FROM audit_demo_dedup").fetchone()[0])
        dedup_distinct_pid = int(con.execute("SELECT COUNT(DISTINCT TRIM(primaryid)) FROM audit_demo_dedup").fetchone()[0])
        dup_removed = (raw_demo_total - matched_deleted) - dedup_total

        # Check retained caseid overlap with cumulative deleted union
        retained_in_deleted = int(con.execute(
            "SELECT COUNT(*) FROM audit_demo_dedup d INNER JOIN audit_del_distinct x ON TRIM(d.caseid) = x.caseid"
        ).fetchone()[0])

        # Check tie-breaking collisions (multiple rows sharing top caseversion, fda_dt, primaryid for same caseid)
        tie_groups = int(con.execute("""
            WITH filtered AS (
                SELECT d.* FROM audit_demo_raw d
                LEFT JOIN audit_del_distinct x ON TRIM(d.caseid) = x.caseid
                WHERE x.caseid IS NULL
            ),
            keyed AS (
                SELECT
                    TRIM(caseid) AS cid,
                    TRY_CAST(TRIM(caseversion) AS BIGINT) AS cv,
                    TRIM(fda_dt) AS fdt,
                    TRY_CAST(TRIM(primaryid) AS BIGINT) AS pid,
                    COUNT(*) AS grp_n,
                    DENSE_RANK() OVER (
                        PARTITION BY TRIM(caseid)
                        ORDER BY
                            TRY_CAST(TRIM(caseversion) AS BIGINT) DESC NULLS LAST,
                            TRIM(fda_dt) DESC NULLS LAST,
                            TRY_CAST(TRIM(primaryid) AS BIGINT) DESC NULLS LAST
                    ) AS rnk
                FROM filtered
                GROUP BY 1, 2, 3, 4
            )
            SELECT COUNT(*) FROM keyed WHERE rnk = 1 AND grp_n > 1;
        """).fetchone()[0])

        # Check symmetry with stored pooled_m2/demo_dedup_all.parquet
        stored_pq = POOLED_DIR / "demo_dedup_all.parquet"
        sym_diff = None
        if stored_pq.is_file():
            sym_diff = int(con.execute(f"""
                WITH a AS (SELECT TRIM(caseid) AS cid, TRIM(primaryid) AS pid, source_quarter FROM audit_demo_dedup),
                     b AS (SELECT TRIM(caseid) AS cid, TRIM(primaryid) AS pid, source_quarter FROM read_parquet('{_p(stored_pq)}'))
                SELECT
                    (SELECT COUNT(*) FROM (SELECT * FROM a EXCEPT SELECT * FROM b))
                    + (SELECT COUNT(*) FROM (SELECT * FROM b EXCEPT SELECT * FROM a))
            """).fetchone()[0])

        record(
            "P2-04_raw_demo_row_count",
            "deduplication",
            "Sum of raw demo.parquet rows across 12 quarters matches lineage",
            "PASS" if raw_demo_total == lineage["deduplication"]["raw_demo_rows_sum"] else "FAIL",
            expected=lineage["deduplication"]["raw_demo_rows_sum"],
            observed=raw_demo_total,
            notes=f"null_or_blank_caseid={null_caseid_raw}, null_or_blank_primaryid={null_pid_raw}, within_q_pid_dups={within_q_pid_dups}, within_q_caseid_dups={within_q_caseid_dups}",
        )
        record(
            "P2-05_deleted_rows_excluded",
            "deduplication",
            "Count of raw demo rows excluded by cumulative DELETE union matches lineage",
            "PASS" if matched_deleted == lineage["deduplication"]["demo_rows_excluded_by_deleted"] else "FAIL",
            expected=lineage["deduplication"]["demo_rows_excluded_by_deleted"],
            observed=matched_deleted,
        )
        record(
            "P2-06_duplicate_rows_removed",
            "deduplication",
            "Count of cross-quarter duplicate rows removed matches lineage",
            "PASS" if dup_removed == lineage["deduplication"]["cross_quarter_duplicates_removed"] else "FAIL",
            expected=lineage["deduplication"]["cross_quarter_duplicates_removed"],
            observed=dup_removed,
            notes=f"top_rank_ties_resolved_by_source_quarter_desc={tie_groups}",
        )
        record(
            "P2-07_reproduce_4224973",
            "deduplication",
            "Independently reproduced deduplicated case count equals 4,224,973",
            "PASS" if (dedup_total == 4224973 and dedup_total == lineage["deduplication"]["dedup_demo_rows"]) else "FAIL",
            expected=4224973,
            observed=dedup_total,
        )
        record(
            "P2-08_global_uniqueness",
            "deduplication",
            "Retained table satisfies total == distinct caseid == distinct primaryid",
            "PASS" if (dedup_total == dedup_distinct_caseid == dedup_distinct_pid) else "FAIL",
            expected={"total": dedup_total, "distinct_caseid": dedup_total, "distinct_primaryid": dedup_total},
            observed={"total": dedup_total, "distinct_caseid": dedup_distinct_caseid, "distinct_primaryid": dedup_distinct_pid},
        )
        record(
            "P2-09_zero_deleted_retained",
            "deduplication",
            "Zero retained caseids appear in union of all 12 deleted.parquet tables",
            "PASS" if retained_in_deleted == 0 else "FAIL",
            expected=0,
            observed=retained_in_deleted,
        )
        record(
            "P2-10_stored_dedup_parquet_exact_match",
            "deduplication",
            "Freshly computed (caseid, primaryid, source_quarter) matches stored pooled_m2/demo_dedup_all.parquet identically",
            "PASS" if sym_diff == 0 else ("NOT VERIFIED" if sym_diff is None else "FAIL"),
            expected=0,
            observed=sym_diff,
        )

        # 4. Cross-quarter primaryid collision audit across DEMO, DRUG, REAC, OUTC, INDI
        print("[p2] step 3: composite key & collision audit", flush=True)
        con.execute("CREATE OR REPLACE TEMP TABLE audit_demo_ids AS SELECT TRIM(primaryid) AS primaryid, TRIM(caseid) AS caseid, source_quarter FROM audit_demo_dedup;")
        con.execute("CREATE OR REPLACE TEMP TABLE audit_demo_pids AS SELECT DISTINCT primaryid FROM audit_demo_ids;")
        con.execute("DROP TABLE audit_demo_raw;")
        con.execute("DROP TABLE audit_demo_dedup;")

        # Inspect source code line in multi_quarter_pipeline.py for join key verification
        mq_src = (ROOT / "src" / "pv_pipeline" / "multi_quarter_pipeline.py").read_text(encoding="utf-8")
        uses_composite_key = bool(re.search(r"TRIM\(t\.primaryid\)\s*=\s*m\.primaryid\s+AND\s+t\.source_quarter\s*=\s*m\.source_quarter", mq_src))

        collision_stats: dict[str, dict[str, int]] = {}
        child_diffs: dict[str, dict[str, int]] = {}
        for tbl in ("drug", "reac", "outc", "indi"):
            un = " UNION ALL ".join(
                f"SELECT TRIM(primaryid) AS primaryid, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / f'{tbl}.parquet')}')"
                for q in QUARTERS
            )
            row = con.execute(f"""
                SELECT
                    COUNT(CASE WHEN m_comp.primaryid IS NOT NULL THEN 1 END) AS n_comp,
                    COUNT(CASE WHEN m_pid.primaryid IS NOT NULL THEN 1 END) AS n_pid_only,
                    COUNT(DISTINCT CASE WHEN m_pid.primaryid IS NOT NULL AND m_comp.primaryid IS NULL THEN t.primaryid END) AS coll_pids
                FROM ({un}) t
                LEFT JOIN audit_demo_ids m_comp ON t.primaryid = m_comp.primaryid AND t.source_quarter = m_comp.source_quarter
                LEFT JOIN audit_demo_pids m_pid ON t.primaryid = m_pid.primaryid
            """).fetchone()
            n_comp, n_pid_only, coll_pids = int(row[0]), int(row[1]), int(row[2])
            collision_stats[tbl] = {
                "raw_cross_quarter_retained_pid_collisions": coll_pids,
                "matched_rows_composite_key": n_comp,
                "matched_rows_primaryid_only": n_pid_only,
                "extra_rows_if_primaryid_only": n_pid_only - n_comp,
            }
            child_diffs[tbl] = collision_stats[tbl]
            print(f"[p2]   collision {tbl}: extra={n_pid_only - n_comp}, coll_pids={coll_pids}", flush=True)

        any_child_collision = any(v["extra_rows_if_primaryid_only"] > 0 for v in collision_stats.values())
        record(
            "P2-11_pipeline_join_key_check",
            "linkage_integrity",
            "Verify multi_quarter_pipeline.py joins DRUG/REAC/OUTC/INDI on composite (primaryid, source_quarter) rather than primaryid alone",
            "PASS" if uses_composite_key else "FAIL",
            expected="composite (primaryid, source_quarter)",
            observed="composite (primaryid, source_quarter)" if uses_composite_key else "primaryid alone",
            notes=(
                f"raw_demo_cross_q_pid_collisions={cross_q_pid_collisions_raw}, "
                f"raw_demo_pid_diff_caseid={cross_q_pid_diff_caseid_raw}, "
                f"any_child_table_extra_rows_if_pid_only={any_child_collision}"
            ),
        )
        # Informational/audit check recording whether primaryid collisions actually exist across quarters
        record(
            "P2-12_primaryid_cross_quarter_collisions",
            "linkage_integrity",
            "Quantify cross-quarter primaryid collisions in raw DEMO and child tables (DRUG/REAC/OUTC/INDI)",
            "PASS",
            expected="documented",
            observed={
                "demo_raw_pids_in_multiple_quarters": cross_q_pid_collisions_raw,
                "demo_raw_pids_mapped_to_multiple_caseids": cross_q_pid_diff_caseid_raw,
                "child_tables": collision_stats,
            },
            notes=(
                "Even if primaryids repeat across quarters (FAERS re-issues/carries same primaryid or ties), "
                "composite (primaryid, source_quarter) prevents cross-quarter inflation of child records."
                if (cross_q_pid_collisions_raw > 0 or any_child_collision)
                else "No retained primaryid appears in multiple quarters in any child table; composite key and primaryid-only yield identical row counts."
            ),
        )

        # 5. Materialize cleaned DRUG, REAC, INDI using composite (primaryid, source_quarter)
        print("[p2] step 4: materializing filtered drug/reac/indi", flush=True)
        def _filtered_union(tbl: str, cols: str) -> str:
            u = " UNION ALL ".join(
                f"SELECT {cols}, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / f'{tbl}.parquet')}')"
                for q in QUARTERS
            )
            return f"({u}) t INNER JOIN audit_demo_ids m ON TRIM(t.primaryid)=m.primaryid AND t.source_quarter=m.source_quarter"

        norm_sql = _tki_case_sql("t.prod_ai", "t.drugname")
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE a_drug AS
            SELECT
                TRIM(t.primaryid) AS primaryid,
                TRIM(t.drug_seq) AS drug_seq,
                UPPER(TRIM(COALESCE(t.role_cod, ''))) AS role_cod,
                t.source_quarter,
                {norm_sql} AS tki_name
            FROM {_filtered_union('drug', 'primaryid, drug_seq, role_cod, prod_ai, drugname')}
            WHERE ({norm_sql}) IS NOT NULL;
        """)
        all_pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for pts in OUTCOME_PTS.values() for p in pts)
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE a_reac AS
            SELECT DISTINCT TRIM(t.primaryid) AS primaryid, UPPER(TRIM(COALESCE(t.pt, ''))) AS pt_upper
            FROM {_filtered_union('reac', 'primaryid, pt')}
            WHERE UPPER(TRIM(COALESCE(t.pt, ''))) IN ({all_pts_sql});
        """)
        con.execute(f"""
            CREATE OR REPLACE TEMP TABLE a_indi AS
            SELECT DISTINCT TRIM(t.primaryid) AS primaryid, TRIM(t.indi_drug_seq) AS indi_drug_seq,
                UPPER(TRIM(COALESCE(t.indi_pt, ''))) AS indi_pt_upper
            FROM {_filtered_union('indi', 'primaryid, indi_drug_seq, indi_pt')}
            WHERE REGEXP_MATCHES(UPPER(TRIM(COALESCE(t.indi_pt, ''))), '{CML_INDI_PAT}|{RCC_INDI_PAT}');
        """)

        # Also check primaryid-only effect on pooled_primary_ps_full_faers QT/HF/AOE broad if collisions exist
        pid_only_impact: dict[str, Any] = {"tested": any_child_collision, "differences_found": 0, "examples": []}
        if any_child_collision:
            def _pid_only_union(tbl: str, cols: str) -> str:
                u = " UNION ALL ".join(
                    f"SELECT {cols}, '{q}' AS source_quarter FROM read_parquet('{_p(PROCESSED_DIR / q.lower() / f'{tbl}.parquet')}')"
                    for q in QUARTERS
                )
                return f"({u}) t INNER JOIN (SELECT DISTINCT primaryid FROM audit_demo_ids) m ON TRIM(t.primaryid)=m.primaryid"

            con.execute(f"""
                CREATE OR REPLACE TEMP TABLE a_drug_po AS
                SELECT DISTINCT TRIM(t.primaryid) AS primaryid, {norm_sql} AS tki_name
                FROM {_pid_only_union('drug', 'primaryid, role_cod, prod_ai, drugname')}
                WHERE UPPER(TRIM(COALESCE(t.role_cod, ''))) = 'PS';
            """)
            con.execute(f"""
                CREATE OR REPLACE TEMP TABLE a_reac_po AS
                SELECT DISTINCT TRIM(t.primaryid) AS primaryid, UPPER(TRIM(COALESCE(t.pt, ''))) AS pt_upper
                FROM {_pid_only_union('reac', 'primaryid, pt')}
                WHERE t.pt IS NOT NULL AND TRIM(t.pt) <> '';
            """)
            for ok in ("primary_qt_tdp_broad", "secondary_heart_failure_broad", "secondary_arterial_occlusive_broad"):
                pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for p in OUTCOME_PTS[ok])
                ev_c = int(con.execute(f"SELECT COUNT(DISTINCT primaryid) FROM a_reac WHERE pt_upper IN ({pts_sql})").fetchone()[0])
                ev_p = int(con.execute(f"SELECT COUNT(DISTINCT primaryid) FROM a_reac_po WHERE pt_upper IN ({pts_sql})").fetchone()[0])
                if ev_c != ev_p:
                    pid_only_impact["differences_found"] += 1
                    pid_only_impact["examples"].append({"outcome": ok, "event_total_composite": ev_c, "event_total_pid_only": ev_p})
                for tki in ALL_8:
                    dr_c = int(con.execute("SELECT COUNT(DISTINCT primaryid) FROM a_drug WHERE role_cod='PS' AND tki_name=?", [tki]).fetchone()[0])
                    dr_p = int(con.execute("SELECT COUNT(DISTINCT primaryid) FROM a_drug_po WHERE tki_name=?", [tki]).fetchone()[0])
                    a_c = int(con.execute(f"SELECT COUNT(DISTINCT d.primaryid) FROM a_drug d INNER JOIN (SELECT DISTINCT primaryid FROM a_reac WHERE pt_upper IN ({pts_sql})) r ON d.primaryid=r.primaryid WHERE d.role_cod='PS' AND d.tki_name=?", [tki]).fetchone()[0])
                    a_p = int(con.execute(f"SELECT COUNT(DISTINCT d.primaryid) FROM a_drug_po d INNER JOIN (SELECT DISTINCT primaryid FROM a_reac_po WHERE pt_upper IN ({pts_sql})) r ON d.primaryid=r.primaryid WHERE d.tki_name=?", [tki]).fetchone()[0])
                    if (dr_c, a_c) != (dr_p, a_p):
                        pid_only_impact["differences_found"] += 1
                        pid_only_impact["examples"].append({
                            "outcome": ok, "drug": tki,
                            "ps_composite": dr_c, "ps_pid_only": dr_p,
                            "a_composite": a_c, "a_pid_only": a_p,
                        })
            con.execute("DROP TABLE a_drug_po; DROP TABLE a_reac_po;")

        record(
            "P2-13_pid_only_vs_composite_sensitivity",
            "linkage_integrity",
            "Sensitivity check of primaryid-only vs composite (primaryid, source_quarter) impact on core PS broad tables",
            "PASS",
            expected="quantified",
            observed=pid_only_impact,
        )

        # Check outcome total cases pooled vs multi_quarter_lineage.json
        outcome_mismatches = []
        observed_outcome_totals: dict[str, int] = {}
        for ok, pts in OUTCOME_PTS.items():
            pts_sql = ", ".join("'" + p.replace("'", "''") + "'" for p in pts)
            con.execute(f"CREATE OR REPLACE TEMP TABLE a_out_{ok} AS SELECT DISTINCT primaryid FROM a_reac WHERE pt_upper IN ({pts_sql});")
            cnt = int(con.execute(f"SELECT COUNT(*) FROM a_out_{ok}").fetchone()[0])
            observed_outcome_totals[ok] = cnt
            exp = lineage["outcome_total_cases_pooled"].get(ok)
            if cnt != exp:
                outcome_mismatches.append({"outcome_key": ok, "expected": exp, "observed": cnt})

        record(
            "P2-14_outcome_totals_pooled",
            "outcomes",
            "Pooled distinct case counts match multi_quarter_lineage.json across all 12 outcome definitions",
            "PASS" if not outcome_mismatches else "FAIL",
            expected=lineage["outcome_total_cases_pooled"],
            observed=observed_outcome_totals,
            notes="" if not outcome_mismatches else f"Mismatches: {outcome_mismatches}",
        )

        # Check PS cohort counts per TKI vs cohort_characteristics.json
        ps_count_mismatches = []
        ps_counts_obs: dict[str, int] = {}
        for tki in ALL_8:
            cnt = int(con.execute("SELECT COUNT(DISTINCT primaryid) FROM a_drug WHERE tki_name=? AND role_cod='PS'", [tki]).fetchone()[0])
            ps_counts_obs[tki] = cnt
            exp = cohort_ref["per_tki_ps"][tki]["ps_cases"]
            if cnt != exp:
                ps_count_mismatches.append({"drug": tki, "expected": exp, "observed": cnt})

        record(
            "P2-15_per_tki_ps_case_counts",
            "cohort",
            "Per-TKI PS case counts match cohort_characteristics.json for all 8 TKIs",
            "PASS" if not ps_count_mismatches else "FAIL",
            expected={k: cohort_ref["per_tki_ps"][k]["ps_cases"] for k in ALL_8},
            observed=ps_counts_obs,
            notes="" if not ps_count_mismatches else f"Mismatches: {ps_count_mismatches}",
        )

        # 6. Independently recalculate ALL 7 strata (every single row, 480 total rows!)
        ref_by_key: dict[tuple[str, str, str], dict[str, Any]] = {}
        ref_counts_by_stratum: dict[str, int] = {}
        for r in mq_results["results"]:
            ref_by_key[(r["analysis"], r["drug"], r["outcome_key"])] = r
            ref_counts_by_stratum[r["analysis"]] = ref_counts_by_stratum.get(r["analysis"], 0) + 1

        cml_sql = ", ".join(f"'{x}'" for x in CML_6)
        rcc_sql = ", ".join(f"'{x}'" for x in RCC_2)
        strata_specs = [
            ("pooled_primary_ps_full_faers", "SELECT primaryid FROM audit_demo_ids",
             "SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IS NOT NULL AND role_cod='PS'", ALL_8),
            ("pooled_sens_ps_ss_full_faers", "SELECT primaryid FROM audit_demo_ids",
             "SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IS NOT NULL AND role_cod IN ('PS','SS')", ALL_8),
            ("pooled_sens_ps_all8_tki", "SELECT DISTINCT primaryid FROM a_drug WHERE tki_name IS NOT NULL AND role_cod='PS'",
             "SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IS NOT NULL AND role_cod='PS'", ALL_8),
            ("pooled_sens_ps_cml_6tki", f"SELECT DISTINCT primaryid FROM a_drug WHERE tki_name IN ({cml_sql}) AND role_cod='PS'",
             f"SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IN ({cml_sql}) AND role_cod='PS'", CML_6),
            ("pooled_sens_ps_rcc_2tki", f"SELECT DISTINCT primaryid FROM a_drug WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'",
             f"SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'", RCC_2),
            ("pooled_sens_ps_cml_indi_restricted",
             f"SELECT DISTINCT d.primaryid FROM a_drug d INNER JOIN a_indi i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq WHERE d.tki_name IN ({cml_sql}) AND d.role_cod='PS' AND REGEXP_MATCHES(i.indi_pt_upper, '{CML_INDI_PAT}')",
             f"SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IN ({cml_sql}) AND role_cod='PS'", CML_6),
            ("pooled_sens_ps_rcc_indi_restricted",
             f"SELECT DISTINCT d.primaryid FROM a_drug d INNER JOIN a_indi i ON d.primaryid=i.primaryid AND d.drug_seq=i.indi_drug_seq WHERE d.tki_name IN ({rcc_sql}) AND d.role_cod='PS' AND REGEXP_MATCHES(i.indi_pt_upper, '{RCC_INDI_PAT}')",
             f"SELECT DISTINCT primaryid, tki_name FROM a_drug WHERE tki_name IN ({rcc_sql}) AND role_cod='PS'", RCC_2),
        ]

        float_fields = [
            "expected_count", "ror", "ror_ci_low", "ror_ci_high",
            "prr", "prr_ci_low", "prr_ci_high", "chi2_pearson", "chi2_p_value",
            "ror_ha", "ror_ha_ci_low", "ror_ha_ci_high",
            "prr_ha", "prr_ha_ci_low", "prr_ha_ci_high",
            "ic", "ic025", "ic975", "ic025_gamma_exact",
        ]
        exact_fields = ["a", "b", "c", "d", "n_total", "zero_cell", "sparse_cell", "ha_applied"]

        strata_summary: dict[str, Any] = {}
        primary_discrepancies: list[dict[str, Any]] = []
        all_discrepancies: list[dict[str, Any]] = []

        for s_id, coh_sql, exp_sql, drugs in strata_specs:
            con.execute(f"CREATE OR REPLACE TEMP TABLE sc AS {coh_sql};")
            con.execute(f"CREATE OR REPLACE TEMP TABLE se AS {exp_sql};")
            n_coh = int(con.execute("SELECT COUNT(*) FROM sc").fetchone()[0])
            expected_rows = len(drugs) * len(OUTCOME_PTS)
            matched_rows = 0
            s_disc: list[dict[str, Any]] = []
            sample_2x2: list[dict[str, Any]] = []

            dr_map = {
                r[0]: int(r[1])
                for r in con.execute(
                    "SELECT e.tki_name, COUNT(DISTINCT c.primaryid) FROM sc c INNER JOIN se e ON c.primaryid=e.primaryid GROUP BY 1"
                ).fetchall()
            }
            for ok in OUTCOME_PTS:
                n_ev = int(con.execute(f"SELECT COUNT(*) FROM sc c INNER JOIN a_out_{ok} o ON c.primaryid=o.primaryid").fetchone()[0])
                a_map = {
                    r[0]: int(r[1])
                    for r in con.execute(
                        f"SELECT e.tki_name, COUNT(DISTINCT c.primaryid) FROM sc c INNER JOIN se e ON c.primaryid=e.primaryid INNER JOIN a_out_{ok} o ON c.primaryid=o.primaryid GROUP BY 1"
                    ).fetchall()
                }
                for d_lbl in drugs:
                    n_dr = dr_map.get(d_lbl, 0)
                    a = a_map.get(d_lbl, 0)
                    b = n_dr - a
                    c = n_ev - a
                    d = n_coh - n_dr - n_ev + a
                    calc = _calc_stats(a, b, c, d)

                    ref = ref_by_key.get((s_id, d_lbl, ok))
                    if ref is None:
                        s_disc.append({"analysis": s_id, "drug": d_lbl, "outcome_key": ok, "error": "missing_in_reference"})
                        continue
                    row_errs = {}
                    for f in exact_fields:
                        if calc[f] != ref[f]:
                            row_errs[f] = {"expected": ref[f], "observed": calc[f]}
                    for f in float_fields:
                        if not _close(calc[f], ref[f], rtol=1e-9, atol=1e-12):
                            row_errs[f] = {"expected": ref[f], "observed": calc[f]}
                    if row_errs:
                        rec = {"analysis": s_id, "drug": d_lbl, "outcome_key": ok, "field_mismatches": row_errs}
                        s_disc.append(rec)
                        all_discrepancies.append(rec)
                        if s_id == "pooled_primary_ps_full_faers":
                            primary_discrepancies.append(rec)
                    else:
                        matched_rows += 1

                    if ok == "primary_qt_tdp_broad":
                        sample_2x2.append({"drug": d_lbl, "a": a, "b": b, "c": c, "d": d, "n_total": n_coh})

            strata_summary[s_id] = {
                "cohort_n_total": n_coh,
                "reference_row_count": ref_counts_by_stratum.get(s_id, 0),
                "expected_row_count": expected_rows,
                "exact_matched_rows": matched_rows,
                "mismatched_rows": len(s_disc),
                "sample_qt_tdp_broad_2x2": sample_2x2,
            }
            record(
                f"P2-stratum_{s_id}",
                "contingency_and_stats",
                f"Stratum {s_id}: row count, cohort N, and every 2x2 cell/stat match multi_quarter_results.json",
                "PASS" if (ref_counts_by_stratum.get(s_id, 0) == expected_rows and len(s_disc) == 0) else "FAIL",
                expected={"rows": expected_rows, "mismatches": 0},
                observed={"rows": ref_counts_by_stratum.get(s_id, 0), "cohort_n_total": n_coh, "matched": matched_rows, "mismatches": len(s_disc)},
                notes="" if not s_disc else json.dumps(s_disc[:5]),
            )

        # Explicitly verify total rows across all 7 strata
        total_ref_rows = len(mq_results["results"])
        total_expected_rows = sum(len(s[3]) * len(OUTCOME_PTS) for s in strata_specs)
        record(
            "P2-16_total_result_rows_all_7_strata",
            "contingency_and_stats",
            "Total rows across all 7 strata match independent recalculation with zero discrepancies",
            "PASS" if (total_ref_rows == total_expected_rows and len(all_discrepancies) == 0) else "FAIL",
            expected={"total_rows": total_expected_rows, "primary_discrepancies": 0, "all_discrepancies": 0},
            observed={"total_rows": total_ref_rows, "primary_discrepancies": len(primary_discrepancies), "all_discrepancies": len(all_discrepancies)},
        )

        # Check multi-quarter drug exposure overlap (cases with >1 TKI as PS) & drug_norm prod_ai coverage
        print("[p2] step 5: checking multi-TKI overlap and unmatched prod_ai (single pass)", flush=True)
        multi_tki_ps = int(con.execute(
            "SELECT COUNT(*) FROM (SELECT primaryid, COUNT(DISTINCT tki_name) AS nt FROM a_drug WHERE tki_name IS NOT NULL AND role_cod='PS' GROUP BY 1 HAVING COUNT(DISTINCT tki_name) > 1)"
        ).fetchone()[0])
        # Single-pass scan for uncaptured salt/brand variants containing canonical INN substring in prod_ai
        like_clause = " OR ".join(f"UPPER(TRIM(COALESCE(t.prod_ai, ''))) LIKE '%{tki}%'" for tki in ALL_8)
        unmatched_rows = con.execute(
            f"SELECT UPPER(TRIM(COALESCE(t.prod_ai, ''))) AS ai, COUNT(DISTINCT TRIM(t.primaryid)) AS n_cases "
            f"FROM {_filtered_union('drug', 'primaryid, role_cod, prod_ai, drugname')} "
            f"WHERE UPPER(TRIM(COALESCE(t.role_cod, ''))) = 'PS' "
            f"AND ({like_clause}) "
            f"AND ({norm_sql}) IS NULL "
            f"GROUP BY 1 ORDER BY 2 DESC"
        ).fetchall()
        potential_missed: dict[str, list[dict[str, Any]]] = {}
        for ai, cnt in unmatched_rows:
            for tki in ALL_8:
                if tki in ai:
                    lst = potential_missed.setdefault(tki, [])
                    if len(lst) < 10:
                        lst.append({"prod_ai": ai, "ps_cases": int(cnt)})

        record(
            "P2-17_ps_exposure_overlap_and_unmatched_prod_ai",
            "data_quality_note",
            "Check cases with multiple TKI PS drugs and any uncaptured prod_ai strings containing a canonical TKI name",
            "PASS",
            expected="documented",
            observed={
                "cases_with_multiple_tki_as_ps": multi_tki_ps,
                "unmatched_ps_prod_ai_containing_tki_substring": potential_missed,
            },
            notes="Combination products or unmapped strings containing TKI INN substring are documented for transparency; exact synonym dictionary matches Protocol.",
        )

        summary_counts = {"PASS": 0, "FAIL": 0, "NOT VERIFIED": 0}
        for chk in checks:
            summary_counts[chk["status"]] += 1

        report = {
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "phase": "Phase 2 — Critical Data Audit",
            "independent_sql": True,
            "imports_pipeline_code": False,
            "quarters_audited": QUARTERS,
            "checks_summary": summary_counts,
            "dedup_4224973_reproduced_exactly": (dedup_total == 4224973),
            "quarterly_raw_row_counts": quarterly_raw_counts,
            "deduplication_reconciliation": {
                "raw_deleted_rows_sum": del_raw_rows,
                "deleted_all_distinct_caseids": del_distinct,
                "raw_demo_rows_sum": raw_demo_total,
                "demo_rows_excluded_by_deleted": matched_deleted,
                "cross_quarter_duplicates_removed": dup_removed,
                "dedup_demo_rows": dedup_total,
                "dedup_distinct_caseids": dedup_distinct_caseid,
                "dedup_distinct_primaryids": dedup_distinct_pid,
                "retained_caseids_in_deleted_union": retained_in_deleted,
                "null_or_blank_caseid_raw": null_caseid_raw,
                "null_or_blank_primaryid_raw": null_pid_raw,
                "within_quarter_primaryid_dups": within_q_pid_dups,
                "within_quarter_caseid_dups": within_q_caseid_dups,
                "top_rank_ties_broken_by_source_quarter": tie_groups,
                "stored_pooled_parquet_symmetric_diff": sym_diff,
            },
            "primaryid_collision_audit": {
                "pipeline_uses_composite_primaryid_source_quarter": uses_composite_key,
                "raw_demo_primaryids_in_multiple_quarters": cross_q_pid_collisions_raw,
                "raw_demo_primaryids_mapped_to_multiple_caseids": cross_q_pid_diff_caseid_raw,
                "child_tables": collision_stats,
                "pid_only_sensitivity_core_ps_broad": pid_only_impact,
            },
            "strata_summary": strata_summary,
            "primary_discrepancies": primary_discrepancies,
            "all_discrepancies": all_discrepancies,
            "checks": checks,
        }
        OUT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"[phase2_done] checks={summary_counts} dedup={dedup_total} all_disc={len(all_discrepancies)}")
    finally:
        con.close()


if __name__ == "__main__":
    main()
