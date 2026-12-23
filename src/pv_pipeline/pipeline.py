"""End-to-end Milestone 1 FAERS 2026Q3 single-quarter pilot pipeline."""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb

from pv_pipeline.download import DEFAULT_QUARTER, DEFAULT_URL
from pv_pipeline.ingest import deduplicate_demo, ingest_tables_to_parquet
from pv_pipeline.normalize import (
    OUTCOME_PTS,
    TKI_SYNONYMS,
    build_drug_normalization_case_sql,
)
from pv_pipeline.stats import compute_disproportionality
from verification_harness.integrity import collect_software_versions, sha256_file

ROOT = Path(__file__).resolve().parents[2]
RAW_ZIP = ROOT / "data" / "raw" / f"faers_ascii_{DEFAULT_QUARTER}.zip"
EXTRACT_DIR = ROOT / "data" / "raw" / DEFAULT_QUARTER
PARQUET_DIR = ROOT / "data" / "processed" / DEFAULT_QUARTER
ARTIFACTS_DIR = ROOT / "artifacts"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _sql_p(path: Path) -> str:
    return path.resolve().as_posix().replace("'", "''")


def run_pilot_pipeline(
    quarter: str = DEFAULT_QUARTER,
    source_url: str = DEFAULT_URL,
    raw_zip: Path = RAW_ZIP,
    extract_dir: Path = EXTRACT_DIR,
    parquet_dir: Path = PARQUET_DIR,
    artifacts_dir: Path = ARTIFACTS_DIR,
) -> dict[str, Any]:
    """Run ingestion (if needed), deduplication, normalization, diagnostics, and 2x2 stats."""
    # Ensure extraction manifest exists and every extracted file is hashed
    extraction_manifest_path = extract_dir / "_extraction_manifest.json"
    if not extraction_manifest_path.is_file():
        raise FileNotFoundError(
            f"Missing {extraction_manifest_path}; run `python -m pv_pipeline.download` first."
        )
    extracted_files = json.loads(extraction_manifest_path.read_text(encoding="utf-8"))

    # Ingest to ZSTD Parquet & deduplicate (re-run deterministically for verified lineage)
    parquet_summary = ingest_tables_to_parquet(extract_dir, parquet_dir)
    dedup_summary = deduplicate_demo(parquet_dir)

    con = duckdb.connect()
    try:
        demo_d = _sql_p(parquet_dir / "demo_dedup.parquet")
        drug_p = _sql_p(parquet_dir / "drug.parquet")
        reac_p = _sql_p(parquet_dir / "reac.parquet")
        indi_p = _sql_p(parquet_dir / "indi.parquet")

        norm_sql = build_drug_normalization_case_sql("d.prod_ai", "d.drugname")

        # Build deduplicated case-level drug exposure table with role flags
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE demo_ids AS
            SELECT TRIM(primaryid) AS primaryid, TRIM(caseid) AS caseid
            FROM read_parquet('{demo_d}');
            """
        )
        n_all_cases = int(con.execute("SELECT COUNT(*) FROM demo_ids").fetchone()[0])

        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE drug_norm AS
            SELECT
                TRIM(d.primaryid) AS primaryid,
                TRIM(d.drug_seq) AS drug_seq,
                UPPER(TRIM(COALESCE(d.role_cod, ''))) AS role_cod,
                d.prod_ai,
                d.drugname,
                CASE WHEN NULLIF(TRIM(COALESCE(d.prod_ai, '')), '') IS NULL THEN 1 ELSE 0 END AS prod_ai_missing,
                CASE WHEN NULLIF(TRIM(COALESCE(d.drugname, '')), '') IS NULL THEN 1 ELSE 0 END AS drugname_missing,
                {norm_sql} AS tki_name
            FROM read_parquet('{drug_p}') d
            INNER JOIN demo_ids m ON TRIM(d.primaryid) = m.primaryid;
            """
        )

        # Missing-data and role_cod diagnostics across deduplicated quarter
        total_drug_rows = int(con.execute("SELECT COUNT(*) FROM drug_norm").fetchone()[0])
        prod_ai_missing_rows = int(con.execute("SELECT SUM(prod_ai_missing) FROM drug_norm").fetchone()[0])
        drugname_missing_rows = int(con.execute("SELECT SUM(drugname_missing) FROM drug_norm").fetchone()[0])
        tki_fallback_rows = int(
            con.execute(
                "SELECT COUNT(*) FROM drug_norm WHERE tki_name IS NOT NULL AND prod_ai_missing = 1"
            ).fetchone()[0]
        )
        role_dist = {
            (r[0] or "MISSING"): int(r[1])
            for r in con.execute(
                "SELECT role_cod, COUNT(*) FROM drug_norm GROUP BY 1 ORDER BY 2 DESC"
            ).fetchall()
        }
        tki_role_dist = {}
        for tki in TKI_SYNONYMS:
            rows = con.execute(
                "SELECT role_cod, COUNT(DISTINCT primaryid) FROM drug_norm WHERE tki_name = ? GROUP BY 1 ORDER BY 2 DESC",
                [tki],
            ).fetchall()
            tki_role_dist[tki] = {(r[0] or "MISSING"): int(r[1]) for r in rows}

        # Indication completeness per TKI (PS drug records joined to INDI by primaryid + drug_seq)
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE indi_clean AS
            SELECT
                TRIM(i.primaryid) AS primaryid,
                TRIM(i.indi_drug_seq) AS indi_drug_seq,
                UPPER(TRIM(COALESCE(i.indi_pt, ''))) AS indi_pt_upper,
                TRIM(COALESCE(i.indi_pt, '')) AS indi_pt
            FROM read_parquet('{indi_p}') i
            INNER JOIN demo_ids m ON TRIM(i.primaryid) = m.primaryid;
            """
        )

        indication_diagnostics: dict[str, Any] = {}
        for tki in TKI_SYNONYMS:
            ps_cases = int(
                con.execute(
                    "SELECT COUNT(DISTINCT primaryid) FROM drug_norm WHERE tki_name = ? AND role_cod = 'PS'",
                    [tki],
                ).fetchone()[0]
            )
            with_indi = int(
                con.execute(
                    """
                    SELECT COUNT(DISTINCT d.primaryid)
                    FROM drug_norm d
                    INNER JOIN indi_clean i
                      ON d.primaryid = i.primaryid AND d.drug_seq = i.indi_drug_seq
                    WHERE d.tki_name = ? AND d.role_cod = 'PS'
                      AND i.indi_pt_upper NOT IN ('', 'PRODUCT USED FOR UNKNOWN INDICATION')
                    """,
                    [tki],
                ).fetchone()[0]
            )
            unknown_indi = int(
                con.execute(
                    """
                    SELECT COUNT(DISTINCT d.primaryid)
                    FROM drug_norm d
                    INNER JOIN indi_clean i
                      ON d.primaryid = i.primaryid AND d.drug_seq = i.indi_drug_seq
                    WHERE d.tki_name = ? AND d.role_cod = 'PS'
                      AND i.indi_pt_upper = 'PRODUCT USED FOR UNKNOWN INDICATION'
                    """,
                    [tki],
                ).fetchone()[0]
            )
            top_indis = [
                {"indi_pt": r[0], "cases": int(r[1])}
                for r in con.execute(
                    """
                    SELECT i.indi_pt, COUNT(DISTINCT d.primaryid) AS n
                    FROM drug_norm d
                    INNER JOIN indi_clean i
                      ON d.primaryid = i.primaryid AND d.drug_seq = i.indi_drug_seq
                    WHERE d.tki_name = ? AND d.role_cod = 'PS' AND i.indi_pt <> ''
                    GROUP BY 1
                    ORDER BY n DESC
                    LIMIT 8
                    """,
                    [tki],
                ).fetchall()
            ]
            indication_diagnostics[tki] = {
                "ps_cases": ps_cases,
                "cases_with_known_indication": with_indi,
                "cases_with_unknown_indication_label": unknown_indi,
                "cases_missing_indication_row": ps_cases - with_indi - unknown_indi if ps_cases >= with_indi + unknown_indi else 0,
                "known_indication_pct": round(100.0 * with_indi / ps_cases, 2) if ps_cases > 0 else 0.0,
                "top_indications": top_indis,
            }

        # Deduplicated REAC table
        con.execute(
            f"""
            CREATE OR REPLACE TEMP TABLE reac_clean AS
            SELECT DISTINCT TRIM(r.primaryid) AS primaryid, UPPER(TRIM(COALESCE(r.pt, ''))) AS pt_upper
            FROM read_parquet('{reac_p}') r
            INNER JOIN demo_ids m ON TRIM(r.primaryid) = m.primaryid
            WHERE r.pt IS NOT NULL AND TRIM(r.pt) <> '';
            """
        )
        reac_missing_cases = n_all_cases - int(
            con.execute("SELECT COUNT(DISTINCT primaryid) FROM reac_clean").fetchone()[0]
        )

        # Build case-set table for each outcome
        outcome_case_counts: dict[str, int] = {}
        for out_key, spec in OUTCOME_PTS.items():
            pts_list = ", ".join("'" + p.replace("'", "''") + "'" for p in spec["pts"])  # type: ignore[index]
            tbl_name = f"out_{out_key}"
            con.execute(
                f"""
                CREATE OR REPLACE TEMP TABLE {tbl_name} AS
                SELECT DISTINCT primaryid
                FROM reac_clean
                WHERE pt_upper IN ({pts_list});
                """
            )
            outcome_case_counts[out_key] = int(
                con.execute(f"SELECT COUNT(*) FROM {tbl_name}").fetchone()[0]
            )

        # Helper to compute all drug x outcome 2x2 tables for a given analysis cohort
        results: list[dict[str, Any]] = []

        def run_analysis(
            analysis_id: str,
            description: str,
            cohort_sql: str,
            drug_exp_sql: str,
            drugs_to_run: list[str],
        ) -> None:
            con.execute(f"CREATE OR REPLACE TEMP TABLE cohort AS {cohort_sql};")
            con.execute(f"CREATE OR REPLACE TEMP TABLE drug_exp AS {drug_exp_sql};")
            n_cohort = int(con.execute("SELECT COUNT(*) FROM cohort").fetchone()[0])

            for out_key, spec in OUTCOME_PTS.items():
                tbl_name = f"out_{out_key}"
                n_event = int(
                    con.execute(
                        f"SELECT COUNT(*) FROM cohort c INNER JOIN {tbl_name} o ON c.primaryid = o.primaryid"
                    ).fetchone()[0]
                )

                for drug_label in drugs_to_run:
                    if drug_label == "ALL_TKIS":
                        n_drug = int(
                            con.execute(
                                "SELECT COUNT(DISTINCT c.primaryid) FROM cohort c INNER JOIN drug_exp e ON c.primaryid = e.primaryid"
                            ).fetchone()[0]
                        )
                        a = int(
                            con.execute(
                                f"""
                                SELECT COUNT(DISTINCT c.primaryid)
                                FROM cohort c
                                INNER JOIN drug_exp e ON c.primaryid = e.primaryid
                                INNER JOIN {tbl_name} o ON c.primaryid = o.primaryid
                                """
                            ).fetchone()[0]
                        )
                    else:
                        n_drug = int(
                            con.execute(
                                "SELECT COUNT(DISTINCT c.primaryid) FROM cohort c INNER JOIN drug_exp e ON c.primaryid = e.primaryid WHERE e.tki_name = ?",
                                [drug_label],
                            ).fetchone()[0]
                        )
                        a = int(
                            con.execute(
                                f"""
                                SELECT COUNT(DISTINCT c.primaryid)
                                FROM cohort c
                                INNER JOIN drug_exp e ON c.primaryid = e.primaryid
                                INNER JOIN {tbl_name} o ON c.primaryid = o.primaryid
                                WHERE e.tki_name = ?
                                """,
                                [drug_label],
                            ).fetchone()[0]
                        )

                    b = n_drug - a
                    c = n_event - a
                    d = n_cohort - n_drug - n_event + a
                    stat = compute_disproportionality(a, b, c, d)
                    row = {
                        "analysis": analysis_id,
                        "analysis_description": description,
                        "quarter": quarter.upper(),
                        "drug": drug_label,
                        "outcome_key": out_key,
                        "outcome_label": spec["label"],
                        "outcome_domain": spec["domain"],
                        "is_smq": False,
                        **stat.to_dict(),
                    }
                    results.append(row)

        all_drug_labels = list(TKI_SYNONYMS.keys()) + ["ALL_TKIS"]

        # 1. Primary analysis: PS only, full deduplicated FAERS 2026Q3
        run_analysis(
            analysis_id="primary_ps_full_faers",
            description="Primary Suspect (PS) drugs only against full deduplicated FAERS 2026Q3 background",
            cohort_sql="SELECT primaryid FROM demo_ids",
            drug_exp_sql="SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod = 'PS'",
            drugs_to_run=all_drug_labels,
        )

        # 2. Sensitivity 1: PS + SS, full deduplicated FAERS 2026Q3
        run_analysis(
            analysis_id="sens_ps_ss_full_faers",
            description="Primary + Secondary Suspect (PS+SS) drugs against full deduplicated FAERS 2026Q3 background",
            cohort_sql="SELECT primaryid FROM demo_ids",
            drug_exp_sql="SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod IN ('PS', 'SS')",
            drugs_to_run=all_drug_labels,
        )

        # 3. Sensitivity 2: Within-class TKI comparator (PS only; each TKI vs. the other 3 TKIs)
        run_analysis(
            analysis_id="sens_ps_within_class_tki",
            description="Within-class TKI comparator (PS only; cases with >=1 of the 4 BCR-ABL1 TKIs)",
            cohort_sql="SELECT DISTINCT primaryid FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod = 'PS'",
            drug_exp_sql="SELECT DISTINCT primaryid, tki_name FROM drug_norm WHERE tki_name IS NOT NULL AND role_cod = 'PS'",
            drugs_to_run=list(TKI_SYNONYMS.keys()),
        )

        # Diagnostics summary
        diagnostics = {
            "total_dedup_cases": n_all_cases,
            "cases_missing_reac_pt": reac_missing_cases,
            "total_drug_rows_in_dedup_cases": total_drug_rows,
            "prod_ai_missing_drug_rows": prod_ai_missing_rows,
            "prod_ai_missing_pct": round(100.0 * prod_ai_missing_rows / total_drug_rows, 2) if total_drug_rows else 0.0,
            "drugname_missing_drug_rows": drugname_missing_rows,
            "tki_rows_matched_via_drugname_fallback": tki_fallback_rows,
            "role_cod_distribution_all_drug_rows": role_dist,
            "tki_unique_cases_by_role": tki_role_dist,
            "indication_completeness_ps": indication_diagnostics,
            "outcome_total_cases_in_quarter": outcome_case_counts,
        }
    finally:
        con.close()

    generated_utc = utc_now()
    sw_versions = collect_software_versions()

    # Write artifacts/input_lineage.json
    lineage = {
        "generated_utc": generated_utc,
        "quarter": quarter.upper(),
        "source_url": source_url,
        "archive_path": str(raw_zip),
        "archive_size_bytes": raw_zip.stat().st_size,
        "archive_sha256": sha256_file(raw_zip),
        "extracted_files": extracted_files,
        "parquet_tables": parquet_summary,
        "deduplication": dedup_summary,
        "software_version": sw_versions,
        "tki_synonyms": {k: list(v) for k, v in TKI_SYNONYMS.items()},
        "outcome_pts_curated_non_smq": {
            k: {"label": v["label"], "domain": v["domain"], "is_smq": False, "pts": list(v["pts"])}  # type: ignore[arg-type]
            for k, v in OUTCOME_PTS.items()
        },
        "indication_sensitivity_note": (
            "Indication-restricted active-comparator analysis deferred to Milestone 2 "
            "pending multi-quarter counts; single-quarter indication completeness and top "
            "indications are reported explicitly in pilot_results.json and pilot_report.md."
        ),
    }

    artifacts_dir.mkdir(parents=True, exist_ok=True)
    lineage_path = artifacts_dir / "input_lineage.json"
    lineage_path.write_text(json.dumps(lineage, indent=2), encoding="utf-8")

    # Write artifacts/pilot_results.json
    results_payload = {
        "generated_utc": generated_utc,
        "quarter": quarter.upper(),
        "disclaimer": (
            "FAERS disproportionality metrics represent spontaneous reporting associations "
            "only. They do NOT establish incidence, clinical relative risk, or causality. "
            "Outcome groupings are investigator-curated MedDRA PT lists, not SMQs."
        ),
        "software_version": sw_versions,
        "diagnostics": diagnostics,
        "results": results,
    }
    results_json_path = artifacts_dir / "pilot_results.json"
    results_json_path.write_text(json.dumps(results_payload, indent=2), encoding="utf-8")

    # Write artifacts/pilot_results.csv
    results_csv_path = artifacts_dir / "pilot_results.csv"
    if results:
        with results_csv_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
            writer.writeheader()
            writer.writerows(results)

    print(f"Wrote {lineage_path}", flush=True)
    print(f"Wrote {results_json_path} ({len(results)} rows)", flush=True)
    print(f"Wrote {results_csv_path}", flush=True)
    return results_payload


if __name__ == "__main__":
    run_pilot_pipeline()
