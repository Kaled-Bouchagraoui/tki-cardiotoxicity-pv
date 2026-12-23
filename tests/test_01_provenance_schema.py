"""Test Group 1: Input schemas, data provenance, and SHA-256 integrity."""

from __future__ import annotations

import json
from pathlib import Path

import duckdb

from verification_harness.integrity import verify_sha256

ROOT = Path(__file__).resolve().parents[1]
PREFLIGHT_PATH = ROOT / "artifacts" / "preflight_report.json"
LINEAGE_PATH = ROOT / "artifacts" / "input_lineage.json"


def test_preflight_report_and_dual_route_separation(record_verification) -> None:
    assert PREFLIGHT_PATH.is_file(), f"Missing {PREFLIGHT_PATH}"
    report = json.loads(PREFLIGHT_PATH.read_text(encoding="utf-8"))

    assert report["faers"]["ok"] is True
    assert report["faers"]["latest_quarter_head"]["status_code"] == 200

    # Route A kinases must be KLIFS-eligible and have AFDB v6 verified
    for kinase in ("ABL1", "KDR"):
        entry = report["structures"]["route_a_kinases"][kinase]
        assert entry["klifs_eligible"] is True
        assert entry["klifs"]["ok"] is True
        assert entry["alphafold_db"]["latest_version"] == 6

    # Route B hERG/KCNH2 must explicitly NOT be routed through KLIFS
    herg = report["structures"]["route_b_herg_non_kinase"]["KCNH2"]
    assert herg["klifs_eligible"] is False
    assert herg["alphafold_db"]["latest_version"] == 6

    record_verification(
        test_group="Group 1: Provenance, Schema & SHA-256 Integrity",
        expected="FAERS HTTP 200; Route A KLIFS=True & AFDB v6; Route B hERG KLIFS=False & AFDB v6",
        actual=f"FAERS={report['faers']['latest_quarter_head']['quarter']}, ABL1/KDR KLIFS ok, KCNH2 KLIFS=False",
    )


def test_input_lineage_manifest_completeness(record_verification) -> None:
    assert LINEAGE_PATH.is_file(), f"Missing {LINEAGE_PATH}"
    lineage = json.loads(LINEAGE_PATH.read_text(encoding="utf-8"))

    required_keys = [
        "generated_utc",
        "quarter",
        "source_url",
        "archive_path",
        "archive_sha256",
        "archive_size_bytes",
        "extracted_files",
        "parquet_tables",
        "deduplication",
        "software_version",
    ]
    missing = [k for k in required_keys if k not in lineage]
    assert not missing, f"Lineage manifest missing keys: {missing}"
    assert len(lineage["archive_sha256"]) == 64
    assert lineage["deduplication"]["dedup_demo_rows"] > 0

    record_verification(
        test_group="Group 1: Provenance, Schema & SHA-256 Integrity",
        expected=f"All {len(required_keys)} required lineage keys present and non-empty",
        actual=f"quarter={lineage['quarter']}, dedup_demo_rows={lineage['deduplication']['dedup_demo_rows']}",
    )


def test_raw_archive_and_extracted_files_sha256_integrity(record_verification) -> None:
    assert LINEAGE_PATH.is_file(), f"Missing {LINEAGE_PATH}"
    lineage = json.loads(LINEAGE_PATH.read_text(encoding="utf-8"))

    archive_path = Path(lineage["archive_path"])
    verify_sha256(archive_path, lineage["archive_sha256"])

    verified_count = 0
    for fentry in lineage["extracted_files"]:
        fpath = Path(fentry["local_path"])
        verify_sha256(fpath, fentry["sha256"])
        verified_count += 1

    assert verified_count > 0
    record_verification(
        test_group="Group 1: Provenance, Schema & SHA-256 Integrity",
        expected="Archive + all extracted files pass SHA-256 verification",
        actual=f"archive + {verified_count} extracted files verified",
    )


def test_processed_parquet_schemas_and_row_counts(record_verification) -> None:
    assert LINEAGE_PATH.is_file(), f"Missing {LINEAGE_PATH}"
    lineage = json.loads(LINEAGE_PATH.read_text(encoding="utf-8"))

    expected_required_cols = {
        "demo": ["primaryid", "caseid", "caseversion", "fda_dt"],
        "drug": ["primaryid", "caseid", "role_cod", "drugname", "prod_ai"],
        "reac": ["primaryid", "caseid", "pt"],
        "indi": ["primaryid", "caseid", "indi_pt"],
        "outc": ["primaryid", "caseid", "outc_cod"],
        "deleted": ["caseid"],
    }

    con = duckdb.connect()
    checked = []
    for table_key, req_cols in expected_required_cols.items():
        info = lineage["parquet_tables"][table_key]
        pq_path = Path(info["parquet_path"])
        assert pq_path.is_file(), f"Missing Parquet file: {pq_path}"
        cols = [
            row[0].lower()
            for row in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{pq_path.as_posix()}')").fetchall()
        ]
        missing = [c for c in req_cols if c.lower() not in cols]
        assert not missing, f"Parquet {table_key} missing required cols: {missing}"
        row_count = int(
            con.execute(f"SELECT COUNT(*) FROM read_parquet('{pq_path.as_posix()}')").fetchone()[0]
        )
        assert row_count == int(info["row_count"]), (
            f"Row count mismatch for {table_key}: parquet={row_count} lineage={info['row_count']}"
        )
        checked.append(f"{table_key}={row_count}")
    con.close()

    record_verification(
        test_group="Group 1: Provenance, Schema & SHA-256 Integrity",
        expected="All 6 processed Parquet tables match lineage row counts and required columns",
        actual=", ".join(checked),
    )


def test_source_register_csv_valid(record_verification) -> None:
    import csv

    reg_path = ROOT / "docs" / "source_register.csv"
    assert reg_path.is_file()
    with reg_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    assert len(rows) >= 51
    bad_rows = [i + 1 for i, r in enumerate(rows) if len(r) != 9]
    assert not bad_rows, f"Malformed CSV lines in source_register.csv: {bad_rows}"
    record_verification(
        test_group="Group 1: Provenance, Schema & SHA-256 Integrity",
        expected="All rows in docs/source_register.csv have exactly 9 columns",
        actual=f"{len(rows)} valid 9-column rows",
    )
