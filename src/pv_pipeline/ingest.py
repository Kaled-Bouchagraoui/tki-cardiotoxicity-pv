"""FAERS ASCII streaming ingestion (PyArrow -> ZSTD Parquet) and DuckDB FDA deduplication.

Note: PyArrow CSV streaming (`quote_char=False, escape_char=False`) is used for raw
FAERS ASCII parsing after confirming DuckDB 2.0.1 `read_csv` with empty quote/escape
options stalled on Windows against DEMO26Q3.txt. DuckDB executes all downstream
deduplication, joins, and contingency-table aggregations directly over Parquet.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import duckdb
import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

from verification_harness.integrity import (
    SchemaValidationError,
    count_lines,
    validate_required_columns,
)

REQUIRED_COLUMNS: dict[str, list[str]] = {
    "demo": ["primaryid", "caseid", "caseversion", "fda_dt"],
    "drug": ["primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai"],
    "reac": ["primaryid", "caseid", "pt"],
    "outc": ["primaryid", "caseid", "outc_cod"],
    "indi": ["primaryid", "caseid", "indi_drug_seq", "indi_pt"],
}

FILE_PREFIXES: dict[str, str] = {
    "demo": "DEMO",
    "drug": "DRUG",
    "reac": "REAC",
    "outc": "OUTC",
    "indi": "INDI",
    "deleted": "DELETE",
}


def discover_faers_tables(extract_dir: Path) -> dict[str, Path]:
    """Dynamically locate extracted FAERS ASCII table files (fail-closed if missing)."""
    txt_files = sorted(extract_dir.rglob("*.txt"))
    found: dict[str, Path] = {}
    for key, prefix in FILE_PREFIXES.items():
        matches = [p for p in txt_files if p.name.upper().startswith(prefix) and p.suffix.lower() == ".txt"]
        if len(matches) != 1:
            raise FileNotFoundError(
                f"Expected exactly 1 file matching prefix '{prefix}' in {extract_dir}, "
                f"found {len(matches)}: {[str(m) for m in matches]}"
            )
        found[key] = matches[0]
    return found


def _read_header(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return [col.strip() for col in fh.readline().rstrip("\r\n").split("$")]


def _sql_quote_path(path: Path) -> str:
    return path.resolve().as_posix().replace("'", "''")


def _stream_csv_to_parquet(src: Path, dst: Path, header_cols: list[str]) -> int:
    """Stream a `$`-delimited FAERS ASCII file to ZSTD-compressed Parquet using PyArrow."""
    read_opts = pacsv.ReadOptions(use_threads=True, block_size=16 * 1024 * 1024)
    parse_opts = pacsv.ParseOptions(delimiter="$", quote_char=False, escape_char=False)
    conv_opts = pacsv.ConvertOptions(
        column_types={c: pa.string() for c in header_cols},
        strings_can_be_null=True,
        null_values=[""],
    )
    row_count = 0
    writer: pq.ParquetWriter | None = None
    try:
        with pacsv.open_csv(
            src,
            read_options=read_opts,
            parse_options=parse_opts,
            convert_options=conv_opts,
        ) as reader:
            for batch in reader:
                if writer is None:
                    writer = pq.ParquetWriter(dst, batch.schema, compression="zstd")
                writer.write_batch(batch)
                row_count += batch.num_rows
    finally:
        if writer is not None:
            writer.close()
    return row_count


def ingest_tables_to_parquet(
    extract_dir: Path,
    parquet_dir: Path,
) -> dict[str, dict[str, Any]]:
    """Convert raw FAERS ASCII tables to ZSTD Parquet with strict row reconciliation."""
    tables = discover_faers_tables(extract_dir)
    parquet_dir.mkdir(parents=True, exist_ok=True)
    summary: dict[str, dict[str, Any]] = {}

    for key in ("demo", "drug", "reac", "outc", "indi"):
        src = tables[key]
        header_cols = _read_header(src)
        validate_required_columns(header_cols, REQUIRED_COLUMNS[key], table_name=src.name)

        raw_lines = count_lines(src)
        expected_data_rows = raw_lines - 1
        dst = parquet_dir / f"{key}.parquet"

        pq_rows = _stream_csv_to_parquet(src, dst, header_cols)
        print(
            f"[ingest] {key}: rows={pq_rows} expected={expected_data_rows} "
            f"size_mb={dst.stat().st_size / 1e6:.2f}",
            flush=True,
        )
        if pq_rows != expected_data_rows:
            raise SchemaValidationError(
                f"Row count mismatch for {src.name}: raw_lines-1={expected_data_rows}, parquet_rows={pq_rows}"
            )
        summary[key] = {
            "source_file": str(src),
            "parquet_path": str(dst),
            "raw_line_count": raw_lines,
            "row_count": pq_rows,
            "columns": header_cols,
            "parquet_size_bytes": dst.stat().st_size,
        }

    # Headerless DELETE file: handle blank leading line explicitly and validate digits
    del_src = tables["deleted"]
    del_dst = parquet_dir / "deleted.parquet"
    del_caseids: set[str] = set()
    raw_del_lines = 0
    blank_del_lines = 0
    nonblank_lines = 0
    with del_src.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            raw_del_lines += 1
            val = line.strip()
            if not val:
                blank_del_lines += 1
                continue
            if not val.isdigit():
                raise SchemaValidationError(
                    f"Unexpected non-numeric caseid in {del_src.name} line {raw_del_lines}: {val!r}"
                )
            nonblank_lines += 1
            del_caseids.add(val)

    del_table = pa.table({"caseid": pa.array(sorted(del_caseids), type=pa.string())})
    pq.write_table(del_table, del_dst, compression="zstd")
    del_rows = del_table.num_rows
    print(
        f"[ingest] deleted: distinct_caseids={del_rows} blank_lines={blank_del_lines} "
        f"nonblank_lines={nonblank_lines}",
        flush=True,
    )
    summary["deleted"] = {
        "source_file": str(del_src),
        "parquet_path": str(del_dst),
        "raw_line_count": raw_del_lines,
        "blank_lines_skipped": blank_del_lines,
        "nonblank_caseid_lines": nonblank_lines,
        "row_count": del_rows,
        "columns": ["caseid"],
        "parquet_size_bytes": del_dst.stat().st_size,
    }

    return summary


def deduplicate_demo(parquet_dir: Path) -> dict[str, Any]:
    """Apply FDA-documented case deduplication: exclude DELETED caseids, keep latest caseversion."""
    demo_pq = parquet_dir / "demo.parquet"
    del_pq = parquet_dir / "deleted.parquet"
    out_pq = parquet_dir / "demo_dedup.parquet"

    con = duckdb.connect()
    try:
        d_sql = _sql_quote_path(demo_pq)
        del_sql = _sql_quote_path(del_pq)
        o_sql = _sql_quote_path(out_pq)

        raw_demo_rows = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{d_sql}')").fetchone()[0])
        deleted_caseids = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{del_sql}')").fetchone()[0])
        rows_matching_deleted = int(
            con.execute(
                f"""
                SELECT COUNT(*)
                FROM read_parquet('{d_sql}') d
                INNER JOIN read_parquet('{del_sql}') x
                  ON TRIM(d.caseid) = x.caseid
                """
            ).fetchone()[0]
        )

        con.execute(
            f"""
            COPY (
                WITH filtered AS (
                    SELECT d.*
                    FROM read_parquet('{d_sql}') d
                    LEFT JOIN read_parquet('{del_sql}') x
                      ON TRIM(d.caseid) = x.caseid
                    WHERE x.caseid IS NULL
                ),
                ranked AS (
                    SELECT
                        *,
                        ROW_NUMBER() OVER (
                            PARTITION BY TRIM(caseid)
                            ORDER BY
                                TRY_CAST(TRIM(caseversion) AS BIGINT) DESC NULLS LAST,
                                TRIM(fda_dt) DESC NULLS LAST,
                                TRY_CAST(TRIM(primaryid) AS BIGINT) DESC NULLS LAST
                        ) AS rn
                    FROM filtered
                )
                SELECT * EXCLUDE (rn)
                FROM ranked
                WHERE rn = 1
                ORDER BY TRIM(caseid), TRIM(primaryid)
            )
            TO '{o_sql}' (FORMAT PARQUET, COMPRESSION ZSTD);
            """
        )
        dedup_rows = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{o_sql}')").fetchone()[0])
        distinct_caseids = int(
            con.execute(f"SELECT COUNT(DISTINCT TRIM(caseid)) FROM read_parquet('{o_sql}')").fetchone()[0]
        )
        distinct_primaryids = int(
            con.execute(f"SELECT COUNT(DISTINCT TRIM(primaryid)) FROM read_parquet('{o_sql}')").fetchone()[0]
        )
        if dedup_rows != distinct_caseids or dedup_rows != distinct_primaryids:
            raise SchemaValidationError(
                f"Deduplication uniqueness failed: rows={dedup_rows}, caseids={distinct_caseids}, primaryids={distinct_primaryids}"
            )

        duplicate_rows_removed = (raw_demo_rows - rows_matching_deleted) - dedup_rows
        return {
            "raw_demo_rows": raw_demo_rows,
            "deleted_file_distinct_caseids": deleted_caseids,
            "demo_rows_excluded_by_deleted": rows_matching_deleted,
            "duplicate_rows_removed": duplicate_rows_removed,
            "dedup_demo_rows": dedup_rows,
            "dedup_parquet_path": str(out_pq),
            "dedup_parquet_size_bytes": out_pq.stat().st_size,
        }
    finally:
        con.close()


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    extract = root / "data" / "raw" / "2026q3"
    pq_dir = root / "data" / "processed" / "2026q3"
    s = ingest_tables_to_parquet(extract, pq_dir)
    dedup = deduplicate_demo(pq_dir)
    print(
        json.dumps(
            {
                "tables": {
                    k: {"row_count": v["row_count"], "size_mb": round(v["parquet_size_bytes"] / 1e6, 2)}
                    for k, v in s.items()
                },
                "deduplication": dedup,
            },
            indent=2,
        )
    )
