"""Test Group 5: Cross-quarter deduplication invariance and cumulative DELETE exclusion."""

from __future__ import annotations

import json
from pathlib import Path

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

ROOT = Path(__file__).resolve().parents[1]
MQ_LINEAGE = ROOT / "artifacts" / "multi_quarter_lineage.json"


def _dedup_quarters_helper(q_dirs: dict[str, Path], out_dir: Path) -> dict[str, int]:
    """Reference cross-quarter deduplication matching multi_quarter_pipeline."""
    out_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    try:
        del_unions = [
            f"SELECT TRIM(caseid) AS caseid FROM read_parquet('{(p / 'deleted.parquet').as_posix()}')"
            for p in q_dirs.values()
        ]
        con.execute(
            f"COPY (SELECT DISTINCT caseid FROM ({' UNION ALL '.join(del_unions)})) "
            f"TO '{(out_dir / 'deleted_all.parquet').as_posix()}' (FORMAT PARQUET, COMPRESSION ZSTD);"
        )
        demo_unions = [
            f"SELECT *, '{q}' AS source_quarter FROM read_parquet('{(p / 'demo.parquet').as_posix()}')"
            for q, p in q_dirs.items()
        ]
        con.execute(
            f"""
            COPY (
                WITH all_demo AS ({' UNION ALL '.join(demo_unions)}),
                filtered AS (
                    SELECT d.*
                    FROM all_demo d
                    LEFT JOIN read_parquet('{(out_dir / 'deleted_all.parquet').as_posix()}') x
                      ON TRIM(d.caseid) = x.caseid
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
                SELECT * EXCLUDE (rn) FROM ranked WHERE rn = 1
            ) TO '{(out_dir / 'demo_dedup_all.parquet').as_posix()}' (FORMAT PARQUET, COMPRESSION ZSTD);
            """
        )
        raw_n = int(con.execute(f"SELECT COUNT(*) FROM ({' UNION ALL '.join(demo_unions)})").fetchone()[0])
        dedup_n = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{(out_dir / 'demo_dedup_all.parquet').as_posix()}')").fetchone()[0])
        del_n = int(con.execute(f"SELECT COUNT(*) FROM read_parquet('{(out_dir / 'deleted_all.parquet').as_posix()}')").fetchone()[0])
        return {"raw": raw_n, "deleted_distinct": del_n, "dedup": dedup_n}
    finally:
        con.close()


@pytest.mark.synthetic
def test_synthetic_cross_quarter_dedup_and_cumulative_delete(tmp_path: Path, record_verification) -> None:
    # SYNTHETIC_FIXTURE:
    # - caseid 100 appears in Q1 (v1) and Q2 (v2) -> must retain Q2 v2 only
    # - caseid 200 appears in Q1 (v1) and is in Q2 DELETE -> must be excluded globally
    # - caseid 300 appears in Q1 only (v1) -> must be retained
    q1 = tmp_path / "q1"
    q2 = tmp_path / "q2"
    q1.mkdir()
    q2.mkdir()
    pq.write_table(
        pa.table({
            "primaryid": ["1001", "2001", "3001"],
            "caseid": ["100", "200", "300"],
            "caseversion": ["1", "1", "1"],
            "fda_dt": ["20250101", "20250102", "20250103"],
        }),
        q1 / "demo.parquet",
    )
    pq.write_table(pa.table({"caseid": pa.array([], type=pa.string())}), q1 / "deleted.parquet")

    pq.write_table(
        pa.table({
            "primaryid": ["1002"],
            "caseid": ["100"],
            "caseversion": ["2"],
            "fda_dt": ["20250401"],
        }),
        q2 / "demo.parquet",
    )
    pq.write_table(pa.table({"caseid": ["200"]}), q2 / "deleted.parquet")

    out_dir = tmp_path / "out"
    stats = _dedup_quarters_helper({"2025Q1": q1, "2025Q2": q2}, out_dir)
    con = duckdb.connect()
    rows = con.execute(
        f"SELECT caseid, primaryid, caseversion, source_quarter "
        f"FROM read_parquet('{(out_dir / 'demo_dedup_all.parquet').as_posix()}') ORDER BY caseid"
    ).fetchall()
    con.close()

    assert stats["raw"] == 4
    assert stats["dedup"] == 2
    assert rows == [("100", "1002", "2", "2025Q2"), ("300", "3001", "1", "2025Q1")]

    record_verification(
        test_group="Group 5: Multi-Quarter Deduplication",
        expected="raw=4 -> dedup=2 retaining (100, v2, 2025Q2) and (300, v1, 2025Q1); deleted 200 excluded",
        actual=f"rows={rows}",
    )


def test_live_multi_quarter_dedup_uniqueness(record_verification) -> None:
    if not MQ_LINEAGE.is_file():
        pytest.skip("multi_quarter_lineage.json not yet generated")
    lin = json.loads(MQ_LINEAGE.read_text(encoding="utf-8"))
    dedup_pq = Path(lin["deduplication"]["dedup_parquet_path"])
    assert dedup_pq.is_file()

    con = duckdb.connect()
    total, distinct_case, distinct_prim = con.execute(
        f"SELECT COUNT(*), COUNT(DISTINCT TRIM(caseid)), COUNT(DISTINCT TRIM(primaryid)) "
        f"FROM read_parquet('{dedup_pq.as_posix()}')"
    ).fetchone()
    con.close()

    assert total == distinct_case == distinct_prim
    assert total == int(lin["deduplication"]["dedup_demo_rows"])

    record_verification(
        test_group="Group 5: Multi-Quarter Deduplication",
        expected="total == distinct caseid == distinct primaryid across pooled window",
        actual=f"window={lin['window_label']}, unique_cases={total}",
    )
