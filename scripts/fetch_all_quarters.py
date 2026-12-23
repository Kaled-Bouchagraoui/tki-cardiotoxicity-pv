"""Resilient, checkpointed 12-quarter FDA AEMS/FAERS downloader and Parquet converter.

Features:
- Pre-seeds verified 2026Q3 without re-downloading.
- Sequential single-connection downloads (avoids bandwidth thrashing on FDA Qlik).
- Mandatory `Accept-Encoding: identity` with byte-range resume (`curl.exe -C -`).
- Immediate `zipfile.testzip()` CRC verification and SHA-256 hashing.
- On CRC/zlib corruption (Milestone 1 D009 mode), deletes only that quarter's corrupt
  archive/part and restarts cleanly from byte 0 (up to 3 clean restarts).
- Streams verified ASCII tables directly from ZIP into ZSTD Parquet via PyArrow and
  records schema-drift diagnostics per quarter.
- Persists checkpoint state atomically to `data/raw/download_state.json`.
"""

from __future__ import annotations

import json
import subprocess
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.csv as pacsv
import pyarrow.parquet as pq

from verification_harness.integrity import SchemaValidationError, sha256_file, validate_required_columns

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"
PROCESSED_DIR = ROOT / "data" / "processed"
STATE_PATH = RAW_DIR / "download_state.json"

VERIFIED_2026Q3_SHA256 = "8e08c7280389f3b18497646f267c0d1c74127cc19e0e2922be4808ef700b9d33"

QUARTERS_12: list[tuple[str, str]] = [
    ("2023Q4", "https://fis.fda.gov/content/Exports/faers_ascii_2023Q4.zip"),
    ("2024Q1", "https://fis.fda.gov/content/Exports/faers_ascii_2024q1.zip"),
    ("2024Q2", "https://fis.fda.gov/content/Exports/faers_ascii_2024q2.zip"),
    ("2024Q3", "https://fis.fda.gov/content/Exports/faers_ascii_2024q3.zip"),
    ("2024Q4", "https://fis.fda.gov/content/Exports/faers_ascii_2024Q4.zip"),
    ("2025Q1", "https://fis.fda.gov/content/Exports/faers_ascii_2025q1.zip"),
    ("2025Q2", "https://fis.fda.gov/content/Exports/faers_ascii_2025q2.zip"),
    ("2025Q3", "https://fis.fda.gov/content/Exports/faers_ascii_2025q3.zip"),
    ("2025Q4", "https://fis.fda.gov/content/Exports/faers_ascii_2025Q4.zip"),
    ("2026Q1", "https://fis.fda.gov/content/Exports/faers_ascii_2026q1.zip"),
    ("2026Q2", "https://fis.fda.gov/content/Exports/faers_ascii_2026q2.zip"),
    ("2026Q3", "https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip"),
]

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


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def load_state() -> dict[str, Any]:
    if STATE_PATH.is_file():
        return json.loads(STATE_PATH.read_text(encoding="utf-8"))
    return {
        "updated_utc": utc_now(),
        "quarters": {
            q: {
                "quarter": q,
                "url": u,
                "status": "pending",
                "resume_attempts": 0,
                "clean_restarts": 0,
                "size_bytes": None,
                "sha256": None,
                "last_error": None,
                "parquet_rows": {},
                "schema_audit": {},
            }
            for q, u in QUARTERS_12
        },
    }


def save_state(state: dict[str, Any]) -> None:
    state["updated_utc"] = utc_now()
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = STATE_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(state, indent=2), encoding="utf-8")
    tmp.replace(STATE_PATH)


def preseed_2026q3(state: dict[str, Any]) -> None:
    q = "2026Q3"
    q_dir = PROCESSED_DIR / q.lower()
    zip_path = RAW_DIR / "faers_ascii_2026q3.zip"
    if not zip_path.is_file():
        return
    actual_sha = sha256_file(zip_path)
    if actual_sha != VERIFIED_2026Q3_SHA256:
        print(f"[preseed] 2026Q3 SHA mismatch ({actual_sha}), will NOT pre-seed.", flush=True)
        return
    pq_counts = {}
    all_pq_ok = True
    for key in ("demo", "drug", "reac", "outc", "indi", "deleted"):
        p = q_dir / f"{key}.parquet"
        if not p.is_file():
            all_pq_ok = False
            break
        pq_counts[key] = pq.read_metadata(p).num_rows
    if all_pq_ok:
        entry = state["quarters"][q]
        entry["status"] = "parquet_verified"
        entry["size_bytes"] = zip_path.stat().st_size
        entry["sha256"] = actual_sha
        entry["parquet_rows"] = pq_counts
        entry["last_error"] = None
        entry["verified_utc"] = utc_now()
        entry["schema_audit"] = {
            key: pq.read_schema(q_dir / f"{key}.parquet").names
            for key in ("demo", "drug", "reac", "outc", "indi", "deleted")
        }
        save_state(state)
        print(f"[preseed] 2026Q3 verified from Milestone 1 ({zip_path.stat().st_size} bytes, sha256={actual_sha[:12]}...).", flush=True)


def download_zip_resumable(url: str, zip_path: Path, entry: dict[str, Any], state: dict[str, Any]) -> bool:
    """Download zip with Accept-Encoding: identity, byte-range resumes, and CRC check."""
    part_path = zip_path.with_suffix(".zip.part")
    max_clean_restarts = 3
    max_resumes_per_restart = 6

    for restart_idx in range(max_clean_restarts):
        if restart_idx > 0:
            entry["clean_restarts"] = entry.get("clean_restarts", 0) + 1
            for p in (zip_path, part_path):
                if p.exists():
                    p.unlink()
            save_state(state)

        download_ok = False
        for resume_idx in range(max_resumes_per_restart):
            entry["status"] = "downloading"
            entry["resume_attempts"] = entry.get("resume_attempts", 0) + 1
            save_state(state)

            cmd = [
                "curl.exe",
                "-sS",
                "-H", "Accept-Encoding: identity",
                "-C", "-",
                "-L",
                "--max-time", "900",
                "--speed-limit", "5120",
                "--speed-time", "60",
                "-o", str(part_path),
                url,
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            cur_size = part_path.stat().st_size if part_path.is_file() else 0
            print(
                f"[dl] {entry['quarter']} r={restart_idx+1}/{max_clean_restarts} "
                f"a={resume_idx+1}/{max_resumes_per_restart} rc={proc.returncode} bytes={cur_size}",
                flush=True,
            )
            if proc.returncode in (0, 33):
                download_ok = True
                break
            entry["last_error"] = f"curl rc={proc.returncode}: {proc.stderr.strip()[:250]}"
            save_state(state)
            time.sleep(min(30, 3 * (2 ** min(resume_idx, 3))))

        if not download_ok:
            # Network/DNS exhaustion: do NOT delete partial bytes or mark corrupt; leave for next retry
            entry["status"] = "failed_exhausted"
            save_state(state)
            return False

        part_path.replace(zip_path)
        # Immediate CRC / integrity verification
        try:
            if not zipfile.is_zipfile(zip_path):
                raise ValueError("Not a valid ZIP archive")
            with zipfile.ZipFile(zip_path, "r") as zf:
                bad_member = zf.testzip()
                if bad_member is not None:
                    raise ValueError(f"CRC failure on member {bad_member}")
            entry["size_bytes"] = zip_path.stat().st_size
            entry["sha256"] = sha256_file(zip_path)
            entry["status"] = "zip_verified"
            entry["last_error"] = None
            entry["zip_verified_utc"] = utc_now()
            save_state(state)
            print(
                f"[zip_ok] {entry['quarter']} size={entry['size_bytes']} sha256={entry['sha256'][:16]}...",
                flush=True,
            )
            return True
        except Exception as exc:
            entry["last_error"] = f"CRC/ZIP check failed: {type(exc).__name__}: {exc}"
            print(f"[zip_corrupt] {entry['quarter']} {entry['last_error']} -> clean restart", flush=True)
            save_state(state)

    entry["status"] = "failed_exhausted"
    save_state(state)
    return False


def _find_member(names: list[str], prefix: str) -> str:
    matches = [
        n for n in names
        if Path(n).name.upper().startswith(prefix) and n.lower().endswith(".txt")
    ]
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected 1 ZIP member matching prefix {prefix}, found {matches}")
    return matches[0]


def convert_zip_to_parquet(quarter: str, zip_path: Path, entry: dict[str, Any], state: dict[str, Any]) -> bool:
    """Extract tables temporarily or stream straight from ZIP to ZSTD Parquet + audit schema."""
    extract_dir = RAW_DIR / quarter.lower()
    pq_dir = PROCESSED_DIR / quarter.lower()
    pq_dir.mkdir(parents=True, exist_ok=True)
    extract_dir.mkdir(parents=True, exist_ok=True)

    try:
        pq_rows: dict[str, int] = {}
        schema_audit: dict[str, Any] = {}
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            for key in ("demo", "drug", "reac", "outc", "indi"):
                member = _find_member(names, FILE_PREFIXES[key])
                # Extract single txt member for line-count reconciliation, remove txt after Parquet verify
                tmp_txt = extract_dir / Path(member).name
                with zf.open(member, "r") as src, tmp_txt.open("wb") as dst:
                    for chunk in iter(lambda: src.read(1024 * 1024), b""):
                        dst.write(chunk)

                # Raw line count + header validation
                raw_lines = 0
                last_byte = b""
                with tmp_txt.open("rb") as fh:
                    header_bytes = fh.readline()
                    raw_lines += 1
                    last_byte = header_bytes[-1:]
                    for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                        raw_lines += chunk.count(b"\n")
                        last_byte = chunk[-1:]
                if last_byte and last_byte != b"\n":
                    raw_lines += 1
                header_cols = [c.strip() for c in header_bytes.decode("utf-8", errors="replace").rstrip("\r\n").split("$")]
                validate_required_columns(header_cols, REQUIRED_COLUMNS[key], table_name=tmp_txt.name)
                expected_rows = raw_lines - 1

                # Stream PyArrow CSV -> ZSTD Parquet
                dst_pq = pq_dir / f"{key}.parquet"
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
                    with pacsv.open_csv(tmp_txt, read_options=read_opts, parse_options=parse_opts, convert_options=conv_opts) as reader:
                        for batch in reader:
                            if writer is None:
                                writer = pq.ParquetWriter(dst_pq, batch.schema, compression="zstd")
                            writer.write_batch(batch)
                            row_count += batch.num_rows
                finally:
                    if writer is not None:
                        writer.close()

                if row_count != expected_rows:
                    raise SchemaValidationError(
                        f"{quarter} {tmp_txt.name}: expected {expected_rows} rows, got {row_count}"
                    )
                pq_rows[key] = row_count
                schema_audit[key] = header_cols
                # Remove large raw txt safely on Windows (PyArrow reader threads may release handle slightly later)
                try:
                    tmp_txt.unlink(missing_ok=True)
                except PermissionError:
                    pass

            # DELETE table (handle both headerless w/ blank lines and headered variants)
            del_member = _find_member(names, FILE_PREFIXES["deleted"])
            del_caseids: set[str] = set()
            del_first_line = None
            blank_lines = 0
            header_skipped = False
            with zf.open(del_member, "r") as fh:
                for i, raw_line in enumerate(fh):
                    val = raw_line.decode("utf-8", errors="replace").strip()
                    if i == 0:
                        del_first_line = val
                    if not val:
                        blank_lines += 1
                        continue
                    if val.upper() == "CASEID":
                        header_skipped = True
                        continue
                    if val.isdigit():
                        del_caseids.add(val)
            del_table = pa.table({"caseid": pa.array(sorted(del_caseids), type=pa.string())})
            pq.write_table(del_table, pq_dir / "deleted.parquet", compression="zstd")
            pq_rows["deleted"] = del_table.num_rows
            schema_audit["deleted"] = {
                "first_line": del_first_line,
                "blank_lines_skipped": blank_lines,
                "header_skipped": header_skipped,
                "columns": ["caseid"],
            }

        # Clean up empty temp dir if nothing kept
        try:
            extract_dir.rmdir()
        except OSError:
            pass

        entry["status"] = "parquet_verified"
        entry["parquet_rows"] = pq_rows
        entry["schema_audit"] = schema_audit
        entry["parquet_verified_utc"] = utc_now()
        entry["last_error"] = None
        save_state(state)
        print(f"[pq_ok] {quarter} demo={pq_rows['demo']} drug={pq_rows['drug']} reac={pq_rows['reac']} del={pq_rows['deleted']}", flush=True)
        return True
    except Exception as exc:
        entry["status"] = "failed_exhausted"
        entry["last_error"] = f"Parquet conversion failed: {type(exc).__name__}: {exc}"
        save_state(state)
        print(f"[pq_err] {quarter} {entry['last_error']}", flush=True)
        return False


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    state = load_state()
    preseed_2026q3(state)

    for q, url in QUARTERS_12:
        entry = state["quarters"][q]
        zip_path = RAW_DIR / Path(url).name
        if entry["status"] == "parquet_verified":
            pq_ok = all((PROCESSED_DIR / q.lower() / f"{k}.parquet").is_file() for k in ("demo", "drug", "reac", "outc", "indi", "deleted"))
            if pq_ok:
                print(f"[skip] {q} already parquet_verified", flush=True)
                continue

        if entry["status"] != "zip_verified" or not zip_path.is_file():
            ok = download_zip_resumable(url, zip_path, entry, state)
            if not ok:
                continue

        convert_zip_to_parquet(q, zip_path, entry, state)

    statuses = {q: state["quarters"][q]["status"] for q, _ in QUARTERS_12}
    print(f"[summary] {json.dumps(statuses)}", flush=True)


if __name__ == "__main__":
    main()
