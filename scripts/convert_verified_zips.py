"""Offline converter for already-downloaded, CRC-verified FAERS ZIP archives.

Safely handles Windows PyArrow file-handle release delays (`WinError 32`) when
cleaning up temporary extracted `.txt` files, verifies SHA-256 and raw row counts,
and updates `data/raw/download_state.json`.
"""

from __future__ import annotations

import gc
import json
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_all_quarters as faq


def main() -> None:
    state = faq.load_state()
    for q, url in faq.QUARTERS_12:
        entry = state["quarters"][q]
        if entry["status"] == "parquet_verified":
            pq_ok = all(
                (faq.PROCESSED_DIR / q.lower() / f"{k}.parquet").is_file()
                for k in ("demo", "drug", "reac", "outc", "indi", "deleted")
            )
            if pq_ok:
                continue
        zip_path = faq.RAW_DIR / Path(url).name
        if not zip_path.is_file():
            continue
        # Verify archive CRC before converting
        try:
            with zipfile.ZipFile(zip_path, "r") as zf:
                bad = zf.testzip()
                if bad is not None:
                    print(f"[skip_corrupt] {q} bad={bad}", flush=True)
                    continue
        except Exception as exc:
            print(f"[skip_badzip] {q} {exc}", flush=True)
            continue

        if not entry.get("sha256"):
            entry["sha256"] = faq.sha256_file(zip_path)
            entry["size_bytes"] = zip_path.stat().st_size

        ok = faq.convert_zip_to_parquet(q, zip_path, entry, state)
        gc.collect()
        # Best-effort cleanup of extracted temp .txt files
        q_raw = faq.RAW_DIR / q.lower()
        if q_raw.is_dir():
            for tf in q_raw.glob("*.txt"):
                try:
                    tf.unlink(missing_ok=True)
                except PermissionError:
                    pass
            try:
                q_raw.rmdir()
            except OSError:
                pass
        print(f"[offline_conv] {q} ok={ok} status={entry['status']}", flush=True)

    statuses = {q: state["quarters"][q]["status"] for q, _ in faq.QUARTERS_12}
    print(f"[summary] {json.dumps(statuses)}", flush=True)


if __name__ == "__main__":
    main()
