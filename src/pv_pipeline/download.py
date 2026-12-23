"""Stream-download and extract one genuine FDA FAERS quarterly ASCII archive."""

from __future__ import annotations

import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

from verification_harness.integrity import count_lines, sha256_file

DEFAULT_QUARTER = "2026q3"
DEFAULT_URL = "https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def download_faers_zip(
    url: str,
    dest_zip: Path,
    timeout: int = 120,
    overwrite: bool = False,
) -> dict[str, Any]:
    """Stream-download a FAERS quarterly zip archive with SHA-256 checksum."""
    dest_zip.parent.mkdir(parents=True, exist_ok=True)
    if dest_zip.is_file() and not overwrite and dest_zip.stat().st_size > 0:
        return {
            "url": url,
            "local_path": str(dest_zip),
            "downloaded": False,
            "reused_existing": True,
            "size_bytes": dest_zip.stat().st_size,
            "sha256": sha256_file(dest_zip),
            "verified_utc": utc_now(),
        }

    headers = {
        "User-Agent": "tki-cardiotoxicity-pv-milestone1/0.1 (academic research download)",
        "Accept-Encoding": "identity",
    }
    tmp_path = dest_zip.with_suffix(".zip.part")
    with requests.get(url, headers=headers, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        content_length = resp.headers.get("Content-Length")
        last_modified = resp.headers.get("Last-Modified")
        etag = resp.headers.get("ETag")
        with tmp_path.open("wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)

    tmp_path.replace(dest_zip)
    size_bytes = dest_zip.stat().st_size
    if content_length is not None and int(content_length) != size_bytes:
        raise RuntimeError(
            f"Incomplete download for {url}: expected {content_length} bytes, got {size_bytes}"
        )

    return {
        "url": url,
        "local_path": str(dest_zip),
        "downloaded": True,
        "reused_existing": False,
        "size_bytes": size_bytes,
        "expected_content_length": int(content_length) if content_length else None,
        "last_modified": last_modified,
        "etag": etag,
        "sha256": sha256_file(dest_zip),
        "downloaded_utc": utc_now(),
    }


def extract_faers_zip(zip_path: Path, extract_dir: Path) -> list[dict[str, Any]]:
    """Extract all members of a FAERS zip archive safely and hash every extracted file."""
    if not zipfile.is_zipfile(zip_path):
        raise ValueError(f"Downloaded file is not a valid zip archive: {zip_path}")

    extract_dir.mkdir(parents=True, exist_ok=True)
    resolved_base = extract_dir.resolve()
    manifest: list[dict[str, Any]] = []

    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            target = (extract_dir / info.filename).resolve()
            if not str(target).startswith(str(resolved_base)):
                raise ValueError(f"Refusing unsafe zip member path: {info.filename}")
            target.parent.mkdir(parents=True, exist_ok=True)
            if not target.is_file() or target.stat().st_size != info.file_size:
                with zf.open(info, "r") as src, target.open("wb") as dst:
                    for chunk in iter(lambda: src.read(1024 * 1024), b""):
                        dst.write(chunk)

            entry: dict[str, Any] = {
                "zip_member": info.filename,
                "local_path": str(target),
                "size_bytes": target.stat().st_size,
                "sha256": sha256_file(target),
            }
            if target.suffix.lower() in {".txt", ".csv"}:
                entry["raw_line_count"] = count_lines(target)
                with target.open("rb") as fh:
                    first_line = fh.readline().decode("utf-8", errors="replace").strip()
                entry["header_line"] = first_line
            manifest.append(entry)

    manifest_path = extract_dir / "_extraction_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def main() -> None:
    root = Path(__file__).resolve().parents[2]
    zip_path = root / "data" / "raw" / f"faers_ascii_{DEFAULT_QUARTER}.zip"
    extract_dir = root / "data" / "raw" / DEFAULT_QUARTER
    dl = download_faers_zip(DEFAULT_URL, zip_path)
    print(f"ZIP: {dl['local_path']} size={dl['size_bytes']} sha256={dl['sha256']}")
    files = extract_faers_zip(zip_path, extract_dir)
    for f in files:
        lines = f.get("raw_line_count", "-")
        print(f"  {f['zip_member']} | bytes={f['size_bytes']} | lines={lines} | sha256={f['sha256'][:16]}...")


if __name__ == "__main__":
    main()
