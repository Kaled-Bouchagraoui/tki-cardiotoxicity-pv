"""Automated manuscript number audit (Phase 4).

Collects every numeric value present in artifacts/*.json and artifacts/*.csv,
extracts numeric tokens from manuscript/manuscript.md and manuscript/tables/*.md,
and checks whether each non-trivial statistic traces to an executed artifact
(within rounding tolerance). Writes artifacts/manuscript_number_audit.json.
"""

from __future__ import annotations

import csv
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS_DIR = ROOT / "artifacts"
MANUSCRIPT_MD = ROOT / "manuscript" / "manuscript.md"
TABLES_DIR = ROOT / "manuscript" / "tables"
OUT_PATH = ARTIFACTS_DIR / "manuscript_number_audit.json"

IGNORE_INTS = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 22, 24, 25, 30, 50, 70, 75, 80, 85, 95, 100,
    200, 300, 600, 2001, 2004, 2007, 2013, 2017, 2020, 2021, 2023, 2024, 2025, 2026,
    # Common residue / accession numbers referenced in prose
    271, 286, 381, 383, 392, 485, 545, 623, 624, 625, 652, 656, 670, 868, 885, 1046, 1048,
}


def collect_numbers(obj: Any, sink: set[float]) -> None:
    if isinstance(obj, bool) or obj is None:
        return
    if isinstance(obj, (int, float)):
        v = float(obj)
        if v == v and abs(v) != float("inf"):
            sink.add(v)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            collect_numbers(v, sink)
    elif isinstance(obj, list):
        for it in obj:
            collect_numbers(it, sink)


LEGACY_PRE_V2_1 = {
    "multi_quarter_results.json",
    "multi_quarter_results.csv",
    "cohort_characteristics.json",
    "temporal_stability.json",
    "derived_metrics.json",
    "multi_quarter_lineage.json",
    "audit_phase2_data.json",
}


def load_artifact_number_bank() -> set[float]:
    sink: set[float] = set()
    for p in sorted(ARTIFACTS_DIR.glob("*.json")):
        if p.name == OUT_PATH.name or p.name in LEGACY_PRE_V2_1:
            continue
        try:
            collect_numbers(json.loads(p.read_text(encoding="utf-8")), sink)
        except Exception:
            pass
    for p in sorted(ARTIFACTS_DIR.glob("*.csv")):
        if p.name in LEGACY_PRE_V2_1:
            continue
        try:
            with p.open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    for val in row.values():
                        if val is None:
                            continue
                        try:
                            sink.add(float(val))
                        except ValueError:
                            pass
        except Exception:
            pass
    # Also add rounded forms of every exact artifact number
    expanded = set(sink)
    for v in sink:
        for dec in (0, 1, 2, 3, 4):
            expanded.add(round(v, dec))
    return expanded


def is_matched(val: float, bank: set[float]) -> bool:
    if val in bank:
        return True
    # Relative/absolute rounding tolerance
    tol = max(0.015, abs(val) * 0.002)
    for bv in bank:
        if abs(val - bv) <= tol:
            return True
    return False


def audit_file(md_path: Path, bank: set[float]) -> dict[str, Any]:
    text = md_path.read_text(encoding="utf-8")
    # Strip reference list (bibliographic page/volume numbers) and 64-char SHA-256 hex strings
    text = re.sub(r"<!-- REFERENCES:START -->.*?<!-- REFERENCES:END -->", " ", text, flags=re.S)
    cleaned = re.sub(r"https?://\S+", " ", text)
    cleaned = re.sub(r"10\.\d{4,9}/\S+", " ", cleaned)
    cleaned = re.sub(r"`?[0-9a-f]{16,64}`?", " ", cleaned)
    cleaned = re.sub(r"\b[0-9a-f]{32}\s+[0-9a-f]{32}\b", " ", cleaned)
    cleaned = re.sub(r"\b(?:CHEMBL\d+|CID:?\s*\d+|PMID:?\s*\d+|RxCUI:?\s*\d+|AF-[A-Z0-9]+-F1)\b", " ", cleaned)
    cleaned = re.sub(r"\b[0-9][A-Z0-9]{3}\b", " ", cleaned)
    cleaned = re.sub(r"\[[^\]]*\]\([^)]*\)", " ", cleaned)
    cleaned = re.sub(r"\[\d+(?:\s*,\s*\d+)*\]", " ", cleaned)
    cleaned = re.sub(r"\b20\d{2}Q[1-4]\b", " ", cleaned)
    cleaned = re.sub(r"\b20\d{2}-\d{2}-\d{2}\b", " ", cleaned)
    cleaned = re.sub(r"\bFI-0[1-8]\b", " ", cleaned)
    cleaned = re.sub(r"\bD0\d{2}\b", " ", cleaned)
    cleaned = re.sub(r"\b[PQ][0-9]{5}\b", " ", cleaned)
    # Split positive hyphenated ranges like 8.86-15.55 into separate numbers (keep true negatives after space/paren)
    cleaned = re.sub(r"(?<=\d)-(?=\d)", " ", cleaned)
    cleaned = re.sub(r"^(#+|\d+\.)\s+", " ", cleaned, flags=re.MULTILINE)

    tokens = re.findall(r"(?<![A-Za-z_])-?\d[\d,]*(?:\.\d+)?(?![A-Za-z_])", cleaned)
    checked = 0
    matched = 0
    unmatched: list[str] = []
    for tok in tokens:
        norm = tok.replace(",", "")
        try:
            v = float(norm)
        except ValueError:
            continue
        if v.is_integer() and int(abs(v)) in IGNORE_INTS:
            continue
        checked += 1
        if is_matched(v, bank):
            matched += 1
        else:
            unmatched.append(tok)

    return {
        "file": md_path.relative_to(ROOT).as_posix(),
        "tokens_checked": checked,
        "tokens_matched": matched,
        "unmatched_count": len(unmatched),
        "unmatched_samples": sorted(set(unmatched))[:30],
    }


def main() -> None:
    bank = load_artifact_number_bank()
    files = []
    if MANUSCRIPT_MD.is_file():
        files.append(MANUSCRIPT_MD)
    supp_md = ROOT / "manuscript" / "supplementary_material.md"
    if supp_md.is_file():
        files.append(supp_md)
    if TABLES_DIR.is_dir():
        files.extend(sorted(TABLES_DIR.glob("*.md")))
    for extra in (
        ROOT / "publication" / "submission_abstract.md",
        ROOT / "publication" / "cover_letter_draft.md",
    ):
        if extra.is_file():
            files.append(extra)
    pub_tables = ROOT / "publication" / "tables"
    if pub_tables.is_dir():
        files.extend(sorted(pub_tables.glob("*.md")))

    reports = [audit_file(f, bank) for f in files]
    total_chk = sum(r["tokens_checked"] for r in reports)
    total_mat = sum(r["tokens_matched"] for r in reports)
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "artifact_number_bank_size": len(bank),
        "total_tokens_checked": total_chk,
        "total_tokens_matched": total_mat,
        "match_rate_pct": round(100.0 * total_mat / total_chk, 2) if total_chk else 100.0,
        "files": reports,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"AUDIT: {total_mat}/{total_chk} matched ({payload['match_rate_pct']}%)")
    for r in reports:
        if r["unmatched_count"]:
            print(f"  UNMATCHED in {Path(r['file']).name}: {r['unmatched_samples']}")


if __name__ == "__main__":
    main()
