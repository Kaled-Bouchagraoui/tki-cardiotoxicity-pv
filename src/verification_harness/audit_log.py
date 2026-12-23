"""Structured JSON audit logging for verification harness runs."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from verification_harness.integrity import collect_software_versions, sanitize_local_paths


@dataclass
class VerificationRecord:
    test_name: str
    test_group: str
    expected: str
    actual: str
    status: str  # PASSED | FAILED | SKIPPED | ERROR
    failure_details: str | None
    software_version: dict[str, str]
    timestamp_utc: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def write_verification_report(
    records: list[VerificationRecord],
    out_path: Path,
) -> None:
    """Write structured verification results JSON with summary counts."""
    summary = {
        "total": len(records),
        "passed": sum(1 for r in records if r.status == "PASSED"),
        "failed": sum(1 for r in records if r.status == "FAILED"),
        "skipped": sum(1 for r in records if r.status == "SKIPPED"),
        "error": sum(1 for r in records if r.status == "ERROR"),
    }
    payload = {
        "generated_utc": utc_now(),
        "software_version": collect_software_versions(),
        "disclaimer": (
            "Automated software verification results mapped to ALCOA+ and CIOMS WG XIV "
            "principles. Passing these tests does NOT constitute formal GxP validation, "
            "certification, or regulatory compliance."
        ),
        "summary": summary,
        "records": [r.to_dict() for r in records],
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(sanitize_local_paths(json.dumps(payload, indent=2)), encoding="utf-8")
