"""Pytest configuration and structured audit logging hook for Verification Harness."""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import pytest

from verification_harness.audit_log import VerificationRecord, utc_now, write_verification_report
from verification_harness.integrity import collect_software_versions

ROOT = Path(__file__).resolve().parents[1]
REPORT_PATH = ROOT / "artifacts" / "verification_results.json"

_RECORDS: list[VerificationRecord] = []
_SOFTWARE_VERSIONS = collect_software_versions()


@pytest.fixture
def record_verification(request: pytest.FixtureRequest) -> Callable[..., None]:
    """Store explicit expected/actual metadata for the current test node."""

    def _record(
        *,
        test_group: str,
        expected: str,
        actual: str,
    ) -> None:
        request.node._verification_meta = {
            "test_group": test_group,
            "expected": expected,
            "actual": actual,
        }

    return _record


def _infer_group(nodeid: str) -> str:
    if "test_01_" in nodeid:
        return "Group 1: Provenance, Schema & SHA-256 Integrity"
    if "test_02_" in nodeid:
        return "Group 2: Statistical Oracles"
    if "test_03_" in nodeid:
        return "Group 3: Determinism & Fail-Closed Handling"
    if "test_04_" in nodeid:
        return "Group 4: Control Calibration"
    if "test_05_" in nodeid:
        return "Group 5: Multi-Quarter Deduplication"
    if "test_06_" in nodeid:
        return "Group 6: Structural Integrity & Oracles"
    if "test_07_" in nodeid:
        return "Group 7: Triage Rank Shift"
    if "test_08_" in nodeid:
        return "Group 8: Controlled Fault Injection"
    if "test_09_" in nodeid:
        return "Group 9: Publication Package QA"
    return "Other"


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item: pytest.Item, call: pytest.CallInfo):
    outcome = yield
    report = outcome.get_result()
    if report.when != "call" and not (report.when == "setup" and report.failed):
        return

    meta = getattr(item, "_verification_meta", {})
    status = report.outcome.upper()
    failure_details = report.longreprtext if report.failed else None
    _RECORDS.append(
        VerificationRecord(
            test_name=item.nodeid,
            test_group=meta.get("test_group", _infer_group(item.nodeid)),
            expected=meta.get("expected", "assertion passes"),
            actual=meta.get("actual", status),
            status=status,
            failure_details=failure_details,
            software_version=_SOFTWARE_VERSIONS,
            timestamp_utc=utc_now(),
        )
    )


def pytest_sessionstart(session: pytest.Session) -> None:
    _RECORDS.clear()


def pytest_sessionfinish(session: pytest.Session, exitstatus: int) -> None:
    write_verification_report(_RECORDS, REPORT_PATH)
