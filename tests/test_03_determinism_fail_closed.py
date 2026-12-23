"""Test Group 3: Deterministic outputs, malformed input handling, and fail-closed behaviour."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from pv_pipeline.stats import ContingencyTableError, compute_disproportionality
from verification_harness.integrity import (
    IntegrityError,
    SchemaValidationError,
    validate_required_columns,
    verify_sha256,
)


def test_disproportionality_is_deterministic_across_repeated_runs(record_verification) -> None:
    first = compute_disproportionality(18, 420, 310, 145000).to_dict()
    for _ in range(10):
        again = compute_disproportionality(18, 420, 310, 145000).to_dict()
        assert again == first
    record_verification(
        test_group="Group 3: Determinism & Fail-Closed Handling",
        expected="10 repeated executions identical dict equality",
        actual=f"identical (ROR={first['ror']:.6f}, IC025={first['ic025']:.6f})",
    )


def test_tampered_sha256_fails_closed(tmp_path: Path, record_verification) -> None:
    sample = tmp_path / "sample.txt"
    sample.write_text("primaryid$caseid\n1$100\n", encoding="utf-8")
    wrong_digest = "0" * 64
    with pytest.raises(IntegrityError, match="SHA-256 mismatch"):
        verify_sha256(sample, wrong_digest)
    record_verification(
        test_group="Group 3: Determinism & Fail-Closed Handling",
        expected="IntegrityError on SHA-256 mismatch",
        actual="IntegrityError raised as expected",
    )


def test_missing_file_sha256_fails_closed(tmp_path: Path, record_verification) -> None:
    missing = tmp_path / "does_not_exist.txt"
    with pytest.raises(IntegrityError, match="does not exist"):
        verify_sha256(missing, "a" * 64)
    record_verification(
        test_group="Group 3: Determinism & Fail-Closed Handling",
        expected="IntegrityError on missing file",
        actual="IntegrityError raised as expected",
    )


def test_missing_required_column_fails_closed(record_verification) -> None:
    observed = ["primaryid", "caseid", "fda_dt"]
    required = ["primaryid", "caseid", "caseversion", "fda_dt"]
    with pytest.raises(SchemaValidationError, match="caseversion"):
        validate_required_columns(observed, required, table_name="DEMO_TEST")
    record_verification(
        test_group="Group 3: Determinism & Fail-Closed Handling",
        expected="SchemaValidationError naming missing 'caseversion'",
        actual="SchemaValidationError raised naming 'caseversion'",
    )


def test_nan_and_inf_and_string_counts_fail_closed(record_verification) -> None:
    bad_inputs = [
        (float("nan"), 10, 10, 10),
        (float("inf"), 10, 10, 10),
        ("10", 10, 10, 10),
        (None, 10, 10, 10),
    ]
    for bad in bad_inputs:
        with pytest.raises(ContingencyTableError):
            compute_disproportionality(*bad)  # type: ignore[arg-type]
    record_verification(
        test_group="Group 3: Determinism & Fail-Closed Handling",
        expected="ContingencyTableError for NaN/Inf/str/None",
        actual=f"Raised for all {len(bad_inputs)} malformed inputs",
    )
