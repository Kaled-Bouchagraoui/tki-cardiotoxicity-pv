"""Test Group 4: Positive and negative control calibration.

Separates deterministic synthetic calibration tests (@pytest.mark.synthetic) from
live single-quarter FAERS empirical checks (@pytest.mark.live_faers).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pv_pipeline.stats import compute_disproportionality
from verification_harness.controls import MILESTONE1_CONTROLS

ROOT = Path(__file__).resolve().parents[1]
PILOT_RESULTS_PATH = ROOT / "artifacts" / "pilot_results.json"


@pytest.mark.synthetic
def test_synthetic_positive_control_signal_detection(record_verification) -> None:
    # SYNTHETIC_FIXTURE: strong simulated drug-event association (not real FAERS data)
    res = compute_disproportionality(a=45, b=455, c=500, d=199000)
    assert res.ic025 > 0.0
    assert res.ror is not None and res.ror > 2.0
    assert res.ror_ci_low is not None and res.ror_ci_low > 1.0
    assert res.chi2_pearson is not None and res.chi2_pearson > 3.841

    record_verification(
        test_group="Group 4: Control Calibration (SYNTHETIC)",
        expected="IC025 > 0, ROR > 2, ROR_CI_low > 1, chi2 > 3.841",
        actual=f"IC025={res.ic025:.4f}, ROR={res.ror:.4f}, chi2={res.chi2_pearson:.2f}",
    )


@pytest.mark.synthetic
def test_synthetic_negative_control_null_behavior(record_verification) -> None:
    # SYNTHETIC_FIXTURE: simulated independent null association (not real FAERS data)
    # 5 / 500 == 1000 / 100000
    res = compute_disproportionality(a=5, b=495, c=1995, d=197505)
    assert res.ic025 <= 0.0
    assert res.ror is not None and 0.9 <= res.ror <= 1.1
    assert res.chi2_pearson is not None and res.chi2_pearson < 3.841

    record_verification(
        test_group="Group 4: Control Calibration (SYNTHETIC)",
        expected="IC025 <= 0, 0.9 <= ROR <= 1.1, chi2 < 3.841",
        actual=f"IC025={res.ic025:.4f}, ROR={res.ror:.4f}, chi2={res.chi2_pearson:.4f}",
    )


def _lookup_primary_result(results_rows: list[dict], drug: str, outcome_key: str) -> dict:
    matches = [
        r
        for r in results_rows
        if r["analysis"] == "primary_ps_full_faers"
        and r["drug"] == drug
        and r["outcome_key"] == outcome_key
    ]
    assert len(matches) == 1, f"Expected exactly 1 primary row for {drug} / {outcome_key}, found {len(matches)}"
    return matches[0]


@pytest.mark.live_faers
def test_live_faers_positive_controls_direction_and_integrity(record_verification) -> None:
    assert PILOT_RESULTS_PATH.is_file(), f"Missing {PILOT_RESULTS_PATH}"
    payload = json.loads(PILOT_RESULTS_PATH.read_text(encoding="utf-8"))
    rows = payload["results"]

    summaries = []
    pos_specs = [c for c in MILESTONE1_CONTROLS if c.control_type == "positive"]
    for spec in pos_specs:
        row = _lookup_primary_result(rows, spec.drug, spec.outcome_key)
        a = int(row["a"])
        ic025 = float(row["ic025"])
        ror = row["ror"]
        summaries.append(
            f"{spec.drug}/{spec.outcome_key}: a={a}, ROR={f'{ror:.2f}' if ror is not None else 'None'}, "
            f"IC025={ic025:.2f}, sparse={row['sparse_cell']}"
        )
        # Do not silently mask unexpected behavior: verify exact counts and positive direction
        # when single-quarter count is non-sparse (a >= 5).
        if a >= 5:
            assert ror is not None and ror > 1.0, (
                f"Positive control {spec.control_id} had a={a} but ROR={ror} (<= 1.0)"
            )
            assert ic025 > 0.0, (
                f"Positive control {spec.control_id} had a={a} but IC025={ic025:.4f} (<= 0.0)"
            )

    record_verification(
        test_group="Group 4: Control Calibration (LIVE FAERS)",
        expected="Positive controls show ROR > 1.0 and IC025 > 0.0 when a >= 5",
        actual="; ".join(summaries),
    )


@pytest.mark.live_faers
def test_live_faers_negative_controls_non_elevation_and_sparsity(record_verification) -> None:
    assert PILOT_RESULTS_PATH.is_file(), f"Missing {PILOT_RESULTS_PATH}"
    payload = json.loads(PILOT_RESULTS_PATH.read_text(encoding="utf-8"))
    rows = payload["results"]

    summaries = []
    neg_specs = [c for c in MILESTONE1_CONTROLS if c.control_type == "negative"]
    for spec in neg_specs:
        row = _lookup_primary_result(rows, spec.drug, spec.outcome_key)
        a = int(row["a"])
        ic025 = float(row["ic025"])
        ror = row["ror"]
        summaries.append(
            f"{spec.outcome_key}(ALL_TKIS): a={a}, ROR={f'{ror:.2f}' if ror is not None else 'None'}, "
            f"IC025={ic025:.2f}, zero={row['zero_cell']}, sparse={row['sparse_cell']}"
        )
        assert ic025 <= 0.0, (
            f"Negative control {spec.control_id} unexpectedly elevated: a={a}, IC025={ic025:.4f}"
        )

    record_verification(
        test_group="Group 4: Control Calibration (LIVE FAERS)",
        expected="Negative controls show IC025 <= 0.0; single-quarter sparsity logged",
        actual="; ".join(summaries),
    )
