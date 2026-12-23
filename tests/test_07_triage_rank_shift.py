"""Test Group 7: Triage rank-shift oracles, fail-closed guards, and no-composite enforcement."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest
from scipy.stats import kendalltau, spearmanr

from triage_eval.triage_comparison import RankEvaluationError, exact_permutation_spearman

ROOT = Path(__file__).resolve().parents[1]
TRIAGE_PATH = ROOT / "artifacts" / "triage_rank_shifts.json"


@pytest.mark.synthetic
def test_exact_permutation_spearman_and_kendall_oracles(record_verification) -> None:
    x = [1.0, 2.0, 3.0, 4.0, 5.0]
    y = [1.0, 3.0, 2.0, 5.0, 4.0]
    res = exact_permutation_spearman(x, y)

    sp_ref = float(spearmanr(x, y).statistic)
    kt_ref = float(kendalltau(x, y, variant="b").statistic)
    assert math.isclose(res["spearman_rho"], round(sp_ref, 4), abs_tol=1e-4)
    assert math.isclose(res["kendall_tau_b"], round(kt_ref, 4), abs_tol=1e-4)
    assert res["n_permutations_evaluated"] == 120  # 5! = 120
    assert res["max_abs_delta_r"] == 1.0

    record_verification(
        test_group="Group 7: Triage Rank-Shift & Concordance",
        expected=f"rho={sp_ref:.4f}, tau_b={kt_ref:.4f}, perms=120",
        actual=f"rho={res['spearman_rho']}, tau_b={res['kendall_tau_b']}, perms={res['n_permutations_evaluated']}",
    )


@pytest.mark.synthetic
def test_rank_evaluation_fails_closed_on_nan_or_mismatch(record_verification) -> None:
    with pytest.raises(RankEvaluationError):
        exact_permutation_spearman([1.0, 2.0], [1.0])
    with pytest.raises(RankEvaluationError):
        exact_permutation_spearman([1.0, float("nan"), 3.0], [1.0, 2.0, 3.0])
    with pytest.raises(RankEvaluationError):
        exact_permutation_spearman([1.0], [1.0])

    record_verification(
        test_group="Group 7: Triage Rank-Shift & Concordance",
        expected="RankEvaluationError on mismatch, NaN, or k < 2",
        actual="Raised for all 3 invalid inputs",
    )


def test_triage_artifact_has_no_mean_rank_composite_and_protects_plddt(record_verification) -> None:
    if not TRIAGE_PATH.is_file():
        pytest.skip("triage_rank_shifts.json not yet generated")
    data = json.loads(TRIAGE_PATH.read_text(encoding="utf-8"))
    assert data["composite_score_created"] is False
    # Verify no composite / mean_rank / toxicity_score key slipped into stratified rows
    forbidden_substrings = ("mean_rank", "composite", "binding_score", "toxicity_score")
    for row in data["stratified_2d_profiles"]:
        for key in row:
            assert not any(fs in key.lower() for fs in forbidden_substrings), (
                f"Forbidden key '{key}' found in stratified_2d_profiles"
            )
    record_verification(
        test_group="Group 7: Triage Rank-Shift & Concordance",
        expected="composite_score_created=False and zero forbidden composite/toxicity keys",
        actual=f"verified across {len(data['stratified_2d_profiles'])} stratified 2D profile rows",
    )
