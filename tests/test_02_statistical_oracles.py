"""Test Group 2: Statistical mathematics against independent calculation oracles."""

from __future__ import annotations

import math

import pytest
from scipy.stats import chi2_contingency, gamma

from pv_pipeline.stats import ContingencyTableError, compute_disproportionality


def test_exact_ror_prr_chi2_against_closed_form_and_scipy(record_verification) -> None:
    # Classic balanced-ish 2x2 table: a=10, b=90, c=20, d=880 (N=1000)
    a, b, c, d = 10, 90, 20, 880
    res = compute_disproportionality(a, b, c, d)

    # Independent closed-form expectations
    expected_ror = (10 * 880) / (90 * 20)  # 4.888888...
    expected_se_ror = math.sqrt(1 / 10 + 1 / 90 + 1 / 20 + 1 / 880)
    z = 1.959963984540054
    expected_ror_low = math.exp(math.log(expected_ror) - z * expected_se_ror)
    expected_ror_high = math.exp(math.log(expected_ror) + z * expected_se_ror)

    expected_prr = (10 / 100) / (20 / 900)  # 4.5
    expected_se_prr = math.sqrt(1 / 10 - 1 / 100 + 1 / 20 - 1 / 900)
    expected_prr_low = math.exp(math.log(expected_prr) - z * expected_se_prr)
    expected_prr_high = math.exp(math.log(expected_prr) + z * expected_se_prr)

    # Independent scipy Pearson chi-square without Yates correction
    chi2_scipy, p_scipy, _, _ = chi2_contingency([[a, b], [c, d]], correction=False)

    assert res.n_total == 1000
    assert res.zero_cell is False
    assert res.sparse_cell is False
    assert res.ha_applied is False
    assert res.ror_ha is None
    assert math.isclose(res.ror, expected_ror, rel_tol=1e-12)
    assert math.isclose(res.ror_ci_low, expected_ror_low, rel_tol=1e-12)
    assert math.isclose(res.ror_ci_high, expected_ror_high, rel_tol=1e-12)
    assert math.isclose(res.prr, expected_prr, rel_tol=1e-12)
    assert math.isclose(res.prr_ci_low, expected_prr_low, rel_tol=1e-12)
    assert math.isclose(res.prr_ci_high, expected_prr_high, rel_tol=1e-12)
    assert math.isclose(res.chi2_pearson, float(chi2_scipy), rel_tol=1e-12)
    assert math.isclose(res.chi2_p_value, float(p_scipy), rel_tol=1e-12)

    record_verification(
        test_group="Group 2: Statistical Oracles",
        expected=f"ROR={expected_ror:.6f}, PRR={expected_prr:.6f}, chi2={chi2_scipy:.6f}",
        actual=f"ROR={res.ror:.6f}, PRR={res.prr:.6f}, chi2={res.chi2_pearson:.6f}",
    )


def test_noren_2013_shrunk_ic_and_ic025_oracle(record_verification) -> None:
    # Example table: a=25, b=75, c=50, d=9850 (N=10000) -> E = (100*75)/10000 = 0.75
    a, b, c, d = 25, 75, 50, 9850
    res = compute_disproportionality(a, b, c, d)

    e_exp = ((a + b) * (a + c)) / (a + b + c + d)
    ic_oracle = math.log2((a + 0.5) / (e_exp + 0.5))
    ic025_oracle = ic_oracle - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
    ic975_oracle = ic_oracle + 2.4 * ((a + 0.5) ** -0.5) - 0.5 * ((a + 0.5) ** -1.5)
    ic025_gamma_oracle = math.log2(float(gamma.ppf(0.025, a=a + 0.5, scale=1.0 / (e_exp + 0.5))))

    assert math.isclose(res.expected_count, e_exp, rel_tol=1e-12)
    assert math.isclose(res.ic, ic_oracle, rel_tol=1e-12)
    assert math.isclose(res.ic025, ic025_oracle, rel_tol=1e-12)
    assert math.isclose(res.ic975, ic975_oracle, rel_tol=1e-12)
    assert math.isclose(res.ic025_gamma_exact, ic025_gamma_oracle, rel_tol=1e-12)

    record_verification(
        test_group="Group 2: Statistical Oracles",
        expected=f"IC={ic_oracle:.6f}, IC025={ic025_oracle:.6f}",
        actual=f"IC={res.ic:.6f}, IC025={res.ic025:.6f}",
    )


def test_zero_cell_no_silent_substitution(record_verification) -> None:
    # a=0 must leave unadjusted ROR/PRR as None and put Haldane-Anscombe separately
    a, b, c, d = 0, 100, 50, 9850
    res = compute_disproportionality(a, b, c, d)

    expected_ror_ha = (0.5 * 9850.5) / (100.5 * 50.5)
    expected_prr_ha = (0.5 / 101.0) / (50.5 / 9901.0)

    assert res.zero_cell is True
    assert res.sparse_cell is True
    assert res.ha_applied is True
    assert res.ror is None
    assert res.ror_ci_low is None
    assert res.ror_ci_high is None
    assert res.prr is None
    assert res.chi2_pearson is not None
    assert math.isclose(res.ror_ha, expected_ror_ha, rel_tol=1e-12)
    assert math.isclose(res.prr_ha, expected_prr_ha, rel_tol=1e-12)
    assert math.isfinite(res.ic) and math.isfinite(res.ic025)

    record_verification(
        test_group="Group 2: Statistical Oracles",
        expected=f"unadjusted=None, zero_cell=True, ror_ha={expected_ror_ha:.6f}",
        actual=f"unadjusted={res.ror}, zero_cell={res.zero_cell}, ror_ha={res.ror_ha:.6f}",
    )


def test_sparse_cell_flag_without_ha_when_nonzero(record_verification) -> None:
    res = compute_disproportionality(3, 97, 20, 9880)
    assert res.zero_cell is False
    assert res.sparse_cell is True
    assert res.ha_applied is False
    assert res.ror is not None
    assert res.ror_ha is None
    record_verification(
        test_group="Group 2: Statistical Oracles",
        expected="sparse_cell=True, zero_cell=False, ha_applied=False",
        actual=f"sparse_cell={res.sparse_cell}, zero_cell={res.zero_cell}, ha_applied={res.ha_applied}",
    )


def test_null_independence_table_yields_unity_and_zero_chi2(record_verification) -> None:
    # Exact independence: 10/100 == 90/900
    res = compute_disproportionality(10, 90, 90, 810)
    assert math.isclose(res.ror, 1.0, rel_tol=1e-12)
    assert math.isclose(res.prr, 1.0, rel_tol=1e-12)
    assert math.isclose(res.chi2_pearson, 0.0, abs_tol=1e-12)
    assert math.isclose(res.chi2_p_value, 1.0, rel_tol=1e-12)
    assert math.isclose(res.ic, 0.0, abs_tol=1e-12)
    record_verification(
        test_group="Group 2: Statistical Oracles",
        expected="ROR=1.0, PRR=1.0, chi2=0.0, IC=0.0",
        actual=f"ROR={res.ror:.6f}, PRR={res.prr:.6f}, chi2={res.chi2_pearson:.6f}, IC={res.ic:.6f}",
    )


@pytest.mark.parametrize(
    "args",
    [
        (-1, 10, 10, 10),
        (1.5, 10, 10, 10),
        (0, 0, 0, 0),
        (True, 10, 10, 10),
    ],
)
def test_invalid_counts_fail_closed(args) -> None:
    with pytest.raises(ContingencyTableError):
        compute_disproportionality(*args)
