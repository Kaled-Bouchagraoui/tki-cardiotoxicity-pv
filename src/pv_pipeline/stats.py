"""Disproportionality statistics for pharmacovigilance 2x2 contingency tables.

Implements:
- Reporting Odds Ratio (ROR) with 95% Wald confidence interval (Rothman et al., 2004).
- Proportional Reporting Ratio (PRR) with 95% Wald CI and Pearson chi-square (1 df)
  (Evans et al., 2001).
- Separate Haldane-Anscombe (+0.5) adjusted ROR/PRR columns when any cell is zero
  (never silently substituted for unadjusted estimates).
- WHO-UMC shrunk Information Component (IC) and credibility lower bound IC025
  (Noren et al., 2013), plus exact Gamma posterior 2.5th percentile cross-check.

Disproportionality metrics quantify reporting association only. They do NOT estimate
incidence, clinical relative risk, or causality.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

from scipy.stats import chi2, gamma


class ContingencyTableError(ValueError):
    """Raised when a 2x2 contingency table contains invalid counts."""


@dataclass(frozen=True)
class DisproportionalityResult:
    a: int  # drug AND event
    b: int  # drug AND NOT event
    c: int  # NOT drug AND event
    d: int  # NOT drug AND NOT event
    n_total: int
    expected_count: float
    zero_cell: bool
    sparse_cell: bool  # min(a, b, c, d) < 5
    # Unadjusted exact estimates (None when zero cell prevents exact calculation)
    ror: float | None
    ror_ci_low: float | None
    ror_ci_high: float | None
    prr: float | None
    prr_ci_low: float | None
    prr_ci_high: float | None
    chi2_pearson: float | None
    chi2_p_value: float | None
    # Haldane-Anscombe (+0.5) adjusted estimates (computed separately, flagged)
    ha_applied: bool
    ror_ha: float | None
    ror_ha_ci_low: float | None
    ror_ha_ci_high: float | None
    prr_ha: float | None
    prr_ha_ci_low: float | None
    prr_ha_ci_high: float | None
    # WHO-UMC Noren et al. (2013) shrunk IC and IC025 / IC975
    ic: float
    ic025: float
    ic975: float
    ic025_gamma_exact: float

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _validate_count(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ContingencyTableError(
            f"Contingency cell '{name}' must be a non-negative integer, got {value!r} ({type(value).__name__})"
        )
    if value < 0:
        raise ContingencyTableError(f"Contingency cell '{name}' must be >= 0, got {value}")
    return value


def _wald_ror(a: float, b: float, c: float, d: float) -> tuple[float, float, float]:
    ror = (a * d) / (b * c)
    se_ln = math.sqrt((1.0 / a) + (1.0 / b) + (1.0 / c) + (1.0 / d))
    z = 1.959963984540054  # norm.ppf(0.975)
    return ror, math.exp(math.log(ror) - z * se_ln), math.exp(math.log(ror) + z * se_ln)


def _wald_prr(a: float, b: float, c: float, d: float) -> tuple[float, float, float]:
    r1 = a / (a + b)
    r0 = c / (c + d)
    prr = r1 / r0
    se_ln = math.sqrt((1.0 / a) - (1.0 / (a + b)) + (1.0 / c) - (1.0 / (c + d)))
    z = 1.959963984540054
    return prr, math.exp(math.log(prr) - z * se_ln), math.exp(math.log(prr) + z * se_ln)


def compute_disproportionality(a: int, b: int, c: int, d: int) -> DisproportionalityResult:
    """Compute ROR, PRR, Pearson chi-square, and Noren (2013) IC/IC025 for a 2x2 table.

    Raises ContingencyTableError on invalid inputs or degenerate zero total.
    """
    a = _validate_count(a, "a")
    b = _validate_count(b, "b")
    c = _validate_count(c, "c")
    d = _validate_count(d, "d")

    n_total = a + b + c + d
    if n_total <= 0:
        raise ContingencyTableError("Total count N = a+b+c+d must be positive.")

    row1 = a + b
    row0 = c + d
    col1 = a + c
    col0 = b + d

    expected = (row1 * col1) / n_total
    zero_cell = min(a, b, c, d) == 0
    sparse_cell = min(a, b, c, d) < 5

    # Unadjusted ROR, PRR, Pearson chi-square
    ror = ror_low = ror_high = None
    prr = prr_low = prr_high = None
    chi2_val = chi2_p = None

    if not zero_cell:
        ror, ror_low, ror_high = _wald_ror(float(a), float(b), float(c), float(d))
        prr, prr_low, prr_high = _wald_prr(float(a), float(b), float(c), float(d))

    # Pearson chi-square (1 df) requires all marginal totals > 0
    if row1 > 0 and row0 > 0 and col1 > 0 and col0 > 0:
        num = float(n_total) * ((float(a) * float(d) - float(b) * float(c)) ** 2)
        den = float(row1) * float(row0) * float(col1) * float(col0)
        chi2_val = num / den
        chi2_p = float(chi2.sf(chi2_val, df=1))

    # Haldane-Anscombe (+0.5) adjusted estimates: computed separately only when zero_cell is True
    ha_applied = zero_cell
    if zero_cell:
        ah, bh, ch, dh = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ror_ha, ror_ha_low, ror_ha_high = _wald_ror(ah, bh, ch, dh)
        prr_ha, prr_ha_low, prr_ha_high = _wald_prr(ah, bh, ch, dh)
    else:
        ror_ha = ror_ha_low = ror_ha_high = None
        prr_ha = prr_ha_low = prr_ha_high = None

    # WHO-UMC Noren et al. (2013) shrunk Information Component
    a_adj = a + 0.5
    e_adj = expected + 0.5
    ic = math.log2(a_adj / e_adj)
    ic025 = ic - 3.3 * (a_adj ** -0.5) - 2.0 * (a_adj ** -1.5)
    ic975 = ic + 2.4 * (a_adj ** -0.5) - 0.5 * (a_adj ** -1.5)
    # Exact Gamma(a+0.5, rate=E+0.5) posterior 2.5th percentile in log2 space
    ic025_gamma_exact = math.log2(float(gamma.ppf(0.025, a=a_adj, scale=1.0 / e_adj)))

    return DisproportionalityResult(
        a=a,
        b=b,
        c=c,
        d=d,
        n_total=n_total,
        expected_count=expected,
        zero_cell=zero_cell,
        sparse_cell=sparse_cell,
        ror=ror,
        ror_ci_low=ror_low,
        ror_ci_high=ror_high,
        prr=prr,
        prr_ci_low=prr_low,
        prr_ci_high=prr_high,
        chi2_pearson=chi2_val,
        chi2_p_value=chi2_p,
        ha_applied=ha_applied,
        ror_ha=ror_ha,
        ror_ha_ci_low=ror_ha_low,
        ror_ha_ci_high=ror_ha_high,
        prr_ha=prr_ha,
        prr_ha_ci_low=prr_ha_low,
        prr_ha_ci_high=prr_ha_high,
        ic=ic,
        ic025=ic025,
        ic975=ic975,
        ic025_gamma_exact=ic025_gamma_exact,
    )
