"""Shared helpers for the Sieve checks: rounding cells, distributions, Finding.

Every check returns Finding objects, serialised as JSON. `check` names the
check (prefix A = arithmetic or bound, B = test with a p value, C = simulation
or bootstrap test with a p value, info = descriptive). grading.classify puts each
finding into one of the grading categories (constraint, test, consistency,
info); grading.grade turns them into the paper level (SKILL.md).

Status vocabulary
  "fail" / "infeasible"  a constraint or consistency check is violated
  "flag"                 a test p value crossed its threshold
  "pass"                 the check ran and found nothing
  "not_applicable"       the check could not run (premise not stated, inputs
                         missing); it does not affect the level
  "info"                 descriptive output, not graded
Constraint violations carry `severity` "strong" or "weak" (the module states
the rule) and a `premise`: "none" (holds under every convention) or "stated"
(needs a method the paper states, e.g. a Cox or logistic model).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field, asdict
from fractions import Fraction
from typing import Any, Optional

HIT_STATUSES = ("infeasible", "implausible", "flag")
# A Tier-A verdict whose float margin is closer to 0 than this is not issued:
# it becomes "cannot_determine" unless the module re-verified it exactly.
BOUNDARY_GUARD = 1e-9

# ---------------------------------------------------------------- statistics

def norm_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def norm_ppf(p: float) -> float:
    """Inverse standard normal CDF (Acklam's rational approximation, refined
    by two Newton steps; accurate to ~1e-15 on (1e-300, 1-1e-16))."""
    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0,1)")
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1 - 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        x = (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
            ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    elif p > phigh:
        q = math.sqrt(-2 * math.log(1 - p))
        x = -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / \
            ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    else:
        q = p - 0.5
        r = q * q
        x = (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / \
            (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)
    for _ in range(2):  # Newton refinement
        e = norm_cdf(x) - p
        x -= e * math.sqrt(2 * math.pi) * math.exp(x * x / 2)
    return x


def z_for_level(level: float) -> float:
    """Two-sided critical value for a confidence level given as 0.95 or 95."""
    if level > 1:
        level = level / 100.0
    return norm_ppf(1 - (1 - level) / 2)


def chi2_cdf(x: float, df: int) -> float:
    """Lower-tail chi-squared CDF via the regularised lower incomplete gamma."""
    if x <= 0:
        return 0.0
    return _gammainc_lower(df / 2.0, x / 2.0)


def _gammainc_lower(s: float, x: float) -> float:
    if x < s + 1:  # series
        term = 1.0 / s
        total = term
        n = 0
        while abs(term) > 1e-16 * abs(total) and n < 10000:
            n += 1
            term *= x / (s + n)
            total += term
        return total * math.exp(-x + s * math.log(x) - math.lgamma(s))
    # continued fraction for the upper tail (Lentz)
    tiny = 1e-300
    b = x + 1 - s
    c = 1 / tiny
    d = 1 / b
    h = d
    for i in range(1, 10000):
        an = -i * (i - s)
        b += 2
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-16:
            break
    upper = h * math.exp(-x + s * math.log(x) - math.lgamma(s))
    return 1.0 - upper


def binom_cdf(k: int, n: int, p: float) -> float:
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return betainc(n-k, k+1, 1-p)


# ------------------------------------------------------------------ rounding

def rounding_cell(value: float, decimals: Optional[int], closed: bool = True,
                  positive: bool = False) -> tuple[float, float]:
    """Interval of unrounded values that print as `value` at `decimals`.

    Closed cells [v-h, v+h] are used by default: they are conservative and do
    not depend on the half-unit tie convention. decimals=None means exact.
    """
    if decimals is None:
        return (value, value)
    h = 0.5 * 10.0 ** (-decimals)
    lo, hi = value - h, value + h
    if positive:
        lo = max(lo, 1e-300)
    return (lo, hi)


def infer_decimals(text: str) -> Optional[int]:
    """Number of printed decimals in a numeric string such as '0.42'."""
    text = text.strip()
    if "." not in text:
        return 0
    return len(text.split(".")[1])


# ------------------------------------------------------------------ findings

@dataclass
class Finding:
    check: str                 # e.g. "A.hr_ci.wald_joint_width"
    tier: str                  # "A" | "B" | "C" | "info"
    status: str                # see module docstring; legacy "pass"/"fail" are mapped
    item: str                  # what was checked, e.g. "OS / PD-L1 <1%"
    message: str               # one-line human-readable statement
    margin: Optional[float] = None   # signed slack (negative = violated)
    p_value: Optional[float] = None
    assumptions: list[str] = field(default_factory=list)
    alternative_explanations: list[str] = field(default_factory=list)
    source: Optional[str] = None     # page / figure / table of the inputs
    details: dict[str, Any] = field(default_factory=dict)
    premise: str = "none"            # "none" | "stated" | "inferred" (A only)
    exact: bool = False              # verdict re-verified in exact rational arithmetic
    severity: Optional[str] = None   # "strong" | "weak" or C1-C3 (see grading.py)
    category: Optional[str] = None   # filled by grading.classify(): constraint | test |
                                     # consistency | info

    review: dict[str, Any] = field(default_factory=dict)  # consistency context and grade

    def __post_init__(self):
        self.status = normalise_status(self.tier, self.status)
        if (self.tier == "A" and self.status == "infeasible" and not self.exact
                and self.margin is not None and abs(self.margin) < BOUNDARY_GUARD):
            self.status = "cannot_determine"
            self.message += " [margin within floating-point guard: not decided]"

    @property
    def hit(self) -> bool:
        return self.status in HIT_STATUSES

    @property
    def evidence(self) -> str:
        """Handbook-style label: T1 / T1c (stated premise) / T1c-inferred / T3 / soft."""
        if self.tier == "A":
            return {"none": "T1", "stated": "T1c"}.get(self.premise, "T1c-inferred")
        return {"B": "T3", "C": "soft"}.get(self.tier, self.tier)

    def set_tier(self, tier: str, status: str):
        self.tier = tier
        self.status = normalise_status(tier, status)

    def to_dict(self) -> dict:
        d = asdict(self)
        if self.hit or self.status == "cannot_determine":
            d["evidence"] = self.evidence
        if self.tier != "A":
            d.pop("premise", None)
        if not self.exact:
            d.pop("exact", None)
        return {k: v for k, v in d.items() if v not in (None, [], {})}


def normalise_status(tier: str, status: str) -> str:
    if status == "pass":
        return "not_excluded"
    if status in ("fail", "flag", "infeasible", "implausible"):
        return {"A": "infeasible", "B": "implausible", "C": "flag"}.get(tier, status)
    return status


def frac(x) -> Fraction:
    """Exact rational from a printed number (string preferred) or int/float."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, str):
        return Fraction(x.strip())
    if isinstance(x, float):
        return Fraction(repr(x))
    return Fraction(x)


def rounding_cell_exact(text: str, decimals: Optional[int] = None) -> tuple[Fraction, Fraction]:
    """Closed rounding interval of a printed number, exactly."""
    v = frac(str(text))
    d = infer_decimals(str(text)) if decimals is None else decimals
    h = Fraction(1, 2 * 10 ** d) if d is not None else Fraction(0)
    return v - h, v + h


def dump(findings: list[Finding]) -> str:
    return json.dumps([f.to_dict() for f in findings], indent=2, ensure_ascii=False)


def betainc(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta I_x(a,b) (continued fraction, NR betacf)."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1 - math.exp(lbt) * _betacf(b, a, 1 - x) / b


def _betacf(a, b, x, itmax=10000, eps=1e-15):
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = tiny if abs(d) < tiny else d
    d = 1 / d
    h = d
    for m in range(1, itmax):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d; d = tiny if abs(d) < tiny else d
        c = 1 + aa / c; c = tiny if abs(c) < tiny else c
        d = 1 / d; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d; d = tiny if abs(d) < tiny else d
        c = 1 + aa / c; c = tiny if abs(c) < tiny else c
        d = 1 / d; de = d * c; h *= de
        if abs(de - 1) < eps:
            break
    return h


def t_sf2(t: float, df: float) -> float:
    """Two-sided Student-t p value P(|T| >= |t|)."""
    return betainc(df / 2, 0.5, df / (df + t * t))


def f_sf(F: float, d1: float, d2: float) -> float:
    """Upper tail of the F distribution."""
    if F <= 0:
        return 1.0
    return betainc(d2 / 2, d1 / 2, d2 / (d2 + d1 * F))
