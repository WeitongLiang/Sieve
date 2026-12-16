"""Checks on one printed hazard ratio row that do not need event order.

Every check reads the printed HR and limits through their rounding cells, so a
violation survives any rounding of the true values.

Constraints (graded by size, see grading.py):
  A.hr.point_outside_ci  the estimate lies outside its own interval for every
                         reading of the printed digits. Strong. Independent of
                         how the interval was computed.
  A.hr.log_symmetry      the paper states a log-Wald interval, but no reading
                         of the digits puts the HR at the geometric midpoint.
                         Strong when the gap is >= 25% of the log half-width.
                         Without a stated Wald interval the same gap is only a
                         consistency item (A.hr.form), because profile-likelihood
                         and exact intervals are asymmetric.
  A.hr.multi_level       the same estimate printed with intervals at two levels
                         (e.g. 95% and 99.67%): log widths must scale as the z
                         ratio. Strong.
Consistency (reported, never above level 1):
  A.hr.form              interval not log-symmetric, method not stated as Wald;
                         equation (1) of the report is then not applied
  A.hr.p_value           report 5.2: a two-sided Wald p from the same fit as the
                         log-Wald interval. Only when the p is stated as Wald.
  A.hr.counts            arm events add to the total; events <= patients

Row fields: hr, lo, hi (printed strings), level, ci_method ("wald" | "lr" |
"profile" | "exact" | "score" | "unknown"), p_value, p_test ("wald" | "log-rank"
| "score" | "unknown"), p_sided (1 or 2), events_arm1, events_arm0,
events_total, n_total, alt_cis [{level, lo, hi}], label, source.
"""
from __future__ import annotations

import math

from common import Finding, infer_decimals, norm_cdf, rounding_cell, z_for_level

TOL = 1e-12
MISSING = (None, "", "NC", "NR", "NE", "NA")


def _cell(v):
    lo, hi = rounding_cell(float(v), infer_decimals(str(v)), positive=True)
    return math.log(lo), math.log(hi)


def symmetry_gap(row):
    """Smallest |log HR - (log L + log U)/2| over the rounding cells (0 when a
    log-symmetric reading exists), and the printed log half-width."""
    B, X, Y = _cell(row["hr"]), _cell(row["lo"]), _cell(row["hi"])
    mid = ((X[0] + Y[0]) / 2, (X[1] + Y[1]) / 2)
    gap = max(0.0, mid[0] - B[1], B[0] - mid[1])
    half = (math.log(float(row["hi"])) - math.log(float(row["lo"]))) / 2
    return gap, half


def log_wald_ok(row):
    """True when equation (1) may be applied: numeric, ordered, log-symmetric
    within rounding, and not an interval stated to be of another kind."""
    if any(row.get(k) in MISSING for k in ("hr", "lo", "hi")):
        return False
    if (row.get("ci_method") or "unknown").lower() not in ("wald", "unknown"):
        return False
    try:
        lo, hr, hi = float(row["lo"]), float(row["hr"]), float(row["hi"])
    except (TypeError, ValueError):
        return False
    if not 0 < lo < hi:
        return False
    return symmetry_gap(row)[0] <= TOL


def check_row(row: dict) -> list[Finding]:
    label, src = row.get("label", "?"), row.get("source")
    out: list[Finding] = []

    def F(check, tier, status, msg, **kw):
        out.append(Finding(check=check, tier=tier, status=status, item=label, message=msg,
                           source=src, **kw))

    D1, D0, D, n = (row.get(k) for k in ("events_arm1", "events_arm0", "events_total", "n_total"))
    if None not in (D1, D0, D) and D1 + D0 != D:
        F("A.hr.counts", "A", "fail", f"Arm events {D1} + {D0} differ from the total {D}.")
    if D is None and None not in (D1, D0):
        D = D1 + D0
    if None not in (D, n) and D > n:
        F("A.hr.counts", "A", "fail", f"{D} events exceed {n} patients for a first-event endpoint.",
          assumptions=["at most one analysed event per patient"])
    if any(row.get(k) in MISSING for k in ("hr", "lo", "hi")):
        return out
    try:
        hr, lo, hi = float(row["hr"]), float(row["lo"]), float(row["hi"])
    except (TypeError, ValueError):
        return out
    if not (hr > 0 and lo > 0 and hi > 0):
        return out
    B, X, Y = _cell(row["hr"]), _cell(row["lo"]), _cell(row["hi"])
    method = (row.get("ci_method") or "unknown").lower()

    # point estimate inside its own interval (any interval method)
    if B[1] < X[0] - TOL or B[0] > Y[1] + TOL:
        F("A.hr.point_outside_ci", "A", "fail",
          f"HR {row['hr']} lies outside its interval ({row['lo']}, {row['hi']}) for every reading "
          "of the printed digits.", severity="strong", premise="none",
          alternative_explanations=["transcription error in one limit", "limits of another row"])
        return out
    if X[0] > Y[1]:
        F("A.hr.counts", "A", "fail", "Lower limit exceeds upper limit.")
        return out

    # log symmetry: a constraint only when the paper states a Wald interval
    gap, half = symmetry_gap(row)
    if gap > TOL and method in ("wald", "unknown"):
        frac_gap = gap / half if half > 0 else float("inf")
        if method == "wald":
            F("A.hr.log_symmetry", "A", "fail",
              f"Stated log-Wald interval, but the HR is {gap:.4f} on the log scale from the geometric "
              f"midpoint for every reading ({frac_gap:.0%} of the log half-width).",
              severity="strong" if frac_gap >= 0.25 else "weak", premise="stated",
              details={"log_gap": gap, "fraction_of_half_width": frac_gap},
              alternative_explanations=["HR and interval from different models",
                                        "transcription error in one limit"])
        else:
            F("A.hr.form", "A", "fail",
              f"Interval is not log-symmetric about the HR (gap {gap:.4f}, {frac_gap:.0%} of the "
              "log half-width) and the CI method is not stated. Information checks skip this row.",
              details={"log_gap": gap, "fraction_of_half_width": frac_gap},
              alternative_explanations=["profile-likelihood, score or exact interval",
                                        "transcription error"])

    # same HR at several confidence levels
    z = z_for_level(float(row.get("level", 95)))
    for alt in row.get("alt_cis", []) or []:
        z2 = z_for_level(float(alt["level"]))
        X2, Y2 = _cell(alt["lo"]), _cell(alt["hi"])
        w1 = (Y[0] - X[1], Y[1] - X[0])
        w2 = (Y2[0] - X2[1], Y2[1] - X2[0])
        if w2[0] <= 0 or w2[1] <= 0:
            continue
        lo_r, hi_r, target = w1[0] / w2[1], w1[1] / w2[0], z / z2
        ok = lo_r - 1e-9 <= target <= hi_r + 1e-9
        F("A.hr.multi_level", "A", "pass" if ok else "fail",
          f"{float(row.get('level', 95)):g}% vs {float(alt['level']):g}% width ratio must equal "
          f"{target:.4f}; the printed digits allow [{lo_r:.4f}, {hi_r:.4f}].",
          severity=None if ok else "strong", premise="stated",
          assumptions=["both intervals log-Wald from the same estimate and SE"])

    # report 5.2: Wald p from the same fit
    p = row.get("p_value")
    if p not in MISSING and (row.get("p_test") or "").lower() == "wald" and gap <= TOL:
        out.extend(_wald_p(row, B, X, Y, z, label, src))
    return out


def _wald_p(row, B, X, Y, z, label, src):
    sides = 1 if str(row.get("p_sided", 2)) == "1" else 2
    s_lo, s_hi = (Y[0] - X[1]) / (2 * z), (Y[1] - X[0]) / (2 * z)
    if s_lo <= 0:
        return []
    b_min = 0.0 if B[0] <= 0 <= B[1] else min(abs(B[0]), abs(B[1]))
    b_max = max(abs(B[0]), abs(B[1]))
    p_min = sides * (1 - norm_cdf(b_max / s_lo))
    p_max = sides * (1 - norm_cdf(b_min / s_hi))
    txt = str(row["p_value"]).replace(" ", "")
    if txt.startswith("<"):
        bound = float(txt[1:].lstrip("="))
        ok = p_min < bound
        printed = (0.0, bound)
    elif txt.startswith(">"):
        bound = float(txt[1:].lstrip("="))
        ok = p_max > bound
        printed = (bound, 1.0)
    else:
        printed = rounding_cell(float(txt), infer_decimals(txt))
        ok = not (p_max < printed[0] - 1e-12 or p_min > printed[1] + 1e-12)
    return [Finding("A.hr.p_value", "A", "pass" if ok else "fail", label,
                    f"Wald p from the interval lies in [{p_min:.3g}, {p_max:.3g}]; printed {row['p_value']}.",
                    source=src, premise="stated",
                    alternative_explanations=["p from a log-rank or score test", "p from another model"])]
