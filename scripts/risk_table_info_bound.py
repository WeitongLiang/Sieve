"""Sparse-risk-table information bound (memo section 8) - Tier A.

For an unstratified, treatment-only Cox fit (Breslow or Efron ties, model-based
variance) the observed information at the estimate is
    I = sum_j q_j (1 - q_j),  q_j = r1j e^b / (r0j + r1j e^b),  sum_j q_j = D1.
A printed number-at-risk table brackets every risk set inside an interval:
    B_ak <= r_aj <= A_ak   (A = at risk at interval start, B = at its end)
so q_j lies in [l_k, u_k] with
    l_k = B1k e^b- / (A0k + B1k e^b-),   u_k = A1k e^b+ / (B0k + A1k e^b+),
where [b-, b+] is the log-rounding cell of the printed HR.
Events in interval k cannot exceed its exits cap_k = (A1k-B1k) + (A0k-B0k).

Upper bound by Lagrangian duality (a certificate: valid for every multiplier):
    I <= U(mu) = mu*D1 + max_{0<=D_k<=cap_k, sum D_k = D} sum_k D_k phi_k(mu),
    phi_k(mu) = max_{q in [l_k,u_k]} q(1-q) - mu*q.
We minimise U over mu numerically; any mu gives a valid bound, so numerical
inaccuracy can only make the bound looser, never invalid.

A Wald CI then needs log-width >= 2 z / sqrt(I_max). Failure inside the
rounding cells is a Tier-A incompatibility (under the stated conventions).

Not applicable to stratified or covariate-adjusted HRs (risk sets are then
weighted within strata/covariates; memo 2.3) - most sponsor primary analyses
are stratified, so this check mainly bites on unstratified analyses and on
subgroup curves with their own risk tables.

Input (one endpoint):
  {"label": "OS", "hr": "0.75", "lo": "0.59", "hi": "0.93", "level": 95,
   "events_arm1": 136, "events_arm0": 169, "stratified": false,
   "covariates": false, "ci_method": "wald"|"unknown",
   "times": [0, 3, ...], "at_risk_arm1": [...], "at_risk_arm0": [...]}
Risk-table convention: counts are "number with follow-up >= t".
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from common import Finding, dump, infer_decimals, rounding_cell, z_for_level
from hr_ci_check import _max_wald_width, TOL


def envelopes(A1, B1, A0, B0, bm, bp):
    eb_m, eb_p = math.exp(bm), math.exp(bp)
    den_l = A0 + B1 * eb_m
    den_u = B0 + A1 * eb_p
    l = (B1 * eb_m / den_l) if den_l > 0 else 0.0
    u = (A1 * eb_p / den_u) if den_u > 0 else 1.0
    return max(0.0, min(l, 1.0)), max(0.0, min(u, 1.0))


def info_upper_bound(times, r1, r0, D1, D0, bm, bp, n_mu=2001):
    """Return (I_max, details). Intervals include a tail after the last time."""
    K = len(times)
    ints = []
    for k in range(K):
        A1, A0 = r1[k], r0[k]
        B1, B0 = (r1[k + 1], r0[k + 1]) if k + 1 < K else (0, 0)
        cap = (A1 - B1) + (A0 - B0)
        if cap <= 0:
            continue
        l, u = envelopes(A1, B1, A0, B0, bm, bp)
        ints.append((l, u, cap))
    D = D1 + D0
    if sum(c for _, _, c in ints) < D:
        return None, {"error": "events exceed exits implied by the risk table"}

    def U(mu):
        vals = []
        for l, u, cap in ints:
            q = min(max((1 - mu) / 2, l), u)
            vals.append((q * (1 - q) - mu * q, cap))
        vals.sort(key=lambda t: -t[0])
        rem, tot = D, 0.0
        for phi, cap in vals:
            take = min(cap, rem)
            tot += take * phi
            rem -= take
            if rem <= 0:
                break
        return mu * D1 + tot

    # coarse grid then golden-section refinement (U is convex in mu)
    grid = [-3 + 6 * i / (n_mu - 1) for i in range(n_mu)]
    vals = [U(m) for m in grid]
    i = min(range(n_mu), key=vals.__getitem__)
    a, b = grid[max(i - 1, 0)], grid[min(i + 1, n_mu - 1)]
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    for _ in range(100):
        if U(c) < U(d):
            b = d
        else:
            a = c
        c, d = b - g * (b - a), a + g * (b - a)
    best = min(vals[i], U((a + b) / 2))
    return min(best, D1 * D0 / D), {"n_intervals": len(ints), "mu_opt": (a + b) / 2,
                              "basic_bound_D1D0_over_D": D1 * D0 / D}


def check(spec: dict) -> list[Finding]:
    lab = spec.get("label", "?")
    src = spec.get("source")
    if spec.get("stratified") or spec.get("covariates"):
        return [Finding("A.rt_info.wald_width", "info", "not_applicable", lab,
                        "Stratified or covariate-adjusted HR: risk-table envelopes do "
                        "not bound weighted shares (memo 2.3).", source=src)]
    D1, D0 = spec.get("events_arm1"), spec.get("events_arm0")
    if D1 is None or D0 is None:
        return [Finding("A.rt_info.wald_width", "info", "not_applicable", lab,
                        "Arm-specific event counts needed.", source=src)]
    z = z_for_level(float(spec.get("level", 95)))
    cells = {}
    for k in ("hr", "lo", "hi"):
        lo, hi = rounding_cell(float(spec[k]), infer_decimals(str(spec[k])), positive=True)
        cells[k] = (math.log(lo), math.log(hi))
    Imax, det = info_upper_bound(spec["times"], spec["at_risk_arm1"], spec["at_risk_arm0"],
                                 D1, D0, *cells["hr"])
    if Imax is None:
        return [Finding("A.rt_info.capacity", "A", "fail", lab,
                        "Reported events exceed the exits implied by the risk table.",
                        details=det, source=src)]
    req = 2 * z / math.sqrt(Imax)
    wmax = _max_wald_width(cells["hr"], cells["lo"], cells["hi"])
    det.update({"I_max": Imax, "required_log_width": req, "max_feasible_log_width": wmax})
    if wmax is None:
        return [Finding("A.rt_info.wald_width", "info", "not_applicable", lab,
                        "Wald symmetry already infeasible (see hr_ci_check).", details=det)]
    m = wmax - req
    method = (spec.get("ci_method") or "unknown").lower()
    assump = ["unstratified treatment-only Cox, model-based variance, Wald CI",
              "risk table counts = number with follow-up >= t, both arms same times",
              "closed rounding cells"]
    if m < -TOL:
        tier, status = ("A", "fail") if method == "wald" else ("C", "flag")
        msg = (f"CI narrower than the risk table allows: I_max={Imax:.2f} needs "
               f"log-width >= {req:.5f}, max feasible {wmax:.5f}.")
        if tier == "C":
            msg += " [CI method not stated: Wald-only result]"
        return [Finding(f"{tier}.rt_info.wald_width", tier, status, lab, msg, margin=m, premise="stated",
                        assumptions=assump, details=det, source=src)]
    return [Finding("A.rt_info.wald_width", "A", "pass", lab,
                    f"Risk-table information bound satisfied (I_max={Imax:.2f}, "
                    f"slack {m:.5f}).", margin=m, details=det, source=src)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    a = ap.parse_args(argv)
    spec = json.load(open(a.json, encoding="utf-8"))
    specs = spec if isinstance(spec, list) else [spec]
    print(dump([f for s in specs for f in check(s)]))


if __name__ == "__main__":
    sys.exit(main())
