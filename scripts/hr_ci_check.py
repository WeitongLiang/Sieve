"""Tier-A feasibility checks for a reported hazard ratio and confidence interval.

Theory: outcome_audit_memo.pdf, sections 2-5. For an unweighted, unpenalized
Cox fit with model-based (inverse observed information) variance, each event
contributes at most 1/4 unit of information, so

    s^2 >= 4/D            (total events only)
    s^2 >= 1/D1 + 1/D0    (events by arm)

and a likelihood-ratio interval with cutoff c = z^2 must satisfy
    b - log L >= 2 z / sqrt(D)   and   log U - b >= 2 z / sqrt(D).

All checks are done jointly over the rounding cells of the printed HR, L, U,
so a row fails only if *no* unrounded triple is compatible.

Input row (dict; strings preferred so the printed precision is kept):
  label, hr, lo, hi            e.g. "0.42", "0.29", "0.60"
  level                        CI level, default 95 (CheckMate 816 uses 97.38!)
  events_total | events_arm1 + events_arm0
  n_total                      optional, enables D <= n check
  ci_method                    "wald" | "lr" | "unknown" (default) | "other"
  variance                     "model" (default) | "robust" | "unknown"
  weighted / penalized         bool, default False
  stratified                   bool (bounds still hold; see memo 2.3)
  p_value, p_test              optional, for the soft p-vs-CI check
  p_sided                      1 when the paper states one-sided p values (default 2)
  source                       page/figure reference
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from typing import Optional

from common import (Finding, dump, infer_decimals, norm_cdf, rounding_cell,
                    z_for_level)

TOL = 1e-11  # log-scale feasibility tolerance (memo appendix C)


def _num(v):
    return float(v) if not isinstance(v, (int, float)) else float(v)


def _cells(row):
    """Log-scale rounding cells for HR, L, U."""
    out = {}
    for key in ("hr", "lo", "hi"):
        raw = row[key]
        dec = row.get(f"{key}_decimals")
        if dec is None and isinstance(raw, str):
            dec = infer_decimals(raw)
        lo, hi = rounding_cell(_num(raw), dec, positive=True)
        out[key] = (math.log(lo), math.log(hi), dec)
    return out


def _max_wald_width(B, X, Y):
    """max (y - x) s.t. x in X, y in Y, x + y = 2b, b in B.  Returns None if
    infeasible. 2-D LP solved by vertex enumeration of the feasible polygon."""
    xl, xu = X
    yl, yu = Y
    sl, su = 2 * B[0], 2 * B[1]
    # half-planes a*x + b*y <= c
    hp = [(-1, 0, -xl), (1, 0, xu), (0, -1, -yl), (0, 1, yu),
          (-1, -1, -sl), (1, 1, su)]
    lines = [(-1, 0, -xl), (0, -1, -yl), (1, 1, su), (1, 1, sl),
             (1, 0, xu), (0, 1, yu)]
    best = None
    for (a1, b1, c1), (a2, b2, c2) in itertools.combinations(lines, 2):
        det = a1 * b2 - a2 * b1
        if abs(det) < 1e-15:
            continue
        x = (c1 * b2 - c2 * b1) / det
        y = (a1 * c2 - a2 * c1) / det
        if all(a * x + b * y <= c + TOL for a, b, c in hp):
            w = y - x
            best = w if best is None else max(best, w)
    return best


def _jensen_lr(D, p, delta):
    """Upper envelope (memo eq. 10) of twice the LR drop at log-HR offset delta."""
    return 2 * D * (math.log(1 - p + p * math.exp(delta)) - p * delta)


def check_row(row: dict) -> list[Finding]:
    label = row.get("label", "?")
    src = row.get("source")
    level = float(row.get("level", 95))
    z = z_for_level(level)
    method = (row.get("ci_method") or "unknown").lower()
    method_stated = method if method in ("wald", "lr") else None
    variance = (row.get("variance") or "model").lower()
    D1, D0 = row.get("events_arm1"), row.get("events_arm0")
    D = row.get("events_total")
    if D is None and D1 is not None and D0 is not None:
        D = D1 + D0
    n = row.get("n_total")
    out: list[Finding] = []

    def F(check, tier, status, msg, **kw):
        out.append(Finding(check=check, tier=tier, status=status, item=label,
                           message=msg, source=src, **kw))

    # ---- applicability ---------------------------------------------------
    p_floor_ok = (row.get("hr") not in (None, "", "NC", "NR") and row.get("p_value") is not None
                  and row.get("events_arm1") and row.get("events_arm0")
                  and not (row.get("weighted") or row.get("penalized") or variance == "robust"))
    if any(row.get(k) in (None, "", "NC", "NR") for k in ("hr", "lo", "hi")):
        if p_floor_ok:
            out.extend(_p_floor(row, label, src, wald_known=(method == "wald"),
                                premise="stated" if method == "wald" else "none"))
        F("A.hr_ci", "info", "not_applicable", "HR or CI not reported numerically.")
        return out
    no_D = D is None
    if no_D:
        F("A.hr_ci.width", "info", "not_applicable",
          "No event count for this row; information/width bounds need D "
          "(symmetry check still run).")
    if row.get("weighted") or row.get("penalized") or variance == "robust":
        F("A.hr_ci", "info", "not_applicable",
          "Weighted/penalized fit or robust (sandwich) variance: the 1/4-per-event "
          "information bound does not apply (memo 2.3).")
        return out
    if D1 is not None and D0 is not None and D1 + D0 != D:
        F("A.counts.arm_sum", "A", "fail",
          f"Arm events {D1}+{D0} != total {D}.", margin=-(abs(D1 + D0 - D)))
    if n is not None and D is not None and D > n:
        F("A.counts.events_le_n", "A", "fail",
          f"Events {D} exceed analysed n {n} for a single-failure endpoint.",
          margin=n - D, assumptions=["at most one analysed event per patient"])

    cells = _cells(row)
    B, X, Y = cells["hr"][:2], cells["lo"][:2], cells["hi"][:2]
    b_mid = math.log(_num(row["hr"]))
    s_print = (math.log(_num(row["hi"])) - math.log(_num(row["lo"]))) / (2 * z)
    rho = (4 / (D * s_print**2) if s_print > 0 else float("inf")) if D else None
    common_assump = [f"{level:g}% interval with z={z:.5f}",
                     "unweighted, unpenalized Cox fit; model-based variance",
                     "closed two-sided rounding cells of the printed digits"]
    if row.get("stratified"):
        common_assump.append("stratified Cox (bounds hold stratum-wise, memo 2.3)")

    req_total = 2 * z * math.sqrt(4 / D) if D else None
    req_arm = (2 * z * math.sqrt(1 / D1 + 1 / D0)) if (D1 and D0) else None
    details = {"s_printed": round(s_print, 5), "rho_printed": round(rho, 5) if rho else None,
               "D": D, "D1": D1, "D0": D0, "z": round(z, 6)}

    # ---- Wald checks ------------------------------------------------------
    wald_fail = False
    if method in ("wald", "unknown"):
        sym_lo = max(B[0], (X[0] + Y[0]) / 2)
        sym_hi = min(B[1], (X[1] + Y[1]) / 2)
        sym_margin = sym_hi - sym_lo
        if sym_margin < -TOL:
            wald_fail = True
            F("A.hr_ci.wald_symmetry", "A", "fail",
              "HR is not the geometric midpoint of the CI for any values inside "
              "the rounding cells (log-Wald intervals are symmetric).",
              margin=sym_margin, assumptions=common_assump + ["log-Wald interval"],
              alternative_explanations=["LR / score / exact interval",
                                        "HR from a different model than the CI",
                                        "transcription or typesetting error"],
              details=dict(details, sqrt_LU_cell=[math.exp((X[0]+Y[0])/2),
                                                  math.exp((X[1]+Y[1])/2)],
                           hr_cell=[math.exp(B[0]), math.exp(B[1])]))
        else:
            F("A.hr_ci.wald_symmetry", "A", "pass",
              f"Wald symmetry satisfiable within rounding; slack {sym_margin:.5f}.",
              margin=sym_margin)
        wmax = _max_wald_width(B, X, Y)
        for name, req in (("total", req_total), ("arm", req_arm)):
            if req is None or wmax is None:
                continue
            m = wmax - req
            if m < -TOL:
                wald_fail = True
                F(f"A.hr_ci.wald_width_{name}", "A", "fail",
                  f"CI too narrow for the reported events ({name} bound): "
                  f"max feasible log-width {wmax:.5f} < required {req:.5f}.",
                  margin=m, assumptions=common_assump + ["log-Wald interval"],
                  alternative_explanations=["fewer events than printed in the analysis",
                                            "robust or other variance estimator",
                                            "transcription error in CI or counts"],
                  details=details)
            else:
                F(f"A.hr_ci.wald_width_{name}", "A", "pass",
                  f"Wald width bound ({name}) satisfiable; slack {m:.5f} on log scale.",
                  margin=m, details=details)

    # ---- LR checks --------------------------------------------------------
    lr_fail = False
    if method in ("lr", "unknown") and not no_D:
        cprime = 2 * z / math.sqrt(D)
        m = min(B[1], Y[1] - cprime) - max(B[0], X[0] + cprime)
        if m < -TOL:
            lr_fail = True
            F("A.hr_ci.lr_onesided", "A", "fail",
              "One side of the CI is closer to the HR than any likelihood-ratio "
              f"interval with D={D} allows (needs >= {cprime:.5f} each side).",
              margin=m, assumptions=common_assump + ["likelihood-ratio interval"],
              details=details)
        else:
            F("A.hr_ci.lr_onesided", "A", "pass",
              f"LR one-sided width bound satisfiable; slack {m:.5f}.", margin=m,
              details=details)
        if D1 and D0 and not row.get("covariates"):  # Jensen envelope: treatment-only fit only
            p = D1 / D
            c = z * z
            gL = lambda b: _jensen_lr(D, p, X[0] - b)
            gU = lambda b: _jensen_lr(D, p, Y[1] - b)
            okL = [b for b in _grid(B) if gL(b) >= c - 1e-9]
            okU = [b for b in _grid(B) if gU(b) >= c - 1e-9]
            feasible = bool(okL and okU and min(okL) <= max(okU) + 1e-12)
            if not feasible:
                lr_fail = True
                F("A.hr_ci.lr_jensen", "A", "fail",
                  "LR interval incompatible with arm-specific event split "
                  "(Jensen envelope, memo eq. 10).",
                  assumptions=common_assump + ["likelihood-ratio interval",
                               "treatment-only scalar fit (envelope not proven with covariates)"],
                  details=details)

    # ---- combine for unknown method --------------------------------------
    # A row is a Tier-A certificate under an unknown CI construction only if it
    # fails under EVERY plausible construction. One-sided failures are demoted:
    # Wald-only failure -> the CI may be profile likelihood (asymmetric);
    # LR-only failure  -> the CI is simply a Wald interval (symmetric).
    # Infer the construction when the paper does not state it: a log-symmetric
    # CI whose printed p equals the Wald p implied by that CI is a Wald interval.
    inferred = None
    if method == "unknown" and row.get("p_value") is not None and s_print > 0:
        txt = str(row["p_value"]).replace(" ", "")
        if not txt.startswith(("<", ">")):
            pw = 2 * (1 - norm_cdf(abs(b_mid) / s_print))
            sym_ok = not any(f.check == "A.hr_ci.wald_symmetry" and f.hit for f in out)
            if sym_ok and abs(pw - float(txt)) <= 0.15 * max(pw, float(txt)) + 0.5 * 10 ** -infer_decimals(txt):
                inferred = "wald"
                details["ci_method_inferred"] = "wald (log-symmetric CI; printed p matches CI-implied Wald p %.4g)" % pw
    if inferred == "wald":
        method = "wald"
        for f in out:
            if f.check.startswith("A.hr_ci.wald") and f.hit and not lr_fail:
                f.premise = "inferred"
                f.assumptions.append("PREMISE INFERRED, not stated: CI method taken as Wald because it is "
                                     "symmetric on the log scale and the printed p equals the Wald p implied "
                                     "by the CI. Under a profile-likelihood CI this row is not excluded.")
        for f in out:
            if f.check.startswith("A.hr_ci.lr") and f.hit:
                f.set_tier("info", "pass")
                f.check = "info." + f.check[2:]
                f.message = "Not an LR interval (CI inferred to be Wald)."

    def demote(prefix, note):
        for f in out:
            if f.check.startswith(prefix) and f.hit:
                f.set_tier("C", "flag")
                f.check = "C." + f.check[2:]
                f.message += note
    if method == "unknown":
        if no_D and wald_fail:
            demote("A.hr_ci.wald", " [CI method unknown and D missing: LR check impossible]")
        elif wald_fail and not lr_fail:
            demote("A.hr_ci.wald", " [Wald only; standard LR interval not excluded]")
            F("C.hr_ci.method_dependent", "C", "flag",
              "Fails under Wald but not under standard LR: incompatibility depends on "
              "the CI construction; check Methods/SMP for profile-likelihood CIs.",
              details=details)
        elif lr_fail and not wald_fail:
            for f in out:
                if f.check.startswith("A.hr_ci.lr") and f.hit:
                    f.set_tier("info", "pass")
                    f.check = "info." + f.check[2:]
                    f.message = ("Not an LR interval (" + f.message.rstrip(".") +
                                 "); compatible with a Wald interval, which is consistent.")

    # ---- same HR, CIs at several levels (e.g. 99.67% and 95%) -------------
    for alt in row.get("alt_cis", []) or []:
        z2 = z_for_level(float(alt["level"]))
        X2 = rounding_cell(_num(alt["lo"]), infer_decimals(str(alt["lo"])), positive=True)
        Y2 = rounding_cell(_num(alt["hi"]), infer_decimals(str(alt["hi"])), positive=True)
        w1 = (Y[0] - X[1], Y[1] - X[0])                       # log widths, main CI
        w2 = (math.log(Y2[0]) - math.log(X2[1]), math.log(Y2[1]) - math.log(X2[0]))
        lo_ratio, hi_ratio = w1[0] / w2[1], w1[1] / w2[0]
        target = z / z2
        ok = lo_ratio - 1e-9 <= target <= hi_ratio + 1e-9
        F("A.hr_ci.multi_level", "A", "pass" if ok else "fail",
          f"{level:g}% vs {float(alt['level']):g}% CI width ratio must be z-ratio "
          f"{target:.4f}; feasible range [{lo_ratio:.4f}, {hi_ratio:.4f}].",
          assumptions=["both intervals log-Wald from the same estimate and SE"],
          margin=min(target - lo_ratio, hi_ratio - target))

    # ---- information ratio (descriptive) ---------------------------------
    if D1 and D0 and s_print > 0:
        rho_arm = (1 / D1 + 1 / D0) / s_print**2
        details["rho_arm_printed"] = round(rho_arm, 4)
        if rho_arm > 1 and not any(f.hit and f.check.startswith("A.hr_ci.wald") for f in out):
            F("info.hr_ci.rounding_rescued", "info", "flag",
              f"At the printed digits the CI is narrower than the arm-specific information "
              f"bound (ratio {rho_arm:.3f} > 1); only rounding of the printed endpoints "
              "reconciles it. Seen in 5 rows of the clean NIAGARA forest plot: recorded for calibration only.",
              details=details)
    if method_stated:
        for f in out:
            if f.tier == "A" and f.hit and f.premise == "none" and \
                    f.check.startswith(("A.hr_ci.wald", "A.hr_ci.lr", "A.hr_ci.multi_level")):
                f.premise = "stated"
    if p_floor_ok:
        out.extend(_p_floor(row, label, src, wald_known=(method == "wald"),
                            premise=("inferred" if inferred == "wald" else
                                     "stated" if method_stated == "wald" else "none")))
    if rho: F("info.hr_ci.rho", "info", "pass",
      f"Printed-width information ratio rho = 4/(D s^2) = {rho:.4f} "
      "(values near 1 are normal for balanced trials; not evidence by itself).",
      details=details)

    # ---- soft p-value consistency ----------------------------------------
    if row.get("p_value") is not None:
        out.extend(_p_check(row, b_mid, s_print, label, src))
    return out


def _p_floor(row, label, src, wald_known=False, premise="none"):
    """A Wald test of log HR has z = |b|/s with s^2 >= 1/D1 + 1/D0, so the
    two-sided p value cannot be smaller than 2(1 - Phi(|b|max / sqrt(1/D1+1/D0)))
    where |b|max uses the HR rounding cell. Applies to Wald/score-type p values
    from an unweighted Cox fit (also with covariates); a log-rank p is close
    to the score p, so it is checked too but flagged softly."""
    dec = row.get("hr_decimals") or infer_decimals(str(row["hr"]))
    lo_h, hi_h = rounding_cell(float(row["hr"]), dec, positive=True)
    bmax = max(abs(math.log(lo_h)), abs(math.log(hi_h)))
    s_min = math.sqrt(1 / row["events_arm1"] + 1 / row["events_arm0"])
    sides = 1 if str(row.get("p_sided", 2)) == "1" else 2   # stated one-sided p values
    p_min = sides * (1 - norm_cdf(bmax / s_min))
    txt = str(row["p_value"]).replace(" ", "")
    if txt.startswith(">"):
        return []
    upper = float(txt.lstrip("<="))
    p_hi = upper if txt.startswith("<") else rounding_cell(upper, infer_decimals(txt))[1]
    test = (row.get("p_test") or "").lower()
    ok = p_hi >= p_min - 1e-12
    D = row["events_arm1"] + row["events_arm0"]
    # LR/score statistics are bounded through the curvature bound D/4 only
    p_min_lr = sides * (1 - norm_cdf(bmax * math.sqrt(D) / 2))
    if "log-rank" in test or "logrank" in test:
        # the log-rank (score at b=0) statistic is not tied to the arm-specific
        # bound; only the D/4 curvature floor is used, as a soft check
        ok = p_hi >= p_min_lr - 1e-12
        tier = "C"
    elif wald_known or "wald" in test:
        tier = "A"
        if "wald" in test:
            premise = "stated"
        if p_hi < p_min_lr - 1e-12:
            premise = "none"          # below the LR/score floor too: no premise needed
    else:
        # test not stated: below the LR/score-curvature floor excludes Wald and LR
        # tests, but a score (log-rank-type) statistic is not bounded by b and D,
        # so the verdict rests on the inferred premise "not a score test"
        tier = "A" if p_hi < p_min_lr - 1e-12 else "C"
        premise = "inferred"
    return [Finding(f"{tier}.hr_ci.p_floor" if not ok else "A.hr_ci.p_floor", tier if not ok else "A",
                    "pass" if ok else ("fail" if tier == "A" else "flag"),
                    label, f"With D1={row['events_arm1']}, D0={row['events_arm0']} and HR {row['hr']}, "
                    f"a Wald p cannot be below {p_min:.3g} (LR/score: {p_min_lr:.3g}); printed {row['p_value']}."
                    + ("" if ok or tier == "A" else " [test not known to be Wald]"),
                    margin=math.log10(p_hi / p_min) if p_hi > 0 and p_min > 0 else p_hi - p_min,
                    source=src, premise=premise,
                    assumptions=["Wald-type test from an unweighted Cox fit, model-based variance"]
                    + (["PREMISE INFERRED: test taken as Wald or LR (not a score/log-rank "
                        "test), which the paper does not state"] if premise == "inferred" else []))]


def _grid(B, k=400):
    return [B[0] + (B[1] - B[0]) * i / k for i in range(k + 1)]


def _p_check(row, b, s, label, src):
    """Compare reported p with the Wald p implied by HR/CI (Tier C only:
    log-rank vs Wald, stratification and multiplicity adjustments differ)."""
    p_rep = row["p_value"]
    if isinstance(p_rep, str):
        txt = p_rep.replace(" ", "")
        bound = txt[0] if txt[0] in "<>" else "="
        val = float(txt.lstrip("<>="))
    else:
        bound, val = "=", float(p_rep)
    zstat = abs(b) / s if s > 0 else float("inf")
    p_wald = (1 if str(row.get("p_sided", 2)) == "1" else 2) * (1 - norm_cdf(zstat))
    if bound == "<":
        ok = p_wald < val * 3
    elif bound == ">":
        ok = p_wald > val / 3
    else:
        ok = val / 3 <= p_wald <= val * 3 or abs(p_wald - val) < 0.01
    sig_flip = (p_wald < 0.05) != ((val < 0.05) if bound != ">" else False)
    status = "pass" if ok and not sig_flip else "flag"
    return [Finding(check="C.hr_ci.p_consistency", tier="C", status=status,
                    item=label, source=src,
                    message=f"Reported p {p_rep} vs Wald p from HR/CI {p_wald:.3g}"
                    + ("" if status == "pass" else " (discordant)"),
                    p_value=None,
                    assumptions=["reported p may come from a stratified log-rank test"],
                    details={"p_wald": p_wald, "p_test": row.get("p_test")})]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json", help="JSON file: a list of rows, or {'rows': [...]}")
    a = ap.parse_args(argv)
    data = json.load(open(a.json, encoding="utf-8"))
    rows = data["rows"] if isinstance(data, dict) else data
    findings = [f for r in rows for f in check_row(r)]
    print(dump(findings))


if __name__ == "__main__":
    sys.exit(main())
