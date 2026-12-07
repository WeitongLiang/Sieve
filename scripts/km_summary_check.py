"""Checks on printed Kaplan-Meier *summaries* (never on digitised curves).

Inputs are numbers printed in text, tables or under the plot: number-at-risk
table, landmark survival estimates S(t) with CI, medians, event totals.
Reading survival probabilities off curve pixels is out of scope.

Per arm:
  {"arm": "Durvalumab", "n_randomized": 533, "events": 187,
   "risk_table": {"times": [0, 2, 4, ...], "at_risk": [533, 517, ...]},
   "landmarks": [{"t": 24, "S": "67.8", "lo": "63.6", "hi": "71.7",
                  "scale": "percent"}],
   "median": {"value": "NR", "lo": "NR", "hi": "NR"}}

Checks
  A.km.risk_table_start    at_risk(0) vs randomised n (ITT)
  A.km.risk_table_monotone at_risk non-increasing
  A.km.censoring_bounds    memo Proposition 2: integer censoring count C(t)
                           compatible with n, R(t), S(t); derived lower bound
                           on events by t must not exceed the total events
  A.km.landmark_order      S(t) non-increasing in t, in [0,1], CI contains S
  A.km.median_vs_landmark  median m: S(t) <= 0.5 for t >= m, > 0.5 for t < m
  A/C.km.landmark_vs_events   KM S(t) <= (n - E(t))/n, so at most
                           floor(n (1 - S)) events by t; the rest of the total
                           events must fall after t. Fail (A) if t >= the
                           maximum possible follow-up ("max_followup"); flag
                           (C) if they must fall in the last 10% of follow-up.

Landmarks may be given as failure probabilities: {"t": 36, "F": "5.74"}.
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from common import Finding, dump, infer_decimals, rounding_cell


def _cell(v, scale):
    """Rounding cell of a printed probability, returned on the 0-1 scale."""
    if isinstance(v, (int, float)):
        txt = repr(v)
    else:
        txt = str(v)
    dec = infer_decimals(txt)
    lo, hi = rounding_cell(float(txt), dec)
    f = 0.01 if scale == "percent" else 1.0
    return max(0.0, lo * f), min(1.0, hi * f), float(txt) * f


def person_time_bound(arm: dict, endpoint: str = "") -> list[Finding]:
    """S-B8: person-time at risk is bounded by the risk table, since nobody
    enters late: PT <= sum_k R(t_k) (t_{k+1} - t_k) + R(t_last)(max_fu - t_last).
    A printed rate events/PT must therefore be >= events / PT_max.
    Tier C unless the paper states that PT is observed time at risk: rates per
    'patient-years' are sometimes computed as n x planned follow-up."""
    r = arm.get("rate")
    rt = arm.get("risk_table") or {}
    t, R = rt.get("times") or [], rt.get("at_risk") or []
    out = []
    if arm.get("person_time") is not None and len(t) >= 2:
        # lower bound needs nothing but the risk table: everyone at risk at
        # t_{k+1} was at risk throughout (t_k, t_{k+1}]
        unit = float(arm.get("time_units_per_year", 12))
        pt_min = sum(R[k + 1] * (t[k + 1] - t[k]) for k in range(len(t) - 1)) / unit
        lo_c, hi_c = rounding_cell(float(arm["person_time"]), infer_decimals(str(arm["person_time"])))
        lab0 = f"{endpoint} / {arm.get('arm', '?')}"
        if hi_c + 1e-9 < pt_min:
            out.append(Finding("A.km.person_time_floor", "A", "fail", lab0,
                               f"Risk table forces at least {pt_min:.1f} person-years; printed {arm['person_time']}.",
                               margin=hi_c - pt_min, premise="stated",
                               assumptions=["risk table and person-time refer to the same population",
                                            "R(t) counts patients still under follow-up at t"],
                               alternative_explanations=["person-time of a different endpoint or population"]))
        else:
            # how much of the in-table censoring/event time the printed PT leaves room for
            slack = hi_c - pt_min
            drop = sum(R[k] - R[k + 1] for k in range(len(t) - 1))
            half = sum((R[k] - R[k + 1]) * (t[k + 1] - t[k]) / 2 for k in range(len(t) - 1)) / unit
            msg = (f"Printed {arm['person_time']} PY >= risk-table floor {pt_min:.1f}; slack {slack:.1f} PY for "
                   f"{drop} patients leaving the table (mid-interval leaving would add {half:.1f}) "
                   f"plus {R[-1]} still at risk at t={t[-1]}.")
            if slack < 0.25 * half:
                out.append(Finding("C.km.person_time_tight", "C", "flag", lab0, msg + " Requires almost all "
                                   "leaving at interval starts and almost no follow-up beyond the last time.",
                                   margin=slack - 0.25 * half,
                                   alternative_explanations=["administrative censoring clustered at visit dates",
                                                             "person-time of a different endpoint"]))
            else:
                out.append(Finding("A.km.person_time_floor", "A", "pass", lab0, msg))
    if not r or len(t) < 2 or arm.get("max_followup") is None:
        return out
    per = float(r.get("per", 1000))
    unit = float(r.get("time_units_per_year", 12))
    pt_max = sum(R[k] * (t[k + 1] - t[k]) for k in range(len(t) - 1))
    pt_max += R[-1] * max(0.0, float(arm["max_followup"]) - t[-1])
    pt_max /= unit
    E = int(r["events"])
    lo, hi = rounding_cell(float(r["value"]), infer_decimals(str(r["value"])))
    rate_min = E / pt_max * per
    lab = f"{endpoint} / {arm.get('arm', '?')}"
    stated = (r.get("pt_definition") == "observed")
    if rate_min <= hi + 1e-12:
        return out + [Finding("A.km.person_time_bound", "A", "pass", lab,
                        f"Rate {r['value']} per {per:g} PY >= {rate_min:.2f} allowed by the risk table.")]
    tier = "A" if stated else "C"
    return out + [Finding(f"{tier}.km.person_time_bound", tier, "fail", lab,
                    f"{E} events over at most {pt_max:.1f} person-years (risk table) gives at least "
                    f"{rate_min:.1f} per {per:g} PY; printed {r['value']}. The denominator exceeds the "
                    "time patients can have been at risk.", premise="stated",
                    margin=hi - rate_min,
                    assumptions=["no late entry; risk table counts R(t-) at the printed times",
                                 "PT = observed time at risk (not n x planned follow-up)"],
                    alternative_explanations=["PT computed as n x planned follow-up",
                                              "time after censoring or after the event counted"])]


def nested_endpoints(endpoints: list) -> list[Finding]:
    """S-B8 generalised (PFS <= OS): an endpoint whose events include every
    event of another (all fractures vs hip fractures, PFS vs OS), analysed with
    the same censoring, has at each time no more patients at risk, at least as
    many first events and no larger survival. Declared by "contains": name."""
    out = []
    by = {e.get("name"): e for e in endpoints}
    for broad in endpoints:
        nm = broad.get("contains")
        if not nm or nm not in by:
            continue
        narrow = by[nm]
        for ab in broad.get("arms", []):
            an = next((a for a in narrow.get("arms", []) if a.get("arm") == ab.get("arm")), None)
            if an is None:
                continue
            lab = f"{broad['name']} vs {nm} / {ab.get('arm')}"
            tb, rb = (ab.get("risk_table") or {}).get("times") or [], (ab.get("risk_table") or {}).get("at_risk") or []
            tn, rn = (an.get("risk_table") or {}).get("times") or [], (an.get("risk_table") or {}).get("at_risk") or []
            common = {t: (rb[i], rn[tn.index(t)]) for i, t in enumerate(tb) if t in tn}
            bad = [(t, x, y) for t, (x, y) in sorted(common.items()) if x > y]
            if common:
                out.append(Finding("A.km.nested_risk_table", "A", "fail" if bad else "pass", lab,
                                   (f"At risk for the broader endpoint exceeds the narrower one at "
                                    + ", ".join(f"t={t}: {x} > {y}" for t, x, y in bad)
                                    + ". Anyone still at risk of a first event of any kind is also still "
                                    "at risk of the narrower event.") if bad else
                                   f"Risk tables nested at {len(common)} common times.",
                                   premise="stated", exact=True,
                                   assumptions=["the two analyses use the same censoring rules (stated)"],
                                   alternative_explanations=["different censoring rules for the two endpoints",
                                                             "transcription error in one risk table"]))
            eb, en = ab.get("events"), an.get("events")
            if eb is not None and en is not None:
                out.append(Finding("A.km.nested_events", "A", "fail" if eb < en else "pass", lab,
                                   f"First events: broader {eb}, narrower {en}.", premise="stated", exact=True))
    return out


def greenwood_floor(N, S_cell, L_cell, U_cell, level=95.0):
    """Handbook S-B5. Whatever the censoring, the Greenwood sum at a landmark
    satisfies G >= (1-S)/(N S) (equality without censoring; Peto's variance
    obeys the same floor because R(t) <= N S(t)). Each scale's CI half-width
    must then be >= z sqrt(G) (log), z S sqrt(G) (plain), z sqrt(G)/|log S|
    (log-log). Sides truncated at 0 or 1 are skipped; each side may use its own
    S in the cell (enlarges the feasible set). Returns (ok, best_rel_margin,
    per-scale margins) or None if nothing is checkable."""
    from common import z_for_level
    z = z_for_level(level)
    Slo, Shi = S_cell
    if Shi <= 0 or Slo >= 1:
        return None
    grid = [Slo + (Shi - Slo) * i / 20 for i in range(21)]
    grid = [x for x in grid if 0 < x < 1]
    if not grid:
        return None
    lo_min, hi_max = L_cell[0], U_cell[1]
    up_ok, lo_ok = hi_max < 1.0, lo_min > 0.0
    if not (up_ok or lo_ok):
        return None
    lg = lambda x: math.log(-math.log(x))
    scales = {
        "plain": (lambda S, u: u - S, lambda S, l: S - l, lambda S: z * math.sqrt(S * (1 - S) / N)),
        "log": (lambda S, u: math.log(u) - math.log(S), lambda S, l: math.log(S) - math.log(l),
                lambda S: z * math.sqrt((1 - S) / (N * S))),
        "log-log": (lambda S, u: lg(S) - lg(u), lambda S, l: lg(l) - lg(S),
                    lambda S: z * math.sqrt((1 - S) / (N * S)) / abs(math.log(S))),
    }
    res = {}
    for name, (hu, hl, req) in scales.items():
        sides = []
        if up_ok:
            sides.append(max(hu(S, hi_max) / req(S) - 1 for S in grid if hi_max > S) if any(hi_max > S for S in grid) else -1.0)
        if lo_ok and lo_min > 0:
            sides.append(max(hl(S, lo_min) / req(S) - 1 for S in grid if lo_min < S) if any(lo_min < S for S in grid) else -1.0)
        res[name] = min(sides)
    best = max(res, key=res.get)
    return (res[best] >= -1e-9, res[best], best if res[best] >= -1e-9 else res)


def censoring_bounds(n: int, R: int, S_lo: float, S_hi: float):
    """Memo Prop. 2 with a rounded survival estimate S in [S_lo, S_hi]:
    max{0, ceil(n S_lo - R)} <= C <= min{n - R, floor(n - R / S_hi)}."""
    eps = 1e-9  # outward rounding at integer boundaries
    CL = max(0, math.ceil(n * S_lo - R - eps))
    CU = min(n - R, math.floor(n - R / S_hi + eps)) if S_hi > 0 else n - R
    return CL, CU


def risk_beyond_followup(arm: dict, endpoint: str = "") -> list[Finding]:
    """Nobody can be at risk after the longest follow-up of any patient."""
    rt = arm.get("risk_table") or {}
    t, R = rt.get("times") or [], rt.get("at_risk") or []
    mf = arm.get("max_followup_stated")
    if mf is None or not t:
        return []
    bad = [(ti, ri) for ti, ri in zip(t, R) if ti > float(mf) + 1e-9 and ri > 0]
    lab = f"{endpoint} / {arm.get('arm', '?')}"
    if bad:
        return [Finding("A.km.risk_beyond_followup", "A", "fail", lab,
                        f"Risk table shows patients at risk at t = {', '.join(str(b[0]) for b in bad)} "
                        f"({', '.join(str(b[1]) for b in bad)}), beyond the stated maximum follow-up {mf}.",
                        premise="stated", exact=True,
                        alternative_explanations=["maximum follow-up misstated", "risk-table times mislabelled"])]
    return [Finding("A.km.risk_beyond_followup", "A", "pass", lab, "Risk table within stated follow-up.")]


def check_arm(arm: dict, endpoint: str = "", source=None) -> list[Finding]:
    return (_check_arm(arm, endpoint, source) + person_time_bound(arm, endpoint)
            + risk_beyond_followup(arm, endpoint))


def _check_arm(arm: dict, endpoint: str = "", source=None) -> list[Finding]:
    out: list[Finding] = []
    name = f"{endpoint} / {arm.get('arm', '?')}".strip(" /")
    n = arm.get("n_randomized")
    D = arm.get("events")
    rt = arm.get("risk_table") or {}
    times, risk = rt.get("times") or [], rt.get("at_risk") or []
    scale = arm.get("scale", "percent")
    src = arm.get("source", source)

    def F(check, tier, status, msg, **kw):
        out.append(Finding(check=check, tier=tier, status=status, item=name,
                           message=msg, source=src, **kw))

    # ---- risk table -------------------------------------------------------
    if arm.get("time_varying_group"):
        # groups defined by a status that changes during follow-up (e.g. ctDNA
        # detected, Mantel-Byar / Simon-Makuch curves): patients move between
        # groups, so the at-risk counts need not be monotone or start at n.
        F("info.km.time_varying_group", "info", "flag",
          "Group membership changes over time; risk-table checks skipped.")
        times, risk = [], []
    if times and risk:
        if len(times) != len(risk):
            F("A.km.risk_table_shape", "info", "error",
              "times and at_risk have different lengths (extraction problem).")
        else:
            if n is not None and times[0] == 0:
                if risk[0] > n:
                    F("A.km.risk_table_start", "A", "fail",
                      f"At risk at t=0 ({risk[0]}) exceeds randomised n ({n}).",
                      margin=n - risk[0])
                elif risk[0] < n:
                    F("A.km.risk_table_start", "C", "flag",
                      f"At risk at t=0 ({risk[0]}) < randomised n ({n}); check "
                      "whether the curve is ITT.", margin=n - risk[0])
                else:
                    F("A.km.risk_table_start", "A", "pass", "At risk at t=0 equals n.")
            bad = [(times[i], risk[i], risk[i + 1]) for i in range(len(risk) - 1)
                   if risk[i + 1] > risk[i]]
            if bad:
                F("A.km.risk_table_monotone", "A", "fail",
                  f"Number at risk increases at {len(bad)} step(s): {bad[:3]}",
                  assumptions=["no delayed entry in a randomised cohort"])
            else:
                F("A.km.risk_table_monotone", "A", "pass", "Number at risk non-increasing.")

    # ---- risk table with cumulative censored counts: "129 (24) 85 (35) ..." --
    # Convention: at_risk[k] = number with follow-up >= t_k (R(t_k-)), censored[k]
    # = cumulative censored up to and including t_k. Then events strictly before
    # t_{k+1} lie in [n - R_{k+1} - C_{k+1}, n - R_{k+1} - C_k].
    cens = rt.get("censored")
    exact = {}
    if times and risk and cens and len(cens) == len(risk) and n is not None:
        lo_e, hi_e = [], []
        for k in range(len(times) - 1):
            lo_e.append(n - risk[k + 1] - cens[k + 1])
            hi_e.append(n - risk[k + 1] - cens[k])
        bad = [times[k + 1] for k in range(len(hi_e)) if hi_e[k] < 0 or lo_e[k] > hi_e[k]]
        dec = [times[i + 1] for i in range(len(cens) - 1) if cens[i + 1] < cens[i]]
        run_lo = 0
        mono = []
        for k in range(len(hi_e)):
            run_lo = max(run_lo, lo_e[k])
            if run_lo > hi_e[k]:
                mono.append(times[k + 1])
        if bad or dec or mono:
            F("A.km.risk_table_events", "A", "fail",
              f"Risk table with censored counts is internally inconsistent at t={(bad or dec or mono)[:3]}.",
              assumptions=["at risk = follow-up >= t; censored cumulative through t"])
        elif D is not None and lo_e and max(lo_e) > D:
            F("A.km.risk_table_events", "A", "fail",
              f"Risk table implies at least {max(lo_e)} events, more than the {D} reported.",
              margin=D - max(lo_e))
        elif lo_e:
            F("A.km.risk_table_events", "A", "pass",
              f"Risk table implies {lo_e[-1]}-{hi_e[-1]} events before t={times[-1]}"
              + (f"; reported total {D}." if D is not None else "."),
              details={"events_before_t": {times[k + 1]: [lo_e[k], hi_e[k]] for k in range(len(lo_e))}})
        exact = {times[k]: (risk[k], risk[k + 1] if k + 1 < len(risk) else 0, cens[k])
                 for k in range(len(times))}

    # ---- landmarks ---------------------------------------------------------
    lms = []
    for lm in arm.get("landmarks") or []:
        if "F" in lm and "S" not in lm:   # failure-probability scale -> survival
            def flip(v):
                txt = str(v); dec = infer_decimals(txt)
                full = 100.0 if lm.get("scale", scale) == "percent" else 1.0
                return f"{full - float(txt):.{dec}f}"
            lm = dict(lm, S=flip(lm["F"]))
            if "lo" in lm and "hi" in lm:
                lm["lo"], lm["hi"] = flip(lm["hi"]), flip(lm["lo"])
        lms.append(lm)
    lms.sort(key=lambda d: d["t"])
    prev = None
    run_CL = run_EL = 0  # censoring and events are non-decreasing in t
    for lm in lms:
        t = lm["t"]
        S_lo, S_hi, S = _cell(lm["S"], lm.get("scale", scale))
        if "lo" in lm and "hi" in lm and lm["lo"] not in (None, "NR"):
            L_lo, L_hi, L = _cell(lm["lo"], lm.get("scale", scale))
            U_lo, U_hi, U = _cell(lm["hi"], lm.get("scale", scale))
            if not (L_lo <= S_hi and S_lo <= U_hi):
                F("A.km.landmark_ci_contains", "A", "fail",
                  f"S({t})={lm['S']} outside its CI ({lm['lo']}, {lm['hi']}).")
            elif n:
                gf = greenwood_floor(n, (S_lo, S_hi), (L_lo, L_hi), (U_lo, U_hi),
                                     float(lm.get("level", 95)))
                if gf is not None:
                    ok, rel, per = gf
                    est = (lm.get("estimator") or arm.get("estimator") or "unknown").lower()
                    var = (lm.get("variance") or arm.get("variance") or "unknown").lower()
                    if est == "km" and var in ("greenwood", "peto"):
                        gt, gprem = "A", "stated"
                    elif est == "km":
                        gt, gprem = "A", "inferred"     # software default is Greenwood
                    else:
                        gt, gprem = "C", "none"         # CIF / Nelson-Aalen / unknown
                    F(f"{gt}.km.greenwood_floor" if not ok else "A.km.greenwood_floor",
                      gt if not ok else "A", "pass" if ok else "fail",
                      (f"S({t}) CI ({lm['lo']}, {lm['hi']}) is narrower than the Greenwood floor "
                       f"G >= (1-S)/(N S) with N={n} allows under every scale "
                       f"(plain, log, log-log)." if not ok else
                       f"S({t}) CI width compatible with the Greenwood floor (best scale: {per})."),
                      margin=rel, details={"scale_margins": gf[2] if not ok else per}, premise=gprem,
                      assumptions=["Kaplan-Meier with Greenwood or Peto variance (estimator %s, "
                                   "variance %s as extracted); CI symmetric on the plain, log or "
                                   "log-log scale (union); N = arm size at time 0" % (est, var)],
                      alternative_explanations=["CI for a larger population than this arm",
                                                "cumulative incidence (competing risks) or "
                                                "Nelson-Aalen/Aalen variance, which can fall "
                                                "slightly below the Greenwood floor",
                                                "bootstrap or exact interval"])
        if prev is not None and S_lo > prev[2] + 1e-12:
            F("A.km.landmark_order", "A", "fail",
              f"S({t}) cell [{S_lo:.4f},{S_hi:.4f}] exceeds S({prev[0]}) "
              f"cell upper {prev[2]:.4f}; KM is non-increasing.")
        prev = (t, S_lo, S_hi)

        # exact censoring known: R/(n-C) <= S(t) <= (R+C)/n   (memo Prop. 2)
        if n is not None and t in exact:
            R, Rnext, C = exact[t]      # R(t+) lies in [R(t_next-), R(t-)]
            lo_b, hi_b = Rnext / (n - C) if n > C else 1.0, (R + C) / n
            if S_hi < lo_b - 1e-12 or S_lo > hi_b + 1e-12:
                F("A.km.landmark_vs_risk_table", "A", "fail",
                  f"S({t})={lm['S']} outside [{lo_b:.4f}, {hi_b:.4f}] implied by at-risk {R} "
                  f"and censored {C} of n={n}.", assumptions=["printed censored counts cumulative to t"])
            else:
                F("A.km.landmark_vs_risk_table", "A", "pass",
                  f"S({t}) within [{lo_b:.4f}, {hi_b:.4f}] implied by the risk table.")
            continue
        # censoring bounds at a risk-table time
        if n is not None and t in times:
            R = risk[times.index(t)]
            # boundary slack: printed at-risk counts are often R(t-) rather than
            # R(t+); allowing R(t+) in [R - slack, R] keeps the bound conservative
            slack = int(arm.get("r_slack", 0))
            CL = censoring_bounds(n, R, S_lo, S_hi)[0]
            CU = censoring_bounds(n, max(R - slack, 0), S_lo, S_hi)[1]
            assump = ["no delayed entry", "R(t) treated as number remaining after "
                      "exits through t (risk-table boundary convention matters, memo 6)",
                      "ordinary KM on the same analysis population"]
            if CL > CU:
                F("A.km.censoring_bounds", "A", "fail",
                  f"No integer censoring count by t={t} is compatible with n={n}, "
                  f"R={R}, S={lm['S']} (bounds {CL} > {CU}).", margin=CU - CL,
                  assumptions=assump)
            elif run_CL > CU or run_EL > n - R - CL:
                F("A.km.censoring_monotone", "A", "fail",
                  f"Bounds at t={t} (C<={CU}, E<={n-R-CL}) contradict earlier "
                  f"landmarks requiring C>={run_CL}, E>={run_EL}.",
                  assumptions=assump)
            else:
                run_CL = max(run_CL, CL)
                run_EL = max(run_EL, n - R - CU)
                Emin = n - R - CU
                det = {"t": t, "R": R, "C_bounds": [CL, CU],
                       "events_by_t_bounds": [Emin, n - R - CL]}
                if D is not None and Emin > D:
                    F("A.km.events_vs_censoring", "A", "fail",
                      f"At least {Emin} events by t={t} are implied, but only {D} "
                      "events are reported in total.", margin=D - Emin,
                      assumptions=assump, details=det)
                else:
                    F("A.km.censoring_bounds", "A", "pass",
                      f"Censoring by t={t} must lie in [{CL}, {CU}].",
                      assumptions=assump, details=det)
                if CU == 0 and t <= lm.get("early_cutoff", 12):
                    F("C.km.no_early_censoring", "C", "flag",
                      f"Summaries force zero censoring by t={t}; plausible only "
                      "with complete early follow-up (cf. LungTIME retraction notice).",
                      details=det)

    # ---- landmark vs total events -------------------------------------------
    maxfu = arm.get("max_followup")
    if n is not None and D is not None:
        for lm in lms:
            S_lo, S_hi, _ = _cell(lm["S"], lm.get("scale", scale))
            Emax = math.floor(n * (1 - S_lo) + 1e-9)
            after = D - Emax
            if after <= 0:
                continue
            t = lm["t"]
            det = {"t": t, "max_events_by_t": Emax, "events_total": D, "min_events_after_t": after}
            if maxfu is not None and t >= maxfu:
                F("A.km.landmark_vs_events", "A", "fail",
                  f"S({t})={lm['S']} allows at most {Emax} events by t, but {D} events "
                  f"are reported and follow-up cannot exceed {maxfu}.", margin=-after, details=det)
            elif maxfu is not None and (maxfu - t) <= 0.1 * maxfu:
                F("C.km.landmark_vs_events", "C", "flag",
                  f"S({t})={lm['S']} implies >= {after} of {D} events after t={t}, i.e. in the "
                  f"last {maxfu - t:g} time units of a maximum {maxfu} follow-up.", details=det)
            else:
                F("info.km.landmark_vs_events", "info", "pass",
                  f">= {after} events must occur after t={t}.", details=det)

    # ---- median vs landmarks ------------------------------------------------
    med = arm.get("median") or {}
    mv = med.get("value")
    if mv is not None:
        for lm in lms:
            S_lo, S_hi, _ = _cell(lm["S"], lm.get("scale", scale))
            t = lm["t"]
            if mv == "reached":   # stated reached, no value: by = latest time it can be
                by = med.get("by")
                if by is not None and t >= by and S_lo > 0.5:
                    F("A.km.median_vs_landmark", "A", "fail",
                      f"Median survival stated as reached by {by}, yet S({t}) >= {S_lo:.4f} > 0.5.")
                continue
            if mv == "NR":
                if S_hi < 0.5:
                    F("A.km.median_vs_landmark", "A", "fail",
                      f"Median not reached, but S({t}) <= {S_hi:.4f} < 0.5.")
            else:
                m = float(mv)
                if t >= m and S_lo > 0.5:
                    F("A.km.median_vs_landmark", "A", "fail",
                      f"Median {m} <= t={t}, yet S({t}) >= {S_lo:.4f} > 0.5.",
                      alternative_explanations=["median and landmark from different "
                                                "data cuts or populations"])
                if t < m and S_hi < 0.5:
                    F("A.km.median_vs_landmark", "A", "fail",
                      f"Median {m} > t={t}, yet S({t}) <= {S_hi:.4f} < 0.5.")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json", help="JSON: list of arm dicts")
    a = ap.parse_args(argv)
    arms = json.load(open(a.json, encoding="utf-8"))
    print(dump([f for arm in arms for f in check_arm(arm)]))


if __name__ == "__main__":
    sys.exit(main())
