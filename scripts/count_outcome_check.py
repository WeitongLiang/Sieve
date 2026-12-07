"""Count outcomes (exacerbations, seizures, hospitalisations, falls ...).

Borrowed from the survival/count handbook (Part II, C-B1..C-B7, C-C, C-D) and
re-derived here in exact integer/rational arithmetic. Every Tier-A verdict is
"infeasible" only if NO integer data set reproduces the printed summaries
(closed rounding cells, union over median conventions and rate units).

Per arm the unknowns are integers: E = total events, K = subjects with >= 1
event (Z = n - K zeros), M = maximum count. Printed numbers define feasible
sets for them; each constraint below is a sound necessary condition, so the
feasible set is only ever enlarged (no false conviction).

Tier A (premise "none" unless stated):
  A.cons.count_grim           mean x n (or total) has no integer total E;
                              zero/any-event % has no integer count     [arithmetic]
  A.count_outcome.mean_vs_any C-B1  E >= K; with "at least k" rows,
                              E >= sum_j (k_j - k_{j-1}) K_{k_j}   (Markov, jointly)
  A.count_outcome.var_floor   C-B2  sample variance >= exact floor from E, K
                              (and M): positives spread as evenly as integers allow
  A.count_outcome.var_ceiling       sample variance <= exact ceiling given max M
                              (integer Bhatia-Davis)
  A.count_outcome.support     C-B4  K <= E <= K M; max >= mean; Samuelson is
                              implied by var_floor with one observation at M
  A.count_outcome.median      C-B3  median vs zeros and vs mean, union over the
                              lower / upper / averaged conventions
  A.count_outcome.joint       C-C   each constraint feasible alone, but no single
                              (E, K, M) satisfies all of them
  A.count_outcome.rate        C-B6  rate x person-time must return an integer E
                              (consistent with the E from the mean); unit union
  A.count_outcome.crude_rr    unadjusted Poisson (stated): RR = crude rate ratio
  A.count_outcome.precision   C-B7  Poisson (or covariate-free NB) model-based
                              Wald CI of log RR has half-width >= z sqrt(1/E1+1/E0)
                              [premise "stated"; unknown model -> Tier C]
Tier B (explicit null, max-p over rounding):
  B.count_outcome.underdispersion  C-B5/C-D  H0: iid Poisson counts (the least
                              dispersed member of the mixed-Poisson class).
                              Conditional on E the counts are multinomial, so the
                              p value P(SS* <= SS_max | E) does not depend on the
                              rate. Monte Carlo with a 99% upper confidence bound.

Rate tables and rate differences (kind = "rate_table" / "rate_difference"):
  A.count_outcome.rate_ci     rate + CI must come from an integer E and a person-
                              time under some Poisson CI convention (exact, mid-p,
                              Byar, Wald, log-Wald); A.cons.rate_ci_poisson when E
                              and person-time are both printed (arithmetic)
  C/A.count_outcome.rate_common_pt  rows over one exposure share a person-time
  A.count_outcome.rate_difference   RD, CI and p from E1/T1 - E0/T0 with the
                              stated Poisson SE; branch and bound over (T1, T0)

Input: "count_outcomes": [ {
   "name": "Moderate/severe exacerbations", "source": "Table 2",
   "count_type": "event_count",          # only then is the Tier-B test run
   "arms": [ {"arm": "Drug", "n": 300, "total_events": 210,
              "mean": "0.70", "sd": "1.10", "sd_type": "sd"|"se",
              "median": "0", "max": "8",
              "pct_zero": "55.3" | "n_zero": 166 | "pct_any": "44.7" | "n_any": 134,
              "at_least": [{"k": 2, "n": 40} | {"k": 2, "pct": "13.3"}],
              "person_time": "290.5", "rate": "0.72", "rate_per": 1 | null } ],
   "rate_ratio": {"estimate": "0.80", "lo": "0.65", "hi": "0.98", "level": 95,
                  "model": "poisson"|"negbin"|"quasipoisson"|"unknown",
                  "covariates": false, "variance": "model"|"robust",
                  "arm1": 0, "arm0": 1} } ]
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import random
import sys
from fractions import Fraction as Fr

from common import (Finding, chi2_cdf, dump, frac, infer_decimals,
                    rounding_cell_exact, z_for_level)

MAX_ENUM = 3_000_000


# ------------------------------------------------------------- feasible sets

def _ints_in(lo: Fr, hi: Fr) -> range:
    return range(math.ceil(lo), math.floor(hi) + 1)


def _E_set(a: dict):
    """Integer totals consistent with total_events and the printed mean."""
    n = int(a["n"])
    lo, hi = Fr(0), None
    if a.get("total_events") is not None:
        e = int(a["total_events"])
        lo, hi = Fr(e), Fr(e)
    if a.get("mean") is not None:
        mlo, mhi = rounding_cell_exact(str(a["mean"]))
        lo, hi = max(lo, n * mlo), (n * mhi if hi is None else min(hi, n * mhi))
    if hi is None:
        return None
    return list(_ints_in(max(lo, Fr(0)), hi))


def _count_set(n: int, count=None, pct=None):
    if count is not None:
        return [int(count)]
    if pct is not None:
        plo, phi = rounding_cell_exact(str(pct))
        return list(_ints_in(max(Fr(0), n * plo / 100), min(Fr(n), n * phi / 100)))
    return None


def _K_set(a: dict):
    n = int(a["n"])
    if a.get("n_any") is not None or a.get("pct_any") is not None:
        return _count_set(n, a.get("n_any"), a.get("pct_any"))
    z = _count_set(n, a.get("n_zero"), a.get("pct_zero"))
    return None if z is None else sorted(n - x for x in z)


def _M_set(a: dict):
    if a.get("max") is None:
        return None
    lo, hi = rounding_cell_exact(str(a["max"]))
    return list(_ints_in(max(lo, Fr(0)), hi))


def _s2_cell(a: dict):
    if a.get("sd") is None:
        return None
    lo, hi = rounding_cell_exact(str(a["sd"]))
    lo = max(lo, Fr(0))
    if (a.get("sd_type") or "sd").lower() in ("se", "sem"):
        n = int(a["n"])
        return lo * lo * n, hi * hi * n
    return lo * lo, hi * hi


def _thresholds(a: dict):
    n = int(a["n"])
    out = []
    for t in a.get("at_least", []) or []:
        k = int(t["k"])
        s = _count_set(n, t.get("n"), t.get("pct"))
        if s is not None and k >= 2:
            out.append((k, s))
    return sorted(out)


# ------------------------------------------------------- exact sub-problems

def _even_ss(X: int, J: int, lo: int = 1, hi=None):
    """min sum of squares of J integers in [lo, hi] summing to X (None if impossible)."""
    if J == 0:
        return 0 if X == 0 else None
    if X < J * lo or (hi is not None and X > J * hi):
        return None
    a, r = divmod(X, J)
    return J * a * a + r * (2 * a + 1)


def _max_ss(X: int, J: int, hi: int, lo: int = 1):
    """max sum of squares of J integers in [lo, hi] summing to X."""
    if J == 0:
        return 0 if X == 0 else None
    if X < J * lo or X > J * hi:
        return None
    extra, step = X - J * lo, hi - lo
    if step == 0:
        return J * lo * lo
    q, r = divmod(extra, step)
    q = min(q, J)
    rest = J - q
    if rest == 0:
        return J * hi * hi
    return q * hi * hi + (lo + r) ** 2 + (rest - 1) * lo * lo


def _var(SS: int, E: int, n: int) -> Fr:
    return (Fr(SS) - Fr(E * E, n)) / (n - 1)


def var_floor(E, K, n, M=None) -> Fr | None:
    """Exact min sample variance: n-K zeros, K positives summing to E (one equal to M)."""
    if K == 0:
        return Fr(0) if E == 0 else None
    if M is None:
        ss = _even_ss(E, K, 1)
    else:
        if M < 1:
            return None
        rest = _even_ss(E - M, K - 1, 1, M)
        ss = None if rest is None else M * M + rest
    return None if ss is None else _var(ss, E, n)


def var_ceiling(E, K, n, M) -> Fr | None:
    if K == 0:
        return Fr(0) if E == 0 else None
    if M < 1:
        return None
    rest = _max_ss(E - M, K - 1, M, 1)
    return None if rest is None else _var(M * M + rest, E, n)


def _median_ok(v: Fr, n: int, K: int, E: int, M=None, conventions=("lower", "upper", "average")) -> bool:
    """Is a median of exactly v possible for n non-negative integers with K
    positives summing to E (max M) under at least one convention?"""
    Z = n - K
    if v < 0 or (v * 2).denominator != 1:
        return False
    for conv in conventions:
        if n % 2 == 1 or conv in ("lower", "upper"):
            p = (n + 1) // 2 if n % 2 == 1 else (n // 2 if conv == "lower" else n // 2 + 1)
            if v.denominator != 1:
                continue
            if v == 0:
                if Z >= p:
                    return True
                continue
            if Z > p - 1 or (M is not None and v > M):
                continue
            above = n - p + 1                     # positions p..n are >= v
            if E >= above * v + (K - above):      # remaining positives >= 1
                return True
        else:                                     # averaged, n even
            p1 = n // 2
            if v == 0:
                if Z >= p1 + 1:
                    return True
                continue
            # x = X_(p1) = 0, y = X_(p1+1) = 2v: exactly p1 zeros, all positives >= 2v
            if Z == p1 and (M is None or 2 * v <= M) and E >= K * 2 * v:
                return True
            if Z <= p1 - 1:
                x = math.floor(v)
                if x >= 1:
                    y = 2 * v - x
                    if (M is None or y <= M) and E >= (p1 - 1 - Z) + x + (n - p1) * y:
                        return True
    return False


def _median_values(a: dict):
    lo, hi = rounding_cell_exact(str(a["median"]))
    lo = max(lo, Fr(0))
    return [Fr(k, 2) for k in range(math.ceil(2 * lo), math.floor(2 * hi) + 1)]


# -------------------------------------------------------------- arm checks

def check_arm(name: str, a: dict, src=None) -> list[Finding]:
    out: list[Finding] = []
    lab = f"{name} / {a.get('arm', '?')}"
    n = int(a["n"])

    def F(check, tier, status, msg, **kw):
        kw.setdefault("source", src)
        out.append(Finding(check, tier, status, lab, msg, **kw))

    Es, Ks, Ms = _E_set(a), _K_set(a), _M_set(a)
    if Es is not None and not Es:
        F("A.cons.count_grim", "A", "fail",
          f"No integer total gives mean {a.get('mean')} with n = {n}"
          + (f" and total {a.get('total_events')}" if a.get('total_events') is not None else "") + ".",
          exact=True, alternative_explanations=["typo", "different denominator (e.g. ITT vs treated)",
                                                "mean of rates rather than of counts"])
        return out
    if Ks is not None and not Ks:
        F("A.cons.count_grim", "A", "fail", f"No integer count of subjects with zero / >=1 events "
          f"matches the printed percentage with n = {n}.", exact=True)
        return out
    if Ms is not None and not Ms:
        F("A.count_outcome.support", "A", "fail", f"Printed maximum {a['max']} is not an integer count.",
          exact=True)
        return out
    s2 = _s2_cell(a)
    med = _median_values(a) if a.get("median") is not None else None
    thr = _thresholds(a)
    if Es is None:
        F("A.count_outcome", "info", "not_applicable", "Neither total events nor mean printed.")
        return out
    Klist = Ks if Ks is not None else list(range(0, n + 1))
    Mlist = Ms if Ms is not None else [None]
    if len(Es) * len(Klist) * len(Mlist) > MAX_ENUM:
        F("A.count_outcome", "info", "not_applicable",
          f"Feasible set too large to enumerate ({len(Es)}x{len(Klist)}x{len(Mlist)}).")
        return out

    def c_any(E, K, M):          # C-B1 incl. thresholds and basic support
        if K > n or K < 0 or E < K or (K == 0 and E != 0):
            return False
        if M is not None and (M * K < E or (K > 0 and M < 1) or (K == 0 and M != 0)):
            return False
        # E = sum_j N(>=j) >= K + sum (k_j - k_{j-1}) N(>=k_j): pick the smallest
        # feasible N(>=k) from the highest k down, keeping N(>=k) monotone and <= K
        need, prev_k = K, 1
        chosen, floor_ = {}, 0
        for k, s in sorted(thr, key=lambda t: -t[0]):
            c = [x for x in s if floor_ <= x <= K]
            if not c:
                return False
            chosen[k] = min(c); floor_ = chosen[k]
            if M is not None and chosen[k] > 0 and M < k:
                return False
        for k in sorted(chosen):
            need += (k - prev_k) * chosen[k]; prev_k = k
        return E >= need

    def c_floor(E, K, M):
        if s2 is None:
            return True
        v = var_floor(E, K, n, M)
        return v is not None and v <= s2[1]

    def c_ceil(E, K, M):
        if s2 is None or M is None:
            return True
        v = var_ceiling(E, K, n, M)
        return v is not None and v >= s2[0]

    def c_med(E, K, M):
        if med is None:
            return True
        return any(_median_ok(v, n, K, E, M) for v in med)

    cons = {"mean_vs_any": c_any, "var_floor": c_floor, "var_ceiling": c_ceil, "median": c_med}
    triples = list(itertools.product(Es, Klist, Mlist))
    base = [t for t in triples if c_any(*t)]
    expl = {
        "mean_vs_any": ("Mean / total events below what the proportion with >= 1 (or >= k) "
                        "events requires (each such subject contributes >= 1, resp. >= k).",
                        ["% of a different population", "events counted over a shorter window"]),
        "var_floor": ("SD smaller than the exact minimum for integer counts with this mean"
                      + (", zero proportion" if Ks is not None else "")
                      + (" and maximum" if Ms is not None else "") + ".",
                      ["SE reported as SD", "SD of a rate or of a transformed count"]),
        "var_ceiling": ("SD larger than the exact maximum for integer counts in [0, max] with this mean.",
                        ["max of a different population", "typo"]),
        "median": ("Median incompatible with the zero proportion / mean under every median "
                   "convention (lower, upper, averaged).",
                   ["median of a rate", "median among subjects with events only"]),
    }
    if not base:
        F("A.count_outcome.mean_vs_any", "A", "fail", expl["mean_vs_any"][0],
          alternative_explanations=expl["mean_vs_any"][1], exact=True,
          details={"E": [min(Es), max(Es)], "K": [min(Klist), max(Klist)] if Ks is not None else "free",
                   "thresholds": [(k, [min(s), max(s)]) for k, s in thr]})
        return out
    F("A.count_outcome.mean_vs_any", "A", "pass", "Mean compatible with the affected proportion(s).")
    single_fail = False
    for key in ("var_floor", "var_ceiling", "median"):
        applicable = {"var_floor": s2 is not None, "var_ceiling": s2 is not None and Ms is not None,
                      "median": med is not None}[key]
        if not applicable:
            continue
        ok = any(cons[key](*t) for t in base)
        if not ok:
            single_fail = True
            d = {}
            if key == "var_floor":
                fl = [v for t in base if (v := var_floor(t[0], t[1], n, t[2])) is not None]
                d = {"min_possible_sd": round(math.sqrt(min(fl)), 4) if fl else None}
            F(f"A.count_outcome.{key}", "A", "fail", expl[key][0], exact=True, details=d,
              alternative_explanations=expl[key][1])
        else:
            F(f"A.count_outcome.{key}", "A", "pass", f"{key}: not excluded.")
    if not single_fail:
        joint = [t for t in base if all(c(*t) for c in cons.values())]
        if not joint:
            F("A.count_outcome.joint", "A", "fail",
              "Each summary is feasible alone, but no single integer data set reproduces "
              "mean, SD, zero proportion, median and maximum together.", exact=True,
              alternative_explanations=["summaries from different analysis populations"])
        else:
            F("A.count_outcome.joint", "A", "pass",
              f"Jointly not excluded ({len(joint)} feasible (E, K, M) combinations).")
    return out


# ------------------------------------------------------------------- rates

RATE_UNIT_UNION = (1, 10, 100, 1000, 10000, 100000)


def check_rate(name: str, a: dict, src=None) -> list[Finding]:
    if a.get("rate") is None or a.get("person_time") is None:
        return []
    lab = f"{name} / {a.get('arm', '?')} (rate)"
    rlo, rhi = rounding_cell_exact(str(a["rate"]))
    tlo, thi = rounding_cell_exact(str(a["person_time"]))
    tlo = max(tlo, Fr(0))
    pers = [int(a["rate_per"])] if a.get("rate_per") else list(RATE_UNIT_UNION)
    Es = _E_set(a)
    ok_units = []
    for per in pers:
        lo, hi = rlo * tlo / per, rhi * thi / per
        cand = set(_ints_in(max(lo, Fr(0)), hi))
        if Es is not None:
            cand &= set(Es)
        if cand:
            ok_units.append(per)
    if ok_units:
        return [Finding("A.count_outcome.rate", "A", "pass", lab,
                        f"Rate x person-time returns an integer event count (unit per {ok_units}).",
                        source=src)]
    return [Finding("A.count_outcome.rate", "A", "fail", lab,
                    f"No integer event count{' (consistent with the mean/total)' if Es is not None else ''} "
                    f"gives rate {a['rate']} over {a['person_time']} person-time under unit(s) per {pers}.",
                    exact=True, premise="stated" if a.get("rate_per") else "none", source=src,
                    alternative_explanations=["person-time in different units (days/months)",
                                              "rate is model-based (adjusted), not crude"])]


# --------------------------------------------------------------- rate ratio

def check_rate_ratio(spec: dict) -> list[Finding]:
    rr = spec.get("rate_ratio")
    if not rr or any(rr.get(k) in (None, "", "NC") for k in ("estimate", "lo", "hi")):
        return []
    out: list[Finding] = []
    name = spec.get("name", "?")
    lab = f"{name} / rate ratio"
    src = rr.get("source", spec.get("source"))
    arms = spec["arms"]
    a1, a0 = arms[rr.get("arm1", 0)], arms[rr.get("arm0", 1)]
    E1, E0 = _E_set(a1), _E_set(a0)
    model = (rr.get("model") or "unknown").lower()
    cov = bool(rr.get("covariates"))
    robust = (rr.get("variance") or "model").lower() == "robust"
    z = z_for_level(float(rr.get("level", 95)))
    cell = lambda t: tuple(float(x) for x in rounding_cell_exact(str(t)))
    H, L, U = cell(rr["estimate"]), cell(rr["lo"]), cell(rr["hi"])
    # crude rate ratio identity: unadjusted Poisson with person-time offset
    if model == "poisson" and not cov and E1 and E0 and a1.get("person_time") and a0.get("person_time"):
        t1, t0 = rounding_cell_exact(str(a1["person_time"])), rounding_cell_exact(str(a0["person_time"]))
        Hl, Hh = rounding_cell_exact(str(rr["estimate"]))
        lo = Fr(min(E1)) / t1[1] / (Fr(max(E0)) / t0[0]) if max(E0) > 0 else None
        hi = Fr(max(E1)) / t1[0] / (Fr(min(E0)) / t0[1]) if min(E0) > 0 else None
        if lo is not None and hi is not None:
            ok = not (hi < Hl or lo > Hh)
            out.append(Finding("A.count_outcome.crude_rr", "A", "pass" if ok else "fail", lab,
                               f"Unadjusted Poisson RR must equal the crude rate ratio, feasible "
                               f"[{float(lo):.4f}, {float(hi):.4f}]; printed {rr['estimate']}.",
                               exact=True, premise="stated", source=src,
                               assumptions=["Poisson regression with treatment only and log person-time offset"]))
    if not (E1 and E0) or max(E1) == 0 or max(E0) == 0:
        return out
    from hr_ci_check import _max_wald_width
    wmax = _max_wald_width((math.log(H[0]), math.log(H[1])), (math.log(max(L[0], 1e-300)), math.log(L[1])),
                           (math.log(U[0]), math.log(U[1])))
    req = 2 * z * math.sqrt(1 / max(E1) + 1 / max(E0))
    if wmax is None:
        out.append(Finding("C.count_outcome.ci_asymmetric", "C", "flag", lab,
                           "Rate-ratio CI is not symmetric on the log scale around the estimate "
                           "(not a Wald interval).", source=src))
        return out
    margin = wmax - req
    stated = (model == "poisson" and not robust) or (model in ("negbin", "negative binomial", "nb")
                                                     and not cov and not robust)
    if margin >= 0:
        out.append(Finding("A.count_outcome.precision", "A", "pass", lab,
                           f"log-RR CI width {wmax:.4f} >= Poisson floor {req:.4f} "
                           f"(E1 <= {max(E1)}, E0 <= {max(E0)}).", margin=margin, source=src))
    else:
        tier = "A" if stated else "C"
        out.append(Finding(f"{tier}.count_outcome.precision", tier, "fail", lab,
                           f"log-RR CI width at most {wmax:.4f} but a model-based Poisson Wald CI needs "
                           f">= 2z sqrt(1/E1 + 1/E0) = {req:.4f} (E1 <= {max(E1)}, E0 <= {max(E0)})."
                           + ("" if stated else " [model not stated as Poisson / covariate-free NB]"),
                           margin=margin, premise="stated", source=src,
                           assumptions=["Poisson GLM with intercept and treatment, model-based variance "
                                        "(covariates cannot reduce it); or NB without covariates"],
                           alternative_explanations=["quasi-Poisson with dispersion < 1",
                                                     "robust SE", "NB with covariates"]))
    return out


# ------------------------------------------------------------- Tier B test

def underdispersion(name: str, a: dict, reps: int = 4000, seed: int = 20261207, src=None) -> Finding:
    lab = f"{name} / {a.get('arm', '?')}"
    n = int(a["n"])
    Es, s2 = _E_set(a), _s2_cell(a)
    if not Es or s2 is None or n < 5:
        return Finding("B.count_outcome.underdispersion", "B", "not_applicable", lab,
                       "Needs n >= 5, a mean/total and an SD.")
    rng = random.Random(seed)
    best = (0.0, None, None)
    # p is (essentially) decreasing in E at fixed SD; evaluate every E when few
    for E in (Es if len(Es) <= 10 else sorted(set(Es[:6] + [max(Es)]))):
        if E == 0:
            continue
        SSmax = (n - 1) * s2[1] + Fr(E * E, n)      # largest SS in the cell: max-p
        if reps * E <= 4_000_000:
            hits = 0
            for _ in range(reps):
                c = [0] * n
                for _ in range(E):
                    c[rng.randrange(n)] += 1
                if sum(x * x for x in c) <= SSmax:
                    hits += 1
            ph = hits / reps
            p = min(1.0, ph + 2.576 * math.sqrt(max(ph * (1 - ph), 1 / reps) / reps) + 1 / reps)
            how = f"Monte Carlo ({reps} reps, 99% upper bound)"
        else:
            Dsup = float((SSmax - Fr(E * E, n)) / (Fr(E, n)))   # dispersion index (n-1)s^2/mean
            p = chi2_cdf(Dsup, n - 1)
            how = "chi-square approximation of the dispersion index"
        if p > best[0]:
            best = (p, E, how)
    p, E, how = best
    if E is None:
        return Finding("B.count_outcome.underdispersion", "B", "not_applicable", lab, "No events.")
    m = E / n
    return Finding("B.count_outcome.underdispersion", "B", "pass" if p >= 0.01 else "flag", lab,
                   f"Variance <= {float(s2[1]):.4g} vs mean {m:.4g}: max-p over rounding = {p:.3g} "
                   f"under iid Poisson ({how}).", p_value=p, source=src,
                   details={"E_at_max_p": E, "var_upper": float(s2[1])},
                   assumptions=["counts of events (not scores or days)",
                                "H0: iid Poisson, the least-dispersed mixed Poisson; unequal follow-up "
                                "and patient heterogeneity only add dispersion"],
                   alternative_explanations=["outcome capped or not a count",
                                             "SD of a per-year rate", "SE reported as SD"])


# ---------------------------------------------- rate tables (rate + 95% CI)

def _chi2_ppf(q: float, df: int) -> float:
    lo, hi = 0.0, max(10.0, df * 3 + 50)
    for _ in range(200):
        mid = (lo + hi) / 2
        if chi2_cdf(mid, df) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


_EXACT_CACHE: dict = {}


def _pois_cdf(k: int, lam: float) -> float:
    """P(X <= k), X ~ Poisson(lam) (regularised upper incomplete gamma)."""
    if lam <= 0:
        return 1.0
    return 1.0 - chi2_cdf(2 * lam, 2 * (k + 1))


def _pois_pmf(k: int, lam: float) -> float:
    if lam <= 0:
        return 1.0 if k == 0 else 0.0
    return math.exp(k * math.log(lam) - lam - math.lgamma(k + 1))


def _solve(f, lo, hi):
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid):
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def poisson_limits(E: int, level: float = 95.0) -> dict:
    """Interval-valued CI limits for a Poisson mean given E events, per CI
    convention: {method: ((L_lo, L_hi), (U_lo, U_hi))}; divide by person-time
    for rate limits. Conventions (union): exact (Garwood), mid-p exact, Byar,
    Wald, log-Wald. Where a limit is approximated, the interval around it is
    widened so that the true limit is inside (no false conviction)."""
    a = 1 - level / 100
    z = z_for_level(level)
    key = (E, level)
    if key in _EXACT_CACHE:
        return _EXACT_CACHE[key]
    out = {}
    pt = lambda v: (v, v)
    def byar_l(k): return 0.0 if k == 0 else k * (1 - 1 / (9 * k) - z / (3 * math.sqrt(k))) ** 3
    def byar_u(k): return (k + 1) * (1 - 1 / (9 * (k + 1)) + z / (3 * math.sqrt(k + 1))) ** 3
    if E <= 400:
        L = 0.0 if E == 0 else _chi2_ppf(a / 2, 2 * E) / 2
        U = _chi2_ppf(1 - a / 2, 2 * E + 2) / 2
        out["exact"] = (pt(L), pt(U))
        hi_b = U + 10 * math.sqrt(U + 1) + 10
        Lm = 0.0 if E == 0 else _solve(lambda lam: 1 - _pois_cdf(E, lam) + 0.5 * _pois_pmf(E, lam) >= a / 2, 0.0, hi_b)
        Um = _solve(lambda lam: _pois_cdf(E, lam) - 0.5 * _pois_pmf(E, lam) <= a / 2, 0.0, hi_b)
        out["mid_p"] = (pt(Lm), pt(Um))
    else:   # exact and mid-p within 0.3% of Byar here; keep them as intervals
        bl, bu = byar_l(E), byar_u(E)
        mid_l, mid_u = E - z * math.sqrt(E), E + z * math.sqrt(E)
        out["exact_or_mid_p"] = ((min(bl, mid_l) * 0.997, max(bl, mid_l) * 1.003),
                                 (min(bu, mid_u) * 0.997, max(bu, mid_u) * 1.003))
    out["byar"] = (pt(byar_l(E)), pt(byar_u(E)))
    if E > 0:
        out["wald"] = (pt(max(0.0, E - z * math.sqrt(E))), pt(E + z * math.sqrt(E)))
        out["log_wald"] = (pt(E * math.exp(-z / math.sqrt(E))), pt(E * math.exp(z / math.sqrt(E))))
    _EXACT_CACHE[key] = out
    return out


def _pt_interval_for(E, rate_cell, lo_cell, hi_cell, per, method_limits):
    """PT range compatible with E events, the printed rate and the printed CI
    limits under one convention whose limits lie in the given intervals."""
    rl, rh = rate_cell
    if E == 0:
        a, b = 0.0, float("inf")
    else:
        a, b = E * per / rh, (E * per / rl if rl > 0 else float("inf"))
    (L1, L2), (U1, U2) = method_limits
    if hi_cell is not None:
        a = max(a, U1 * per / hi_cell[1]) if hi_cell[1] > 0 else float("inf")
        b = min(b, U2 * per / hi_cell[0]) if hi_cell[0] > 0 else b
    if lo_cell is not None:
        if L2 <= 0:
            if lo_cell[0] > 0:
                return None
        else:
            a = max(a, L1 * per / lo_cell[1]) if lo_cell[1] > 0 else float("inf")
            b = min(b, L2 * per / lo_cell[0]) if lo_cell[0] > 0 else b
    tol = 1e-9 * max(1.0, a)
    return (a, b) if a <= b + tol else None


def check_rate_table(spec: dict) -> list[Finding]:
    """Rows of a rate table: rate per `per` person-time with a CI, optional
    events and person-time. For each row, find the integer event counts and
    person-time compatible with rate and CI under at least one Poisson CI
    convention (exact / Wald / log-Wald). Rows in the same `pt_group` (events
    counted over the same exposure, e.g. all AE rows of one arm) must share one
    person-time. Infeasible = no E (or no common PT) works."""
    out: list[Finding] = []
    name = spec.get("name", "rate table")
    per = float(spec.get("per", 100))
    level = float(spec.get("level", 95))
    src = spec.get("source")
    groups: dict = {}
    for r in spec.get("rows", []):
        lab = " / ".join(x for x in (name, r.get("group"), r["label"]) if x)
        if r.get("rate") in (None, "NE", "NA") or r.get("lo") in (None, "NE", "NA"):
            continue
        def cells(widen=0.0):
            def c(t):
                lo_, hi_ = (float(x) for x in rounding_cell_exact(str(t)))
                w = (hi_ - lo_) * widen
                return (max(lo_ - w, 0.0), hi_ + w)
            return c(r["rate"]), c(r["lo"]), c(r["hi"])
        rc, lc, hc = cells()
        if not (lc[0] <= rc[1] and rc[0] <= hc[1]):
            out.append(Finding("A.cons.rate_ci_contains", "A", "fail", lab,
                               f"Rate {r['rate']} lies outside its own CI ({r['lo']}-{r['hi']}).",
                               exact=True, source=r.get("source", src),
                               alternative_explanations=["CI copied from the neighbouring row"]))
            continue
        pt_known = r.get("person_time") or (spec.get("person_time_by_group", {}).get(r.get("pt_group"))
                                             if r.get("pt_group") else None)
        ptc = tuple(float(x) for x in rounding_cell_exact(str(pt_known))) if pt_known else None
        both_printed = r.get("events") is not None and pt_known is not None

        def solve(rc, lc, hc):
            if r.get("events") is not None:
                Es = [int(r["events"])]
            elif ptc:
                Es = list(range(math.ceil(rc[0] * ptc[0] / per - 1e-9), math.floor(rc[1] * ptc[1] / per + 1e-9) + 1))
            else:
                hi_ratio = hc[1] / lc[0] if lc[0] > 0 else float("inf")
                lo_ratio = hc[0] / lc[1] if lc[1] > 0 else 0.0
                Es, E = [], 0
                while E < 200000:
                    lims = poisson_limits(E, level)
                    rats = [u[1] / l[0] for (l, u) in lims.values() if l[0] > 0]
                    rats_lo = [u[0] / l[1] for (l, u) in lims.values() if l[1] > 0]
                    if E > 0 and rats and max(rats) < lo_ratio:
                        break
                    if not rats_lo or min(rats_lo) <= hi_ratio:
                        Es.append(E)
                    E = E + 1 if E < 2000 else int(E * 1.002) + 1
            feas = {}
            for E in Es:
                for m, lim in poisson_limits(E, level).items():
                    iv = _pt_interval_for(E, rc, lc, hc, per, lim)
                    if iv and ptc:
                        iv = (max(iv[0], ptc[0]), min(iv[1], ptc[1]))
                        iv = iv if iv[0] <= iv[1] * (1 + 1e-9) else None
                    if iv:
                        feas.setdefault(E, []).append((m, iv))
            return feas
        feas = solve(rc, lc, hc)
        chk = "A.cons.rate_ci_poisson" if both_printed else "A.count_outcome.rate_ci"
        if not feas:
            near = bool(solve(*cells(0.1)))     # feasible if a last digit was truncated?
            out.append(Finding(chk, "A", "cannot_determine" if near else "fail", lab,
                               f"No integer event count{' and person-time ' + str(pt_known) if pt_known else ''} "
                               f"reproduces rate {r['rate']} ({r['lo']}-{r['hi']}) per {per:g} under any Poisson "
                               "CI convention (exact, mid-p, Byar, Wald, log-Wald)"
                               + (" - but it does within 0.1 of the last printed digit (truncation instead "
                                  "of rounding?), so not decided." if near else "."),
                               premise="stated", source=r.get("source", src),
                               assumptions=["CI is a Poisson CI for the crude rate (stated)"],
                               alternative_explanations=["adjusted rate", "CI from another row",
                                                         "person-time of another endpoint", "typo"]))
            continue
        Emin, Emax = min(feas), max(feas)
        out.append(Finding("A.count_outcome.rate_ci", "A", "pass", lab,
                           f"Compatible with E in [{Emin}, {Emax}] events.",
                           details={"E_range": [Emin, Emax]}, source=r.get("source", src)))
        if r.get("pt_group"):
            groups.setdefault(r["pt_group"], []).append((lab, feas))
    # common person-time within each group: union over E and methods per row, intersect over rows
    for g, rows in groups.items():
        if len(rows) < 2:
            continue
        ivs = []
        for lab, feas in rows:
            ivs.append(sorted(iv for lst in feas.values() for _, iv in lst))
        # candidate common PT: sweep the endpoints
        cands = sorted({x for lst in ivs for iv in lst for x in iv if math.isfinite(x)})
        def inside(t, lst):
            return any(a * (1 - 1e-9) <= t <= b * (1 + 1e-9) for a, b in lst)
        ok = [t for t in cands if all(inside(t, lst) for lst in ivs)]
        if ok:
            out.append(Finding("A.count_outcome.rate_common_pt", "A", "pass", f"{name} / {g}",
                               f"{len(rows)} rows share a common person-time, e.g. {ok[0]:.1f}.",
                               details={"pt_range": [min(ok), max(ok)]}, source=src))
        else:
            # report the minimal conflicting pair
            pair = None
            for i in range(len(ivs)):
                for j in range(i + 1, len(ivs)):
                    cc = sorted({x for iv in ivs[i] + ivs[j] for x in iv if math.isfinite(x)})
                    if not any(inside(t, ivs[i]) and inside(t, ivs[j]) for t in cc):
                        pair = (rows[i][0], rows[j][0]); break
                if pair: break
            ptier = "A" if spec.get("common_pt_stated") else "C"
            out.append(Finding(f"{ptier}.count_outcome.rate_common_pt", ptier, "fail", f"{name} / {g}",
                               "Rows counted over the same exposure cannot share one person-time"
                               + (f" (e.g. '{pair[0]}' vs '{pair[1]}')" if pair else "") + ".",
                               premise="stated", source=src,
                               assumptions=["these rows use the same person-time denominator "
                                            "(multiple occurrences counted, not time to first event)"],
                               alternative_explanations=["some rows use time to first event",
                                                         "different data cut-offs per row"]))
    return out


# --------------------------------------- Poisson rate difference (two arms)

def check_rate_difference(spec: dict) -> list[Finding]:
    """Rows with events and rate per arm and a rate difference with CI and p,
    'estimated under a Poisson distribution with SE from event counts and
    person-years': RD = E1/T1 - E0/T0, SE = sqrt(E1/T1^2 + E0/T0^2). The
    person-times are unknown (per endpoint, time to first event), bounded by
    the printed rates and optionally by total follow-up. Branch and bound over
    (T1, T0) with outward interval bounds: 'infeasible' only if every box is
    excluded."""
    out: list[Finding] = []
    name = spec.get("name", "rate difference")
    per = float(spec.get("per", 100))
    z = z_for_level(float(spec.get("level", 95)))
    tmax = spec.get("max_person_time") or {}
    for r in spec.get("rows", []):
        lab = f"{name} / {r['label']}"
        src = r.get("source", spec.get("source"))
        E1, E0 = int(r["e1"]), int(r["e0"])
        if E1 == 0 or E0 == 0:
            continue
        cell = lambda t: tuple(float(x) for x in rounding_cell_exact(str(t)))
        r1, r0 = cell(r["r1"]), cell(r["r0"])
        D, L, U = cell(r["rd"]), cell(r["lo"]), cell(r["hi"])
        P = None
        if r.get("p") and not str(r["p"]).startswith("<"):
            P = cell(r["p"])
        def tbox(E, rc, arm):
            a, b = E * per / rc[1], (E * per / rc[0] if rc[0] > 0 else 1e12)
            if arm in tmax:
                b = min(b, float(rounding_cell_exact(str(tmax[arm]))[1]))
            return (a, b)
        B1, B0 = tbox(E1, r1, "1"), tbox(E0, r0, "0")
        if B1[0] > B1[1] or B0[0] > B0[1]:
            out.append(Finding("A.count_outcome.rate_difference", "A", "fail", lab,
                               "Printed rate incompatible with the follow-up bound.", premise="stated", source=src))
            continue
        def bounds(b1, b0):
            # RD decreasing in T0? RD = E1/T1 - E0/T0: decreasing in T1, increasing in T0
            rd_lo = per * (E1 / b1[1] - E0 / b0[0]); rd_hi = per * (E1 / b1[0] - E0 / b0[1])
            se_lo = per * math.sqrt(E1 / b1[1] ** 2 + E0 / b0[1] ** 2)
            se_hi = per * math.sqrt(E1 / b1[0] ** 2 + E0 / b0[0] ** 2)
            return rd_lo, rd_hi, se_lo, se_hi
        def possible(b1, b0):
            rd_lo, rd_hi, se_lo, se_hi = bounds(b1, b0)
            if rd_hi < D[0] or rd_lo > D[1]:
                return False
            if rd_hi - z * se_lo < L[0] or rd_lo - z * se_hi > L[1]:
                return False
            if rd_hi + z * se_hi < U[0] or rd_lo + z * se_lo > U[1]:
                return False
            if P is not None:
                zmax = max(abs(rd_lo), abs(rd_hi)) / se_lo
                zmin = 0.0 if rd_lo <= 0 <= rd_hi else min(abs(rd_lo), abs(rd_hi)) / se_hi
                pmin, pmax = 2 * (1 - _ncdf(zmax)), 2 * (1 - _ncdf(zmin))
                if pmax < P[0] or pmin > P[1]:
                    return False
            return True
        stack, found, n_boxes = [(B1, B0, 0)], False, 0
        while stack and n_boxes < 200000:
            b1, b0, d = stack.pop(); n_boxes += 1
            if not possible(b1, b0):
                continue
            if d >= 30 or ((b1[1] - b1[0]) < 1e-6 * b1[1] and (b0[1] - b0[0]) < 1e-6 * b0[1]):
                found = True; break
            if (b1[1] - b1[0]) / b1[1] >= (b0[1] - b0[0]) / b0[1]:
                m = (b1[0] + b1[1]) / 2; stack += [((b1[0], m), b0, d + 1), ((m, b1[1]), b0, d + 1)]
            else:
                m = (b0[0] + b0[1]) / 2; stack += [(b1, (b0[0], m), d + 1), (b1, (m, b0[1]), d + 1)]
        if not found and stack:
            found = True   # search budget exhausted: not decided -> not excluded
        out.append(Finding("A.count_outcome.rate_difference", "A", "pass" if found else "fail", lab,
                           (f"RD {r['rd']} ({r['lo']}, {r['hi']}), p {r.get('p')} reproducible from "
                            f"{E1} and {E0} events with person-times compatible with the rates."
                            if found else
                            f"No person-times compatible with {E1} events at {r['r1']} and {E0} at {r['r0']} "
                            f"per {per:g} reproduce RD {r['rd']} ({r['lo']}, {r['hi']})"
                            + (f", p {r['p']}" if P else "") + " under the stated Poisson Wald formula."),
                           premise="stated", source=src, exact=False,
                           assumptions=["RD and CI from E/PT with SE sqrt(E1/T1^2 + E0/T0^2) (stated)"],
                           alternative_explanations=["rates rounded from a different person-time",
                                                     "RD from a model (cluster-adjusted)"]))
    return out


def _ncdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def run(spec: dict) -> list[Finding]:
    out: list[Finding] = []
    kind = spec.get("kind", "count")
    if kind == "rate_table":
        return check_rate_table(spec)
    if kind == "rate_difference":
        return check_rate_difference(spec)
    name = spec.get("name", "count outcome")
    src = spec.get("source")
    for a in spec.get("arms", []):
        out += check_arm(name, a, a.get("source", src))
        out += check_rate(name, a, a.get("source", src))
        if (spec.get("count_type") or "").lower() == "event_count":
            out.append(underdispersion(name, a, src=a.get("source", src)))
    out += check_rate_ratio(spec)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json", help="one count_outcomes entry, or a list of them")
    a = ap.parse_args(argv)
    spec = json.load(open(a.json, encoding="utf-8"))
    specs = spec if isinstance(spec, list) else [spec]
    print(dump([f for s in specs for f in run(s)]))


if __name__ == "__main__":
    sys.exit(main())
