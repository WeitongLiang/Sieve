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
  A.count_outcome.precision   C-B7  Poisson (or expected-information NB2) model-based
                              Wald CI of log RR has half-width >= z sqrt(1/E1+1/E0)
                              [premise "stated"; unknown model -> skipped]
Report section 4 grading:
  constraint   A.count_outcome.var_floor / var_ceiling / joint, A.count_outcome.precision
  test         B.count_outcome.occupancy, variance and maximum (README.md)
  consistency  everything else here (count_grim, mean_vs_any, support, median, rate, crude_rr)
Input: "count_outcomes": [ {
   "name": "Moderate/severe exacerbations", "source": "Table 2",
   "count_type": "event_count",          # only then is the occupancy test run
   "arms": [ {"arm": "Drug", "n": 300, "total_events": 210,
              "mean": "0.70", "sd": "1.10", "sd_type": "sd"|"se",
              "median": "0", "max": "8",
              "pct_zero": "55.3" | "n_zero": 166 | "pct_any": "44.7" | "n_any": 134,
              "at_least": [{"k": 2, "n": 40} | {"k": 2, "pct": "13.3"}],
              "person_time": "290.5", "rate": "0.72", "rate_per": 1 | null } ],
   "rate_ratio": {"estimate": "0.80", "lo": "0.65", "hi": "0.98", "level": 95,
                  "model": "poisson"|"negbin"|"unknown",
                  "covariates": false, "variance": "model"|"robust",
                  "arm1": 0, "arm0": 1} } ]
"""
from __future__ import annotations

from consistency_grading import bind
from hr_checks import ratio_p
import argparse
import itertools
import json
import math
import sys
from fractions import Fraction as Fr

from conditional_outcomes import spread_tests
from outcome_models import count_spread, skip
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
        if pct is not None and int(count) not in _count_set(n, pct=pct):
            return []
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

    if n<=0 or (a.get("sd") is not None and n==1):
        return [skip(lab,"Invalid denominator for count summary.","A.count_outcome")]
    Es, Ks, Ms = _E_set(a), _K_set(a), _M_set(a)
    zeros = _count_set(n,a.get("n_zero"),a.get("pct_zero"))
    if zeros is not None and Ks is not None:
        Ks = sorted(set(Ks).intersection(n-z for z in zeros))
    if Ks is not None:
        Ks = [k for k in Ks if 0<=k<=n]
    if Es is not None and not Es:
        F("A.cons.count_grim", "A", "fail",
          f"No integer total gives mean {a.get('mean')} with n = {n}"
          + (f" and total {a.get('total_events')}" if a.get('total_events') is not None else "") + ".",
          exact=True, alternative_explanations=["typo", "different denominator (e.g. ITT vs treated)",
                                                "mean of rates rather than of counts"])
        return out
    if Ks is not None and not Ks:
        F("A.cons.count_grim", "A", "fail", f"No compatible count of subjects with zero / >=1 events "
          f"matches the printed percentage with n = {n}.", exact=True)
        return out
    if Ms is not None and not Ms:
        F("A.count_outcome.support", "A", "fail", f"Printed maximum {a['max']} is not an integer count.",
          exact=True)
        return out
    if Ms is not None:
        F("A.count_outcome.support","A","pass","Maximum compatible with an integer count.")
    if a.get("mean") is not None or a.get("pct_zero") is not None or a.get("pct_any") is not None:
        F("A.cons.count_grim","A","pass","Printed summaries admit integer counts.")
    s2 = _s2_cell(a)
    if s2 is not None and n>1 and a.get("sd_divisor") != "n-1":
        # Bounds use sample variance. Enclose both conventions if unknown.
        factor = Fr(n, n-1)
        s2 = (s2[0]*factor if a.get("sd_divisor") == "n" else s2[0], s2[1]*factor)
    med = _median_values(a) if a.get("median") is not None else None
    thr = _thresholds(a)
    if Es is None and med is not None and Ks:
        # Compare the two middle observations without requiring a total.
        if all(2*k<n for k in Ks) and 0 not in med or all(2*k>n for k in Ks) and max(med,default=0)<1:
            F("A.count_outcome.median","A","fail","Median conflicts with the zero count.",exact=True)
        else:
            F("A.count_outcome.median","A","pass","Zero count does not exclude the median.")
        return out
    if Es is None:
        F("A.count_outcome", "info", "not_applicable", "Neither total events nor mean printed.")
        return out
    if Ks is None and Ms is None and not thr and s2 is None and med is None:
        if a.get("mean") is None:
            F("A.count_outcome","info","not_applicable","Only a total is available.")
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
    if Ks is not None or Ms is not None or thr:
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
            d, sev = {}, None
            if key == "var_floor":
                fl = [v for t in base if (v := var_floor(t[0], t[1], n, t[2])) is not None]
                if fl:
                    ratio = math.sqrt(float(min(fl))) / max(math.sqrt(float(s2[1])), 1e-300)
                    d = {"min_possible_sd": round(math.sqrt(min(fl)), 4), "ratio": round(ratio, 4)}
                    sev = "strong" if ratio > 1.10 else "weak"
            elif key == "var_ceiling":
                cl = [v for t in base if t[2] is not None and (v := var_ceiling(t[0], t[1], n, t[2])) is not None]
                if cl:
                    ratio = math.sqrt(float(s2[0])) / max(math.sqrt(float(max(cl))), 1e-300)
                    d = {"max_possible_sd": round(math.sqrt(max(cl)), 4), "ratio": round(ratio, 4)}
                    sev = "strong" if ratio > 1.10 else "weak"
            F(f"A.count_outcome.{key}", "A", "fail", expl[key][0], exact=True, details=d,
              severity=sev or ("weak" if key != "median" else None),
              alternative_explanations=expl[key][1])
        else:
            F(f"A.count_outcome.{key}", "A", "pass", f"{key}: not excluded.")
    if not single_fail and sum((Ks is not None,Ms is not None,bool(thr),s2 is not None,med is not None))>=2:
        joint = [t for t in base if all(c(*t) for c in cons.values())]
        if not joint:
            F("A.count_outcome.joint", "A", "fail",
              "Each summary is feasible alone, but no single integer data set reproduces "
              "mean, SD, zero proportion, median and maximum together.", exact=True, severity="weak",
              alternative_explanations=["summaries from different analysis populations"])
        else:
            F("A.count_outcome.joint", "A", "pass",
              f"Jointly not excluded ({len(joint)} feasible (E, K, M) combinations).")
    return out


# ------------------------------------------------------------------- rates

RATE_UNIT_UNION = (1, 10, 100, 1000, 10000, 100000)


def check_rate(name: str, a: dict, src=None) -> list[Finding]:
    if a.get("adjusted") or a.get("rate_adjusted") or a.get("rate") is None or a.get("person_time") is None:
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
    cov = bool(rr.get("covariates") or rr.get("adjusted"))
    robust = (rr.get("variance") or "model").lower() == "robust"
    if (robust or rr.get("robust") or rr.get("variance") not in (None,"model","unknown","expected")
        or rr.get("ci_method") not in (None,"wald","unknown") or model not in
            ("unknown","poisson","negbin","negative binomial","nb","nb2")
        or any(rr.get(k) for k in ("interaction","weighted","penalized","clustered","imputed","different_sample"))):
        return [skip(lab,"Requires model-based log-rate Wald inference.","A.count_outcome.precision")]
    if min(float(rr[k]) for k in ("estimate","lo","hi"))<=0:
        return [skip(lab,"Need positive limits for log inference.","A.count_outcome.precision")]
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
        out.append(skip(lab, "Need positive event totals in both arms.", "A.count_outcome.precision"))
        return out
    # Report 4.2: Var(log IRR) >= 1/E1 + 1/E0 for a log-link Poisson fit, or a
    # negative binomial fit with expected information. Unknown model -> skipped.
    if model not in ("poisson", "negbin", "negative binomial", "nb", "nb2"):
        out.append(skip(lab, "Rate-ratio model not stated as Poisson or negative binomial.",
                        "A.count_outcome.precision"))
        return out
    s_wide = (math.log(U[1]) - math.log(max(L[0], 1e-300))) / (2 * z)
    floor = math.sqrt(1 / max(E1) + 1 / max(E0))
    ratio = (floor / s_wide) ** 2
    if s_wide >= floor:
        out.append(Finding("A.count_outcome.precision", "A", "pass", lab,
                           f"log-RR SE (widest reading) {s_wide:.4f} >= floor {floor:.4f} "
                           f"(E1 <= {max(E1)}, E0 <= {max(E0)}).", margin=s_wide - floor, source=src,
                           details={"information_ratio": ratio}))
    else:
        out.append(Finding("A.count_outcome.precision", "A", "fail", lab,
                           f"log-RR SE at most {s_wide:.4f} (widest reading of the CI) but the "
                           f"{model} model needs >= sqrt(1/E1 + 1/E0) = {floor:.4f} "
                           f"(E1 <= {max(E1)}, E0 <= {max(E0)}); information ratio {ratio:.3g}.",
                           margin=s_wide - floor, premise="stated", source=src,
                           severity="strong" if ratio >= 1.25 else "weak",
                           details={"information_ratio": ratio, "se_widest": s_wide, "floor": floor},
                           assumptions=["log-link Poisson, or negative binomial with expected information; "
                                        "treatment main effect; model-based variance; totals from the fitted patients"],
                           alternative_explanations=["quasi-Poisson with dispersion < 1",
                                                     "robust SE", "events counted in a different population"]))
    return out


def run(spec: dict, reps=9999, seed=736890) -> list[Finding]:
    out: list[Finding] = []
    if spec.get("kind", "count") in ("rate_table", "rate_difference"):
        return [skip(spec.get("name", "rates"), "Rate tables are checked only as rate x exposure "
                     "(consistency.rates); confidence-interval reconstruction was removed.", "A.count_outcome.rate")]
    name = spec.get("name", "count outcome")
    src = spec.get("source")
    for idx, a in enumerate(spec.get("arms", [])):
        a = dict(a)
        a.setdefault("source",src)
        if a.get("adjusted") or a.get("annualized") or a.get("binary") or a.get("first_event"):
            out.append(skip(name,"Use raw recurrent counts for the count audit.","A.count_outcome"))
            continue
        checks = check_arm(name, a, a.get("source", src))
        out += bind(checks + check_rate(name, a, a.get("source", src)), a, spec.get("table_id") or src)
        if (spec.get("count_type") or "").lower() == "event_count":
            if any(f.hit for f in checks) or any(a.get(k) or spec.get(k) for k in
                    ("capped","informative_followup","clustered","weighted","imputed","first_event","event_dependent")):
                out.append(skip(name+" / "+a.get("arm","?"),"Conflicting summaries or incompatible event process.","B.count_outcome.spread"))
                continue
            affected = _K_set(a)
            zeros = _count_set(int(a["n"]),a.get("n_zero"),a.get("pct_zero"))
            if zeros is not None and affected:
                affected=sorted(set(affected).intersection(int(a["n"])-z for z in zeros))
            totals = _E_set(a)
            out.append(count_spread(name,a,totals,affected))
            item = name+" / "+a.get("arm","?")
            out += spread_tests(item,a,totals,_s2_cell(a),_M_set(a),reps,seed+idx)
    rr = spec.get("rate_ratio") or {}
    out += bind(ratio_p(rr,"estimate",name),rr,spec.get("table_id") or src)
    if not any(any(a.get(k) for k in ("adjusted","annualized","binary","first_event","capped"))
               for a in spec.get("arms",[])):
        out += bind(check_rate_ratio(spec), spec.get("rate_ratio") or {}, spec.get("table_id") or src)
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
