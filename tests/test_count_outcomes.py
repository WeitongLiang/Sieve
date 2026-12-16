"""Count-outcome checks: honest examples stay silent, constructed violations
are caught, and the exact variance bounds agree with brute force."""
import itertools
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import count_outcome_check as C  # noqa: E402


def _hits(spec):
    return {f.check for f in C.run(spec) if f.hit}


def _arm(**kw):
    return {"name": "test", "count_type": "event_count", "arms": [dict(arm="A", **kw)]}


def _brute(n, vmax):
    """min / max sample variance by (E, K, M) over all multisets of n values in 0..vmax."""
    lo, hi = {}, {}
    for xs in itertools.combinations_with_replacement(range(vmax + 1), n):
        E, K, M = sum(xs), sum(x > 0 for x in xs), max(xs)
        v = (Fr(sum(x * x for x in xs)) - Fr(E * E, n)) / (n - 1)
        for key in ((E, K, None), (E, K, M)):
            lo[key] = min(lo.get(key, v), v)
            hi[key] = max(hi.get(key, v), v)
    return lo, hi


def results():
    R = []
    # handbook C-E: epilepsy trial summaries (MASS::epil) -> every C-B check silent
    epi = {"name": "seizures (epilepsy)", "count_type": "event_count", "arms": [
        {"arm": "placebo", "n": 28, "mean": "34.39", "sd": "35.13", "n_zero": 0, "median": "16"},
        {"arm": "progabide", "n": 31, "mean": "31.84", "sd": "53.88", "pct_zero": "3.2", "median": "15"}]}
    R.append(("count: epilepsy trial (honest) -> nothing infeasible or implausible", _hits(epi) == set()))
    R.append(("count: SD below exact floor given 80% zeros -> var_floor",
              "A.count_outcome.var_floor" in _hits(_arm(n=100, mean="0.50", pct_zero="80.0", sd="0.80"))))
    R.append(("count: same SD as SE*sqrt(n) is fine (SE/SD mix-up explains it)",
              "A.count_outcome.var_floor" not in _hits(_arm(n=100, mean="0.50", pct_zero="80.0",
                                                            sd="0.11", sd_type="se"))))
    R.append(("count: mean 0.30 with 40% affected -> mean_vs_any",
              "A.count_outcome.mean_vs_any" in _hits(_arm(n=100, mean="0.30", pct_any="40.0"))))
    R.append(("count: >=1 40% and >=2 25% need mean >= 0.65 -> mean_vs_any (Markov, jointly)",
              "A.count_outcome.mean_vs_any" in _hits(_arm(n=100, mean="0.60", pct_any="40",
                                                          at_least=[{"k": 2, "pct": "25"}]))))
    R.append(("count: median 3 with mean 1.00 -> median",
              "A.count_outcome.median" in _hits(_arm(n=100, mean="1.00", median="3"))))
    R.append(("count: median 0 and SD 0.5 each feasible, jointly infeasible -> joint",
              _hits(_arm(n=10, mean="1.0", median="0", sd="0.5")) >= {"A.count_outcome.joint"}))
    R.append(("count: mean 34.40 impossible with n=28 -> count_grim",
              "A.cons.count_grim" in _hits(_arm(n=28, mean="34.40"))))
    R.append(("count: SD above integer Bhatia-Davis ceiling given max 3 -> var_ceiling",
              "A.count_outcome.var_ceiling" in _hits(_arm(n=50, mean="0.40", sd="1.40", max="3"))))
    R.append(("count: rate 6.48 from 37 events / 551.88 PY under every unit -> rate",
              "A.count_outcome.rate" in _hits(_arm(n=260, total_events=37, person_time="551.88",
                                                   rate="6.48"))))
    R.append(("count: rate 6.70 per 100 PY from 37 / 551.88 not excluded",
              "A.count_outcome.rate" not in _hits(_arm(n=260, total_events=37, person_time="551.88",
                                                       rate="6.70", rate_per=100))))
    rr = {"name": "exacerbations", "arms": [
        {"arm": "drug", "n": 300, "total_events": 120, "person_time": "290.0"},
        {"arm": "placebo", "n": 300, "total_events": 150, "person_time": "288.0"}],
        "rate_ratio": {"estimate": "0.80", "lo": "0.66", "hi": "0.97", "model": "poisson",
                       "covariates": True, "arm1": 0, "arm0": 1}}
    R.append(("count: Poisson RR CI narrower than 1/E1+1/E0 allows -> precision (T1c)",
              any(f.check == "A.count_outcome.precision" and f.hit and f.evidence == "T1c"
                  for f in C.run(rr))))
    rr2 = dict(rr, rate_ratio=dict(rr["rate_ratio"], model="unknown"))
    R.append(("count: same CI with the model not stated -> bound skipped (not verifiable)",
              any(f.check == "A.count_outcome.precision" and f.status == "not_applicable" for f in C.run(rr2))
              and not any(f.check == "A.count_outcome.precision" and f.hit for f in C.run(rr2))))
    rr3 = dict(rr, rate_ratio=dict(rr["rate_ratio"], estimate="0.79", lo="0.62", hi="1.01", covariates=False))
    R.append(("count: honest-width Poisson CI equal to the crude RR 0.79 not excluded",
              not any(f.hit for f in C.run(rr3))))
    fast = {"name": "FAST falls", "count_type": "event_count", "arms": [
        {"arm": "Experimental", "n": 186, "total_events": 327, "n_any": 104},
        {"arm": "Control", "n": 184, "total_events": 500, "n_any": 109}],
        "rate_ratio": {"model": "negbin", "estimate": "0.67", "lo": "0.48", "hi": "0.94"}}
    fs = C.run(fast)
    R.append(("count: FAST (report 4.4) occupancy upper tails near one, NB rate ratio within its bound",
              all(f.p_value > 0.99 for f in fs if f.check == "B.count_outcome.occupancy")
              and not any(f.hit for f in fs)))
    # exact bounds vs brute force (n = 6, values 0..5)
    lo, hi = _brute(6, 5)
    ok = True
    for (E, K, M), v in lo.items():
        f = C.var_floor(E, K, 6, M)
        ok &= f is not None and f <= v and (M is not None or f == v)
    for (E, K, M), v in hi.items():
        if M is not None:
            c = C.var_ceiling(E, K, 6, M)
            ok &= c is not None and c >= v
    R.append(("count: exact variance floor/ceiling agree with brute force (n=6, values 0-5)", ok))
    # the median rule never excludes a real data set (n = 5..6, values 0..4)
    ok = True
    for n in (5, 6):
        for xs in itertools.combinations_with_replacement(range(5), n):
            E, K, M = sum(xs), sum(x > 0 for x in xs), max(xs)
            meds = {Fr(xs[(n - 1) // 2]), Fr(xs[n // 2]), Fr(xs[(n - 1) // 2] + xs[n // 2], 2)}
            for v in meds:
                ok &= C._median_ok(v, n, K, E, M)
    R.append(("count: median rule never excludes a real data set (brute force n=5,6)", ok))
    return R


if __name__ == "__main__":
    for name, ok in results():
        print(("PASS " if ok else "FAIL ") + name)
