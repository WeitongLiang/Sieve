"""Design / protocol / SAP consistency (mostly Tier C, some Tier A).

Compares what the Methods, protocol, SAP or registry say with what the
Results report. These are soft checks: legitimate amendments explain many
discrepancies, so they prioritise review rather than certify an error.

Input:
  {"label": "EFS",
   "sample_size": {"hr": 0.73, "alpha_two_sided": 0.049, "power": 0.90,
                   "allocation": 0.5, "planned_events": 451},
   "interim": {"planned_events": 410, "reported_events": 433,
               "critical_hr": 0.81, "observed_hr": 0.68},
   "registry": {"primary_endpoints": ["pCR", "EFS"],
                "paper_primary_endpoints": ["pCR", "EFS"],
                "planned_n": 1050, "randomised_n": 1063}}

Checks
  C.design.schoenfeld     planned events vs Schoenfeld's formula
                          D = (z_{1-a/2} + z_{1-b})^2 / (p(1-p) log(HR)^2);
                          group-sequential inflation usually <= ~1.3
  C.design.interim_events reported events vs the planned analysis trigger
  A.design.boundary       a result declared significant must lie beyond the
                          stated critical HR (if both are printed)
  C.design.endpoint_switch primary endpoints differ between registry and paper
  C.design.spending_fraction  first-look nominal alpha implied by a printed
                          non-95% CI level (e.g. 97.38%) -> implied information
                          fraction under Lan-DeMets O'Brien-Fleming or Pocock
                          spending, compared with reported/planned events
  C.design.smp_mismatch   statistical method proposal / SAP (planned model, CI
                          method, ties, stratification, test) vs what the
                          paper reports using

  A.design.timeline       follow-up claims vs calendar: a follow-up that every
                          patient completed ("all_followed_months") must fit
                          between the end of enrolment and the data cut-off /
                          submission / publication date; a median follow-up
                          cannot exceed cut-off minus start of enrolment
  C.design.median_followup median follow-up well above what uniform accrual
                          would give (cut-off minus accrual midpoint, x1.15)

Extra input keys:
   "timeline": {"enrol_start": "2021-09", "enrol_end": "2022-11",
                "cutoff": "2024-10" | null, "received": "2024-03" | null,
                "published": "2025-10", "median_followup_months": 33.2,
                "all_followed_months": 24}
   "spending": {"total_alpha_two_sided": 0.05, "function": "obf"|"pocock",
                "ci_level": 97.38, "look": 1, "planned_events": 185,
                "reported_events": 144}
   "smp": {"planned": {"primary_model": "stratified Cox", "ci_method": "wald",
                       "ties": "efron", "test": "stratified log-rank",
                       "stratification": ["stage", "PD-L1"]},
           "reported": {...same keys...}}
"""
from __future__ import annotations

import argparse
import json
import math
import sys

from common import Finding, dump, norm_ppf


def schoenfeld_events(hr, alpha_two_sided, power, allocation=0.5):
    za = norm_ppf(1 - alpha_two_sided / 2)
    zb = norm_ppf(power)
    return (za + zb) ** 2 / (allocation * (1 - allocation) * math.log(hr) ** 2)


def implied_fraction(total_alpha, nominal, function="obf"):
    """Information fraction t at which the first-look spent alpha equals the
    nominal two-sided alpha (exact for the first look only)."""
    if function == "obf":
        return (norm_ppf(1 - total_alpha / 2) / norm_ppf(1 - nominal / 2)) ** 2
    if function == "pocock":
        return (math.exp(nominal / total_alpha) - 1) / (math.e - 1)
    raise ValueError(function)


def _months(ym):
    if not ym:
        return None
    y, m = (ym.split("-") + ["1"])[:2]
    return int(y) * 12 + int(m) - 1


def run(spec: dict) -> list[Finding]:
    lab = spec.get("label", "?")
    out = []
    ss = spec.get("sample_size")
    if ss and ss.get("planned_events"):
        need = schoenfeld_events(ss["hr"], ss["alpha_two_sided"], ss["power"],
                                 ss.get("allocation", 0.5))
        ratio = ss["planned_events"] / need
        ok = 0.85 <= ratio <= 1.35
        out.append(Finding("C.design.schoenfeld", "C", "pass" if ok else "flag", lab,
                           f"Planned {ss['planned_events']} events vs Schoenfeld "
                           f"{need:.1f} (ratio {ratio:.2f}).",
                           details={"schoenfeld": need, "ratio": ratio},
                           assumptions=["two-sided log-rank, proportional hazards",
                                        "ratio >1 expected for interim analyses / dropout"]))
    it = spec.get("interim")
    if it:
        if it.get("planned_events") and it.get("reported_events"):
            r = it["reported_events"] / it["planned_events"]
            out.append(Finding("C.design.interim_events", "C",
                               "pass" if 0.9 <= r <= 1.15 else "flag", lab,
                               f"Reported {it['reported_events']} vs planned trigger "
                               f"{it['planned_events']} events (ratio {r:.2f})."))
        if it.get("critical_hr") and it.get("observed_hr") and it.get("declared_significant"):
            if it["observed_hr"] > it["critical_hr"]:
                out.append(Finding("A.design.boundary", "A", "fail", lab,
                                   f"Declared significant but HR {it['observed_hr']} is not "
                                   f"beyond the critical value {it['critical_hr']}.",
                                   assumptions=["critical HR refers to the same analysis"]))
    sp = spec.get("spending")
    if sp:
        if sp.get("look", 1) != 1:
            out.append(Finding("C.design.spending_fraction", "info", "not_applicable", lab,
                               "Only the first interim look is exact without recursive "
                               "integration (TODO)."))
        else:
            nominal = 1 - sp["ci_level"] / 100
            t = implied_fraction(sp["total_alpha_two_sided"], nominal, sp.get("function", "obf"))
            det = {"nominal_alpha": nominal, "implied_fraction": t}
            ev = sp.get("reported_events")
            if ev and sp.get("planned_events"):
                t_obs = ev / sp["planned_events"]
                det["observed_fraction"] = t_obs
                ok = abs(t - t_obs) <= 0.05
                out.append(Finding("C.design.spending_fraction", "C", "pass" if ok else "flag",
                                   lab, f"{sp['ci_level']}% CI implies information fraction "
                                   f"{t:.3f}; reported {ev}/{sp['planned_events']} = {t_obs:.3f}.",
                                   details=det,
                                   assumptions=[f"{sp.get('function','obf')} spending, first look",
                                                "fraction measured in events"]))
            else:
                out.append(Finding("C.design.spending_fraction", "info", "pass", lab,
                                   f"{sp['ci_level']}% CI implies information fraction {t:.3f} "
                                   f"(~{t*sp.get('planned_events',0):.0f} events if planned "
                                   f"{sp.get('planned_events')}).", details=det))
    smp = spec.get("smp")
    if smp and smp.get("planned") and smp.get("reported"):
        for k, pv in smp["planned"].items():
            rv = smp["reported"].get(k)
            if rv is None:
                continue
            norm = lambda x: sorted(map(str.lower, x)) if isinstance(x, list) else str(x).lower().strip()
            if norm(pv) != norm(rv):
                out.append(Finding("C.design.smp_mismatch", "C", "flag", f"{lab} / {k}",
                                   f"Planned {k}: {pv!r}; reported: {rv!r}.",
                                   alternative_explanations=["documented SAP amendment",
                                                             "journal-requested reanalysis"]))
    tl = spec.get("timeline")
    if tl:
        es, ee = _months(tl.get("enrol_start")), _months(tl.get("enrol_end"))
        # latest date by which data must exist: cutoff, else received, else published
        bound_key = next((k for k in ("cutoff", "received", "published") if tl.get(k)), None)
        cut = _months(tl.get(bound_key)) if bound_key else None
        if cut is not None and ee is not None and tl.get("all_followed_months"):
            need = ee + tl["all_followed_months"]
            # enrol_end month counts as its last day: +1 month slack
            if need > cut + 1:
                out.append(Finding("A.design.timeline", "A", "fail", f"{lab} / timeline",
                                   f"All patients followed {tl['all_followed_months']} months requires data "
                                   f"to ~{need//12}-{need%12+1:02d}, but enrolment ended {tl['enrol_end']} "
                                   f"and the {bound_key} date is {tl[bound_key]}.",
                                   margin=cut + 1 - need,
                                   alternative_explanations=["follow-up described loosely (not all patients)",
                                                             "wrong enrolment dates printed"]))
        if cut is not None and es is not None and tl.get("median_followup_months"):
            mf = tl["median_followup_months"]
            if mf > cut - es + 1:
                out.append(Finding("A.design.timeline", "A", "fail", f"{lab} / median follow-up",
                                   f"Median follow-up {mf} months exceeds the time from first enrolment "
                                   f"({tl['enrol_start']}) to the {bound_key} date ({tl[bound_key]}).",
                                   margin=cut - es + 1 - mf))
            elif ee is not None and mf > 1.15 * (cut - (es + ee) / 2):
                out.append(Finding("C.design.median_followup", "C", "flag", f"{lab} / median follow-up",
                                   f"Median follow-up {mf} months vs {cut - (es + ee)/2:.1f} expected "
                                   "under uniform accrual; implies strongly front-loaded enrolment.",
                                   assumptions=["follow-up to a common cut-off"]))
    reg = spec.get("registry")
    if reg and reg.get("primary_endpoints") and reg.get("paper_primary_endpoints"):
        a = {x.lower() for x in reg["primary_endpoints"]}
        b = {x.lower() for x in reg["paper_primary_endpoints"]}
        if a != b:
            out.append(Finding("C.design.endpoint_switch", "C", "flag", lab,
                               f"Registry primary {sorted(a)} vs paper {sorted(b)}.",
                               alternative_explanations=["documented protocol amendment"]))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("json")
    a = ap.parse_args(argv)
    spec = json.load(open(a.json, encoding="utf-8"))
    specs = spec if isinstance(spec, list) else [spec]
    print(dump([f for s in specs for f in run(s)]))


if __name__ == "__main__":
    sys.exit(main())
