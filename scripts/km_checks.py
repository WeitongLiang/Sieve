"""Kaplan-Meier summaries: risk tables, landmark estimates, medians.

Constraint (graded by size):
  A.km.median_vs_landmark  the KM median is the first time S(t) <= 0.5, so a
                           landmark at or after the median cannot exceed 0.5 and
                           one before it cannot fall below 0.5 ("not reached":
                           no landmark below 0.5). Every reading of the printed
                           digits is tried. Strong when the landmark is more
                           than 5 percentage points on the wrong side.
Consistency (C1-C3, see README.md):
  A.km.risk_table      times increase, counts never increase, start <= n
  A.km.landmarks       survival never increases over time; each estimate lies
                       inside its own interval
  A.km.events          arm events <= arm size
  A.km.nested          a composite endpoint (e.g. EFS) that contains another
                       (OS): at every time the composite has no more patients
                       at risk and no fewer events

Arm fields: arm, n_randomized, events, risk_table {times, at_risk, censored},
landmarks [{t, S, lo, hi}], median {value, lo, hi}, "NR", or
{"value": "reached", "by": T} (text says the median was reached by T), scale ("percent"
default | "proportion"), time_varying_group (skips the arm: patients move
between groups). Endpoint field "contains": name of the nested endpoint.
"""
from __future__ import annotations

from common import Finding, infer_decimals, rounding_cell

NR = ("NR", "NE", "not reached", "Not reached", "NA")


def _cell(v, scale):
    lo, hi = rounding_cell(float(v), infer_decimals(str(v)))
    k = 1.0 if scale == "proportion" else 100.0
    return max(lo, 0) / k, min(hi, k) / k


def check_arm(arm: dict, endpoint: str = "") -> list[Finding]:
    name = f"{endpoint} / {arm.get('arm', '?')}"
    src = arm.get("source")
    out: list[Finding] = []

    def F(check, msg, **kw):
        out.append(Finding(check, "A", "fail", name, msg, source=src, **kw))

    if arm.get("time_varying_group"):
        return [Finding("A.km.risk_table", "info", "not_applicable", name,
                        "Group membership changes over follow-up; KM checks skipped.")]
    n, ev = arm.get("n_randomized"), arm.get("events")
    if None not in (n, ev) and ev > n:
        F("A.km.events", f"{ev} events exceed {n} patients.")
    elif None not in (n, ev):
        out.append(Finding("A.km.events","A","pass",name,f"{ev} events within n={n}.",source=src))
    rt = arm.get("risk_table") or {}
    times, risk = rt.get("times") or [], rt.get("at_risk") or []
    if times and risk:
        if len(times) != len(risk):
            F("A.km.risk_table", "Risk-table times and counts differ in length.")
        else:
            if any(b <= a for a, b in zip(times, times[1:])):
                F("A.km.risk_table", "Risk-table times do not increase.")
            ups = [(times[i + 1], risk[i], risk[i + 1]) for i in range(len(risk) - 1) if risk[i + 1] > risk[i]]
            if ups:
                F("A.km.risk_table", "Number at risk increases: " +
                  "; ".join(f"{a} -> {b} at t={t}" for t, a, b in ups) + ".",
                  alternative_explanations=["delayed entry", "time-varying groups", "transcription error"])
            if n is not None and risk[0] > n:
                F("A.km.risk_table", f"Risk table starts at {risk[0]} but the arm has {n} patients.")
        if not any(f.check=="A.km.risk_table" for f in out):
            out.append(Finding("A.km.risk_table","A","pass",name,"Risk counts and time order compatible.",source=src))
    elif rt:
        out.append(Finding("A.km.risk_table","info","not_applicable",name,"Missing times or risk counts.",source=src))
    scale = arm.get("scale", "percent")
    lms = sorted((l for l in arm.get("landmarks", []) or [] if l.get("S") not in (None, "")),
                 key=lambda l: float(l["t"]))
    cells = []
    for l in lms:
        S = _cell(l["S"], scale)
        cells.append((float(l["t"]), S, l))
        if l.get("lo") not in (None, "") and l.get("hi") not in (None, ""):
            L, U = _cell(l["lo"], scale), _cell(l["hi"], scale)
            if S[1] < L[0] - 1e-12 or S[0] > U[1] + 1e-12:
                F("A.km.landmarks", f"S({l['t']}) = {l['S']} lies outside its interval ({l['lo']}, {l['hi']}).")
    for (t1, s1, l1), (t2, s2, l2) in zip(cells, cells[1:]):
        if t2 > t1 and s2[0] > s1[1] + 1e-12:
            F("A.km.landmarks", f"Survival increases from {l1['S']} at t={l1['t']} to {l2['S']} at t={l2['t']}.")
    if (len(cells)>1 or any(l.get("lo") and l.get("hi") for l in lms)) and not any(
            f.check=="A.km.landmarks" for f in out):
        out.append(Finding("A.km.landmarks","A","pass",name,"Landmark order and supplied intervals compatible.",source=src))
    med = arm.get("median")
    if med is not None and cells:
        out += _median(med, cells, scale, name, src)
    return out


def _median(med, cells, scale, name, src):
    out = []
    value = med.get("value") if isinstance(med, dict) else med
    if value in (None, ""):
        return out
    not_reached = str(value).strip() in NR or "not reached" in str(value).lower()
    if str(value).strip().lower() == "reached" and isinstance(med, dict) and med.get("by") is not None:
        # "median reached by time T": S(t) <= 0.5 for every t >= T
        m_lo = m_hi = float(med["by"])
    elif not not_reached:
        try:
            m_lo, m_hi = rounding_cell(float(value), infer_decimals(str(value)))
        except (TypeError, ValueError):
            return out
    for t, (s_lo, s_hi), l in cells:
        gap, why = None, None
        if not_reached and s_hi < 0.5:
            gap, why = 0.5 - s_hi, f"median not reached, yet S({l['t']}) = {l['S']} is below 50%"
        elif not not_reached and t >= m_hi and s_lo > 0.5:
            gap, why = s_lo - 0.5, f"median {value}, yet S({l['t']}) = {l['S']} is above 50% after it"
        elif not not_reached and t < m_lo and s_hi < 0.5:
            gap, why = 0.5 - s_hi, f"median {value}, yet S({l['t']}) = {l['S']} is below 50% before it"
        if gap is not None:
            out.append(Finding("A.km.median_vs_landmark", "A", "fail", name,
                               f"Kaplan-Meier median and landmark disagree: {why} "
                               f"({gap * 100:.1f} percentage points on the wrong side).",
                               severity="strong" if gap > 0.05 else "weak", premise="none", source=src,
                               details={"gap": gap},
                               alternative_explanations=["median and landmark from different analyses or data cuts",
                                                         "transcription error"]))
    return out


def nested_endpoints(endpoints: list) -> list[Finding]:
    by_name = {e.get("name"): e for e in endpoints}
    out = []
    for broad in endpoints:
        narrow = by_name.get(broad.get("contains"))
        if not narrow:
            continue
        for a in broad.get("arms", []) or []:
            b = next((x for x in narrow.get("arms", []) or [] if x.get("arm") == a.get("arm")), None)
            if not b or a.get("time_varying_group") or b.get("time_varying_group"):
                continue
            item = f"{broad['name']} vs {narrow['name']} / {a.get('arm')}"
            ra, rb = a.get("risk_table") or {}, b.get("risk_table") or {}
            pa = dict(zip(ra.get("times") or [], ra.get("at_risk") or []))
            pb = dict(zip(rb.get("times") or [], rb.get("at_risk") or []))
            bad = [(t, pa[t], pb[t]) for t in sorted(set(pa) & set(pb)) if pa[t] > pb[t]]
            if not bad and set(pa) & set(pb):
                out.append(Finding("A.km.nested","A","pass",item,"Risk counts ordered at common times."))
            if None not in (a.get("events"), b.get("events")) and a["events"] >= b["events"]:
                out.append(Finding("A.km.nested","A","pass",item,"Event counts ordered."))
            if bad:
                out.append(Finding("A.km.nested", "A", "fail", item,
                                   "Composite endpoint has more patients at risk than the endpoint it contains: "
                                   + "; ".join(f"t={t}: {x} > {y}" for t, x, y in bad) + "."))
            if None not in (a.get("events"), b.get("events")) and a["events"] < b["events"]:
                out.append(Finding("A.km.nested", "A", "fail", item,
                                   f"Composite endpoint has fewer events ({a['events']}) than the endpoint "
                                   f"it contains ({b['events']})."))
    return out
