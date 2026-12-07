# Kaplan-Meier appearance: Tier-C review checklist

Never digitise. Describe what is visible and connect it to printed numbers.
These observations raise priority only; none of them is evidence alone.

1. **Steps vs smoothness.** With n per arm and D events the curve has at most
   D distinct drops. A curve that looks continuous with few events, or step
   sizes inconsistent with 1/(number at risk), is noteworthy. (Quantitative
   version needs a generative model; see roadmap.)
2. **Censoring ticks.** Absence of ticks during early follow-up when the risk
   table implies censoring (or vice versa). Cross-check with
   `A.km.censoring_bounds`; a printed-number contradiction is Tier A.
3. **Curve end vs risk table.** Curve continues after the risk table reaches 0;
   curve ends while many remain at risk.
4. **Landmark annotations** printed on the plot (dashed lines at 12/24 months)
   must equal those in text -> put both in `consistency.cross_refs`.
5. **Separation pattern** that is implausibly constant (perfect proportional
   hazards with tiny subgroups) or curves that are near-scaled copies.
6. **Identical shapes across endpoints or papers** by the same group
   (duplication).

Record: `{"module": "km_shape", "item": "OS figure", "finding": "...",
"status": "flag"}`.
