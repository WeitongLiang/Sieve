# Round 2: systematic pass over the prepared papers (v0.4.1)

19 papers from `samples/` (14 retracted, 5 controls), extracted by hand from the PDFs
(scanned NAGOYA pages via OCR + page images; figure risk tables read from the page
images). Build scripts that produce each extraction are in `build/`; machine-readable
results in `round2_results.csv`. Levels are provisional and uncalibrated.

| Paper | Set | Level | Outcome T1/T1c items | Inferred-premise items | Arithmetic | What drives it |
|---|---|---|---|---|---|---|
| COOPERATE, Lancet 2003 | retracted | 3 | 2 | 0 | 13 | Both primary HRs (0.40 [0.17–0.69], 0.38 [0.18–0.63], 10 vs 20 events) asymmetric and narrower than any LR interval allows; Table 2/3 HRs all asymmetric, CI containing 1 with p<0.05; glomerular denominators swapped text vs Table 1; 139/263 printed 58% |
| Arginine, J Cancer Res Clin Oncol 2013 | retracted | 3 | 1 | 0 | 1 | Text says 17/37 vs 6/36 deaths yet HR 0.53 (0.30–0.93): CI far narrower than 23 deaths allow; Table 1 p 0.95 for 32/5 vs 28/8 (attainable ≈0.33–0.51) |
| LungTIME-C01, Nat Med 2025 | retracted | 3 | 5 | 0 | 1 | PFS forest: liver-mets HR 1.31 (0.48–2.23), PD-L1 <1% 0.35 (0.19–0.50), 1–49% 0.53 (0.41–0.72) impossible; PD-L1 events sum 173 vs 172; OS rows as before |
| VART, Hypertens Res 2011 | retracted | 3 | 1 | 4 | 5 | Angina HR 1.0 (0.1–0.7) outside its CI; p values (0.843, 0.8445, 0.9313) below the floor for HR 1.0 with 21/21, 10/10, 2/2 events (premise: not a score test); every Table 5 HR equals the crude event-count ratio; AE p 0.16 for 1 vs 0 (same counts elsewhere 0.32); amlodipine PT 1648 leaves 9.5 PY of slack over the risk-table floor (soft) |
| Jikei Heart, Lancet 2007 | retracted | 2 | 1 | 0 | 5 | Risk table at 48 mo beyond the stated maximum follow-up (3.9 y; one item for both arms); FPG Table 4 baseline (7.0, n=1488) impossible inside Table 1 (6.5, n=1541); PT 4326+4321 ≠ 8627; aortic dissection HR printed differently in text and figure |
| ALTERNATIVE, JCO 2018 | retracted | 2 | 1 | 0 | 0 | OS HR 0.60 (0.35–1.04) slightly narrower than 21 vs 30 deaths allow (margin 0.007 on log width — small) |
| COPD transitional care, JAMA 2018 (original) | retracted | 2 | 1 | 0 | 8 | Usual-care risk table 54 at day 180 incompatible with 6-mo event-free 0.43 (needs events exactly at day 180); means 0.72×113 and 1.40×112 force ≥238 events vs study total 237; Table 1 percentages with n=119 instead of 120 |
| SBRT + pembro, Lancet Oncol 2021 (replacement) | retracted | 2 | 0 | 4 | 0 | All four landmark CIs about half the Greenwood floor with no censoring (KM stated, variance inferred); 2-y OS 1.5% not attainable with ≤2 censorings (manual) ; p-values look two-sided though stated one-sided |
| TACE + RFA, JAMA 2008 | retracted | 2 | 0 | 0 | 7 | Carlisle (3-arm, 11 variables) p(too similar) = 1.4e-6; performance-status rows sum to 108 of 100 (RFA); size categories off by one in all three arms |
| KYOTO HEART, EHJ 2009 | retracted | 1 | 0 | 0 | 1 | Arithmetic + soft only |
| Jikei sex subgroups, J Hypertens 2010 | retracted | 1 | 0 | 0 | 5 | Fig 4 N (478+476) contradicts text "67% of women aged ≥55"; women FPG overall 113 vs arms 110/114 (must be 112); cross-paper sums to the Lancet paper all match |
| NAGOYA HEART, Hypertension 2012 | retracted | 1 | 0 | 0 | 11 | Table 1 χ² p values not attainable (sulfonylurea p 0.58 matches Table 2's 133, not Table 1's 134); rate table, nesting and risk tables consistent |
| Hollon, JAMA Psychiatry 2014 (replacement) | retracted | 1 | 0 | 1 | 0 | NNT 28 for 74.2% vs 70.1% (1/ARD = 24–25) |
| Everolimus PNET, Med Oncol 2014 | retracted | 1 | 0 | 0 | 13 | 13 percentage errors (16/35 printed 56%), Table 4 vs text 11% vs 14% |
| OPERA I/II, NEJM 2017 | control | 0 | 0 | 0 | 0 | — |
| Rodenhuis, NEJM 2003 | control | 0 | 0 | 0 | 0 | Subgroup risk tables sum exactly to the overall table at every time |
| KEYNOTE-826 5-y, JAMA Oncol 2026 | control | 0 | 0 | 0 | 0 | Forest partitions exact (race/ECOG/histology non-exhaustive, recorded as info) |
| ctDNA tissue-free vs tumour-informed, JAMA Oncol 2026 | control | 0 | 0 | 0 | 0 | Time-varying "ctDNA detected" group: risk-table checks skipped by declaration |
| Azithromycin COPD, NEJM 2011 | control | 1 | 0 | 0 | 0 | Soft only: intubation HR 0.79 (0.04–1.75) asymmetric (no event counts) |

Summary: retracted 4 × L3, 5 × L2, 5 × L1; controls 4 × L0, 1 × L1 (soft).
Combined with the v0.4 rounds: no control reached L2.

## What this round taught

1. **Detection is uneven by mechanism.** Fabricated or badly altered outcome
   statistics (COOPERATE, arginine, LungTIME, VART Table 5) are caught at the outcome
   level. The Diovan papers whose misconduct was in the underlying data (KYOTO,
   NAGOYA, Jikei sex) look internally consistent and only show reporting errors;
   single-paper checks cannot see that.
2. **Cross-paper checks work.** The Jikei sex paper sums exactly to the Lancet paper
   (events, categorical counts, pooled means/SDs). This is a strength of the method
   when the same trial is reported twice, and an argument for adding cross-paper
   partitions systematically.
3. **Arithmetic count is informative but not decisive.** COOPERATE, NAGOYA and the
   everolimus paper have ≥11 arithmetic failures each, while the controls in this
   round have none. The "systematic reporting inconsistency" rule (≥5 failures at a
   ≥20% failure rate) does not fire for any of them because they also have hundreds
   of passing arithmetic checks; a count-based threshold should be calibrated.
4. **False-positive mechanisms found and fixed** (before grading):
   time-varying groups (ctDNA status) → declared field `time_varying_group`;
   non-exhaustive forest categories → info, not soft; the same follow-up
   contradiction in both arms → one item; NNT premise → inferred; one-sided p
   values → `p_sided`.
5. **Weak spots.** COPD's L2 rests on a landmark at exactly t = 180 days (events on
   the landmark day would reconcile it); ALTERNATIVE's L2 rests on a 0.007 margin.
   Both should be read as "check", not as findings.

## New checks added in this round

- `A.cons.pooled_mean` / `A.cons.pooled_sd`: overall mean and SD of a disjoint union
  of groups (within a table, or across papers reporting the same trial).
- `A.cons.common_pt` (soft unless stated) and `A.cons.pt_nesting` (inferred): rows of a
  rate table without CIs must share person-time; a composite cannot have more PT than
  a component.
- `A.cons.nnt` (premise inferred): NNT vs 1/ARD over rounding cells.
- `A.km.person_time_floor`: printed PT must exceed Σ R(t_{k+1})Δt; `C.km.person_time_tight`
  when the slack is < 1/4 of the mid-interval allowance.
- `p_sided` for stated one-sided p values; `baselines` (several Table 1 blocks);
  `time_varying_group` for KM arms.
