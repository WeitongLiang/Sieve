# Supplement, protocol, SAP and registry: review checklist

Record findings as `manual_review` entries with module "supplement" or
"protocol". Numbers that can be checked arithmetically go into the
`consistency` or `endpoints` sections instead, so scripts check them.

## Supplement (supplementary appendix / SMP)
- Extract supplementary tables that repeat main-text quantities (event
  counts Table S3/S4, CONSORT Fig S1, sensitivity analyses) into
  `consistency.cross_refs` and `consistency.partitions`.
- CONSORT flow: randomised = treated + not treated; numbers analysed per
  endpoint match denominators; withdrawals plausible over follow-up.
- Supplementary forest plots and KM risk tables: extract like main-text ones
  (Carlisle notes supplements get less scrutiny).
- Sensitivity analyses: HRs that are identical to 2 decimals across very
  different censoring rules are unusual (Tier C).

## Statistical method proposal (SMP) / statistical analysis plan (SAP)
Many papers publish an SMP/SAP alongside the protocol. Extract into
`design[].smp.planned` and compare with `design[].smp.reported`
(script: C.design.smp_mismatch):
- primary_model (stratified Cox? which strata?), test (stratified log-rank?)
- ci_method (Wald / profile likelihood), ties (Efron / Breslow / exact)
- handling of intercurrent events and censoring rules per endpoint
- alpha allocation, spending function, planned events per look
  (-> `design[].spending`, checks the printed CI level, e.g. 97.38%)
- subgroup list (prespecified vs post hoc) and the subgroup model
- planned sensitivity analyses that are missing from the paper
Use the SMP's CI method and ties to fill hr_rows: it decides whether a
Wald-only incompatibility is Tier A or Tier C.

## Protocol / SAP (other items)
- Primary and key secondary endpoints and their order; definitions (e.g. what
  counts as an EFS event, censoring at subsequent therapy).
- Planned sample size, events, interim triggers, alpha allocation -> `design`.
- CI method and tie handling for Cox models -> fill `ci_method`, `ties`.
- Amendments: dates relative to enrolment and to unblinding.

## Registry (ClinicalTrials.gov / EudraCT / ChiCTR)
- Registration date vs first enrolment (retrospective registration).
- Primary outcome and time frame vs paper (`design.registry`).
- Planned vs actual enrolment; trial status at publication.
- Posted results vs published numbers (cross_refs).

Note: the LungTIME-C01 retraction notice cited registration/protocol
discrepancies alongside the outcome concerns.
