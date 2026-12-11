# Real World Evidence: External Control Arm in SAS

Single-arm trials are common in rare disease and oncology, but without a control group it's hard
to say how much of the outcome is due to the drug. One answer regulators are seeing more often is
an **external control arm** built from real world data (RWD), such as hospital EHR records.

This project builds one end to end in SAS:
1. take messy EHR-style data for patients with the same condition
2. apply the trial's inclusion/exclusion criteria to find comparable patients
3. balance the two groups with propensity score matching
4. compare overall survival (Kaplan-Meier, Cox)

The data is simulated with a **known true effect (HR 0.65)**, so I can check whether each method
gets close to the right answer, and show how wrong a naive comparison can be.

All data is simulated. No real patients, sponsors or studies. Python is only used to generate
the data. All the analysis is in SAS.

## The setup

| | Trial (Drug X) | Real world data |
|---|---|---|
| Source | single-arm trial RWE-301 | EHR extract (patients, diagnoses, meds, observations) |
| Patients | 150 | 8,000 in the extract, 433 eligible |
| Population | younger, fitter (trial criteria) | older, sicker, more ECOG 1 and lower albumin |
| Data quality | clean ADSL | messy: missing ECOG, mixed albumin units, old and duplicate lab records |

## Result

| Method | HR (Drug X vs RWD) | |
|---|---|---|
| Naive comparison | 0.37 | way too optimistic, Drug X looks almost 3x better |
| Covariate adjusted Cox | 0.63 | close to the truth |
| Propensity score matched | 0.59 | close to the truth |
| **True effect built into the data** | **0.65** | |

The naive comparison makes the drug look much better than it is because real world patients are
sicker to begin with. After balancing on baseline factors, both adjusted methods land close to the
true value. That's the main point of the project.

Full expected numbers (attrition, baseline, SMDs, KM medians, CIs) are in
[`docs/expected_results.md`](docs/expected_results.md).

## RWD cohort attrition

| Step | N |
|---|---|
| Patients with Advanced Condition Y in the EHR extract | 8,000 |
| No first-line therapy on or after diagnosis | -1,228 |
| Index date outside 2018 to mid 2024 | -244 |
| Age at index outside 18 to 80 | -749 |
| Received Drug X at any time | -154 |
| No ECOG within 30 days before index | -2,954 |
| ECOG 2 or higher | -682 |
| Missing baseline labs (60 days) | -1,519 |
| eGFR below 30 | -25 |
| No follow-up after index | -12 |
| **Eligible** | **433** |

Missing ECOG is the biggest loss, which is very typical of real EHR data. Performance status
is often not recorded in structured fields.

## SAS programs

| Program | What it does | Main SAS |
|---|---|---|
| `00_run_all.sas` | driver, runs everything, one PDF output | `%include`, ODS PDF |
| `00_setup.sas` | libraries, macro variables, formats | LIBNAME, PROC FORMAT |
| `01_import.sas` | import the 5 CSVs | PROC IMPORT |
| `02_rwd_cohort.sas` | index date, baseline windows, unit conversion, I/E criteria, attrition | PROC SQL, DATA step, PROC TRANSPOSE |
| `03_analysis_dataset.sas` | stack trial + eligible RWD with the same derivations | DATA step |
| `04_psmatch.sas` | propensity score, 1:1 greedy matching (caliper 0.2 SD of logit PS), balance | PROC PSMATCH |
| `05_km.sas` | KM curves with numbers at risk, medians, log-rank, before and after matching | PROC LIFETEST |
| `06_cox.sas` | naive, adjusted and matched Cox (robust SE by pair), HR summary | PROC PHREG |

Key derivation choices:
- **Index date:** first SOC-A or SOC-B start on or after the diagnosis date (trial: first dose)
- **Baseline:** closest record before index, ECOG within 30 days, labs within 60 days
- **Albumin:** g/dL converted to g/L
- **Outcome:** death from any cause, censored at last encounter or data cut (31DEC2025)
- **Exclusion:** each patient gets the first criterion they fail, so the attrition adds up

## How to run (SAS OnDemand for Academics, free)

1. Create an account at SAS OnDemand for Academics and open SAS Studio.
2. Upload this repo folder to your home directory as `rwe-external-control`
   (at least the `data/` and `sas/` folders).
3. Open `sas/00_run_all.sas`, check the `%let root=` path, and run it.
4. Results: `output/RWE-301_results.pdf`. Datasets are in `sasdata/`.
5. Compare against `docs/expected_results.md`.

To regenerate the data (optional): `pip install pandas numpy` then `python python/simulate.py`.

## QC

`python/reference.py` is an independent check. It applies the same cohort rules and the same
analysis in Python (statsmodels, lifelines) and writes `docs/expected_results.md`:
- attrition counts and baseline means should match SAS exactly
- naive and adjusted HRs should match to about 2 decimals (both use Efron ties)
- matched results should be close but not identical, since the greedy matching order can differ

Same logic, two languages, compared output. Basically double programming.

## Limits (what I'd say to a regulator)

- **Unmeasured confounding.** Matching only balances what's recorded. In this simulation every
  prognostic factor is measured, so the adjusted HR recovers the truth. In real data that's never
  guaranteed.
- **Residual imbalance.** After matching, eGFR still has an SMD around 0.19 in the Python run. I'd
  report it and run the Cox model with eGFR added as a sensitivity analysis.
- **Missing data.** Dropping patients without ECOG assumes they're similar to those with ECOG.
  Multiple imputation would be the next step.
- **Fewer matches.** Only 114 of 150 trial patients found a match within the caliper, so the matched
  estimate describes a slightly different population than the full trial.
- **Index date.** Trial patients start at first dose, RWD patients at first-line therapy. Lining these
  up properly matters a lot (immortal time bias), and it's simplified here.

FDA and EMA guidance on external controls covers these points in detail.

## What I'd add next

- IPTW (ATT weights) as a second balancing method, also with PROC PSMATCH
- Multiple imputation for missing ECOG (PROC MI / MIANALYZE)
- E-value or quantitative bias analysis for unmeasured confounding
- Power BI page: attrition funnel, love plot, KM curves

## Folder structure

```
rwe-external-control/
├── data/            # simulated CSVs (EHR tables + trial ADSL)
├── sas/             # all analysis programs
├── python/
│   ├── simulate.py  # makes the data
│   └── reference.py # independent QC in Python
└── docs/
    └── expected_results.md
```

## Note

I used an AI assistant to help draft the code, both the Python data simulation and the SAS
programs. The SAS results are checked against the independent Python reference. The study design,
cohort rules and limits section reflect how I'd approach an external control in practice.
