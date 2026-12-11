"""
--------------------------------------------------------------------------------
Program    : reference.py
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Independent QC. Same cohort rules and analysis as the SAS programs,
             done in Python, to give expected numbers to check the SAS output against.
Input      : data/*.csv
Output     : docs/expected_results.md
Notes      : Counts, baseline means, KM medians and unmatched Cox HRs should match
             SAS exactly (or to rounding). Matched results can differ a little
             because the greedy matching order may not be identical.
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
--------------------------------------------------------------------------------
"""

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter, KaplanMeierFitter

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CUT = pd.Timestamp("2025-12-31")
COVS = ["AGE", "MALE", "ECOG", "ALB", "HGB", "EGFR", "DIAG_MO"]


def read(name, dates):
    return pd.read_csv(DATA / f"{name}.csv", parse_dates=dates)


def rwd_cohort():
    pat = read("rwd_patients", ["DEATH_DATE", "LAST_ENCOUNTER_DATE"])
    con = read("rwd_conditions", ["DIAG_DATE"])
    med = read("rwd_medications", ["START_DATE"])
    obs = read("rwd_observations", ["OBS_DATE"])

    dx = con[con["CODE"] == "X01.0"].groupby("PATID")["DIAG_DATE"].min()
    df = pat.set_index("PATID").join(dx)

    m = med.join(df["DIAG_DATE"], on="PATID")
    first = m[m["DRUG"].isin(["SOC-A", "SOC-B"]) & (m["START_DATE"] >= m["DIAG_DATE"])]
    df["INDEX_DATE"] = first.groupby("PATID")["START_DATE"].min()
    df["DRUGX"] = med[med["DRUG"] == "DRUG-X"].groupby("PATID").size().reindex(df.index).notna()
    df["AGE"] = df["INDEX_DATE"].dt.year - df["BIRTH_YEAR"]

    o = obs.join(df["INDEX_DATE"], on="PATID")
    o.loc[(o["OBS_CODE"] == "ALB") & (o["UNIT"] == "g/dL"), "VALUE"] *= 10
    lag = (o["INDEX_DATE"] - o["OBS_DATE"]).dt.days
    win = np.where(o["OBS_CODE"] == "ECOG", 30, 60)
    o = o[(lag >= 0) & (lag <= win)].sort_values(["PATID", "OBS_CODE", "OBS_DATE"])
    base = o.groupby(["PATID", "OBS_CODE"])["VALUE"].last().unstack()
    df = df.join(base[["ECOG", "ALB", "HGB", "EGFR"]])

    end = df["DEATH_DATE"].fillna(df["LAST_ENCOUNTER_DATE"].clip(upper=CUT))
    df["EVENT"] = df["DEATH_DATE"].notna().astype(int)
    df["TIME_MO"] = (end - df["INDEX_DATE"]).dt.days / 30.4375
    df["DIAG_MO"] = (df["INDEX_DATE"] - df["DIAG_DATE"]).dt.days / 30.4375
    df["MALE"] = (df["SEX"] == "M").astype(int)

    reasons = [
        ("No first-line therapy (SOC-A/SOC-B) on or after diagnosis", df["INDEX_DATE"].isna()),
        ("Index date outside 01JAN2018 to 30JUN2024",
         (df["INDEX_DATE"] < "2018-01-01") | (df["INDEX_DATE"] > "2024-06-30")),
        ("Age at index outside 18 to 80", (df["AGE"] < 18) | (df["AGE"] > 80)),
        ("Received Drug X at any time", df["DRUGX"]),
        ("No ECOG within 30 days before index", df["ECOG"].isna()),
        ("ECOG 2 or higher", df["ECOG"] >= 2),
        ("Missing baseline albumin, hemoglobin or eGFR (60 days)", df[["ALB", "HGB", "EGFR"]].isna().any(axis=1)),
        ("eGFR below 30", df["EGFR"] < 30),
        ("No follow-up after index", df["TIME_MO"] <= 0),
    ]
    df["EXCL"] = ""
    for label, cond in reasons:
        df.loc[(df["EXCL"] == "") & cond.fillna(False), "EXCL"] = label
    attr, left = [("Patients with Advanced Condition Y in the EHR extract", len(df))], len(df)
    for label, _ in reasons:
        n = (df["EXCL"] == label).sum()
        left -= n
        attr.append((f"Excluded: {label}", n))
    attr.append(("Eligible real world patients", left))
    elig = df[df["EXCL"] == ""].reset_index()
    elig["TRT"] = 0
    return elig, attr


def trial():
    t = read("trial_adsl", ["DIAG_DATE", "INDEX_DATE", "LAST_DATE"])
    t["TRT"] = 1
    t["MALE"] = (t["SEX"] == "M").astype(int)
    t["EVENT"] = t["DEATH"]
    t["TIME_MO"] = (t["LAST_DATE"] - t["INDEX_DATE"]).dt.days / 30.4375
    t["DIAG_MO"] = (t["INDEX_DATE"] - t["DIAG_DATE"]).dt.days / 30.4375
    return t.rename(columns={"USUBJID": "ID"})


def smd(df, w=None):
    t, c = df[df["TRT"] == 1], df[df["TRT"] == 0]
    return {v: (t[v].mean() - c[v].mean()) / np.sqrt((t[v].var() + c[v].var()) / 2) for v in COVS}


def cox(df, covs=("TRT",), cluster=None):
    cols = list(covs) + ["TIME_MO", "EVENT"] + ([cluster] if cluster else [])
    m = CoxPHFitter().fit(df[cols], "TIME_MO", "EVENT", cluster_col=cluster, robust=bool(cluster))
    s = m.summary.loc["TRT"]
    return s["exp(coef)"], s["exp(coef) lower 95%"], s["exp(coef) upper 95%"]


def km_median(df):
    out = {}
    for trt, g in df.groupby("TRT"):
        out[trt] = KaplanMeierFitter().fit(g["TIME_MO"], g["EVENT"]).median_survival_time_
    return out


def greedy_match(df, caliper=0.2):
    X = sm.add_constant(df[COVS].astype(float))
    ps = sm.Logit(df["TRT"], X).fit(disp=0).predict(X)
    df = df.assign(PS=ps, LPS=np.log(ps / (1 - ps)))
    t, c = df[df["TRT"] == 1], df[df["TRT"] == 0]
    cal = caliper * np.sqrt((t["LPS"].var() + c["LPS"].var()) / 2)
    avail = c.copy()
    pairs = []
    for i, row in t.sort_values("PS", ascending=False).iterrows():
        dist = (avail["LPS"] - row["LPS"]).abs()
        if dist.empty or dist.min() > cal:
            continue
        j = dist.idxmin()
        pairs += [(i, len(pairs) // 2 + 1), (j, len(pairs) // 2 + 1)]
        avail = avail.drop(j)
    idx, mid = zip(*pairs)
    matched = df.loc[list(idx)].assign(MATCHID=list(mid))
    return df, matched, cal


def main():
    elig, attr = rwd_cohort()
    tr = trial()
    keep = ["ID", "TRT"] + COVS + ["TIME_MO", "EVENT"]
    allp = pd.concat([tr[keep], elig.rename(columns={"PATID": "ID"})[keep]], ignore_index=True)
    allp[COVS] = allp[COVS].astype(float)

    allp, matched, cal = greedy_match(allp)
    hr_naive = cox(allp)
    hr_adj = cox(allp, ["TRT"] + COVS)
    hr_match = cox(matched, cluster="MATCHID")
    med_all, med_m = km_median(allp), km_median(matched)
    smd_before, smd_after = smd(allp), smd(matched)

    L = ["# Expected results (Python reference)", "",
         "Generated by `python/reference.py` from the same CSVs. Use these to QC the SAS output.", "",
         "## 1. RWD cohort attrition (02_rwd_cohort.sas)", "", "| Step | N |", "|---|---|"]
    L += [f"| {a} | {n} |" for a, n in attr]
    L += ["", "Should match SAS exactly.", "",
          "## 2. Baseline means before matching (04_psmatch.sas, PROC MEANS)", "",
          "| Variable | Trial (N={}) | RWD eligible (N={}) | SMD |".format((allp.TRT == 1).sum(), (allp.TRT == 0).sum()),
          "|---|---|---|---|"]
    for v in COVS:
        L.append(f"| {v} | {allp.loc[allp.TRT == 1, v].mean():.2f} | {allp.loc[allp.TRT == 0, v].mean():.2f} | {smd_before[v]:.3f} |")
    L += ["", "Means should match SAS exactly. SMD here uses the pooled SD of the group being described.", "",
          "## 3. Propensity score matching (04_psmatch.sas)", "",
          f"- Caliper: 0.2 x pooled SD of logit PS = {cal:.4f}",
          f"- Matched pairs: {len(matched) // 2} of {(allp.TRT == 1).sum()} trial patients",
          "", "| Variable | Trial mean | Matched RWD mean | SMD after |", "|---|---|---|---|"]
    for v in COVS:
        L.append(f"| {v} | {matched.loc[matched.TRT == 1, v].mean():.2f} | {matched.loc[matched.TRT == 0, v].mean():.2f} | {smd_after[v]:.3f} |")
    L += ["", "Pairs and after-matching values can differ slightly from SAS (greedy order). "
          "Target is |SMD| below 0.1. Anything above that is residual imbalance worth mentioning in the write-up.", "",
          "## 4. Kaplan-Meier median overall survival, months (05_km.sas)", "",
          "| Population | Trial (Drug X) | RWD control |", "|---|---|---|",
          f"| All eligible (unmatched) | {med_all[1]:.1f} | {med_all[0]:.1f} |",
          f"| Matched | {med_m[1]:.1f} | {med_m[0]:.1f} |", "",
          "## 5. Cox hazard ratio, Drug X vs RWD control (06_cox.sas, ties=efron)", "",
          "| Model | HR | 95% CI |", "|---|---|---|",
          f"| Naive (unadjusted, all eligible) | {hr_naive[0]:.3f} | {hr_naive[1]:.3f} to {hr_naive[2]:.3f} |",
          f"| Covariate adjusted (all eligible) | {hr_adj[0]:.3f} | {hr_adj[1]:.3f} to {hr_adj[2]:.3f} |",
          f"| PS matched (robust SE by pair) | {hr_match[0]:.3f} | {hr_match[1]:.3f} to {hr_match[2]:.3f} |",
          "", f"True HR built into the simulation: 0.65.", "",
          "Naive and adjusted should match SAS to about 2 decimals. Matched should be close (within ~0.05)."]
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs" / "expected_results.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
