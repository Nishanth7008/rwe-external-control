"""
--------------------------------------------------------------------------------
Program    : simulate.py
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Create the input data for the SAS analysis.
               - EHR style real world data (patients, diagnoses, meds, observations),
                 a bit messy on purpose (mixed albumin units, old records, duplicates,
                 missing ECOG)
               - single-arm trial ADSL for Drug X
             Real world patients are older and sicker than trial patients, and the
             true Drug X effect is built in as HR 0.65 so we know the right answer.
Input      : none
Output     : data/*.csv
Notes      : All data is fake. Fixed seed. Python is only used to make the data,
             the analysis is all in SAS (sas/ folder).
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
--------------------------------------------------------------------------------
"""

from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 301
DATA_CUT = date(2025, 12, 31)
TRUE_HR = 0.65
N_RWD = 8000
N_TRIAL = 150
LAMBDA0 = 1 / 20          # baseline hazard per month
DX_CODE, DX_DESC = "X01.0", "Advanced Condition Y"   # made up code


def lin_pred(age, ecog, alb, hgb, egfr, male):
    """Prognostic part of the hazard, same model for trial and RWD."""
    ecog_eff = np.select([ecog == 0, ecog == 1, ecog == 2], [0.0, 0.5, 1.0], 1.5)
    return (0.025 * (age - 65) + ecog_eff - 0.06 * (alb - 37) - 0.008 * (hgb - 120)
            - 0.006 * (egfr - 70) + 0.10 * male)


def months(n):
    return timedelta(days=float(n) * 30.4375)


def d(x):
    return x.isoformat() if x is not None else ""


def simulate_rwd(rng):
    pats, conds, meds, obs = [], [], [], []
    for i in range(1, N_RWD + 1):
        pid = f"P{i:06d}"
        dx = date(2017, 9, 1) + timedelta(days=int(rng.integers(0, 2373)))
        age = float(np.clip(rng.normal(67, 11), 18, 95))
        male = int(rng.random() < 0.52)
        ecog = int(rng.choice([0, 1, 2, 3], p=[0.30, 0.45, 0.18, 0.07]))
        alb = rng.normal(37 - 2 * ecog, 4.5)
        hgb = rng.normal(118 - 3 * ecog, 15)
        egfr = float(np.clip(rng.normal(66, 22), 8, 130))

        conds.append(dict(PATID=pid, CODE=DX_CODE, DESCRIPTION=DX_DESC, DIAG_DATE=d(dx)))
        if rng.random() < 0.3:  # unrelated diagnosis rows, like a real extract
            conds.append(dict(PATID=pid, CODE="I10", DESCRIPTION="Essential hypertension",
                              DIAG_DATE=d(dx - timedelta(days=int(rng.integers(100, 2000))))))

        r = rng.random()
        index = None
        if r < 0.13:
            pass  # never treated
        elif r < 0.15:  # treatment recorded only before the diagnosis date (data issue)
            meds.append(dict(PATID=pid, DRUG="SOC-A", START_DATE=d(dx - timedelta(days=int(rng.integers(30, 300))))))
        else:
            index = dx + months(rng.exponential(4))
            meds.append(dict(PATID=pid, DRUG=str(rng.choice(["SOC-A", "SOC-B"])), START_DATE=d(index)))
            if rng.random() < 0.3:  # later line of therapy
                meds.append(dict(PATID=pid, DRUG="SOC-C", START_DATE=d(index + months(rng.uniform(4, 20)))))
            if rng.random() < 0.03:  # got Drug X through expanded access, must be excluded
                meds.append(dict(PATID=pid, DRUG="DRUG-X", START_DATE=d(index + months(rng.uniform(1, 12)))))

        anchor = index or (dx + months(3))
        birth_year = anchor.year - int(round(age))

        # ECOG: only recorded for ~78%, and not always inside the 30 day window
        if rng.random() < 0.70:
            obs.append(dict(PATID=pid, OBS_CODE="ECOG", VALUE=ecog, UNIT="",
                            OBS_DATE=d(anchor - timedelta(days=int(rng.integers(0, 46))))))
        # labs: baseline record (sometimes outside 60 days) + an older record + some same day duplicates
        for code, val, unit, dec in [("ALB", alb, "g/L", 0), ("HGB", hgb, "g/L", 0), ("EGFR", egfr, "mL/min/1.73m2", 0)]:
            if rng.random() < 0.92:
                od = anchor - timedelta(days=int(rng.integers(0, 91)))
                rec = dict(PATID=pid, OBS_CODE=code, VALUE=round(val, dec), UNIT=unit, OBS_DATE=d(od))
                if code == "ALB" and rng.random() < 0.30:  # some labs report albumin in g/dL
                    rec.update(VALUE=round(val / 10, 1), UNIT="g/dL")
                obs.append(rec)
                if rng.random() < 0.05:
                    obs.append(dict(rec))
            obs.append(dict(PATID=pid, OBS_CODE=code, VALUE=round(val + rng.normal(0, 5), dec), UNIT=unit,
                            OBS_DATE=d(anchor - timedelta(days=int(rng.integers(200, 400))))))

        # outcome from the anchor date
        lp = lin_pred(np.array(age), np.array(ecog), alb, hgb, egfr, male)
        t_death = rng.exponential(1 / (LAMBDA0 * np.exp(lp)))
        t_loss = rng.exponential(40)
        t_cut = (DATA_CUT - anchor).days / 30.4375
        if rng.random() < 0.02:
            t_loss = 0  # no follow up after index
        if t_death <= min(t_loss, t_cut):
            death = anchor + months(t_death)
            last_enc = death
        else:
            death = None
            last_enc = anchor + months(min(t_loss, t_cut))
        pats.append(dict(PATID=pid, BIRTH_YEAR=birth_year, SEX="M" if male else "F",
                         DEATH_DATE=d(death), LAST_ENCOUNTER_DATE=d(last_enc)))

    return dict(rwd_patients=pd.DataFrame(pats), rwd_conditions=pd.DataFrame(conds),
                rwd_medications=pd.DataFrame(meds), rwd_observations=pd.DataFrame(obs))


def simulate_trial(rng):
    rows = []
    for i in range(1, N_TRIAL + 1):
        index = date(2022, 6, 1) + timedelta(days=int(rng.integers(0, 760)))
        dx = index - months(rng.exponential(6))
        age = int(np.clip(rng.normal(60, 9), 18, 80))
        male = int(rng.random() < 0.55)
        ecog = int(rng.random() < 0.35)
        alb = round(rng.normal(39, 4))
        hgb = round(rng.normal(125, 13))
        egfr = round(float(np.clip(rng.normal(75, 18), 30, 130)))
        lp = lin_pred(np.array(age), np.array(ecog), alb, hgb, egfr, male) + np.log(TRUE_HR)
        t_death = rng.exponential(1 / (LAMBDA0 * np.exp(lp)))
        t_cens = min(rng.exponential(120), (DATA_CUT - index).days / 30.4375)
        event = int(t_death <= t_cens)
        last = index + months(min(t_death, t_cens))
        rows.append(dict(STUDYID="RWE-301", USUBJID=f"RWE-301-{i:03d}", AGE=age, SEX="M" if male else "F",
                         ECOG=ecog, ALB=alb, HGB=hgb, EGFR=egfr, DIAG_DATE=d(dx), INDEX_DATE=d(index),
                         DEATH=event, LAST_DATE=d(last)))
    return pd.DataFrame(rows)


def simulate(seed=SEED):
    rng = np.random.default_rng(seed)
    tables = simulate_rwd(rng)
    tables["trial_adsl"] = simulate_trial(rng)
    return tables


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "data"
    out.mkdir(exist_ok=True)
    for name, df in simulate().items():
        df.to_csv(out / f"{name}.csv", index=False)
        print(f"{name:18s} {len(df):6d} rows")
