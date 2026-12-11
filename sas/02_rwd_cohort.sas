/*******************************************************************************
Program    : 02_rwd_cohort.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Build the real world comparator cohort from the EHR tables.
               - diagnosis date, index date (first SOC-A/SOC-B on or after dx)
               - baseline ECOG (30 days) and labs (60 days), closest to index
               - albumin g/dL converted to g/L
               - trial-like inclusion/exclusion, first failed criterion per patient
               - attrition table
Input      : RAW.RWD_*
Output     : ANA.RWD_ALL (all patients + exclusion reason), ANA.RWD_ELIG,
             ANA.ATTRITION
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

/*---------------------------------------------------------- diagnosis, index, Drug X */
proc sql;
  create table dx as
    select patid, min(diag_date) as diag_date format=date9.
    from raw.rwd_conditions
    where code = 'X01.0'
    group by patid
    order by patid;

  create table idx as
    select a.patid, min(m.start_date) as index_date format=date9.
    from dx as a inner join raw.rwd_medications as m
      on a.patid = m.patid
    where m.drug in ('SOC-A', 'SOC-B') and m.start_date >= a.diag_date
    group by a.patid
    order by a.patid;

  create table drugx as
    select distinct patid
    from raw.rwd_medications
    where drug = 'DRUG-X'
    order by patid;
quit;

/*---------------------------------------------------------- baseline ECOG and labs */
data obs;
  set raw.rwd_observations;
  if obs_code = 'ALB' and unit = 'g/dL' then value = value * 10;  /* standardize to g/L */
run;

proc sql;
  create table obs_win as
    select o.patid, o.obs_code, o.obs_date, o.value
    from obs as o inner join idx as i
      on o.patid = i.patid
    where (o.obs_code = 'ECOG' and (i.index_date - o.obs_date) between 0 and 30)
       or (o.obs_code in ('ALB', 'HGB', 'EGFR') and (i.index_date - o.obs_date) between 0 and 60)
    order by patid, obs_code, obs_date;
quit;

/* closest to index = last record in the window */
data base_long;
  set obs_win;
  by patid obs_code obs_date;
  if last.obs_code;
run;

proc transpose data=base_long out=base(drop=_name_);
  by patid;
  id obs_code;
  var value;
run;

/*---------------------------------------------------------- one row per patient + criteria */
proc sort data=raw.rwd_patients out=pat; by patid; run;

data ana.rwd_all;
  merge pat(in=p) dx idx drugx(in=x) base;
  by patid;
  if p;

  drugx    = x;
  age      = year(index_date) - birth_year;
  male     = (sex = 'M');
  event    = (death_date ne .);
  end_date = coalesce(death_date, min(last_encounter_date, &cut));
  time_mo  = (end_date - index_date) / &mo;
  diag_mo  = (index_date - diag_date) / &mo;
  format end_date date9.;

  length excl $70;
  if index_date = . then excl = 'No first-line therapy (SOC-A/SOC-B) on or after diagnosis';
  else if not ('01JAN2018'd <= index_date <= '30JUN2024'd) then excl = 'Index date outside 01JAN2018 to 30JUN2024';
  else if not (18 <= age <= 80) then excl = 'Age at index outside 18 to 80';
  else if drugx then excl = 'Received Drug X at any time';
  else if ecog = . then excl = 'No ECOG within 30 days before index';
  else if ecog >= 2 then excl = 'ECOG 2 or higher';
  else if nmiss(alb, hgb, egfr) > 0 then excl = 'Missing baseline albumin, hemoglobin or eGFR (60 days)';
  else if egfr < 30 then excl = 'eGFR below 30';
  else if time_mo <= 0 then excl = 'No follow-up after index';
run;

data ana.rwd_elig;
  set ana.rwd_all;
  where excl = '';
  keep patid diag_date index_date end_date &covs time_mo event;
run;

/*---------------------------------------------------------- attrition table */
data reasons;
  length excl $70;
  order + 1;
  input excl & $70.;
  datalines;
No first-line therapy (SOC-A/SOC-B) on or after diagnosis
Index date outside 01JAN2018 to 30JUN2024
Age at index outside 18 to 80
Received Drug X at any time
No ECOG within 30 days before index
ECOG 2 or higher
Missing baseline albumin, hemoglobin or eGFR (60 days)
eGFR below 30
No follow-up after index
;
run;

proc sql noprint;
  select count(*) into :n_start trimmed from ana.rwd_all;

  create table excl_n as
    select r.order, r.excl, coalesce(count(a.patid), 0) as n_excluded
    from reasons as r left join ana.rwd_all as a
      on r.excl = a.excl
    group by r.order, r.excl
    order by r.order;
quit;

data ana.attrition;
  length step $90;
  set excl_n end=eof;
  retain remaining &n_start;
  if _n_ = 1 then do;
    step = 'Patients with Advanced Condition Y in the EHR extract';
    n = &n_start; remaining = &n_start; output;
  end;
  step = 'Excluded: ' || strip(excl);
  n = n_excluded;
  remaining = remaining - n_excluded;
  output;
  if eof then do;
    step = 'Eligible real world patients'; n = remaining; output;
  end;
  keep step n remaining;
run;

title 'RWD cohort attrition';
proc print data=ana.attrition noobs label;
  label step = 'Step' n = 'N' remaining = 'Remaining';
run;
title;
