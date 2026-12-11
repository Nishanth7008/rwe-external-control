/*******************************************************************************
Program    : 03_analysis_dataset.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Stack the trial arm and the eligible RWD patients into one analysis
             dataset with the same variables and derivations.
Input      : RAW.TRIAL_ADSL, ANA.RWD_ELIG
Output     : ANA.ANALYSIS (one row per patient, TRT 1 = trial, 0 = RWD)
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

data trial;
  length id $20 source $5;
  set raw.trial_adsl;
  id      = usubjid;
  source  = 'TRIAL';
  trt     = 1;
  male    = (sex = 'M');
  event   = death;
  time_mo = (last_date - index_date) / &mo;
  diag_mo = (index_date - diag_date) / &mo;
  keep id source trt &covs time_mo event;
run;

data rwd;
  length id $20 source $5;
  set ana.rwd_elig;
  id     = patid;
  source = 'RWD';
  trt    = 0;
  keep id source trt &covs time_mo event;
run;

data ana.analysis;
  set trial rwd;
  label trt     = 'Treatment (1 = Drug X trial, 0 = RWD control)'
        age     = 'Age at index (years)'
        male    = 'Male (1/0)'
        ecog    = 'Baseline ECOG'
        alb     = 'Baseline albumin (g/L)'
        hgb     = 'Baseline hemoglobin (g/L)'
        egfr    = 'Baseline eGFR (mL/min/1.73m2)'
        diag_mo = 'Months from diagnosis to index'
        time_mo = 'Overall survival time (months)'
        event   = 'Death (1/0)';
run;

title 'Analysis dataset: N by source';
proc freq data=ana.analysis;
  tables source*trt / nopercent norow nocol;
run;
title;
