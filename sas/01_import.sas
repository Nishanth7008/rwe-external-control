/*******************************************************************************
Program    : 01_import.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Import the CSVs (EHR tables + trial ADSL) into RAW.
Input      : &root/data/*.csv
Output     : RAW.RWD_PATIENTS, RAW.RWD_CONDITIONS, RAW.RWD_MEDICATIONS,
             RAW.RWD_OBSERVATIONS, RAW.TRIAL_ADSL
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

%macro imp(name);
  proc import datafile="&root/data/&name..csv" out=raw.&name dbms=csv replace;
    getnames=yes;
    guessingrows=max;
  run;
%mend imp;

%imp(rwd_patients);
%imp(rwd_conditions);
%imp(rwd_medications);
%imp(rwd_observations);
%imp(trial_adsl);

/* quick check: dates should come in as numeric with a date format */
proc contents data=raw.rwd_patients varnum; run;
proc contents data=raw.trial_adsl varnum; run;
