/*******************************************************************************
Program    : 05_km.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Kaplan-Meier overall survival, Drug X vs RWD control, before and
             after matching. Medians from the Quartiles table.
Input      : ANA.ANALYSIS, ANA.MATCHED
Output     : KM plots with numbers at risk, median OS, log-rank test
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

%macro km(data=, label=);
  title "Overall survival, &label";
  proc lifetest data=&data plots=survival(test atrisk=0 to 36 by 6);
    time time_mo*event(0);
    strata trt;
    format trt trtf.;
  run;
  title;
%mend km;

%km(data=ana.analysis, label=all eligible patients (unmatched));
%km(data=ana.matched,  label=propensity score matched);
