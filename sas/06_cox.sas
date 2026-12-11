/*******************************************************************************
Program    : 06_cox.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Cox models for Drug X vs RWD control.
               1. naive (unadjusted, all eligible)
               2. covariate adjusted (all eligible)
               3. PS matched, robust SE clustered on matched pair
             Summary table of the 3 hazard ratios.
Input      : ANA.ANALYSIS, ANA.MATCHED
Output     : ANA.HR_SUMMARY
Notes      : ties=efron so results line up with the Python reference.
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

title 'Cox model 1: naive';
ods output ParameterEstimates=pe1;
proc phreg data=ana.analysis;
  model time_mo*event(0) = trt / ties=efron rl;
run;

title 'Cox model 2: covariate adjusted';
ods output ParameterEstimates=pe2;
proc phreg data=ana.analysis;
  model time_mo*event(0) = trt &covs / ties=efron rl;
run;

title 'Cox model 3: PS matched, robust SE by matched pair';
ods output ParameterEstimates=pe3;
proc phreg data=ana.matched covs(aggregate);
  model time_mo*event(0) = trt / ties=efron rl;
  id _matchid;
run;

data ana.hr_summary;
  length model $45;
  set pe1(in=a) pe2(in=b) pe3(in=c);
  where upcase(parameter) = 'TRT';
  if a then model = 'Naive (unadjusted, all eligible)';
  else if b then model = 'Covariate adjusted (all eligible)';
  else if c then model = 'PS matched (robust SE by pair)';
  keep model hazardratio hrlowercl hruppercl probchisq;
run;

title 'Drug X vs RWD control: hazard ratio summary (true HR in simulation = 0.65)';
proc print data=ana.hr_summary noobs label;
  label model = 'Model' hazardratio = 'HR' hrlowercl = 'Lower 95% CL'
        hruppercl = 'Upper 95% CL' probchisq = 'p-value';
  format hazardratio hrlowercl hruppercl 6.3 probchisq pvalue6.4;
run;
title;
