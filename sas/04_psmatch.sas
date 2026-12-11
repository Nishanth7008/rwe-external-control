/*******************************************************************************
Program    : 04_psmatch.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Propensity score (probability of being a trial patient given
             baseline covariates) and 1:1 greedy nearest neighbour matching on
             the logit of the PS, caliper 0.2 SD. Balance before and after.
Input      : ANA.ANALYSIS
Output     : ANA.MATCHED (matched trial + RWD patients with _MATCHID)
Notes      : Target is |standardized mean difference| below 0.1 after matching.
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

title 'Baseline characteristics before matching';
proc means data=ana.analysis n mean std maxdec=2;
  class trt;
  var &covs;
  format trt trtf.;
run;

title 'Propensity score model and matching';
proc psmatch data=ana.analysis region=allobs;
  class trt;
  psmodel trt(Treated='1') = &covs;
  match method=greedy(k=1) distance=lps caliper=0.2;
  assess lps var=(&covs) / weight=none plots=(boxplot stddiff);
  output out(obs=match)=ana.matched lps=_lps matchid=_matchid;
run;

title 'Baseline characteristics after matching';
proc means data=ana.matched n mean std maxdec=2;
  class trt;
  var &covs;
  format trt trtf.;
run;
title;
