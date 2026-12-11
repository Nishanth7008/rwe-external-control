/*******************************************************************************
Program    : 00_run_all.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Driver. Runs all programs in order and writes one PDF with all output.
Input      : &root/data/*.csv
Output     : &root/output/RWE-301_results.pdf, datasets in &root/sasdata
Notes      : Upload the repo folder to your SAS OnDemand home first.
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

/* CONFIRM: folder where you uploaded the project (SAS OnDemand home is /home/<userid>) */
%let root = /home/&sysuserid/rwe-external-control;

%include "&root/sas/00_setup.sas";

ods pdf file="&root/output/RWE-301_results.pdf" style=journal startpage=yes;

%include "&root/sas/01_import.sas";
%include "&root/sas/02_rwd_cohort.sas";
%include "&root/sas/03_analysis_dataset.sas";
%include "&root/sas/04_psmatch.sas";
%include "&root/sas/05_km.sas";
%include "&root/sas/06_cox.sas";

ods pdf close;
