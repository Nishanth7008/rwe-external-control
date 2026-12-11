/*******************************************************************************
Program    : 00_setup.sas
Project    : rwe-external-control (study RWE-301, simulated)
Author     : Nishanth
Purpose    : Libraries, global macro variables and formats used by all programs.
Input      : &root (set in 00_run_all.sas)
Output     : libraries RAW and ANA, format TRTF.
Notes      : Written for SAS OnDemand for Academics (SAS/STAT needed for
             PSMATCH, LIFETEST, PHREG).
--------------------------------------------------------------------------------
Modification history
  Date        By         Change
  11DEC2026   Nishanth   Initial version
*******************************************************************************/

options dlcreatedir nofmterr mprint;

/* create folders if they don't exist yet */
libname sasd "&root/sasdata";
libname raw  "&root/sasdata/raw";
libname ana  "&root/sasdata/ana";
libname outd "&root/output";
libname sasd clear;
libname outd clear;

%let cut = '31DEC2025'd;   /* data cut, same for trial and RWD */
%let mo  = 30.4375;        /* days per month                   */
%let covs = age male ecog alb hgb egfr diag_mo;

proc format;
  value trtf 1 = 'Drug X (trial)'
             0 = 'RWD control';
run;

ods graphics on;
