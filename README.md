# Satellite orbit determination — complete team research package
**Simulation and Comparative Analysis of MCMC and Gaussian-Sum Extended Kalman Filtering for Satellite Orbit Determination**

Sun Yat-sen University · School of System Science and Engineering · System Simulation

Chun Samnang · Bo Sane · Chea Makara · Gnep Vandara · Oeung Heaklinh

## Start here
1. Extract the complete archive into a writable folder; preserve subdirectories.
2. Read `report/Research_Report_and_Calculation_Guide.docx` for the mathematics, methodology, results, VV&A and interpretation. Editable Markdown and LaTeX source are included; see `report/README.md`. The report is a team-review draft, not an accredited final submission.
3. For MATLAB: open `matlab/` as Current Folder in R2024b. Run `test_team_package`, then `R = run_orbit_team('demo');`. To view archived results, use `R = run_orbit_team('review');`. Read `matlab/START_HERE.txt` for individual or full runs.
4. For Python: follow `python/README.md`. Open the original notebook to inspect cached outputs first; execute cells in order for fresh calculations.
5. To independently check saved results: from the extracted root run `python -m pip install numpy pandas scipy`, then `python calculations/verify_results.py`. It writes `calculations/verified/` and checks representative trajectory RMSE, original/improved pass counts, paired statistics and endpoint covariance scores. No MCMC simulation is run. For the full posterior covariance audit, append `--posterior`. This independent audit passed all 140 MCMC and 20 GS-EKF covariance rows. MATLAB-only worked examples: run `run_calculation_examples` from `matlab/` (new helper, not execution-tested in MATLAB).
6. Review `presentation/Final_Team_Presentation.pptx` and the figures/tables under `evidence/`.

## MATLAB launch options
| Command | Purpose |
|---|---|
| `R=run_orbit_team('review');` | Archived evidence only |
| `R=run_orbit_team('demo');` | Two 1 km representative cases |
| `R=run_orbit_team('original',0);` | All original representative cases |
| `R=run_orbit_team('improve',0);` | All improved representative cases from archived input |
| `R=run_orbit_team('extension',0);` | Agent replay and saved sample sweep |
| `R=run_orbit_team('extension',5);` | 20 paired covariance reruns |
| `R=run_orbit_team('representative');` | All stages from scratch, no repeats |
| `R=run_orbit_team('full',3,3);` | Smaller end-to-end experiment |
| `R=run_orbit_team('full',30,5);` | Full expensive replication |

Archived MATLAB outputs are in `matlab/reference_results/`. New outputs are in `matlab/results/`. `archive/` holds the 20 original covariance MAT files omitted in the compact MATLAB bundle. `evidence/` includes previously generated calculations and figures from the actual runs; not every raw original per-trial MAT or editable FIG is included. The existing MATLAB launcher was statically checked, not execution-tested here; its constituent stages were run by the team. Python source and cached results are unchanged.

## Sharing / repository
This is a source-available **private team handoff**, ready to upload to a private Git repository. No open-source license is asserted. All members should agree on authorship, code licensing and any university requirements before making it public. Check the ESA/third-party ephemeris redistribution conditions before public release; the SP3 is bundled for course-team reproducibility, not relicensed. Do not publish credentials, student IDs, or private records. If public distribution is approved, choose a license for team-owned code only, document data provenance and add a citation file. Do not commit newly generated multi-GB output directories. The report/presentation, archived results and original proposal drafts are separate from source code.

## Scope and evidence
No ground-station angle-only simulation or EnGMF/MCMC-EnGMF is part of the final study. MATLAB and Python evidence is separate: different proposal schemes, seeds and trial counts. Batch MCMC sees the full observation arc; GS-EKF is sequential. Use endpoint accuracy for the fairer comparison. Accreditation is pending. See report limitations.
