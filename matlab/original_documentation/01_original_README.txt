SATELLITE ORBIT DETERMINATION — MATLAB R2024b
System Simulation course | Notebook conversion

START HERE
1. Extract the entire ZIP. Keep the .m files and SP3 file together.
2. Open MATLAB R2024b and select the extracted folder in Current Folder.
3. In Command Window enter:
       test_satellite_project
4. Then run:
       run_satellite_project
   This is QUICK mode: Experiment A, Gaussian_1km, four 300-step chains,
   burn-in 60, 60 posterior trajectory samples. It is a pilot, not a final result.

RUN OPTIONS
   run_satellite_project('full','A')        % all 8 synthetic conditions
   run_satellite_project('quick','B')       % Swarm-A, 1 km Gaussian
   run_satellite_project('full','B')        % all 8 Swarm-A conditions
   run_satellite_project('full','both')     % both experiments, all conditions
   run_satellite_project('full','both',3)   % also 3 paired repeat trials per condition
   run_satellite_project('full','both',30)  % larger study; potentially expensive
Full mode uses the notebook's 1500 iterations, 300 burn-in and four chains.
The MATLAB source exports up to 200 posterior trajectories per full run
(the Python notebook uses up to 400). Each run recomputes estimates;
cached Python results are not imported or claimed as new MATLAB results.
All calculations use base MATLAB functions; no extra toolbox intended.
No internet or Python required.

OUTPUTS
Each execution creates results/<timestamp>/ inside the extracted folder.
comparison_metrics.csv: scenario, method, scheduled/received observations,
position/velocity RMSE, endpoint error, runtime and MCMC screening.
A_reference.csv/B_reference.csv: reference states at common epochs.
A_numerical_verification.csv: ODE45 vs analytical orbit and RK4 step checks.
B_model_mismatch.csv: two-body and J2 discrepancies from the Swarm-A reference.
Scenario .mat files contain reference, observations, estimates, chains,
covariances and settings. Open them in MATLAB or use load().
PNG and editable FIG plots: 3D orbit, residuals, MCMC traces, posterior
histograms, position uncertainty and observation availability (selected
scenarios); bar charts of all computed scenarios.
Optional *_monte_carlo.csv files hold paired repeated-trial metrics.

METHODS AND SCENARIOS
A: 90 min synthetic circular 500 km altitude, 45 deg inclination, two-body
truth and estimator dynamics. B: 541 epochs of the embedded historical
Swarm-A SP3 (L47), approximate arc-local inertial conversion, J2 estimator.
B observations are synthetic noisy position observations, not raw GNSS
measurements. The embedded SP3 is copied byte-for-byte after decompressing
the supplied notebook data; independent provenance has not been verified.
Eight conditions: 46 observations, 181 observations, 1/0.5/2/5 km
Gaussian noise, 95/5 mixture (1/10 km), tracking outage 30–40 min.
Units: km, km/s, seconds. Noise sigma is per coordinate.
Methods: full-arc Bayesian batch Metropolis-Hastings (Student-t independent
proposal centered on MAP using Hessian preconditioning), and sequential
Gaussian-sum EKF with mixture pruning/merging. Full-arc batch RMSE and
sequential RMSE are not directly equivalent information sets; endpoint error
is a more comparable statistic. Basic R-hat and ESS are screening diagnostics,
not proof of convergence; MATLAB diagnostics are not identical to Python ArviZ.
If screen fails, inspect chains and increase iterations rather than reporting
unqualified results. Quick mode is deliberately not tuned for convergence.

IMPORTANT PROJECT SCOPE
This is a conversion of Satellite_Orbit_Complete_Improved.ipynb, especially
its embedded MATLAB source section. It is NOT a reproduction of Durant 2023
MCMC-EnGMF or the team's seven-filter angles-only comparison plan. It does not
implement ground station RA/Dec, EKF/UKF/EnKF/EnGMF/Batch EnGMF comparisons,
SNEES or the original 60-orbit tracking-gap experiment. Those require separate
implementation. Use this package as a preliminary simulation and discuss the
scope with your team.

CHANGES
Extracted all 14 embedded .m files; replaced the original driver with a
configurable MATLAB function and added a smoke test. Fixed noise broadcasting,
normalized likelihood mixture weights, hardened Hessian/R-hat handling,
corrected a malformed fprintf and removed the MCMC screen flag from GS-EKF
results. Included SP3 source and output exporters.
MATLAB R2024b is not available in the conversion environment; these files
have been statically checked, not executed in MATLAB. The embedded data record
counts and a separate Python RK4 numerical check were verified. Run the smoke
test locally before relying on results.
