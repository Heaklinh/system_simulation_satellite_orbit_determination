STAGE 6.5 — MATLAB R2024b sampler improvement
==========================================
Copy run_mcmc_stage65.m and run_stage65_pilot.m into your existing
Satellite_Orbit_MATLAB_R2024b folder. Keep all original files. The patch calls
satellite_log_posterior, satellite_rk4_propagate, satellite_orbit_rhs,
calculate_orbit_metrics, generate_satellite_measurements and run_gaussian_sum_ekf
from the original project; it is not a standalone replacement project.

Open MATLAB in the project folder. Run in Command Window:
    [T, sourceFolder] = run_stage65_pilot;
Choose A_Gaussian_1km.mat INSIDE the completed both-experiments timestamped
folder (e.g. 20261207_142521_253). The pilot also loads B_Gaussian_1km.mat.
It uses the exact same stored observations, physical model, prior, noise model
and sample budget (4 chains, 1500 iterations, 300 burn-in). It does not use
reference truth in estimation. It compares with the saved original MCMC and
GS-EKF. The output is a new stage65_timestamp folder INSIDE the selected
run folder. No original results are overwritten.

Inspect stage65_metrics.csv and the new chains/error figures.
Screening: basic Rhat <=1.01, basic ESS >=400 for every state, and split
Rhat <=1.01 for every state (additional check). PASS=1, FAIL=0. Acceptance
is descriptive only; independence proposals can legitimately have much higher
acceptance than random-walk proposals. These basic diagnostics do not guarantee
exploration of every mode; inspect traces, rerun with distinct seeds, and report
failed runs. This is not a rank-normalized Rhat/bulk-ESS implementation.

If both pilot cases pass:
    run_stage65_pilot(sourceFolder,'all',0)
This reprocesses all 16 representative saved cases (not 480 trials).
If time permits, test three repeated trials per 1-km case:
    run_stage65_pilot(sourceFolder,'pilot',3)
The runner also repeats the saved representative cases (Trial=0). Positive
trial IDs are repeated noisy observations, paired with GS-EKF, using the
original measurement-seed convention. The repeat summary excludes Trial=0.
If adequate time and the pilot is satisfactory, repeat all 16 scenarios:
    run_stage65_pilot(sourceFolder,'all',30)
This is substantially more computation. Do not mix old failed MCMC trials and
new trials when reporting the new method. The new program does not save all
state covariances needed for full SNEES analysis.

Method: standardized state z, weighted Gauss-Newton MAP with backtracking on
the unchanged exact posterior, QR-based local covariance, fixed hybrid MH
transition (80% Student-t independence with df=12 and 20% covariance-scaled
symmetric Gaussian random walk). Each selected MH kernel preserves the same
target; the independence transition includes its proposal-density correction.
No adaptive sampling during retained iterations. This is improved batch MCMC,
not MCMC-EnGMF or EnGMF. GS-EKF remains the comparator.

Independent_Python_Verification.csv: actual independently executed Python
implementation of the same method on 16 saved representative cases from
results.zip, folder 20261207_142521_253. It uses the same seed (20261208)
for each saved case for a controlled algorithm check, not 16 independent
Monte Carlo random realizations. It uses a separate NumPy RNG implementation,
so MATLAB numbers will differ. Acceptance is a fraction in that CSV.
Original and GS-EKF errors are from the saved MATLAB result table. All 16
Python cases passed basic Rhat, split Rhat and ESS. This is encouraging evidence,
not a MATLAB execution result or a substitute for a repeated-trial validation.
Reproduce with Python + NumPy/SciPy/Numba:
    python reproduce_python_check.py results.zip python_check.csv

MATLAB R2024b was not available in this environment; MATLAB code was inspected
but not executed here. Run the pilot to verify actual compatibility and results.
