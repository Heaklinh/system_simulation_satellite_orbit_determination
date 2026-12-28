---
title: "Simulation and Comparative Analysis of MCMC and Gaussian-Sum Extended Kalman Filtering for Satellite Orbit Determination"
subtitle: "System Simulation | Research report and calculation guide"
author:
- Chun Samnang
- Bo Sane
- Chea Makara
- Gnep Vandara
- Oeung Heaklinh
date: "11 December 2026"
---

**Sun Yat-sen University**  
School of System Science and Engineering  
Team-review edition — revised project scope

# Abstract

Satellite orbit determination requires estimating position and velocity from observations affected by uncertainty and intermittent availability. This study compares Batch Markov Chain Monte Carlo (MCMC) and Gaussian-Sum Extended Kalman Filtering (GS-EKF) using a common six-dimensional orbital model, synthetic Cartesian pseudo-observations and a selected Swarm-A precise reference ephemeris arc. Two reference configurations and eight measurement conditions were evaluated using 30 paired trials per condition (480 pairs). Initial MCMC sampling failed its convergence screen in all 480 trials. A standardized, weighted Gauss–Newton MAP initialization, QR-based covariance and fixed hybrid Metropolis–Hastings proposal increased the observed pass rate to 480/480. Mean full-arc position RMSE decreased from 3,818.81 m to 210.03 m, compared with 591.59 m for GS-EKF. The final-position error difference was small, with a paired bootstrap confidence interval including zero. GS-EKF remained much faster. Agent-based message replay, a 20-pair covariance recovery study and a Python pilot provide additional system-level evidence. Dense Swarm-A observations exhibited elevated scaled normalized estimation error squared (SNEES), indicating remaining uncertainty-calibration limitations. The findings support retrospective Batch MCMC estimation and efficient sequential GS-EKF, within the simulated scope.

**Keywords:** Orbit determination; MCMC; GS-EKF; Monte Carlo; agent-based simulation; SNEES; VV&A.

# 1. Introduction and scope

Accurate orbital states are required for satellite tracking and prediction. Estimation becomes difficult when measurements are noisy, sparse or temporarily missing. Nonlinear orbital propagation and non-Gaussian measurement noise motivate Bayesian sampling and Gaussian-mixture representations. The question is not which method is universally superior, but how accuracy, runtime and uncertainty differ under the same simulated input.

**Objectives.** Develop a common dynamics and sensor model; compare Batch MCMC and GS-EKF under matched observations; diagnose and improve sampling; quantify accuracy, convergence and covariance consistency; document reproducibility in MATLAB and Python.

**Scope.** A six-state, 90-minute orbit model with position pseudo-observations. No actual ground-station tracking, angles-only observability experiment, orbit-control maneuver, EnGMF or MCMC-EnGMF is implemented in the final scope. These were earlier proposals and are retained only as historical context. Instructor acceptance of the revised scope remains to be confirmed.

# 2. Literature and methodological basis

Two-body dynamics and the $J_2$ perturbation are conventional orbital models (Vallado, 2013). Kalman (1960) provides the linear recursive-estimation basis; the extended Kalman filter uses a local Jacobian to approximate nonlinear state transitions. Gaussian-sum filtering represents uncertainty by multiple weighted Gaussians, rather than forcing one Gaussian when the likelihood has mixture components. Metropolis et al. (1953) and Hastings (1970) provide the acceptance/rejection sampling framework used here. Related sparse-tracking research by Durant et al. (2023) and Yun et al. (2022) uses ensemble Gaussian mixtures; those methods motivated the original proposal but are **not** the GS-EKF implemented here. The present contribution is a course-project implementation and controlled numerical investigation, not a claim of new general MCMC theory.

# 3. Dataset and preprocessing

| Parameter | Experiment A | Experiment B |
|:--|:--|:--|
| Reference | Analytical circular orbit and ODE45 | Swarm-A SP3, satellite ID L47 |
| Dynamics in estimator | Two-body | Two-body plus $J_2$ |
| Duration / grid | 5,400 s / 10 s | Same |
| Evaluation epochs | 541 | 541 |
| Initial uncertainty | 10 km per position axis | Same |
| Initial velocity uncertainty | 0.02 km/s per axis | Same |

The Swarm-A file is `SW_OPER_SP3ACOM_2__20250115T235942_20250116T235942_0203.sp3`. Its header specifies 16 January 2025, 00:00:00, 8,640 records, 10 s cadence, IGS20 and TUD. Parse paired P/V entries, reject nonfinite/unphysical values, check cadence, and select the first 541 valid records. Position is in km; velocity fields in decimetres per second are divided by 10,000 to give km/s. Relative time starts at the first selected epoch. The file is a reference ephemeris, not an independently measured raw sensor stream.

For B, convert Earth-fixed position and velocity to an approximate arc-local inertial frame with a fixed spin axis:

$$\mathbf r_I=R_z(\omega_E t)\mathbf r_F,\qquad \mathbf v_I=R_z(\omega_E t)(\mathbf v_F+\boldsymbol\omega_E\times\mathbf r_F)$$

$$\omega_E=7.2921150\times10^{-5}\ \mathrm{rad/s},\quad R_z(\phi)=\begin{bmatrix}\cos\phi&-\sin\phi&0\\\sin\phi&\cos\phi&0\\0&0&1\end{bmatrix}.$$

This approximation is not a full ITRF-to-GCRS/J2000 transformation. In B the initial prior is deliberately offset from rounded reference position and velocity; this is a controlled initial-state estimation experiment, not blind real-world orbit acquisition. For A the prior mean is $(6882,-3,2,0.003,5.38,5.39)^T$ in km and km/s. The estimator never receives reference truth as a likelihood input; reference data generate observations and evaluate error.

**Code mapping:** `parse_swarm_sp3.m`, `itrf_to_arc_local_inertial.m`, `run_satellite_project.m`; Python notebook Sections 1–3 and 16.

# 4. Mathematical and numerical modelling

## 4.1 State-space dynamics

$$\mathbf x=\begin{bmatrix}\mathbf r\\\mathbf v\end{bmatrix}=\begin{bmatrix}x&y&z&v_x&v_y&v_z\end{bmatrix}^T,\quad \dot{\mathbf x}=\begin{bmatrix}\mathbf v\\\mathbf a\end{bmatrix}.$$

Let $r=\|\mathbf r\|$, $\mu=398600.4418\ \mathrm{km^3/s^2}$, $R_E=6378.137\ \mathrm{km}$ and $J_2=1.08262668\times10^{-3}$. Two-body acceleration and its optional oblateness correction are

$$\mathbf a_0=-\mu\frac{\mathbf r}{r^3},$$

$$\mathbf a_{J_2}=\frac{3J_2\mu R_E^2}{2r^5}\begin{bmatrix}x(5z^2/r^2-1)\\y(5z^2/r^2-1)\\z(5z^2/r^2-3)\end{bmatrix}.$$

For A use $\mathbf a=\mathbf a_0$; for B use $\mathbf a=\mathbf a_0+\mathbf a_{J_2}$. The simulations use no explicit process noise ($Q=0$). Atmospheric drag, higher harmonics and other perturbations are omitted.

## 4.2 Worked initial-state calculation

For the synthetic circular orbit, $h=500\ \mathrm{km}$, inclination $i=45^\circ$.

$$r_0=R_E+h=6878.137\ \mathrm{km}$$
$$v_0=\sqrt{\mu/r_0}=7.612608\ \mathrm{km/s}$$
$$n=\sqrt{\mu/r_0^3}=0.001106783\ \mathrm{rad/s},\quad T=2\pi/n=94.6163\ \mathrm{min}.$$

$$\mathbf x_0=(r_0,0,0,0,v_0\cos i,v_0\sin i)^T.$$

The circular analytical reference is $\mathbf r(t)=r_0(\cos nt,\sin nt\cos i,\sin nt\sin i)^T$ and its derivative gives velocity. The 90-minute arc covers slightly less than one revolution. For MATLAB's synthetic reference, ODE45 uses relative tolerance $10^{-10}$ and absolute tolerance $10^{-12}$.

## 4.3 Numerical integration (RK4)

For state derivative $f(\mathbf x)$ and step $\Delta t$:

$$\begin{aligned}k_1&=f(x_k),\quad k_2=f(x_k+\tfrac{\Delta t}{2}k_1),\\ k_3&=f(x_k+\tfrac{\Delta t}{2}k_2),\quad k_4=f(x_k+\Delta t k_3),\\ x_{k+1}&=x_k+\frac{\Delta t}{6}(k_1+2k_2+2k_3+k_4).\end{aligned}$$

The estimator propagates from the initial state to each requested epoch with maximum step 10 s; sparse observations still use internal substeps. The integration verification compares ODE45 against the analytical solution and RK4 (10 s and 5 s steps) against ODE45, not directly against the analytical orbit.

**Code:** `satellite_orbit_rhs.m`, `satellite_rk4_propagate.m`, `analytical_circular_orbit.m`; Python Sections 2–3.

## 4.4 Observation model and scenarios

$$\mathbf y_k=H\mathbf x_k+\varepsilon_k,\quad H=[I_3\ \ 0_{3\times3}],\qquad p(\varepsilon_k)=\sum_{j=1}^{J}w_j\,\mathcal N(\varepsilon_k;0,\sigma_j^2 I_3).$$

At each available epoch, the same three-dimensional measurement is supplied to both methods. For a mixture, draw a noise component with probability $w_j$, then draw independent coordinate errors conditional on that component. Unavailable epochs are masked, not filled with zero observations. Noise standard deviations are per coordinate, not three-dimensional position RMSE.

| Scenario | Cadence | Noise SD (km) | Available |
|:--|--:|:--|--:|
| Gaussian_46 | 120 s | 1 | 46 |
| Gaussian_181 | 30 s | 1 | 181 |
| Gaussian_1km | 10 s | 1 | 541 |
| Gaussian_0p5km | 10 s | 0.5 | 541 |
| Gaussian_2km | 10 s | 2 | 541 |
| Gaussian_5km | 10 s | 5 | 541 |
| GaussianMixture_95_5 | 10 s | 1 (95%), 10 (5%) | 541 |
| Tracking_outage | 10 s | 1 | 481 |

Outage interval is $1800\leq t<2400$ s, removing 60 scheduled measurements. The common evaluation grid always has $5400/10+1=541$ epochs. The actual first measurement residual in the saved A 1 km representative run is $(0.216441,-0.646205,-0.416697)$ km; noise is a realization, not exactly one km per measurement.

**Code:** `generate_satellite_measurements.m`; Python Section 4.

# 5. Estimation algorithms

## 5.1 Bayesian Batch MCMC

The unknown parameter is the initial six-state vector $\theta=x_0$. Let $F_k(\theta)$ denote numerical propagation to epoch $k$. Use a Gaussian prior with mean $\bar x_0$ and diagonal standard deviations $s_0$; $D=\mathrm{diag}(s_0)$. Only available measurements (index set $\mathcal O$) enter the likelihood. With residual $r_k=y_k-HF_k(\theta)$:

$$p(\theta\mid Y)\propto p(\theta)\prod_{k\in\mathcal O}\sum_j w_j\mathcal N(r_k;0,\sigma_j^2I_3).$$

The log posterior used in code (up to a prior normalization constant) is

$$\ell(\theta)=-\tfrac12\|D^{-1}(\theta-\bar x_0)\|^2+\sum_{k\in\mathcal O}\log\!\sum_j\exp\left[\log w_j-3\log\sigma_j-\tfrac32\log(2\pi)-\frac{\|r_k\|^2}{2\sigma_j^2}\right].$$

Log-sum-exp prevents numerical underflow. Invalid nonfinite states or position radii inside Earth are rejected. For current state $z$ and proposal $z'$ the MH rule is

$$\log\alpha=\min(0,\ell(z')-\ell(z)+\log q(z\mid z')-\log q(z'\mid z)).$$

Accept if $\log u<\log\alpha$, with $u\sim U(0,1)$; otherwise retain the old state. The batch uses all available observations in the arc. Posterior state estimates and trajectory summaries are obtained by propagating selected retained initial-state draws. MATLAB's plotted main trajectory is the mean of up to 200 evenly selected propagated draws; the endpoint covariance extension propagates all 4,800 draws.

## 5.2 What failed and what changed

The original MATLAB implementation used a numerical MAP and finite-difference Hessian for a Student-t independence proposal. The observed acceptance rates were below 0.23% in representative cases; chains failed the numerical screen. This is evidence of ineffective proposal scaling/initialization in this implementation, not failure of the theory. The exact cause is not isolated by an ablation experiment.

The improved MATLAB sampler standardizes the unknown state $\theta=\bar x_0+Dz$. At a candidate state define mixture responsibilities

$$\gamma_{kj}=\frac{w_j\sigma_j^{-3}\exp[-\|r_k\|^2/(2\sigma_j^2)]}{\sum_l w_l\sigma_l^{-3}\exp[-\|r_k\|^2/(2\sigma_l^2)]},\qquad \lambda_k=\sum_j\gamma_{kj}/\sigma_j^2.$$

Build a weighted numerical Jacobian $J$ of predicted positions with respect to $z$ (central difference $10^{-4}$). In the following expression $W$ repeats $\sqrt{\lambda_k}$ for the three coordinates and $r$ stacks residuals. The Gauss–Newton update solves

$$A\Delta z=b,\qquad A=\begin{bmatrix}WJ\\I_6\end{bmatrix},\qquad b=\begin{bmatrix}Wr\\-z\end{bmatrix}.$$

Use a backtracking line search on the exact log posterior for up to 30 MAP iterations. With thin QR factorization $A=QR$, the proposal scale is $C=R^{-1}R^{-T}$ and $L=R^{-1}$. The code avoids explicit inversion of a poorly scaled Hessian. The proposal mechanism randomly selects a fixed MH kernel each iteration:

- Probability 0.8: Student-t independence proposal centered on the MAP, with 12 degrees of freedom and scale $LL^T$. Draw $z'=z_{MAP}+L\xi\sqrt{12/\chi^2_{12}}$, where $\xi\sim N(0,I)$. Apply the independence proposal correction $\log q(z)-\log q(z')$.
- Probability 0.2: symmetric Gaussian random walk $z'=z+(2.38/\sqrt6)L\xi$. The proposal-density ratio cancels.

Both kernels use the same exact posterior in acceptance; no adaptation occurs during retained sampling. The fixed mixture of valid MH kernels preserves the target. The full run uses four chains, 1,500 iterations and 300 burn-in per chain: $4(1500-300)=4800$ retained draws. Samples are correlated, so 4,800 does not mean 4,800 independent samples.

**Python distinction:** the teammate notebook uses weighted least-squares initialization and a Student-t independence proposal (8 degrees of freedom), with ArviZ diagnostics. It is not a byte-for-byte port of the hybrid MATLAB sampler.

**Code:** `satellite_log_posterior.m`, `run_metropolis_hastings_mcmc.m`, `run_mcmc_stage65.m`, `run_stage65_pilot.m`; Python Sections 5–6, 14.

## 5.3 Gaussian-Sum Extended Kalman Filter

GS-EKF estimates the state sequentially using a mixture $p(x_k\mid Y_{1:k})=\sum_i\pi_i\mathcal N(x_k;m_i,P_i)$. Initialize one Gaussian from the common prior. For each component propagate with RK4 and approximate the transition Jacobian $\Phi$ by central differences (position step $10^{-3}$ km, velocity step $10^{-6}$ km/s).

$$m_i^-=F(m_i^+),\quad P_i^-=\Phi_iP_i^+\Phi_i^T+Q.$$

At an available observation, create a branch for each predicted component $i$ and noise component $j$. Define $R_j=\sigma_j^2I_3$ and

$$\begin{aligned}\nu_{ij}&=y-Hm_i^-,\quad S_{ij}=HP_i^-H^T+R_j,\\K_{ij}&=P_i^-H^TS_{ij}^{-1},\quad m_{ij}^+=m_i^-+K_{ij}\nu_{ij},\\P_{ij}^+&=(I-K_{ij}H)P_i^-(I-K_{ij}H)^T+K_{ij}R_jK_{ij}^T.\end{aligned}$$

The Joseph covariance form helps preserve symmetry and numerical stability. Branch weights are normalized:

$$\tilde\pi_{ij}\propto\pi_i^- w_j\mathcal N(\nu_{ij};0,S_{ij}),\qquad \sum_{ij}\tilde\pi_{ij}=1.$$

Prune weights below $10^{-6}$; retain at least one component. If more than four components remain, merge the nearest pair by the covariance-scaled distance in the implementation. Moment matching preserves first and second moments:

$$\bar m=\sum_i\pi_i m_i,\qquad \bar P=\sum_i\pi_i[P_i+(m_i-\bar m)(m_i-\bar m)^T].$$

If tracking is unavailable, perform only prediction. There is no ensemble of 1,000 particles and no EnGMF resampling in this implementation. The maximum number of Gaussian components is four.

**Code:** `run_gaussian_sum_ekf.m`, `reduce_gaussian_mixture.m`, `gaussian_logpdf.m`; Python Section 7.

# 6. System simulation and experiment design

**Workflow:** Define parameters → generate reference orbit → preprocess B → produce observations and event masks → run both estimators → calculate error and runtime → diagnose MCMC → improve and repeat → evaluate agent messages and covariance → compare platforms → VV&A → report.

The synchronous agent coordinator publishes a reference state event at each epoch, the sensor emits a message containing the observation and availability flag, and separate buffers in the MCMC and GS-EKF agents receive identical data. The evaluation agent uses truth after estimation. In the MATLAB extension the algorithms execute after message replay; the GS-EKF's internal update remains sequential. The event count measures state/sensor messages, not separate deliveries or estimator calls. There are $2\times541=1082$ events per case; 16 saved replays and 20 recomputed paired cases yield $36\times1082=38952$ events. This is an agent-based orchestration layer, not a physical model of autonomous satellite behavior.

For the main experiment, the two reference configurations each have eight scenarios and 30 repetitions. Each method sees the same realization within a pair. Thus $2\times8\times30=480$ paired trials, or 960 method evaluations, in each main stage. Representative Trial 0 rows are excluded from repeated statistics. The improved run's 1,008 rows include 48 representatives (three algorithms × 16) and 960 repeated evaluations (two algorithms × 480). The 20 covariance trials recover prior runs using the same seeds; they are not additional independent trials. The Python pilot has 18 pairs in three shared scenarios, plus a separate two-trial-per-condition covariance pilot. Do not combine the two languages' populations.

## 6.1 Evaluation metrics and worked calculations

For epoch $k$ define $e_r(k)=\|\hat r_k-r_k\|$ and $e_v(k)=\|\hat v_k-v_k\|$. Position RMSE and velocity RMSE are computed separately:

$$\mathrm{RMSE}_r=\sqrt{\frac1N\sum_{k=1}^Ne_r(k)^2},\qquad \mathrm{RMSE}_v=\sqrt{\frac1N\sum_{k=1}^Ne_v(k)^2}.$$

The final-position error is $e_r(N)$, not an RMSE over time. Across $M$ trials calculate the mean and sample standard deviation of per-trial RMSE values: $\bar a=\sum_i a_i/M$, $s=\sqrt{\sum_i(a_i-\bar a)^2/(M-1)}$. Use km internally, then multiply by 1,000 for m. For the saved A 1 km representative improved MCMC trajectory, the sum of squared 3D position errors is 4.032230 km² over 541 epochs:

$$1000\sqrt{4.032230/541}=86.3324\ \mathrm{m}.$$

This is an actual single-run example from the full representative run, not the average across 30 trials. A separate earlier pilot has different random draws. The observed mean reduction of the improved sampler relative to the original across the repeated trials is

$$100(1-210.033/3818.806)=94.50\%.$$

For each paired trial compute $d_i=e_{MCMC,i}(N)-e_{GS,i}(N)$. The 95% bootstrap interval is formed by resampling pairs within each scenario, computing the equally weighted overall mean difference, and taking the 2.5th and 97.5th percentiles of 10,000 replicates. The same procedure is implemented in `calculations/verify_results.py`.

## 6.2 MCMC diagnostics and uncertainty

For $m$ chains with $n$ retained samples each, within-chain variance $W$, between-chain variance $B=n\operatorname{Var}(\bar z_c)$, the basic R-hat is

$$\hat R=\sqrt{\frac{(n-1)W/n+B/n}{W}}.$$

Split R-hat applies the calculation to chain halves. The implemented basic ESS estimate uses truncated pairs of autocorrelations:

$$N_{eff}\approx\frac{mn}{1+2\sum_{l\ge1}\rho_l}.$$

The code truncates at lag 200 or the chain length minus one, stops at the first negative paired sum, and caps ESS at $mn$. All six parameters must satisfy basic and split R-hat ≤ 1.01 and ESS ≥ 400 for the improved sampler's numerical screen. These are not rank-normalized diagnostics in MATLAB; Python uses ArviZ. Passing is not proof of universal convergence. Acceptance alone is not a pass criterion.

Covariance consistency is measured at the final epoch with six-state error $e=\hat x-x_{ref}$ and full covariance $P$:

$$\mathrm{NEES}=e^TP^{-1}e,\qquad \mathrm{SNEES}=\frac1{6M}\sum_{i=1}^M e_i^TP_i^{-1}e_i.$$

Use Cholesky $P=LL^T$ and solve $Lw=e$; then scaled NEES is $w^Tw/6$. Do not silently replace invalid covariance matrices. For MCMC, propagate retained posterior states and calculate the full sample covariance at the endpoint. For GS-EKF use the mixture covariance at that epoch. SNEES near one is an expected reference under appropriate assumptions, not a guaranteed pass threshold. Compare endpoint position RMSE across trials, $\sqrt{\sum_i e_r(N,i)^2/M}$, separately from mean endpoint error.

Seven sample prefixes (100, 200, 400, 800, 1,200, 2,400, 4,800) interleave equal draws from four chains. They reuse the same propagated samples, not seven separate sampler runs. MATLAB evaluates five trials in each of A sparse, A dense, B sparse and B dense; full-trajectory RMSE uses the main estimator trajectory whereas this study uses the prefix-specific endpoint mean.

# 7. Results and discussion

## 7.1 Numerical verification and convergence

| Test | Measured result |
|:--|--:|
| ODE45 vs analytical maximum deviation | 1.273 mm |
| RK4 10 s vs ODE45 maximum deviation | 17.163 mm |
| RK4 5 s vs ODE45 maximum deviation | 2.211 mm |
| B two-body propagation RMS discrepancy | 27.894 km |
| B with $J_2$ RMS discrepancy | 0.123 km |

The $J_2$ model reduces the selected B arc's RMS propagation discrepancy by 99.56%; this is an arc-specific model-fidelity test, not a global guarantee. The verification file gives numerical differences with their precise reference choices.

| Diagnostic | Original | Improved |
|:--|:--|:--|
| Repeated pass count | 0/480 | 480/480 |
| Worst basic R-hat (improved) | — | 1.003843 |
| Worst split R-hat | — | 1.005147 |
| Minimum ESS | — | 1629.58 |
| Mean acceptance | — | 74.54% |

Original representative acceptance was extremely low. Improved screening requires split R-hat in addition to the original basic thresholds; no requirements were relaxed. The minimum ESS greatly exceeds the numerical target. All 16 representative improved cases also passed. Failure of the old algorithm is retained as scientific evidence.

![Representative original/improved chain behavior (saved-data comparison).](../evidence/main/trace_comparison.png){width=85%}

## 7.2 Accuracy and computational trade-offs

| Repeated-trial mean | Original MCMC | Improved MCMC | GS-EKF |
|:--|--:|--:|--:|
| Position RMSE (m) | 3818.81 | 210.03 | 591.59 |
| Velocity RMSE (m/s) | 4.013 | 0.228 | 2.975 |
| Final position error (m) | 3448.36 | 252.37 | 253.75 |
| Runtime (s; improved-stage runs) | — | 13.900 | 0.078 |

![Mean full-arc position RMSE across 16 scenarios, 30 trials per condition.](../evidence/main/full_arc_rmse.png){width=95%}

The improved MCMC has lower full-arc RMSE in 480/480 pairs and reduces average RMSE by 64.50% relative to GS-EKF. However, batch MCMC has access to later observations that the sequential filter does not yet have. Full-arc RMSE is not an equal-information test. At the common endpoint, mean difference (MCMC minus GS-EKF) is −1.39 m, stratified paired bootstrap 95% CI [−3.12, 0.26] m; 227 of 480 pairs favor MCMC. There is no clear evidence of a difference in average final-position error, not proof of equivalence. GS-EKF is about 178 times faster on the recorded MATLAB implementation; timing depends on hardware and software. Neither improved estimator had endpoint error exceeding 10 km in the tested 480 pairs. This is a selected robustness threshold, not operational certification.

## 7.3 Covariance and sample-size study

| Condition (5 pairs each) | MCMC SNEES | GS-EKF SNEES | MCMC endpoint RMSE (m) | GS-EKF endpoint RMSE (m) |
|:--|--:|--:|--:|--:|
| A, 46 observations | 0.899 | 0.905 | 492.66 | 489.58 |
| A, 541 observations | 1.228 | 1.232 | 152.11 | 151.29 |
| B, 46 observations | 1.495 | 1.499 | 412.19 | 414.19 |
| B, 541 observations | 9.157 | 9.123 | 136.79 | 137.64 |

![Sample-prefix SNEES at common endpoint, five paired trials per condition.](../evidence/extension/final_sample_size_sensitivity.png){width=93%}

All 20 recovered MCMC runs passed screening and all 160 covariance evaluations (7 MCMC prefixes plus 1 GS-EKF per pair) were numerically valid. The synthetic cases lie relatively near one, whereas B dense is approximately nine for both estimators. More posterior draws do not fix that discrepancy: B dense SNEES changes from 10.723 at 100 draws to 9.157 at 4,800. Plausible explanations include force-model mismatch, reference-frame approximations, no process noise, and overconfident covariance. The experiment does not isolate these causes. Five trials per condition on a fixed reference arc cannot establish general statistical calibration. Sampling convergence and physical model adequacy are distinct.

## 7.4 Cross-platform support

Shared conditions are 1 km noise, mixture noise and tracking outage in both A and B. The MATLAB subset has 180 pairs (30 per condition); Python has 18 pairs (3 per condition). The average full-arc RMSE is 114.45 m vs 117.46 m for MCMC (MATLAB vs Python) and 342.80 m vs 349.37 m for GS-EKF. Average final errors are similar for the two estimators within each implementation. At 4,800 draws the Python B-dense SNEES pilot is 8.393 (MCMC) and 8.455 (GS-EKF), supporting the MATLAB finding qualitatively. Different seeds, proposal kernels, diagnostics and sample counts prevent an exact numerical replication claim. The Python notebook contains cached results and a configurable study; its declared 300-trial target was not demonstrated by the supplied evidence.

# 8. Verification, validation and accreditation (VV&A)

| Activity | Evidence | Status |
|:--|:--|:--|
| Verification — equations and numerical integration | Analytical orbit, ODE45/RK4 test, units and cadence | Selected tests passed |
| Verification — software and estimator | Smoke tests, message equality, trajectory RMSE recalculation, MCMC screens | Evidence available |
| Validation — selected reference and conditions | Swarm-A arc, paired trials, Python supporting pilot | Limited to simulated intended use |
| Validation — covariance consistency | SNEES pilot and sample-prefix study | Limitations found, particularly B dense |
| Accreditation — intended-use approval | Review of scope, criteria, assumptions and findings | Pending instructor/team review; no formal operational accreditation |

The independent `verify_results.py` calculation script recalculates representative RMSE, trial screening, paired bootstrap and endpoint covariance values using archived data. The combined MATLAB launcher was checked structurally but was not execution-tested here; the constituent algorithms were run by team members. No numerical result in the report comes from an illustrative plot. Archived results are separate from new runs.

# 9. Conclusion and final deliverables

Within the revised scope, the team established a reproducible two-algorithm simulation framework and identified and addressed ineffective MCMC sampling. The improved sampler passed all 480 observed screening tests and achieved substantially lower retrospective RMSE than the original sampler. Sequential GS-EKF remained computationally efficient, with comparable observed endpoint accuracy. Agent orchestration demonstrated identical information delivery; covariance analysis identified a remaining model/calibration problem. The Swarm-A arc is a limited reference experiment with simulated measurements. Future work may include multiple arcs, higher-fidelity forces, realistic sensor geometry, process-noise modelling, and comparison against a batch Gaussian or fixed-interval smoother under equal information. Ground-station and ensemble-mixture research are optional future directions, not completed outputs.

## Reproduction and submission checklist

1. Extract the project; read the root README. MATLAB: run `test_team_package`, then the demo, or use the full launcher only when necessary. Python: open the original notebook and follow its execution controls. The report does not require rerunning 480 trials to inspect evidence.
2. Run `python calculations/verify_results.py` from the project root after installing numpy, pandas and scipy. Inspect `calculations/verified/` and `evidence/`. The optional `--posterior` switch independently propagates the retained draws for the covariance study.
3. Match report figures to the archived CSV/MAT files and clearly distinguish representative, repeated and exploratory results. Inspect the PPTX; revise the prior proposals to match the final scope.
4. All five members should understand state dynamics, likelihood, MH acceptance, GS-EKF update, paired comparisons and the SNEES finding before presentation. Confirm instructor acceptance and credit actual contributions. Do not claim an open-source license or publish third-party data until permission is confirmed.

# Appendix A. Source-code and calculation map

| Stage | MATLAB entry point / function | Python notebook |
|:--|:--|:--|
| Data and dynamics | `run_satellite_project`, `parse_swarm_sp3`, `itrf_to_arc_local_inertial`, `satellite_orbit_rhs`, `satellite_rk4_propagate` | §§1–4, 16 |
| Estimation | `satellite_log_posterior`, `run_metropolis_hastings_mcmc`, `run_gaussian_sum_ekf`, `reduce_gaussian_mixture` | §§5–7 |
| Metrics | `calculate_orbit_metrics`, `run_repeated_monte_carlo` | §§8–15 |
| Improved MCMC | `run_mcmc_stage65`, `run_stage65_pilot` | §6 (related, different proposal) |
| Agents and covariance | `run_final_extension` | §§20–23 |
| Team reproduction | `test_team_package`, `run_orbit_team` | Run cells in order; read Python README |

# Appendix B. Evidence register

- Main MATLAB originals: `matlab/reference_results/01_original/All_Monte_Carlo_Trials.csv`, `A_numerical_verification.csv`, `B_model_mismatch.csv`, and 16 representative MATs. Repeated original screen and RMSE data are taken from this archive.
- Improved: `matlab/reference_results/02_improved/stage65_metrics.csv`, `stage65_screen_summary.csv`, `stage65_repeat_summary.csv`, and 16 representative MATs. Filter Trial > 0 for repeated means.
- Extension: `matlab/reference_results/03_extension/agent_summary.csv`, `agent_event_log.csv`, `repeat_consistency_trials.csv`, `repeated_summary.csv`. Twenty full recovered covariance MATs are included in `archive/`.
- Python: `python/Satellite_Orbit_Experiments_A_B.ipynb` (embedded data and cached results); `evidence/main/python_pilot_summary.csv`, `python_sample_sweep_pilot.csv`, `cross_platform_pilot_comparison.csv`. Additional figures and derived statistics are under `evidence/main`, `evidence/extension` and `evidence/original`.
- `presentation/Final_Team_Presentation.pptx`: final 24-slide Times New Roman deck. Historical methodology documents are included solely to preserve the initial research plan and its evolution.

# References

Hastings, W. K. (1970). Monte Carlo sampling methods using Markov chains and their applications. *Biometrika, 57*(1), 97–109. https://doi.org/10.1093/biomet/57.1.97

Kalman, R. E. (1960). A new approach to linear filtering and prediction problems. *Journal of Basic Engineering, 82*(1), 35–45. https://doi.org/10.1115/1.3662552

Metropolis, N., Rosenbluth, A. W., Rosenbluth, M. N., Teller, A. H., & Teller, E. (1953). Equation of state calculations by fast computing machines. *Journal of Chemical Physics, 21*(6), 1087–1092. https://doi.org/10.1063/1.1699114

Vallado, D. A. (2013). *Fundamentals of astrodynamics and applications* (4th ed.). Microcosm Press.

Yun, S., Zanetti, R., & Jones, B. A. (2022). Kernel-based ensemble Gaussian mixture filtering for orbit determination with sparse data. *Advances in Space Research, 69*(12), 4179–4197. https://doi.org/10.1016/j.asr.2022.03.041

Durant, D., Popov, A. A., & Zanetti, R. (2023). *MCMC EnGMF for sparse data orbit determination* (AAS 23-356). Related method, not the implemented GS-EKF. URL in archived literature review.

Data and project evidence: Swarm-A SP3 ephemeris identified in Section 3; MATLAB R2024b and Python notebook source and archived experiments, December 2026. The literature references are carried from the team's earlier review; verify departmental citation style and ephemeris provenance/redistribution conditions before formal public release.
