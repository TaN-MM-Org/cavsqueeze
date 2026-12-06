# How the results are checked

303 tests run on every push to `main` and every pull request, on
Python 3.10, 3.11, 3.12, 3.13 and 3.14, and once more on Python 3.10
with the oldest versions the package allows (NumPy 1.24.0, SciPy 1.10.0,
Matplotlib 3.7.0, QuTiP 5.0.0). A further job runs on Python 3.14
without QuTiP; there the tests that need QuTiP are skipped. 3 more
tests always skip here: they check scripts of the paper's companion
repository, which are not in this repository. The whole suite takes a
few minutes; most of it is one test of the trajectory solver.

**The cumulant solver**

- For 2 spins the second-order equations are complete, so the solver
  must equal the exact QuTiP master-equation solution: every pair
  correlation agrees to 2e-6 and every average to 2e-6 plus 1e-5 of
  its size, for three random sets of detunings and couplings, with
  decay, thermal absorption and dephasing switched on.
- For 4 spins it agrees with the exact solution to 2e-3 at short times
  and to 0.15 at the end of the run (the error of the approximation).
- For 40 identical spins with decay, thermal absorption and dephasing,
  its Wineland parameter agrees with the exact PIQS solution to 0.2 dB
  and its mean spin to 5 % of `N/2`, up to a twisting strength
  `chi N t = 1.5`. In this test the dephasing is weak
  (`gamma_phi t` below 0.002). A second comparison (new in 1.20) has
  strong dephasing, `gamma_phi t = 0.3` at the end: 0.2 dB and 0.02 in
  the mean spin (0.11 dB and 0.006 measured). Before 1.20 the PIQS
  reference had half the intended dephasing (see
  [Corrections in earlier versions](#corrections-in-earlier-versions)).
- The production solver (correlations stored with the averages
  subtracted) agrees with the raw-moment form: averages to 1e-8 plus
  1e-5 of their size, correlations to 1e-7, the Wineland parameter to
  1e-7, for classes of one and of several spins.
- Rotations: a coherent spin state keeps `xi2 = 1` to 1e-12, and
  rotating back and forth returns the state to 1e-12 plus 1e-5 of
  each value's size. A pulse of vanishing length equals an
  instantaneous rotation to 1e-5.
- With the measurement switched on and nothing else, the variance of
  `J_z` follows the closed-form result `(N/4)/(1 + Gamma_m N t/4)` to
  1e-5 relative, and the uncertainty product `Var(J_y) Var(J_z)` stays
  at its smallest allowed value, `(N/4)^2`, to 1e-6 relative.
- The mean-field equations (averages only, no correlations) match the
  pendulum equations of the paper to 0.2 %.
- A leading-order formula for the growth rate of the `J_z` variance
  under collective emission (Sec. S7 of the paper) matches an exact
  6-spin master-equation solution to 0.2 %. This test uses QuTiP only;
  it checks the formula, not the solver.

**Dropping the cavity** (new in 1.21)

- Two spins with detunings and uneven couplings, against the exact
  master equation with the cavity mode kept (`exact.spin_cavity`). With
  `chi g^2` and `Gamma_SR g^2` held fixed while the cavity is detuned
  further, the largest difference in any mean or pair moment falls like
  `1/Delta`: 0.0216, 0.0118 and 0.0062 for `Delta` = 40, 80 and 160
  `chi g^2` (`kappa = Delta`, 0.2 thermal photons, ratios 1.83 and 1.91;
  the test asks for 1.6 to 2.4 and below 0.01 at the end). Without the
  thermal-photon shift (as in 1.20) the difference stays at 0.060 to
  0.065. With `kappa = Delta/5` and no thermal photons the difference
  is 0.028 for `Delta = +80` and 0.031 for `-80` (test: below 0.05);
  with the sign of `chi` flipped it is 0.54. The highest kept
  photon-number state never holds more than 1.2e-7 of the population.
- For a line symmetric about the spin frequency, flipping the sign of
  `Delta` mirrors the state (`J_y -> -J_y`): `xi2` equal to 6e-14
  relative, the contrast exactly, with thermal photons on.

**The independent trajectory solver**

- For 200 identical spins, its best Wineland parameter matches the
  exact one-axis-twisting result to 0.05 dB (4000 trajectories, seed
  1). This tolerance is smaller than the random scatter between
  seeds: with seeds 1 to 4 the difference is +0.03, -0.13, +0.03 and
  -0.22 dB, so the test passes for seed 1 but would not for every
  seed.
- Making its time step four times smaller (200 to 800 steps) changes
  the answer by less than 0.01 dB.
- Its equations, rewritten in 1.21 with fewer array operations, equal
  the 1.20 code (kept in `tests/test_dtwa_speed_121.py`) to 2.4e-16 of
  the largest derivative, and a seeded run with detunings, twisting and
  dephasing gives the 1.20 moments to 8e-16 (test: 1e-12 and 1e-9).
- Without interaction, a Gaussian line dephases as `exp(-t^2/2)` to
  0.02.
- For 4 spins with different detunings, its mean spin follows exact
  free precession when there is no interaction, and agrees with the
  cumulant solver when there is, to 0.08 in spin units (4000
  trajectories). This pins the sign of `J_y` (new in 1.15.1).
- The moments are returned at exactly the requested times: for spins
  with one common detuning and no interaction, the mean spin and the
  covariance at each time equal those at `t = 0` rotated by
  `delta t`, to 1e-9 (new in 1.16; 1.15.1 is off by 1.3e-4 here).
- Dephasing (new in 1.20). Without interaction the random turns are
  exact: for 6 spins with different detunings, the mean spin follows
  `exp(-gamma_phi t)` times free precession within 4 standard errors of
  the sample mean, and the covariance matrix the exact spin-1/2 values
  to 0.05 (20000 trajectories). For 4 spins with detunings, twisting
  and dephasing, the mean spin agrees with the exact master equation to
  0.08 (0.018 to 0.042 for seeds 1 to 8; leaving the dephasing out
  misses by 0.29 to 0.32). For 40 identical spins with twisting and
  strong dephasing (`gamma_phi t = 0.3`), the Wineland parameter agrees
  with PIQS to 0.35 dB at each time and `<J_x>` to 4 standard errors
  (4000 trajectories; seeds 1 to 8 give 0.06 to 0.27 dB). With
  `gamma_phi = 0` the solver draws the same random numbers as before,
  so seeded results are unchanged.

**Metrology and one-axis twisting**

- A coherent spin state gives `xi2_S = xi2_R = 1`, contrast 1 and
  `dphi = 1/sqrt(N)`.
- On a state squeezed by the solver, `xi2_R = xi2_S / contrast^2` to
  1e-10 and equals the solver's own Wineland parameter to 1e-12.
- The clock and magnetometer formulas follow the expected scalings
  with `tau`, atom number and dead time.
- `oat_closed_form` against brute-force exact evolution for N = 2, 5
  and 8 at random twisting angles: the mean spin, and the variance at
  the predicted best angle, to 1e-12; the smallest and largest
  variance over a 2001-point angle grid to 1e-4. `mu = 0` gives exactly
  `xi2_S = 1`.
- For many spins (new in 1.18): at the optimal twisting angle the
  smallest variance agrees with the same formulas evaluated with 60
  decimal digits (Python's `decimal` module) to 1e-9 for N = 10^7, 10^8
  and 10^9, and with exact evolution in the (N + 1)-dimensional Dicke
  basis at N = 10^6 to 1e-8. For N up to 1000 the values differ from
  those of 1.17 by less than 1e-11 of `N/4`.

**Readout protocols** (new in 1.18)

- Without decay, the twisting is a shear of the transverse noise by
  `Q = chi N t`. For N = 10^6 and `Q` = 0.5 and 2, `twist_untwist`
  gives the gain `1 + Q^2` (and `(1 + Q^2)/(1 + 4 sigma_det^2/N)` with
  detection noise) and the amplification `sqrt(1 + Q^2)` to 2e-5, and
  `plain_squeezed_readout` gives `1/xi2` with
  `xi2 = 1 + Q^2/2 - Q sqrt(1 + Q^2/4)` to 2e-5. An ideal
  `twist_imperfect` equals `twist` exactly.

**Dick effect**

- The closed-form Fourier coefficients equal independent adaptive
  numerical quadrature to 1e-9 (three cycle layouts, with and without
  finite pulses).
- Continuous interrogation (no dead time, no pulses) gives every
  coefficient below 1e-12 and a Dick deviation below 1e-18.
- Without pulses, the size of each coefficient divided by the zeroth
  one equals `|sin(pi m eta)/(pi m eta)|` to 1e-12, where `eta` is the
  Ramsey time divided by the cycle time.
- The floor scales as `1/sqrt(tau)` to 1e-12; doubling the harmonic
  cutoff changes it by less than 1e-3; too low a cutoff is refused.
- For white frequency noise `S_y = h0` and instantaneous pulses, the
  Allan variance equals the closed form `h0 (1 - eta) / (2 eta tau)`
  (from the Fourier series `sum sin^2(m x)/m^2 = x (pi - x)/2`) to
  6e-5 for `eta` = 0.1, 0.4 and 0.9, and the small shortfall equals the
  harmonics left out above the default cutoff, about
  `1 / (pi^2 eta (1 - eta) m_max)`, to 1e-6 of itself (new in 1.17).
- With a noisy laser, about 10 dB of squeezing improves the total by
  less than 10 %; with a quiet laser, by more than 3 times.
- `synchronized_comparison`: for two equal ensembles the difference is
  sqrt(2) times one clock (to 1e-18 relative) and `per_clock` equals
  one clock (to 1e-15 relative); the single-ensemble values equal
  `clock_allan_deviation` exactly.

**Measured data and planning**

- A noise-free tomography record returns the covariance matrix to
  1e-9, and the smallest and largest variances equal NumPy's
  eigenvalues to 1e-9.
- Shots drawn from the exact one-axis-twisting state return its
  `xi2_R` within 4 reported error bars.
- Coherent-spin-state shots return `xi2_R` compatible with 1 (within 4
  error bars). Through the full file-to-estimate path, with a fitted
  contrast, the test allows 4 error bars plus 0.1 (and the contrast
  4 error bars plus 0.02 from 1).
- Over 150 (squeezing) and 60 (contrast) seeded repeats, the scatter of
  the estimates is between 0.6 and 1.6 times (squeezing) and 0.5 and
  2 times (contrast) the reported error bar.
- A clean fringe returns contrast and phase to 1e-7.
- Shot files round-trip exactly.
- The formula for the scatter of a sample variance,
  `sigma^4 [kurtosis/M - (M-3)/(M(M-1))]`, equals the exact value
  obtained by listing every possible outcome of a three-valued
  distribution (2, 4 and 5 shots), to 1e-12 relative.
- With weights that are not the true errors, the fit covariance
  reported with `error_sigmas` matches 3000 simulated fits to 10 %;
  with the true errors as weights it equals the usual matrix to 1e-12.
- Over 400 seeded experiments (9 angles, 20 shots each), the fitted
  mean variance `(V1 + V2)/2` is 14 % low with `weighting="sample"`
  and within 3 standard errors of the truth with `weighting="model"`.
  The model-weighted covariance equals `plan_tomography` at the
  fitted values to 1e-9.
- With 3 shots per angle (200 seeded datasets), whenever the default
  falls back it returns exactly the `weighting="sample"` result with
  one `RuntimeWarning`, and it refuses only datasets that
  `weighting="sample"` also refuses.
- With 5 % outlier shots, over 200 experiments the Gaussian error bar
  is too small by more than 1.5 times, and the empirical one is within
  0.85 and 1.2 times the scatter.
- For a coherent state, the low bias of the fitted smallest variance
  (see [Limits](limits.md#limits)) is between 0.85 and 1.3 reported error bars
  over 400 experiments; the expected value for many shots is
  `sqrt(pi/3) = 1.02`.
- `squeezing_test` (new in 1.22): the vectorized fit used in its
  simulations returns the minimal variance of `estimate_squeezing` to
  1e-10 for 120 data sets (3, 5 and 30 shots per angle, with and
  without detection variance), including those where the model weights
  fall back to sample weights. Over 150 unsqueezed states at the
  standard quantum limit (9 angles, 100 shots), it claims squeezing at
  the 5 % level at most 15 times (7.5 expected), and so does it for a
  state with variances 1 and 3 times the limit, while the rule
  "`xi2_R` plus 1.645 error bars below 1" claims it at least 25 times and
  more than twice as often. For a squeezed state (`xi2_R` = 0.7) its 95 %
  upper bound holds 0.7 in at least 34 of 40 runs; the p-value crosses
  0.05 at the bound (1.001 and 0.999 times the bound give p below and
  at or above 0.05); a contrast error widens the bound; with
  Student-t shots (5 degrees of freedom) `shot_model="resample"`
  claims squeezing for at most 10 of 60 unsqueezed states and at least
  5 fewer than half as often as the Gaussian model. Done once outside
  the test suite (`n_sim=1000`, 200 shots per angle): 54 false claims
  in 1000 unsqueezed states at the limit (5.4 %; the rule above, 248)
  and 13 in 300 with unequal variances (4.3 %); the 95 % bound held
  the truth in 946 of 1000 unsqueezed and 943 of 1000 squeezed runs.
  With Student-t shots (400 per angle) the resampled test made 32
  false claims in 300 (10.7 %), the Gaussian model 108 and the rule
  175.
- Fit quality (new in 1.17): the reported `chi2` equals the weighted
  sum of squared residuals recomputed in the test from the shots (to
  1e-9), for the tomography with both weightings and for the fringe.
  The general form used with `shot_noise="empirical"` equals the usual
  sum when the weights are the errors (to 1e-10), and for Gaussian data
  with other weights it follows the chi-square law (2000 seeded fits:
  mean within 3 standard errors of the degrees of freedom, p-values
  uniform by a Kolmogorov-Smirnov test). Over 400 seeded experiments
  with 200 shots per angle (both `shot_noise` options) and 400 fringe
  experiments, between 2 % and 9 % give `p < 0.05`. Rotation angles or
  fringe phases 5 % larger than recorded give `p < 0.01` in each of 20
  experiments.

**Planning for shots that are not Gaussian** (new in 1.20)

- `kurtosis=3` gives the Gaussian plan to 1e-12. For an isotropic state
  at `K` equally spaced angles, the planned error of `var_min` equals
  the closed form `V sqrt(f/K)`, `f = kurtosis/M - (M-3)/(M(M-1))`, to
  1e-12, and with one kurtosis at all angles the covariance is the
  Gaussian one times `f (M-1)/2` to 1e-12.
- At the fitted ellipse and with each angle's measured kurtosis, the
  plan equals the error bars of `estimate_squeezing(...,
  shot_noise="empirical")` to 1e-9 (shots with a Student t distribution,
  detection noise subtracted).
- 300 seeded tomographies (9 angles, 400 shots each): with 5 % of the
  shots 3 times wider (kurtosis 7.65) and with uniform shots (kurtosis
  1.8), the scatter of `var_min` is 0.85 to 1.15 times the planned error
  bar (0.96 and 0.99 measured), while the Gaussian plan is 1.75 times
  too small and 1.6 times too large.
- `shots_for_squeezing` with one kurtosis gives the root of the
  quadratic condition on `M`, solved separately in the test, for 4
  kurtoses and 3 targets; the count meets the target and one shot fewer
  does not. With a kurtosis per angle, the same holds.
- Without a kurtosis (new in 1.21): with the target set to the error bar
  that `m` shots give, `shots_for_squeezing` returns `m` (for 50, 1000
  and 22116 shots, and 40 random counts with a detection-variance error),
  and `m - 1` shots miss the target.

**Decay fits** (new in 1.17)

- Noise-free echo, Gaussian-line and Lorentzian-line decays built from
  the formulas are recovered to 1e-9.
- The echo decay computed by the cumulant solver (a 2 kHz Gaussian
  line in 16 classes, no interaction) gives back the `T2` given to
  `from_hz` to 1e-7. The Ramsey decay computed by the mean-field solver
  on a Gaussian line cut into 20000 classes gives back the FWHM given
  to `lineshape` and the `T2` to 5e-5 (the limit set by the 20000
  classes). This checks that the fitted numbers mean what the model's
  inputs mean.
- Over 300 seeded noisy datasets, the scatter of the fitted FWHM and
  `1/T2` is between 0.8 and 1.2 times the reported error bar, with no
  bias beyond 3 standard errors; the same holds for the Lorentzian
  width with a known `T2`. The mean `chi2` is within 3 standard errors
  of its degrees of freedom and 2 % to 9 % of the p-values are below
  0.05.
- With `T2` known only to +/- 0.2 ms, passing `T2_sigma` gives a width
  error bar within 0.8 to 1.2 times the scatter; leaving it out makes
  the error bar more than 1.3 times too small. The propagated term
  equals a finite-difference refit to 2 %.
- A Gaussian-line Ramsey decay fitted without the line gives
  `p < 1e-6`.
- Voigt line (new in 1.18): decays built from the product formula are
  recovered to 1e-9 (FWHM, `lorentz_fraction` and both parts, for
  fractions 0.1, 0.3 and 0.6), and decays computed by numerical Fourier
  integration of the profile of `lineshape("voigt", ...)` give back its
  FWHM and fraction to 1e-7. Over 300 seeded datasets, in which the
  given `T2` is itself drawn with its error bar, the scatter of the FWHM
  and of the fraction is between 0.8 and 1.2 times the reported error
  bars (1.00 and 1.00 in the test run).
- Stretched echo (new in 1.18): noise-free decays with `x` = 0.7, 1,
  1.5 and 2.4 are recovered to 1e-9. The exponential reference
  `chi2_exponential` equals a separate fit by SciPy's `curve_fit` to
  1e-7. For exponential data (200 seeds) the scatter of `T_M` and `x` is
  0.8 to 1.2 times the error bars, and 1 % to 10 % of the datasets give
  `p_exponential < 0.05` (3.5 % in the test run; the p-values pass a
  Kolmogorov-Smirnov test for uniformity). For `x` = 1.8 (100 seeds)
  every dataset rejects `x = 1`.

**Projection-noise calibration** (new in 1.19)

- Variances that follow `c0 + c1 N (+ c2 N^2)` exactly give back the
  coefficients to 1e-9, for atom numbers up to 10^6.
- At the weights the fit converges to, the coefficients and their
  covariance equal those of NumPy's `polyfit` (a separate implementation)
  to 1e-9 of the error bars, and the weights equal the fitted curve times
  `sqrt(2/(M-1))`.
- Binomial shots (pure projection noise) plus detection noise of
  variance 16, 200 seeded calibrations: no bias beyond 3 standard errors,
  the scatter of `c0` and `c1` is 0.8 to 1.2 times the reported error
  bars, and between 1 and 22 of the 200 tests of `c1 = 1/4` and of the
  fit give `p < 0.05` (10 expected).
- Shots tipped by a common random angle (0.02 rad rms): the parabola
  gives back `c1 = (1 + e)/8` and `c2 = (1 - e)/8`, `e = exp(-2 s^2)`,
  derived in the test, within 4 error bars, and the straight line is
  rejected (`p < 1e-6`).
- With 5 % of detector shots at 4 times the width, the Gaussian error bar
  of `c0` is more than 1.3 times too small over 200 seeds, and the
  empirical one is within 0.8 to 1.2 times the scatter.
- Atom numbers with 3 % errors (new in 1.21), 200 seeds: with `N_sigma`
  the scatter of `c0` and `c1` is 0.89 to 1.00 times the reported error
  bars (test: 0.8 to 1.2) for the line and the parabola, with no bias
  beyond 3 standard errors, and 7 and 12 of the 200 fits give `p < 0.05`
  (10 expected); without it the scatter of `c1` is 1.37 and 1.24 times
  the error bar and 66 and 59 fits give `p < 0.05`. At the converged
  weights the coefficients and covariance equal NumPy's `polyfit` to
  1.3e-13 of the error bars, the weights equal the formula rebuilt in the
  test to 8e-13, and `N_sigma=None` gives exactly the 1.20 fit.
- The whole chain (calibration, then a tomography fit with
  `detection_variance` and `detection_variance_sigma`), 200 seeds: the
  scatter of `xi2_S` is 0.8 to 1.2 times the reported error bar, and
  without `detection_variance_sigma` the error bar is more than 1.5 times
  too small. On data, subtracting the detector variance moves `var_min` by
  that constant (to rounding) and leaves its error bar and the fit
  covariance unchanged, for both weightings and both `shot_noise` options;
  the planned error bar equals the estimate's to 1e-9.

**Speed-ups** (1.18 and 1.19)

- The 1.17 code of each routine made faster in 1.18 is kept in
  `tests/test_speed_118.py` as the reference: the Dick Fourier
  coefficients for nine cycle layouts (20000 harmonics, including exact
  resonances) agree to 1e-12 of the largest coefficient, the solver's
  right-hand side for 1, 3 and 16 classes to 1e-12 of its largest entry,
  and a whole solver run to 1e-9; `optimal_squeezing` gives exactly the
  result of a separate `squeezing_after` call at its best time. (Until
  1.19 these tests demanded bit-identical results. The vectorized Dick
  coefficients call NumPy's array functions where the 1.17 code called
  scalar ones, whose last digits can differ between processors, so the
  tests now use these tolerances.)
- The 1.18 right-hand side is kept in `tests/test_speed_119.py` as the
  reference for the 1.19 one: for random states with 1, 3 and 16
  classes, with and without the correlation feedback and with the
  continuous measurement, they agree to 1e-12 of the largest entry (5e-16
  measured), and whole runs of README examples 1 and 2 agree to 1e-9 of
  the largest entry of the state (8e-14 measured) and to 1e-6 in `xi2`
  (1e-9 measured).

**Line shapes and inputs**

- The Voigt line's total FWHM, checked by computing the profile as a
  direct numerical convolution of its Gaussian and Lorentzian parts
  (independently of SciPy's Voigt function), equals the requested
  width: the profile at half the width is half its peak to 1e-9, for
  Lorentzian fractions 0.1, 0.3, 0.6 and 0.9. At the same fractions the
  old split misses by between 1e-6 and 2.5e-4. Its tabulated quantiles
  agree with numerical integration of the profile to 1e-7, and its
  pure-Lorentzian limit with the exact Lorentzian quantiles to 1e-6.
- Each refusal added in 1.16 is triggered in the tests, and the
  accepted edge cases (no dephasing, zero temperature, a lossless
  cavity, a negative gyromagnetic ratio) still work.
- The planned covariance equals the fitted one to 1e-12, equally
  spaced angles give the diagonal design to 1e-12, and over 300 seeded
  experiments the scatter matches the planned error bar to 20 %.
- `bosonic_mode` maps a coherent spin state to the vacuum, and its
  squeezing agrees with `squeezing_parameters` to 1e-10; the QuTiP
  export reproduces the covariance at 25 angles to 1e-4; a deliberately
  small Fock cutoff is caught.

Each input that 1.16 accepted with a wrong or `nan` answer and 1.17
refuses has a test (`tests/test_fixes_117.py`) that fails on 1.16.0.
Each bug fixed in 1.18 has a test (`tests/test_fixes_118.py`) that
fails on 1.17.0, each one fixed in 1.19 a test
(`tests/test_fixes_119.py`) that fails on 1.18.0, each one fixed in
1.20 a test (`tests/test_fixes_120.py`) that fails on 1.19.0, and each one
fixed in 1.21 a test (`tests/test_fixes_121.py` and, for the cavity terms,
`tests/test_spin_cavity_121.py`) that fails on 1.20.0. The tutorials are
run by `tests/test_tutorials.py`, which checks every printed number to
its last digit.
The remaining tests check refusals, further identities of the same
functions, properties of the paper's pendulum model (the locking
condition and a conserved quantity), and that the version number is
the same in the package, its metadata and CITATION.cff.

## Corrections in earlier versions

**1.21.0 corrects the sign convention of the detuning and adds a missing
thermal term.** Both came to light when the model without the cavity was
compared with the exact model that keeps it (example 14).

- `CavityParams` documented `Delta` as the cavity frequency minus the
  spin frequency. With the package's
  Hamiltonian `+chi J+ J-` and `chi = 4 g^2 Delta/(4 Delta^2 + kappa^2)`,
  the full spin-cavity model is matched only when `Delta` is the spin
  frequency minus the cavity frequency: for two spins the mean and pair
  moments then agree to 0.028, and with the other sign they miss by
  0.54. The documentation now says so; the code and all numbers are
  unchanged. For a line symmetric about the spin frequency the sign
  changes neither `xi2` nor the contrast (the state is mirrored,
  `J_y -> -J_y`); it sets the direction of the frequency shifts and of
  the twist, and it matters for a line that is not symmetric.
- Thermal photons in the cavity shift each spin's frequency by
  `2 n_th chi g_j^2` (the photon-number part of the dispersive shift; its
  vacuum part, `chi g_j^2`, was already in the model). Without it the
  model did not approach the full one as the cavity was detuned further:
  with 0.2 thermal photons the difference stayed at 0.06 instead of
  falling like `1/Delta`. `Rates.from_params` now adds the shift to the
  class detunings. At zero temperature nothing changes. For a uniform
  coupling it is a common shift, which changes no squeezing parameter and
  no contrast; with uneven couplings its effect is of relative size
  `1/N`: for 1000 spins with couplings spread by a factor 4 and 0.19
  thermal photons (80 mK at 3.08 GHz), `xi2` after a 20 us echo twist moves
  by 5e-5 dB, and for 10^8 spins by 3e-11 dB.

Some inputs that gave wrong or `nan` results without an error are now
refused (see
[When it refuses, and why](limits.md#when-it-refuses-and-why)), and
`shots_for_squeezing` (without a kurtosis) could return one shot more
than needed: when the target was exactly an error bar that `m` shots
give, rounding in its closed form returned `m + 1` (for 1000 and 22116
shots in the design of example 6, and for 23 of 40 random counts in the
test). It now checks the count on the plan itself. Targets that are not
exactly reachable (as in examples 6 and 13) give the same counts as
before.

**1.20.0 fixes a wrong reference and three unchecked inputs.**

- The exact PIQS reference `cavsqueeze.exact.dicke_piqs` had half the
  dephasing it was given. PIQS's own dephasing rate makes each spin's
  coherence decay at half that rate, and the function passed
  `gamma_phi` to it unchanged, while the rest of the package uses
  `L_j = sqrt(gamma_phi/2) sigma z_j`, a decay at `gamma_phi`. For 4
  spins with only dephasing (`gamma_phi = 0.7`), `<J_x>` at `t = 1` was
  1.409 (`2 exp(-0.35)`) instead of 0.993 (`2 exp(-0.7)`). It now passes
  `2 gamma_phi`, and agrees with `full_hilbert`, which builds the
  Lindblad operators explicitly, to 1e-6. The package's own solvers were
  not affected. The existing 40-spin comparison with the cumulant solver
  had weak dephasing; its largest difference moves from 0.157 to
  0.164 dB (tolerance 0.2 dB). With strong dephasing the cumulant solver
  differed from the old reference by 1.2 dB and agrees with the corrected
  one to 0.11 dB.
- The continuous-measurement settings were not checked. With
  `Rates.meas_eta = 1.5` (an efficiency above 1), `Var(J_y) Var(J_z)`
  ended at 0.833 of the smallest value the uncertainty relation allows.
  A negative `Rates.meas` made `Var(J_z)` of 10^6 spins grow to 2.5e11
  instead of shrinking from 2.5e5, and `nan` kept the integrator from
  finishing. With spectator spins, which the measurement does not
  condition, half the spins as spectators gave `Var(J_z)` = 2.08e5 where
  the measurement of all of `J_z` gives 1.25e5. Each is now refused.
- `twist_untwist` with `phi = 0` returned a gain of `nan`; a zero or
  non-finite `phi` is now refused.

Two docstrings were corrected: the `theta` of `dicke_piqs` is measured
from `+z` (`<J_z> = (N/2) cos theta`), not from the south pole, and
`cavsqueeze.exact` now states its dephasing convention.

**1.19.0 fixes two input problems.**

- The 1.18 notes said `ramsey_cumulant` and `ramsey_meanfield` take the
  times in any order. A time that appeared twice, even in a sorted list
  such as `[1e-3, 1e-3]`, ended in SciPy's error "Values in `t_eval` are
  not properly sorted". `evolve` and `evolve_meanfield` now accept output
  times in any order and with repeats, and return each in the order
  given (for `T2` = 10 ms and no coupling, `[2e-3, 1e-3, 2e-3, 0.0]`
  gives the contrasts 0.818731, 0.904837, 0.818731, 1). Results for
  strictly increasing times are unchanged (the same solver call).
- `pulse` with a negative duration returned the instantaneous pulse
  without an error (the same state as `duration=0`); it is now refused,
  as are a non-finite duration and an `n_steps` that is not a whole
  number of at least 1 (0 used to end in `ZeroDivisionError`).

A docstring that disagreed with the code was corrected:
`CavityParams.chi` and `CavityParams.Gamma_SR` include `g^2` (they are
per unit product of the coupling weights, not "per unit `g_j g_k`").

**1.18.0 fixes wrong numbers that came without an error.**

- `oat_closed_form` lost its accuracy for many spins. The formulas
  raise cosines close to 1 to the power N, which multiplies their
  rounding error by about N. At the optimal twisting angle the smallest
  variance was off by -4.0e-4 of its value for N = 10^7 and by +3.9 %
  for N = 10^8, and for N = 10^9 it came out negative (-2251.75; the
  true value is 275.16). It is now computed in a form without that
  loss (see How the results are checked).
- `ramsey_cumulant` integrated up to the last time in the list, not the
  largest. With the times `[1e-3, 0.0]` it returned the contrast 1.0 at
  1 ms, where the true value is 0.9048. The root cause, now refused:
  `evolve` with `t = 0` returned the starting state for any requested
  output time. The Ramsey functions now accept the times in any order.
- `ramsey_meanfield` and `evolve_meanfield` failed with a `TypeError`
  for `t = 0`.
- `save_shots_csv` left an angle without shots out of the file without
  a word (3 angles saved, 2 loaded back).
- `sample_variance_sigma` returned `nan` for a kurtosis below 1, and
  `dick_allan_deviation` returned `nan` for a spectrum with `nan` or
  negative values.
- The harmonic-cutoff check of `dick_allan_deviation` could look at a
  single harmonic: with `m_max = 10` and a Ramsey time of 0.4 of the
  cycle that harmonic is exactly zero, and the result (8.476e-16 for
  `h0 = 1e-30`) was 2.1 % below the converged 8.660e-16 without an
  error. For `m_max` of 1000 or more the check is unchanged.

**1.17.0 refuses inputs that gave wrong numbers without an error.**
No result of a valid input changes. The inputs that are now refused:

- `oat_closed_form` truncated a number of spins that was not a whole
  number: `oat_closed_form(2.9, 0.3)` returned the result for 2 spins
  (`xi2_S = 0.8506`), and `oat_closed_form(100.7, 0.05)` the one for
  100.
- `plan_tomography` truncated a fractional shot count: 9.9 shots per
  angle were planned as 9 (`var_min_sigma` 28.72 in the test design,
  where 10 shots give 27.08).
- `evolve_meanfield` integrated backwards for a negative time: with
  `T2 = 1 ms` and `t = -1 ms` it returned a contrast of 2.718 (a spin
  longer than 1). `evolve` already refused this.
- A `nan` or infinite `contrast_sigma` gave a `nan` or infinite
  `xi2_R_sigma`; a `nan` or infinite `T_cycle`, or a `nan` Ramsey or
  pulse time, gave a `nan` or infinite clock instability or Dick floor;
  `nan` or infinite laser-noise coefficients were accepted;
  `log_uniform_weights` returned empty arrays for 0 weights and `nan`
  weights for an infinite range.

Docstrings that disagreed with the code were corrected: the fine scan
of `optimal_squeezing` runs between the neighbors of the best coarse
point (the docstring said `[t*/2, 2 t*]`); the gain formula of
`plain_squeezed_readout` includes the contrast,
`1/(xi2 + 4 sigma_det^2 / (S2 C^2))`; and the harmonic-cutoff check of
`dick_allan_deviation` looks at the top 10 % of the harmonics (it said
"last decade") and bounds the omitted part only roughly (see its
docstring).

**1.16.0 changed the tomography fit weights.** Each angle's sample
variance is weighted by how precisely it is known, and that precision
is proportional to the variance itself. Up to 1.15.1 the variance in
the weight was the measured one, so an angle whose variance came out
low by chance got a larger weight, and the fit leaned low. With few
shots per angle this is large: over 400 simulated experiments with 9
angles and 20 shots each, the fitted mean variance was 14 % low. Since
1.16.0 the weight uses the fitted curve, and the fit is repeated until
it no longer changes; in the same test the mean is off by
-0.2 % +/- 0.6 %, consistent with no bias. With many shots the
difference is small (example 5 moved from `xi2_R = 0.1421` to
`0.1420`). `weighting="sample"` gives the old result, and it is also
what the default falls back to (with a warning) when there are too few
shots per angle for the new weights.

**1.16.0 returns trajectory-solver moments at the requested times.**
`cavsqueeze.dtwa.evolve` stepped on one uniform grid and returned the
moments at the grid point nearest each requested time, up to half a
step away (for example `t = 0.37` was read at `0.370075`). Each
requested time is now reached exactly. In the one-axis-twisting test
the best squeezing moves from -14.1731 dB to -14.1736 dB (exact:
-14.2020 dB).

**1.16.0 made the Voigt width match the request.** The Gaussian and
Lorentzian parts of a Voigt line were split with the
Olivero-Longbothum approximation, which gives a total FWHM off by up
to about 2.3e-4 of the requested width. The split is now solved for
numerically, and the width is checked to 1e-9. For
`lorentz_fraction = 0.3` the class detunings of a 16-class
discretization move by at most 2.0e-4 of their value.

**1.15.1 fixed a sign in the trajectory solver.** `cavsqueeze.dtwa`
integrates the same equations as the cumulant solver, whose variable
is `<sigma^+> = (x + i y)/2`, but read the results out as if the
variable were `<sigma^->`. The `J_y` component of the mean spin, and
the `xy` and `yz` covariances, therefore came out with the wrong sign
(in the 4-spin case of the new test at `t = 1`, `<J_y> = -0.34`
where the cumulant solver gives `+0.33`).
Squeezing parameters did not change, because they do not depend on
that sign. The read-out is fixed, seeded runs give the same squeezing
parameters as before, and a new test checks the sign.

**Corrected claims (documentation only, 1.15.1).**

- Earlier documents said the Dick coefficients gave "exactly zero"
  noise for continuous interrogation and the "exact"
  rectangular-window ratio; the tests check these to 1e-12. The
  module docstring of `cavsqueeze.dick` also said the coefficients
  were checked against an FFT; the test uses adaptive quadrature.
- The 1.10.0 notes said every quantity returned by `oat_closed_form`
  is checked against exact evolution to 1e-12. The mean spin and the
  smallest variance are; the largest variance is checked to 1e-4 on
  an angle grid, and `xi2_S` and `xi2_R` are computed from these,
  not compared separately.
- "Machine precision" and "exact identity" for the planner mean
  agreement to 1e-12.
- The `dtwa` module said the cumulant solver was checked against 8
  distinguishable spins; the tests use 2 and 4.

The full history is in [CHANGELOG.md](../CHANGELOG.md).
