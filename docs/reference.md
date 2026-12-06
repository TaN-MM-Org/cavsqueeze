# What is in the package

Every name below is importable from `cavsqueeze` directly. Each
docstring (`help(cavsqueeze.estimate_squeezing)`, for example) gives the
inputs, units and conventions.

**Cavity and spins**

- `CavityParams`, `from_hz`: coupling `g`, cavity linewidth `kappa`,
  detuning `Delta` (spin frequency minus cavity frequency), spin
  frequency, temperature and dephasing; the twisting and collective-decay
  rates follow from them. Since 1.21 `Rates.from_params` also adds the
  frequency shift that thermal cavity photons give each spin,
  `2 n_th chi g_j^2`.
- `thermal_occupation`: the thermal photon number at a frequency and
  temperature.
- `loop_gap_dispersive(N, T, T2)`: the parameters of the dispersive
  loop-gap resonator of Fukumori et al. (arXiv:2604.26909):
  g/2pi = 15 mHz, kappa/2pi = 660 kHz, Delta/2pi = 22 MHz.
- `Ensemble`, `homogeneous`: a set of classes (detuning, coupling
  weight, number of spins); one class with no disorder.
- `lineshape`: Gaussian, Lorentzian or Voigt line from its FWHM. For
  the Voigt line (a Gaussian and a Lorentzian combined),
  `lorentz_fraction` sets the Lorentzian part's FWHM as a fraction of
  the total, and since 1.16 the Gaussian part is solved for so that the
  total FWHM is the one asked for, checked to 1e-9 (`split="olivero"`
  gives the approximate split used before).
- `equal_probability_classes`: cuts a line into M classes of equal
  weight. `product_classes` combines this with a spread of coupling
  strengths, and `log_uniform_weights` makes such a spread.
  (`cavsqueeze.ensemble.tail_resolved_classes` resolves the far tails
  of a Lorentzian line and treats spins far outside it as free
  "spectator" spins.)

**Solver** (second-order cumulant expansion)

- `Rates`: the model rates per class, from `Rates.from_params(params,
  ensemble)`. Setting `Rates.meas` (and `meas_eta`, the detection
  efficiency) adds a continuous measurement of `J_z` through the
  resonator and conditions the state on it.
- `State`, `product_state`: the solver state, made of per-class averages and
  pair correlations.
- `evolve`, `evolve_meanfield`: time evolution with and without
  correlations.
- `rotate`: an instantaneous rotation (pulse) of all spins.
- `collective_moments`, `transverse_variances`, `wineland_xi2`,
  `coherence`: mean collective spin and covariance; the variances
  across the mean spin; the Wineland parameter; the Ramsey contrast.

**Pulse sequences**

- `css_x`: the starting state (coherent spin state along `+x`).
- `twist`, `twist_imperfect`, `pulse`: twisting with or without an
  echo; an echo with a pulse of finite length or uneven angle; a
  pulse during which the interaction continues.
- `squeezing_after`, `squeezing_trace`, `optimal_squeezing`:
  squeezing after one time, over a list of times, and at the best
  time.
- `ramsey_cumulant`, `ramsey_meanfield`: Ramsey decay of the
  contrast (since 1.18 the times can be given in any order).
- `twist_untwist`: the twist-untwist readout of Davis, Bentsen,
  Schleier-Smith, PRL 116, 053601 (2016), with detection noise.
- `plain_squeezed_readout`: the gain of an ordinary squeezed Ramsey
  readout with detection noise.

**Metrology**

- `squeezing_parameters`, `phase_sensitivity`, `metrological_gain_db`:
  `xi2_S`, `xi2_R`, contrast and per-shot phase noise; gain in dB.
- `clock_allan_deviation`, `magnetometer_sensitivity`: the
  projection-noise-limited clock instability and Ramsey magnetometer
  field noise.
- `oat_closed_form`: exact one-axis twisting without decay.

**Dick effect**

- `ramsey_sensitivity`, `dick_fourier_coefficients`: the Ramsey
  sensitivity function over one cycle and its Fourier coefficients in
  closed form.
- `power_law_psd`: the laser noise spectrum from its coefficients.
- `dick_allan_deviation`, `total_clock_allan_deviation`: the Dick
  floor; the floor and the projection noise together, with a
  `dick_limited` verdict.
- `synchronized_comparison`: two ensembles read by one laser.

**Measured data**

- `save_shots_csv`, `load_shots_csv`: the shot-record file format.
- `estimate_contrast` (returns `ContrastEstimate`): fringe contrast
  and its error bar.
- `squeezing_test` (returns `SqueezingTest`; new in 1.22): is the state
  squeezed? A p-value for `xi2_R` below a null value (default 1) and a
  one-sided upper bound on `xi2_R`, both calibrated by simulating the
  experiment, so that the low bias of the minimal variance does not
  fake squeezing (example 16).
- `estimate_squeezing` (returns `SqueezingEstimate`) and the fit behind
  it, `variance_tomography`: squeezing parameters and error bars
  from tomography shots. Options (new in 1.16): `weighting="model"`
  (default) or `"sample"` (the 1.15 fit weights), and
  `shot_noise="gaussian"` (default) or `"empirical"` (example 9).
  With few shots per angle the model weights cannot always be
  computed (the fitted curve can dip to zero or below at a measured
  angle). The default then returns the `"sample"` fit instead, warns
  (`RuntimeWarning`) and records why in `weighting_fallback`, so it
  never refuses data the 1.15 weights can fit. In a seeded script (not
  part of the test suite; setup in CHANGELOG 1.16.0) with 6 angles this
  happened for 27-29 % of the datasets with 3 shots per
  angle, 11-13 % with 5 and 1-2 % with 10.
- `sample_variance_sigma`: the error bar of one sample variance,
  from the measured kurtosis or a given one.
- Fit quality (new in 1.17): `SqueezingEstimate` and `ContrastEstimate`
  carry `chi2`, `dof` and `p_value`, which test whether the data follow
  the rotation law or the fringe law (example 11); `variance_tomography`
  returns the same three numbers.
- `plan_tomography`, `shots_for_squeezing`: predicted error bars and
  the shot count for a target. New in 1.20: `kurtosis` plans for shots
  that are not Gaussian (example 13).
- `fit_coherence_decay` (returns `DecayFit`, new in 1.17): `T2` from
  an echo decay, and the FWHM of a Gaussian or Lorentzian line from a
  Ramsey decay, with error bars and a fit-quality test (example 10).
  New in 1.18: `line="voigt"` fits a Voigt line and returns its total
  FWHM and `lorentz_fraction`, the two numbers `lineshape("voigt", ...)`
  takes (also `fwhm_gaussian` and `fwhm_lorentzian`).
- `fit_stretched_decay` (returns `StretchedDecayFit`, new in 1.18):
  fits an echo decay with `A exp(-(t/T_M)^x)` and tests `x = 1`, the
  exponential decay of the model (`p_exponential`).
- `calibrate_projection_noise` (returns `ProjectionNoiseFit`, new in
  1.19): the readout noise of coherent spin states against the atom
  number, `c0 + c1 N` (or `+ c2 N^2`), with the test of projection noise
  `c1 = 1/4` and the detector variance `c0` with its error bar
  (example 12). New in 1.21: `N_sigma`, the error bars of the atom
  numbers (example 15).
- `detection_variance_sigma` (new in 1.19) in `estimate_squeezing`,
  `plan_tomography` and `shots_for_squeezing`: the error bar of the
  subtracted detector variance, added to that of `var_min` in quadrature.
  Subtracting a constant moves the fitted `var_min` by that constant and
  leaves the fit weights unchanged, so this needs no approximation.

**Bridge to QuTiP**

- `bosonic_mode`, `to_qutip`: see example 8.

**Reference solvers** (not imported at the package root)

- `cavsqueeze.exact` (needs QuTiP): exact master-equation solutions
  for a few distinguishable spins (`full_hilbert`) and the
  permutation-invariant Dicke solver PIQS for identical spins
  (`dicke_piqs`; before 1.20 it had half the intended dephasing, see
  [Corrections in earlier versions](checks.md#corrections-in-earlier-versions)),
  both for the model without the cavity, and (new in 1.21)
  `spin_cavity`, a few spins together with the cavity mode itself
  (example 14).
- `cavsqueeze.cumulant_raw`: the same cumulant equations written in
  raw moments, kept as a test reference.
- `cavsqueeze.dtwa`: an independent solver based on the discrete
  truncated Wigner approximation (J. Schachenmayer, A. Pikovski and
  A. M. Rey, Phys. Rev. X 5, 011022 (2015)): many classical
  trajectories started from random samples of the initial state. It
  covers twisting and detunings and, since 1.20, the dephasing of each
  spin (`gamma_phi`, the same rate `1/T2` as the cumulant solver),
  applied as a random turn of each spin about z in every step. Collective
  decay and thermal photons are not covered.
