# Limits, and when it refuses

## When it refuses, and why

`cavsqueeze` raises `ValueError` instead of guessing when:

- `lineshape` is given a name other than gaussian, lorentzian or voigt,
  a width that is not finite and positive, or a `lorentz_fraction`
  outside [0, 1] (new in 1.16; before, a negative width gave `nan`
  detunings without an error);
- an `Ensemble` has arrays of different lengths, non-finite values,
  negative occupations or no spins; `equal_probability_classes` gets
  fewer than 1 class; `product_classes` gets negative or all-zero
  probabilities (new in 1.16);
- cavity parameters are not finite, `kappa`, the temperature or the
  dephasing rate is negative, `kappa` and `Delta` are both zero, or
  `T2` is not positive (new in 1.16; before, a negative `T2` gave a
  negative dephasing rate without an error);
- an evolution time is negative, or `optimal_squeezing` gets limits
  that do not satisfy `0 < t_lo < t_hi` (new in 1.16; since 1.17
  `evolve_meanfield` refuses a negative or non-finite time too, where it
  used to integrate backwards and return a contrast above 1);
- a clock or magnetometer projection gets a phase noise, clock
  frequency, Ramsey time, averaging time or gyromagnetic ratio that is
  not finite and positive (only its size is used for the gyromagnetic
  ratio), `metrological_gain_db` gets `xi2_R <= 0`, or the Dick floor
  gets an averaging time that is not positive (new in 1.16; before,
  a negative `tau` returned `nan`);
- `oat_closed_form` is asked for fewer than 2 spins, or (new in 1.17)
  for a number of spins that is not a whole number (2.9 used to be
  truncated to 2 without a word) or a twisting angle that is not
  finite;
- a clock or magnetometer cycle time `T_cycle` is shorter than the
  Ramsey time, or (new in 1.17) not finite (before, `nan` or `inf` came
  back as the result);
- the Ramsey timing is impossible (`T_ramsey <= 0`, a negative pulse
  length, or a cycle shorter than the Ramsey time plus two pulses), any
  of its times is not finite (new in 1.17; before, the Dick floor came
  back as `nan`), or fewer than 1 harmonic is asked for;
- laser noise coefficients are negative or (new in 1.17) not finite;
- `log_uniform_weights` gets fewer than 1 weight or an infinite range
  (new in 1.17);
- the harmonic cutoff of `dick_allan_deviation` is too low: if the top
  10 % of the harmonics (since 1.18, at least the top 100) still carry
  more than `tail_tol` (default 1e-3) of the sum, it asks for a larger
  `m_max` rather than returning a truncated answer;
- `synchronized_comparison` gets a per-shot phase noise that is not
  finite and positive;
- the mean spin is zero (there is then no direction to squeeze across),
  the covariance is not positive definite, or it breaks the
  uncertainty relation (`bosonic_mode`);
- the Fock-space cutoff distorts the state exported by `to_qutip`;
- a fit has fewer than 3 angles, or angles that give fewer than 3
  different directions (angles that differ by a half turn are the same
  direction for the tomography; by a full turn for the fringe);
- a shot array has fewer than 2 shots, non-finite values or zero
  scatter, or the number of shot arrays does not match the angles;
- `N` given to the measured-data functions is not an integer (a Python
  or NumPy integer; `100.0` is refused) of at least 2;
- the contrast given to `estimate_squeezing` or `plan_tomography` is
  not in (0, 1], or its error is negative or (new in 1.17) not finite;
- the fitted fringe contrast exceeds 1 by more than two error bars
  (usually a wrong `N` or a `J_z` calibration problem; the message
  says so). A smaller overshoot is returned unclipped;
- the detection variance is negative or not finite, or subtracting it
  leaves a smallest variance of zero or less;
- a shot file is empty, has the wrong header, a row without exactly two
  fields, no data rows, or an angle with fewer than 2 shots; saving
  refuses repeated angles;
- the planned variances do not satisfy `0 < var_min <= var_max`, the
  planned shot counts are not whole numbers (new in 1.17; 9.9 used to
  be planned as 9), or a target error bar is not positive, uses a
  degenerate angle set, or is below the contrast floor (example 6);
- `fit_coherence_decay` (new in 1.17) gets a Lorentzian line without a
  known `T2`, `T2` together with `line="none"`, inputs of different
  lengths, negative or non-finite times, non-finite contrasts, error
  bars that are not finite and positive, too few points (one more than
  the fitted parameters) or distinct times, or times that leave the
  parameters undetermined; or when a fitted rate or width is not at
  least `min_significance` (default 2) error bars above zero.

New in 1.18:

- the output times `t_eval` of `evolve` and `evolve_meanfield` lie
  outside `[0, t]` (before, `evolve` with `t = 0` returned the starting
  state for every requested time), or the times given to
  `ramsey_cumulant` and `ramsey_meanfield` are negative or not finite;
- `save_shots_csv` gets an angle with fewer than 2 shots, a non-finite
  angle or non-finite shots (before, an angle without shots was left out
  of the file without a word, and the others gave files that
  `load_shots_csv` could not read);
- `sample_variance_sigma` gets a kurtosis below 1 or not finite (no
  distribution has a kurtosis below 1; before, the result was `nan`);
- `dick_allan_deviation` gets a spectrum with `nan` or negative values
  at the harmonics (before, the floor came back as `nan`), a `tail_tol`
  that is not finite and positive, or `dick_fourier_coefficients` a
  cutoff that is not a whole number (2.7 used to mean 2). The cutoff
  check now looks at no fewer than the top 100 harmonics (the top half
  when there are fewer than 200); before, a window of one harmonic could
  fall on a zero of the coefficients and pass a result 2 % short;
- `plan_tomography` and `shots_for_squeezing` get a `theta_min` that is
  not finite (before, NumPy's `LinAlgError`), and
  `cavsqueeze.ensemble.tail_resolved_classes` gets class counts below 1
  or impossible edges (before, `ZeroDivisionError` for `M_core = 0`);
- `fit_coherence_decay(line="voigt")` gets no `T2`, or one part of the
  line (Lorentzian or Gaussian) is not at least `min_significance` error
  bars above zero (the message names the simpler line to fit);
- `fit_stretched_decay` gets fewer than 4 points or 3 distinct times,
  times that do not sample the decay, or a `T_M` or exponent that is not
  at least `min_significance` error bars above zero.

New in 1.19:

- `calibrate_projection_noise` gets inputs of different lengths, atom
  numbers that are not finite and positive, fewer than 2 shots or
  non-finite shots at an atom number, identical shots, fewer atom numbers
  than fitted coefficients plus one, fewer distinct atom numbers than
  coefficients, or data whose fitted variance curve reaches zero or below
  at a measured atom number (it cannot then set the weights);
- `detection_variance_sigma` is negative or not finite, or a target of
  `shots_for_squeezing` lies below the floor set by the contrast error and
  the detection-variance error together (the message names that floor);
- `pulse` and `twist_imperfect` get a pulse duration that is negative or
  not finite (before, a negative duration gave an instantaneous pulse
  without a word), or `pulse` gets an `n_steps` that is not a whole
  number of at least 1 (before, 0 ended in `ZeroDivisionError`).

New in 1.20:

- `evolve` is given a continuous measurement (`Rates.meas`) with a rate
  that is negative or not finite, a detection efficiency `meas_eta`
  outside (0, 1], or spectator spins (before, an efficiency of 1.5 gave
  a state that breaks the uncertainty relation, a negative rate made the
  variance of `J_z` grow, `nan` kept the integrator from finishing, and
  spectators were left out of the conditioning although they are part
  of the measured `J_z`);
- `twist_untwist` gets a signal step `phi` that is zero or not finite
  (before, `phi = 0` returned a gain of `nan`);
- `cavsqueeze.dtwa.evolve` gets a dephasing rate `gamma_phi` that is
  negative or not finite, and the planners get a `kurtosis` below 1, not
  finite, or not one number or one per angle.

New in 1.21:

- `load_shots_csv` meets a value that is not a finite number; the
  message names the line (before, an infinite `J_z` was loaded, every row
  with the angle `nan` became an angle of one shot, and text gave
  Python's message without the line);
- `optimal_squeezing` gets an `n_coarse` below 2 (1 used to scan `t_lo`
  alone and return it as the best time), a `max_fine` below 8 or a
  `points_per_period` that is not finite and positive, and
  `squeezing_trace` an empty list of times (before, an `IndexError`);
- `cavsqueeze.dtwa.evolve` gets fewer than 2 trajectories (1 gave a
  covariance of `nan`), detunings and couplings of different lengths, or
  non-finite detunings, couplings or `chi1`;
- `calibrate_projection_noise` gets an `N_sigma` that is negative, not
  finite, or not one number or one per point;
- `exact.spin_cavity` gets detunings and weights of different lengths or
  fewer than 2 photon-number states.

Also: `evolve` raises `RuntimeError` if SciPy's integrator reports a
failure, and a planned design with fewer than 3 distinct directions is
reported by `plan_tomography` as `identifiable = False` (and refused
by `shots_for_squeezing`).

## Limits

- The cavity is eliminated: its field follows the spins instantly,
  which holds when the cavity is far detuned or much faster than the
  spin dynamics. Since 1.21 `exact.spin_cavity` measures the error of
  this for a few spins (example 14; the error falls like `1/Delta`), but
  only a few spins fit in it, so for a large ensemble the error has to be
  judged from scaled-down cases. The solver itself still has no cavity
  mode.
- The solver keeps averages and pair correlations only. Tests bound
  the resulting error for small systems (above); for strongly
  non-Gaussian states it grows.
- The trajectory solver covers the twisting, the detunings and (since
  1.20) the dephasing of each spin, not collective decay or thermal
  photons. Its dephasing step is exact without interaction; with
  interaction it is split from the interaction step, and its accuracy
  rests on the comparisons above (4 and 40 spins).
- The continuous-measurement option does not condition the spectator
  spins of `tail_resolved_classes`, so since 1.20 `evolve` refuses the
  two together; use a discretization without spectators with it.
- `fit_coherence_decay` knows only the decays of this model: an
  exponential echo decay and a Gaussian, Lorentzian or (since 1.18)
  Voigt line. Echo decays in solids are often not exponential (spectral
  diffusion). `fit_stretched_decay` (new in 1.18) measures the stretch
  exponent and tests the exponential form, but the solver itself has
  only exponential (Markovian) dephasing: when the test fails, `T2` is
  not a parameter that describes the measured decay. The fits' error
  bars are the standard linear approximation, checked in the tests for
  decays sampled well past their half point.
- The `chi2` tests of the tomography and fringe fits assume nearly
  Gaussian sample variances and means, which needs many shots per
  angle (the tests use 200 to 2000). With `shot_noise="empirical"` and
  few shots, small p-values are more common than stated.
- By default the error bars of `estimate_squeezing` assume Gaussian
  shot noise, and heavy-tailed detection noise makes them too small;
  use `shot_noise="empirical"`. That option estimates the kurtosis of
  each angle's shots from the shots themselves, which needs enough
  shots to see the tails (the tests use 400 per angle). The planning
  functions (`plan_tomography`, `shots_for_squeezing`) assume Gaussian
  shots unless they are given a `kurtosis` (new in 1.20). That kurtosis
  is your input, measured on shots like the planned ones; the planners
  do not check it, and a pilot run with few shots measures it poorly.
  They keep the fit weights of `estimate_squeezing`, which are not the
  best possible weights when the kurtosis differs between angles.
- The fitted smallest variance is the smaller of two noisy numbers and
  is biased low. For a coherent state (two equal variances) measured at
  equally spaced angles the bias is about one reported error bar, so
  such a state can look slightly squeezed. The estimate is not
  corrected. To claim squeezing, use `squeezing_test` (new in 1.22),
  whose p-value and upper bound are calibrated by simulation (example
  16). It assumes the true contrast is the one given, takes the state
  with two equal variances as the one most likely to fake squeezing
  (checked in simulations, not proved), and its p-value carries a
  Monte Carlo error of about `sqrt(p (1 - p) / n_sim)`. With
  heavy-tailed shots `shot_model="resample"` is far better than the
  Gaussian model but not exact: with Student-t shots (5 degrees of
  freedom, 400 per angle) it claimed squeezing for 10.7 % of
  unsqueezed states at the 5 % level.
- The clock and magnetometer formulas use linear error propagation
  around the operating point (the same approximation that defines
  `xi2_R`).
- The Voigt line's quantiles come from a tabulated cumulative
  distribution (checked to 1e-7 against numerical integration).
- The bosonic export keeps second moments only.
- `calibrate_projection_noise` treats the atom numbers as exact unless
  it is given `N_sigma` (new in 1.21), which covers independent errors
  of each point. An error in N that is common to all points scales `c1`
  (and so `projection_ratio`) and cannot be found from the calibration
  itself. With `N_sigma` the parabola's error bars are first-order (they
  drop the term `c2 dN^2`), and errors in N pull the fitted slope towards
  zero by a fraction of order `(N_sigma / spread of N)^2`, which is
  small when the atom numbers are spread much wider than their errors. Its p-values, like
  those of the tomography fit, assume nearly Gaussian sample variances
  (the tests use 1500 or more shots per point).
