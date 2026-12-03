# Words, units and conventions

## A short guide to the words used here

- **Spin, collective spin.** Each spin is a two-level system (up or
  down). Adding up all N spins gives one large **collective spin** `J`
  with components `J_x`, `J_y`, `J_z`. `J_z = (N_up - N_down)/2`
  is what a population measurement reads out.
- **Coherent spin state.** All spins point the same way (here along
  `+x`). Its measurement noise is the **standard quantum limit**
  (SQL): a phase uncertainty of `1/sqrt(N)` radians per shot. This
  noise, which comes from each spin landing randomly up or down when
  it is measured, is called **projection noise**.
- **Squeezing.** Correlations between the spins shrink the noise in
  one direction perpendicular to the mean spin, at the cost of more
  noise in the other. Two numbers measure it, both equal to 1 for a
  coherent spin state and smaller than 1 when squeezed:
  - `xi2_S` (**Kitagawa-Ueda parameter**): the smallest variance
    across the mean spin, divided by its coherent-state value `N/4`.
  - `xi2_R` (**Wineland parameter**): `xi2_S` divided by the contrast
    squared. It is the one that sets phase precision. The gain over
    the SQL in decibels is `-10 log10(xi2_R)`.
- **Contrast.** The length of the mean spin as a fraction of its
  largest possible value, `2|J|/N`. Decay and dephasing shrink it.
- **One-axis twisting (OAT).** The interaction that creates the
  squeezing here: each spin's precession speed depends on `J_z`, which
  shears the noise circle into an ellipse.
- **Cavity-mediated interaction.** The spins do not touch each other
  directly; they exchange energy through the cavity. With the cavity
  tuned away from the spins by `Delta` (the **detuning**), this gives
  a twisting strength `chi` and a collective decay rate `Gamma_SR`
  (formulas in `help(cavsqueeze.resonator)`). `g` is the coupling
  of one spin to the cavity and `kappa` the cavity linewidth. In these
  formulas `Delta` is the spin frequency minus the cavity frequency
  (positive when the spins lie above the cavity; see
  [Corrections in earlier versions](checks.md#corrections-in-earlier-versions)).
- **Inhomogeneous line.** In a solid the spins do not all have the
  same frequency. The spread is the **line**, described by its shape
  (Gaussian, Lorentzian or Voigt) and its full width at half maximum
  (FWHM).
- **Cumulant expansion.** The solver follows averages and pairwise
  correlations of the spins and drops higher-order correlations
  (a "second-order", Gaussian approximation). Tests compare it with
  exact solutions where those exist.
- **Echo.** A pi pulse (a pulse that turns every spin by half a
  turn) half way through the twisting. It undoes the dephasing
  (spreading out of the spins' directions) caused by static frequency
  differences.
- **Ramsey measurement, tomography.** A Ramsey sequence turns an
  accumulated phase into a population difference. **Fringe**: the
  mean `J_z` as the phase of the last pulse is scanned. **Tomography**:
  the shot-to-shot variance of `J_z` as the noise ellipse is rotated
  by an angle `theta`; its smallest value is the squeezed variance.
- **Allan deviation.** The standard measure of a clock's fractional
  frequency instability after averaging for a time `tau`.
- **Dick effect.** A pulsed clock looks at its laser (the local
  oscillator) only part of the time, so laser noise leaks into the
  result. It sets a floor that no squeezing can lower.
- **Exact references.** QuTiP is a Python library for quantum
  simulations. A **master-equation** solution computes the full
  quantum state, including decay; it is exact but only feasible for a
  few spins. **PIQS** (part of QuTiP) solves the same problem exactly
  for many *identical* spins by using their symmetry (the **Dicke**
  basis).

## Install, requirements and units

```
pip install cavsqueeze          # core package
pip install cavsqueeze[exact]   # adds QuTiP, needed for cavsqueeze.exact and to_qutip
```

To run the tests from a copy of the source:

```
git clone https://github.com/TaN-MM-Org/cavsqueeze
cd cavsqueeze
pip install -e .[test]
pytest tests
```

It needs Python 3.10 or newer, NumPy 1.24 or newer, SciPy 1.10 or
newer and Matplotlib 3.7 or newer (Matplotlib is a declared
dependency, although no module of the package imports it). QuTiP 5.0
or newer is optional. QuTiP 5.0.0 imports `setuptools`, so with that
QuTiP version `setuptools` must also be installed.

Units and conventions:

- Inside the package every rate and frequency is an **angular**
  frequency in rad/s. `from_hz` takes ordinary frequencies in Hz and
  multiplies them by 2 pi. Line widths passed to `lineshape` are also
  in rad/s.
- Temperature `T` in kelvin, times in seconds, `T2` in seconds
  (`from_hz` sets the dephasing rate to `1/T2`).
- `J_z` and all variances are in spin units: `J_z = (N_up - N_down)/2`,
  variances in spin units squared. Angles and phases are in radians.
- The spin state variable is `<sigma^+> = (x + i y)/2`. A spin whose
  frequency is above the reference (detuning `delta > 0`) turns from
  `+x` towards `+y`.
- The protocols start from the coherent spin state along `+x`.
