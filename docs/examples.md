# Examples

Each example runs as written, and the output shown is what it printed
with cavsqueeze 1.21.0 (example 16: 1.22.0). All device values are illustrative
(chosen to show the behavior), not the values of a specific
experiment. Examples that draw random numbers use a fixed seed.

## 1. How much squeezing does a cavity give, and when?

```python
import numpy as np
from cavsqueeze import from_hz, homogeneous, optimal_squeezing

# Illustrative values, not a specific device.
N = 1e10                                   # number of spins
p = from_hz(g_hz=1e6 / np.sqrt(N),         # coupling of one spin (Hz)
            kappa_hz=1e4,                  # cavity linewidth (Hz)
            Delta_hz=30e6,                 # cavity-spin detuning (Hz)
            T=0.02,                        # temperature (K)
            T2=0.15)                       # spin coherence time (s)
best = optimal_squeezing(p, homogeneous(N), 1e-6, 1e-2)
print(f"best squeezing {10 * np.log10(best['xi2']):.2f} dB "
      f"after {best['t'] * 1e6:.1f} us, contrast {best['contrast']:.4f}")
```

```
best squeezing -23.59 dB after 124.3 us, contrast 0.9992
```

`optimal_squeezing` scans the twisting time between the two limits
given (here 1 us to 10 ms), with an echo pulse in the middle, and
returns the time with the smallest `xi2_R`. It first scans a coarse
grid of 12 times spaced evenly on a log scale, then a finer linear
grid between the neighbors of the best coarse point. `best` also
holds the whole scan (`scan_t`, `scan_xi2`).

## 2. A disordered line, with 10^15 spins

```python
import numpy as np
from cavsqueeze import (from_hz, homogeneous, lineshape,
                        equal_probability_classes, squeezing_after)

N = 1e15
p = from_hz(g_hz=1e6 / np.sqrt(N), kappa_hz=1e4, Delta_hz=30e6,
            T=0.02, T2=0.15)
# A Gaussian line 2 kHz wide (FWHM), cut into 16 classes of equal weight.
line = lineshape("gaussian", 2 * np.pi * 2e3)
for name, ens in [("one class, no disorder", homogeneous(N)),
                  ("16 classes, 2 kHz line", equal_probability_classes(line, 16, N))]:
    r = squeezing_after(p, ens, 2e-5)
    print(f"{name:24s} xi2 = {10 * np.log10(r['xi2']):6.2f} dB, "
          f"contrast {r['contrast']:.4f}")
```

```
one class, no disorder   xi2 = -12.86 dB, contrast 0.9999
16 classes, 2 kHz line   xi2 = -12.84 dB, contrast 0.9972
```

Both runs take seconds: the size of the problem is the number of
classes (1 or 16), not the number of spins. `squeezing_after` uses an
echo by default, which removes most of the effect of the static
frequency spread; the contrast still drops a little.

## 3. What the squeezed state buys a clock

```python
import numpy as np
from cavsqueeze import (Rates, from_hz, homogeneous, css_x, twist,
                        squeezing_parameters, metrological_gain_db,
                        clock_allan_deviation)

N = 1e8
p = from_hz(g_hz=1e6 / np.sqrt(N), kappa_hz=1e4, Delta_hz=30e6,
            T=0.02, T2=0.15)
ens = homogeneous(N)
rt = Rates.from_params(p, ens)            # the model's rates, per class
state = twist(css_x(rt.M), rt, 5e-5)      # 50 us of twisting, with an echo

m = squeezing_parameters(state, ens.n)
print(f"xi2_S = {m['xi2_S']:.5f}, xi2_R = {m['xi2_R']:.5f}, "
      f"contrast = {m['contrast']:.5f}")
print(f"gain over the standard quantum limit: "
      f"{metrological_gain_db(m['xi2_R']):.2f} dB")
print(f"phase noise per shot: {m['dphi']:.3e} rad "
      f"(standard quantum limit {1 / np.sqrt(N):.3e} rad)")
# Illustrative clock: 429 THz transition, 0.1 s Ramsey time, 1 s averaging.
print(f"projected Allan deviation: "
      f"{clock_allan_deviation(m['dphi'], nu0=4.29e14, T_ramsey=0.1, tau=1.0):.3e}")
```

```
xi2_S = 0.01013, xi2_R = 0.01013, contrast = 0.99967
gain over the standard quantum limit: 19.94 dB
phase noise per shot: 1.007e-05 rad (standard quantum limit 1.000e-04 rad)
projected Allan deviation: 1.181e-20
```

`twist` evolves the state; `squeezing_parameters` reads both squeezing
parameters, the contrast and the per-shot phase noise `dphi` from it.
`clock_allan_deviation` uses the standard projection-noise formula
`sigma_y = dphi / (2 pi nu0 T_ramsey) * sqrt(T_cycle / tau)`, with the
cycle time equal to the Ramsey time unless you give `T_cycle`.

## 4. The exact one-axis-twisting benchmark

```python
from cavsqueeze import oat_closed_form

for mu in (0.0, 0.05, 0.2):
    r = oat_closed_form(100, mu)
    print(f"mu = {mu:4.2f}: <Jx> = {r['Jx']:7.3f}, Vmin = {r['Vmin']:6.3f}, "
          f"xi2_S = {r['xi2_S']:.4f}, xi2_R = {r['xi2_R']:.4f}")
```

```
mu = 0.00: <Jx> =  50.000, Vmin = 25.000, xi2_S = 1.0000, xi2_R = 1.0000
mu = 0.05: <Jx> =  48.477, Vmin =  3.128, xi2_S = 0.1251, xi2_R = 0.1331
mu = 0.20: <Jx> =  30.453, Vmin =  3.946, xi2_S = 0.1578, xi2_R = 0.4255
```

`oat_closed_form(N, mu)` gives the Kitagawa-Ueda closed-form results for
N spins twisted by the angle `mu` with no decay and no disorder
(`mu = 2 chi t`). The dissipative solver can be compared against it.
At `mu = 0.2` the smallest variance has grown again and the contrast
has fallen, so `xi2_R` is much worse than `xi2_S`: twisting too long
costs precision.

## 5. Squeezing from measured shot data

```python
import os, tempfile
import numpy as np
from cavsqueeze import (oat_closed_form, save_shots_csv, load_shots_csv,
                        estimate_contrast, estimate_squeezing,
                        metrological_gain_db)

# Make a synthetic, seeded experiment: N = 100 spins, one-axis-twisted
# by mu = 0.05 (the exact answer is known from oat_closed_form).
N, rng = 100, np.random.default_rng(0)
oat = oat_closed_form(N, 0.05)
C_true = 2 * oat["Jx"] / N                         # true fringe contrast

# Fringe scan: mean J_z = (N C / 2) cos(phase), plus projection noise.
phases = np.linspace(0, 2 * np.pi, 12, endpoint=False)
fringe = [0.5 * N * C_true * np.cos(ph) + rng.normal(0, 5, 400)
          for ph in phases]
# Tomography: J_z variance at angle theta follows the squeezed ellipse.
a = oat["alpha_min"]
cov = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]) @ \
    np.diag([oat["Vmin"], oat["Vmax"]]) @ \
    np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
angles = np.linspace(0, np.pi, 12, endpoint=False)
tomo = [rng.normal(0, np.sqrt(np.array([np.cos(t), np.sin(t)]) @ cov
                              @ np.array([np.cos(t), np.sin(t)])), 4000)
        for t in angles]

folder = tempfile.mkdtemp()
save_shots_csv(os.path.join(folder, "fringe.csv"), phases, fringe)
save_shots_csv(os.path.join(folder, "tomography.csv"), angles, tomo)

ph, fr = load_shots_csv(os.path.join(folder, "fringe.csv"))
cest = estimate_contrast(ph, fr, N=N)
th, sh = load_shots_csv(os.path.join(folder, "tomography.csv"))
est = estimate_squeezing(th, sh, N=N, contrast=min(cest.contrast, 1.0),
                         contrast_sigma=cest.contrast_sigma)
print(f"contrast: {cest.contrast:.4f} +/- {cest.contrast_sigma:.4f} "
      f"(true {C_true:.4f})")
print(f"xi2_R:    {est.xi2_R:.4f} +/- {est.xi2_R_sigma:.4f} "
      f"(true {oat['xi2_R']:.4f})")
print(f"gain:     {metrological_gain_db(est.xi2_R):.2f} dB")
```

```
contrast: 0.9713 +/- 0.0020 (true 0.9695)
xi2_R:    0.1420 +/- 0.0043 (true 0.1331)
gain:     8.48 dB
```

The data here are synthetic, drawn from the exact twisted state of
example 4 so the true answer is known. With real data you would only
run the last block. The steps:

1. `save_shots_csv` / `load_shots_csv` read and write shot records in a
   plain-text format: a header `angle_rad,jz`, then one row per shot.
   Rows with the same angle form that angle's shots.
2. `estimate_contrast` fits the fringe. The mean follows
   `A cos(phi) + B sin(phi) + d` for any state, so the fit is a
   weighted linear least-squares fit: a standard fit whose answer is
   given by a formula, with no iterative search.
3. `estimate_squeezing` fits the tomography. The variance at angle
   `theta` follows `c + a cos(2 theta) + b sin(2 theta)` for any state
   (it is how a 2x2 covariance matrix rotates), so this fit is also
   linear. Each angle is weighted by how precisely its variance is
   known, which is proportional to the variance itself; since 1.16 the
   variance used for that weight is read from the fitted curve, and
   the fit is repeated until it no longer changes (see
   [Corrections in earlier versions](checks.md#corrections-in-earlier-versions)
   for why). By default the uncertainty of each sample variance of `M`
   shots is taken as `sigma^2 sqrt(2/(M-1))`, which holds for Gaussian
   shot noise; `shot_noise="empirical"` measures it from the shots
   instead (example 9). A known detection-noise variance can be
   subtracted with `detection_variance=...`.

In this run the estimate is about two error bars from the true value,
which is within normal scatter for one experiment. (With 1.15.1 this
example printed `xi2_R: 0.1421` and `gain: 8.47 dB`; the change is the
new fit weights.)

## 6. Planning the number of shots

```python
import numpy as np
from cavsqueeze import plan_tomography, shots_for_squeezing

# Illustrative plan: 480 spins, expected variances 90 and 160 (spin units^2),
# contrast 0.92 +/- 0.01, nine equally spaced angles.
angles = np.linspace(0.0, np.pi, 9, endpoint=False)
plan = plan_tomography(angles, shots_per_angle=50, var_min=90.0,
                       var_max=160.0, N=480, contrast=0.92,
                       contrast_sigma=0.01)
print(f"50 shots per angle: xi2_R = {plan['xi2_R']:.4f} "
      f"+/- {plan['xi2_R_sigma']:.4f}")

m, plan = shots_for_squeezing(0.02, angles, 90.0, 160.0, N=480,
                              contrast=0.92, contrast_sigma=0.01)
print(f"for +/- 0.02: {m} shots per angle (gives {plan['xi2_R_sigma']:.4f})")

try:
    shots_for_squeezing(0.015, angles, 90.0, 160.0, N=480,
                        contrast=0.92, contrast_sigma=0.01)
except ValueError as err:
    print("refused:", err)
```

```
50 shots per angle: xi2_R = 0.8861 +/- 0.1159
for +/- 0.02: 22116 shots per angle (gives 0.0200)
refused: target 0.015 is below the contrast floor 0.0193 = xi2_R * 2 sigma_C / C: no number of tomography shots reaches it -- improve the fringe (contrast) measurement instead
```

Because the tomography fit is linear, its error bars depend only on
the design (angles, shots per angle, the variances you expect), so
they can be computed before measuring. `plan_tomography` returns them;
`shots_for_squeezing` finds the smallest number of shots per angle
that meets a target error bar on `xi2_R`. The contrast error sets a
floor, `xi2_R * 2 sigma_C / C`, that more tomography shots cannot
lower, so a target below it is refused. Equally spaced angles over
half a turn are the efficient choice: they make the three fitted
numbers independent.

## 7. When the laser, not the atoms, limits a clock

```python
from cavsqueeze import (power_law_psd, total_clock_allan_deviation,
                        synchronized_comparison)

# Illustrative clock: 429 THz, 0.4 s Ramsey time in a 1 s cycle.
# The laser noise level h0 is a placeholder -- use your laser's measured value.
laser = power_law_psd(h0=1e-30)
for label, dphi in [("no squeezing", 1e-2), ("10 dB squeezing", 3.16e-3)]:
    r = total_clock_allan_deviation(dphi, nu0=4.29e14, T_ramsey=0.4,
                                    tau=1.0, T_cycle=1.0, S_y=laser)
    print(f"{label:16s} projection {r['qpn']:.2e}  Dick {r['dick']:.2e}  "
          f"total {r['total']:.2e}  Dick-limited: {r['dick_limited']}")

# Two ensembles read by the same laser: the Dick term cancels in the difference.
out = synchronized_comparison(3.16e-3, 3.16e-3, nu0=4.29e14, T_ramsey=0.4,
                              tau=1.0, T_cycle=1.0)
print(f"synchronized comparison: difference {out['differential']:.2e}, "
      f"per clock {out['per_clock']:.2e}")
```

```
no squeezing     projection 9.27e-18  Dick 8.66e-16  total 8.66e-16  Dick-limited: True
10 dB squeezing  projection 2.93e-18  Dick 8.66e-16  total 8.66e-16  Dick-limited: True
synchronized comparison: difference 4.14e-18, per clock 2.93e-18
```

With this laser noise the Dick floor is about 100 times the projection
noise, so 10 dB of squeezing leaves the total unchanged
(`dick_limited` is `True`). The Dick floor is computed from the
laser's noise spectrum through the Fourier coefficients of the Ramsey
timing, in closed form; `power_law_psd` builds the usual
`h0 + h_-1/f + h_-2/f^2` spectrum from your measured coefficients (the
package ships none).

Record clock comparisons avoid the Dick effect by reading two
ensembles with the same laser in the same cycles, so the laser noise
is common to both and cancels in their difference (Robinson et al.,
Nat. Phys. 20, 208 (2024): 1.9(2) dB of stability enhancement at the
10^-17 level; Yang et al., PRL 135, 193202 (2025): 2.0(2) dB beyond
the standard quantum limit at 1.1x10^-18). `synchronized_comparison`
models exactly that: the difference has the two projection noises
added in quadrature and no Dick term, and `per_clock` is the
difference divided by sqrt(2). Noise that is not common to both
ensembles (for example path-length differences or gradients) is not
modeled and adds on top.

## 8. Handing the state to QuTiP

```python
import numpy as np
from cavsqueeze import (Rates, from_hz, homogeneous, css_x, twist, bosonic_mode,
                        to_qutip)

N = 1e8
p = from_hz(g_hz=1e6 / np.sqrt(N), kappa_hz=1e4, Delta_hz=30e6,
            T=0.02, T2=0.15)
rt = Rates.from_params(p, homogeneous(N))
state = twist(css_x(rt.M), rt, 2e-5)

mode = bosonic_mode(state, rt.n)
print(f"r = {mode['r']:.4f}, thermal occupation = {mode['n_th']:.5f}, "
      f"purity = {mode['purity']:.5f}, squeezing = {mode['squeezing_db']:.2f} dB")
rho, mode = to_qutip(state, rt.n)            # needs QuTiP
print("QuTiP density matrix:", rho.shape, f"trace {rho.tr().real:.6f}")
```

```
r = 1.4828, thermal occupation = 0.00239, purity = 0.99525, squeezing = -12.86 dB
QuTiP density matrix: (216, 216) trace 1.000000
```

For a strongly polarized spin, the small fluctuations across the mean
spin behave like one bosonic mode (the Holstein-Primakoff picture).
`bosonic_mode` gives that mode's 2x2 covariance, scaled so that a
coherent spin state is the vacuum (variance 1/2), and splits it into
a squeezing strength `r`, an angle, a thermal occupation and a purity.
`to_qutip` builds the matching QuTiP density matrix, then checks that
the exported state reproduces the two extreme variances to 1 %, and
raises if the Fock-space cutoff (the number of photon-number levels
QuTiP keeps) was too small. It keeps second moments (variances and
covariances) only.

## 9. Error bars when the detector has outliers

```python
import numpy as np
from cavsqueeze import estimate_squeezing

# Synthetic tomography of a squeezed state of N = 100 spins (variances 5 and
# 40 in spin units squared, xi2_S = 0.2), read out by a detector that gives
# 5 % of shots with three times the usual spread (outliers).
rng = np.random.default_rng(1)
angles = np.linspace(0, np.pi, 6, endpoint=False)
var = 22.5 - 17.5 * np.cos(2 * (angles - 0.3))
z = rng.normal(0, 1, (6, 400))
z = np.where(rng.random((6, 400)) < 0.05, 3 * z, z) / np.sqrt(0.95 + 0.05 * 9)
shots = z * np.sqrt(var)[:, None]

for noise in ("gaussian", "empirical"):
    est = estimate_squeezing(angles, shots, N=100, contrast=1.0,
                             shot_noise=noise)
    print(f"shot_noise={noise!r:12s} xi2_S = {est.xi2_S:.4f} "
          f"+/- {est.xi2_S_sigma:.4f}")
```

```
shot_noise='gaussian'   xi2_S = 0.2202 +/- 0.0182
shot_noise='empirical'  xi2_S = 0.2202 +/- 0.0382
```

The error bar of a squeezing estimate comes from how much each
angle's sample variance scatters. For Gaussian shots that scatter is
fixed by the variance alone; with outliers (a heavy-tailed
distribution) it is larger. `shot_noise="empirical"` measures it from
the shots through the **kurtosis** (the fourth moment of the shots
divided by the squared variance; 3 for a Gaussian), using the exact
formula `Var(s^2) = sigma^4 [kurtosis/M - (M-3)/(M(M-1))]` for `M`
shots, and carries it through the fit. The estimate itself is the same
either way; only the error bar changes. Here the true value 0.2 is
1.1 Gaussian error bars away but 0.5 empirical ones. In the tests, over
200 experiments like this one the Gaussian error bar is too small by
more than a factor 1.5, and the empirical one matches the actual
scatter to within 20 %. `sample_variance_sigma(shots)` gives the same
error bar for a single shot array.

## 10. T2 and the line width from your own decays

```python
import numpy as np
from cavsqueeze import fit_coherence_decay, from_hz, lineshape

# Synthetic, seeded contrasts standing in for a measurement (for example
# estimate_contrast at each time), each with error 0.01.  Truth: T2 = 5 ms,
# a Gaussian line of FWHM 150 Hz, contrast 0.9 at t = 0.
rng = np.random.default_rng(2)
err = np.full(12, 0.01)
s = 2 * np.pi * 150.0 / (2 * np.sqrt(2 * np.log(2)))    # line std, rad/s
t_echo = np.linspace(1e-3, 15e-3, 12)                    # s, total echo time
echo = 0.9 * np.exp(-t_echo / 5e-3) + rng.normal(0, 0.01, 12)
t_ramsey = np.linspace(0.2e-3, 4e-3, 12)                 # s
ramsey = (0.9 * np.exp(-t_ramsey / 5e-3 - 0.5 * (s * t_ramsey) ** 2)
          + rng.normal(0, 0.01, 12))

e = fit_coherence_decay(t_echo, echo, err)                  # echo: T2 only
print(f"echo:   T2 = {e.T2 * 1e3:.2f} +/- {e.T2_sigma * 1e3:.2f} ms, "
      f"p = {e.p_value:.2f}")
r = fit_coherence_decay(t_ramsey, ramsey, err, line="gaussian",
                        T2=e.T2, T2_sigma=e.T2_sigma)       # Ramsey: the line
print(f"Ramsey: FWHM = {r.fwhm / (2 * np.pi):.1f} +/- "
      f"{r.fwhm_sigma / (2 * np.pi):.1f} Hz, p = {r.p_value:.2f}")
bad = fit_coherence_decay(t_ramsey, ramsey, err)            # wrong model
print(f"Ramsey fitted without a line: p = {bad.p_value:.1e}")

# The fitted values are the model's inputs (rates in rad/s, times in s):
params = from_hz(g_hz=1e-4, kappa_hz=1e4, Delta_hz=30e6, T=0.02, T2=e.T2)
line = lineshape("gaussian", r.fwhm)
```

```
echo:   T2 = 5.05 +/- 0.09 ms, p = 0.24
Ramsey: FWHM = 149.4 +/- 2.3 Hz, p = 0.98
Ramsey fitted without a line: p = 4.8e-29
```

The model needs the dephasing rate `1/T2` and the line of the spin
frequencies. `fit_coherence_decay` (new in 1.17) fits both from decays
you measure. Measure them with the interaction switched off or too weak
to matter on these time scales (for example with the cavity tuned far
away); otherwise the fitted rates include the interaction.

- An echo decays as `A exp(-t/T2)`, with `t` the total time of both
  halves: the pi pulse removes the effect of the frequency spread, so
  `line="none"` gives `T2`.
- A Ramsey decay also contains the line. For a Gaussian line of FWHM
  `F` (standard deviation `s = F / (2 sqrt(2 ln 2))`) it is
  `A exp(-t/T2 - s^2 t^2 / 2)`; for a Lorentzian line of FWHM `F` it is
  `A exp(-(1/T2 + F/2) t)`. The Ramsey fit takes `T2` and its error bar
  from the echo fit and propagates that error into the width.

The fit is a weighted least-squares fit of the contrast itself. Its
error bars come from the curvature of the fit (the standard linear
approximation); in the tests they match the scatter over 300 seeded
datasets to 20 %. `chi2`, `dof` and `p_value` say whether the decay
follows the formula within the error bars: the last line shows a
Ramsey decay fitted without its Gaussian line, which the p-value
rejects. The fit refuses a Lorentzian width without a known `T2`
(only the sum `1/T2 + F/2` can be measured from a Ramsey decay) and
any rate or width that is not at least two error bars above zero.
The fitted values (in rad/s and s) go straight into `from_hz` and
`lineshape`, as the last two lines show.

Since 1.18 the fit also takes `line="voigt"` (a Gaussian and a
Lorentzian part together, with `T2` from the echo), and
`fit_stretched_decay` tests whether the echo decay is exponential. The
tutorial `examples/tutorial_decays_to_model.py` uses both (see
[Tutorials](tutorials.md)).

## 11. Do the tomography data follow the rotation law?

```python
import numpy as np
from cavsqueeze import estimate_squeezing

# Synthetic tomography of a squeezed state (variances 5 and 40 in spin
# units squared, N = 100), 12 angles, 2000 shots each.  In the second
# record the rotation actually applied was 5 % larger than recorded.
rng = np.random.default_rng(3)
angles = np.linspace(0, np.pi, 12, endpoint=False)
for label, applied in [("angles as recorded", angles),
                       ("angles 5 % too large", 1.05 * angles)]:
    var = 22.5 - 17.5 * np.cos(2 * (applied - 0.3))
    shots = rng.normal(0, 1, (12, 2000)) * np.sqrt(var)[:, None]
    est = estimate_squeezing(angles, shots, N=100, contrast=1.0)
    print(f"{label:21s} xi2_S = {est.xi2_S:.4f} +/- {est.xi2_S_sigma:.4f}, "
          f"chi2 = {est.chi2:4.1f} ({est.dof} dof), p = {est.p_value:.1g}")
```

```
angles as recorded    xi2_S = 0.2048 +/- 0.0048, chi2 =  5.6 (9 dof), p = 0.8
angles 5 % too large  xi2_S = 0.1979 +/- 0.0046, chi2 = 101.1 (9 dof), p = 9e-18
```

The variance at angle `theta` follows `c + a cos(2 theta) + b sin(2 theta)`
for any state, so a fit that does not describe the data points at the
measurement, not the state: wrong or drifting rotation angles, a state
that changed between angles, or detection noise that depends on the
angle. Since 1.17 `estimate_squeezing` reports `chi2`, its degrees of
freedom (angles minus 3) and the p-value, and `estimate_contrast` does
the same for the fringe. In the second record above the squeezing
estimate looks normal, but `p` is tiny. The test assumes nearly
Gaussian sample variances, which needs many shots per angle. In the
tests, with 200 shots per angle, between 2 % and 9 % of 400 correct
experiments give `p < 0.05` (5 % is expected).

## 12. Does the detector see projection noise?

```python
import numpy as np
from cavsqueeze import calibrate_projection_noise

# Synthetic, seeded calibration: coherent states of N spins (binomial shots)
# read by a detector with noise variance 9, at eight atom numbers.  In the
# second record every shot's pi/2 pulse also jitters by 0.02 rad (rms), which
# moves all spins together and adds noise that grows like N^2.
rng = np.random.default_rng(5)
N = np.arange(500.0, 4001.0, 500.0)
for jitter in (0.0, 0.02):
    shots = []
    for n in N:
        tip = rng.normal(0, jitter, 2000)                # common tipping angle
        up = rng.random((2000, int(n))) < (1 + np.sin(tip))[:, None] / 2
        shots.append(up.sum(axis=1) - n / 2 + rng.normal(0, 3.0, 2000))
    line = calibrate_projection_noise(N, shots)
    quad = calibrate_projection_noise(N, shots, quadratic=True)
    print(f"jitter {jitter} rad: line p = {line.p_value:.2g}, "
          f"4 c1 = {line.projection_ratio:.3f}; parabola p = {quad.p_value:.2f}, "
          f"4 c1 = {quad.projection_ratio:.2f} +/- {quad.projection_ratio_sigma:.2f}, "
          f"c2 = {quad.technical_coefficient:.1e} +/- {quad.technical_coefficient_sigma:.1e}")
```

```
jitter 0.0 rad: line p = 0.46, 4 c1 = 1.010; parabola p = 0.39, 4 c1 = 0.96 +/- 0.07, c2 = 3.3e-06 +/- 4.6e-06
jitter 0.02 rad: line p = 1.7e-22, 4 c1 = 2.297; parabola p = 0.55, 4 c1 = 1.12 +/- 0.11, c2 = 9.0e-05 +/- 8.7e-06
```

Before a squeezing measurement, an experiment checks its readout on
coherent spin states. For N independent spins, each up or down with
probability 1/2, `J_z` is a binomial count minus N/2, so its variance is
`N/4` (projection noise; W. M. Itano et al., Phys. Rev. A 47, 3554
(1993)). A detector adds a constant variance `c0`. Noise that moves all
spins together adds a term in `N^2`: if every spin is tipped by the same
random angle, the variance is `(N/4) E[cos^2] + (N^2/4) Var(sin)` of that
angle, exactly. `calibrate_projection_noise` (new in 1.19) fits
`c0 + c1 N` (or, with `quadratic=True`, `c0 + c1 N + c2 N^2`) to the
measured variances and reports `projection_ratio = 4 c1` (1 for pure
projection noise) with its error bar and the p-value `p_projection` of
`c1 = 1/4`, the detector variance `detection_variance = c0` with its
error bar, and `chi2`, `dof`, `p_value` for the fit.

Here the truth is `4 c1 = 1.000` and `c2 = 0` without jitter, and
`4 c1 = 1.000` and `c2 = 1.0e-4` with it (from the formula above). Without
jitter the straight line fits. With jitter the straight line is rejected
(`p = 1.7e-22`) and its slope is wrong by more than a factor 2; the
parabola fits, and its two numbers are within about one error bar of
the truth. The fit weights each point by the error of its sample
variance, read from the fitted curve and iterated, as in
`estimate_squeezing`; `shot_noise="empirical"` uses each point's measured
kurtosis instead of assuming Gaussian shots.

The detector variance and its error bar go into the squeezing estimate:
`estimate_squeezing(..., detection_variance=c0,
detection_variance_sigma=...)` subtracts it and adds its error to that
of `var_min`, `xi2_S` and `xi2_R` (new in 1.19). The tutorial
`examples/tutorial_detection_noise.py` does both steps (see
[Tutorials](tutorials.md)).

## 13. Planning when the shots are not Gaussian

```python
import numpy as np
from scipy import stats
from cavsqueeze import plan_tomography, shots_for_squeezing

# The plan of example 6, but a short pilot run with the same detector shows
# outliers: its shots (synthetic and seeded here; 5 % of them three times
# wider than the rest) have a kurtosis well above the Gaussian value 3.
rng = np.random.default_rng(7)
pilot = rng.normal(0, 1, 4000)
pilot = np.where(rng.random(4000) < 0.05, 3 * pilot, pilot)
k = stats.kurtosis(pilot, fisher=False)        # fourth moment / variance^2
print(f"kurtosis of the pilot shots: {k:.2f}")

angles = np.linspace(0.0, np.pi, 9, endpoint=False)
for label, kurt in [("Gaussian shots", None), ("measured kurtosis", k)]:
    plan = plan_tomography(angles, 5000, var_min=90.0, var_max=160.0, N=480,
                           contrast=0.92, contrast_sigma=0.01, kurtosis=kurt)
    m, _ = shots_for_squeezing(0.02, angles, 90.0, 160.0, N=480, contrast=0.92,
                               contrast_sigma=0.01, kurtosis=kurt)
    print(f"{label:17s}: 5000 shots per angle give +/- {plan['xi2_R_sigma']:.4f}; "
          f"+/- 0.02 needs {m} shots per angle")
```

```
kurtosis of the pilot shots: 7.47
Gaussian shots   : 5000 shots per angle give +/- 0.0223; +/- 0.02 needs 22116 shots per angle
measured kurtosis: 5000 shots per angle give +/- 0.0280; +/- 0.02 needs 71506 shots per angle
```

Example 9 showed that outliers make the measured variances scatter
more than Gaussian shots would. The planners (new in 1.20) take that
into account before the measurement: with `kurtosis` (one number, or
one per angle), each sample variance gets the exact error
`sigma^2 sqrt(kurtosis/M - (M-3)/(M(M-1)))` instead of the Gaussian
`sigma^2 sqrt(2/(M-1))`. The fit itself is the one `estimate_squeezing`
does, so the planned error bar is the one that
`estimate_squeezing(..., shot_noise="empirical")` will report when the
measured kurtosis is the planned one. Here the
outliers raise the cost of a +/- 0.02 error bar about 3.2 times, close
to `(kurtosis - 1)/2` for many shots. A kurtosis below 3 (shots with
short tails, such as the binomial projection noise of a few spins,
`3 - 2/N`) lowers it. The kurtosis has to be measured on shots like
the planned ones, for example in a pilot run; with `kurtosis=None` (the
default) the planners give the Gaussian results of earlier versions.

## 14. Is it right to drop the cavity?

```python
import numpy as np
from cavsqueeze import CavityParams, Ensemble
from cavsqueeze.cumulant_raw import Rates
from cavsqueeze.exact import full_hilbert, spin_cavity    # needs QuTiP

# Two spins (detunings 0.3 and -0.2, coupling weights 0.9 and 1.1) on the
# equator, in units where chi g^2 = 1.  The cavity is detuned by Delta and
# its linewidth is kappa = Delta / 5, so chi g^2 and Gamma_SR g^2 = 0.2 stay
# the same while g^2 grows with Delta.
delta, w = np.array([0.3, -0.2]), np.array([0.9, 1.1])
times = np.linspace(0.0, 3.0, 7)
for D in (10.0, 40.0, 160.0):
    kappa = D / 5
    g = np.sqrt((4 * D**2 + kappa**2) / (4 * D))
    p = CavityParams(g=g, kappa=kappa, Delta=D, gamma_phi=0.05)
    full = spin_cavity(p, delta, w, [1, 0, 0], times)          # cavity kept
    rt = Rates.from_params(p, Ensemble(delta=delta, weight=w, n=np.ones(2)))
    model = full_hilbert(rt, [1, 0, 0], times)                 # cavity eliminated
    diff = max(np.max(np.abs(full[k] - model[k])) for k in ("s", "z", "P", "Q", "R", "Z"))
    print(f"Delta = {D:5.0f}: largest difference {diff:.3f}, "
          f"photons in the cavity {full['n_photon'].max():.3f}")
```

```
Delta =    10: largest difference 0.144, photons in the cavity 0.081
Delta =    40: largest difference 0.057, photons in the cavity 0.035
Delta =   160: largest difference 0.014, photons in the cavity 0.008
```

The solver drops the cavity mode and keeps only its effect on the spins,
the twisting `chi` and the collective decay `Gamma_SR` (see
[Limits](limits.md#limits)). `cavsqueeze.exact.spin_cavity` (new in 1.21, needs
QuTiP) keeps the cavity: it solves the exact master equation of a few
spins together with the cavity's lowest photon-number states. Comparing
it with the model without the cavity (`full_hilbert`, exact for that
model) shows how large the error of dropping the cavity is. The printed
difference is the largest over the mean and pair moments of the spins at
seven times. It shrinks like `1/Delta` as the cavity is moved away, as
it should when the dropped terms are of order `g^2/Delta^2`. To check
your own parameters, scale them down to a few spins while keeping
`chi g^2`, `Gamma_SR g^2` and the ratios of the rates.

This comparison found two things that 1.20 had wrong (see
[Corrections in earlier versions](checks.md#corrections-in-earlier-versions)):
`Delta` is the spin frequency minus the cavity frequency, not the reverse
as the documentation said, and thermal photons in the cavity shift each
spin's frequency, which the model now includes.

## 15. Atom numbers that are not known exactly

```python
import numpy as np
from cavsqueeze import calibrate_projection_noise

# Synthetic, seeded calibration as in example 12 (binomial shots, detector
# variance 9), but the atom number of each point is only known to 3 %:
# the recorded N is the true one plus a random error of that size.
rng = np.random.default_rng(4)
N_true = np.arange(500.0, 4001.0, 500.0)
shots = [(rng.random((2000, int(n))) < 0.5).sum(axis=1) - n / 2
         + rng.normal(0, 3.0, 2000) for n in N_true]
N_rec = N_true * (1 + 0.03 * rng.normal(size=N_true.size))
for label, N_sigma in [("N taken as exact", None), ("N_sigma = 3 %", 0.03 * N_rec)]:
    fit = calibrate_projection_noise(N_rec, shots, N_sigma=N_sigma)
    print(f"{label:16s}: 4 c1 = {fit.projection_ratio:.3f} +/- "
          f"{fit.projection_ratio_sigma:.3f}, c0 = {fit.detection_variance:.1f} +/- "
          f"{fit.detection_variance_sigma:.1f}, fit p = {fit.p_value:.2g}")
```

```
N taken as exact: 4 c1 = 0.997 +/- 0.018, c0 = 9.0 +/- 5.4, fit p = 0.011
N_sigma = 3 %   : 4 c1 = 0.996 +/- 0.025, c0 = 9.1 +/- 7.2, fit p = 0.18
```

In example 12 the atom numbers were exact. In practice each point's
`N` is itself measured, with an error. A point whose `N` is off by
`dN` has its expected variance off by `c1 dN` (`(c1 + 2 c2 N) dN` for
the parabola). With `N_sigma` (new in 1.21; one number, or one per
point) `calibrate_projection_noise` adds that to each point's error and
iterates it with the fit weights. In this run, taking `N` as exact makes
the error bars too small and the correct straight line looks rejected
(`p = 0.011`); with `N_sigma` the fit is accepted and the error bars are
larger. In the tests, over 200 such calibrations, the scatter of `c1` is
1.37 times its error bar without `N_sigma` and 1.00 times with it, and
the fit gives `p < 0.05` for 66 of the 200 without it and 7 with it.
An error that all points share (a wrong scale of `N`) cannot be seen in
these data and is not covered.

## 16. Is the state squeezed?

```python
import numpy as np
from cavsqueeze import squeezing_test

# Illustrative tomography of an unsqueezed state at the standard quantum
# limit: 1000 spins, Ramsey contrast 0.9, 9 angles, 100 shots per angle.
N, C = 1000, 0.9
angles = np.linspace(0.0, np.pi, 9, endpoint=False)
v_sql = N * C**2 / 4                       # variance at xi2_R = 1
rng = np.random.default_rng(16)
claims_rule = claims_test = 0
for run in range(200):
    shots = [rng.normal(0.0, np.sqrt(v_sql), 100) for _ in angles]
    t = squeezing_test(angles, shots, N, C, n_sim=500, seed=run)
    e = t.estimate
    claims_rule += e.xi2_R + 1.645 * e.xi2_R_sigma < 1   # "1.645 error bars below 1"
    claims_test += t.squeezed                            # p < 0.05
print(f"unsqueezed state, 200 runs: squeezing claimed by the error-bar rule "
      f"{claims_rule} times, by squeezing_test {claims_test} times")

# One run of a squeezed state (true xi2_R = 0.7)
V1, V2 = 0.7 * v_sql, 5 * v_sql
var = 0.5 * (V1 + V2) + 0.5 * (V1 - V2) * np.cos(2 * angles)
shots = [rng.normal(0.0, np.sqrt(v), 100) for v in var]
t = squeezing_test(angles, shots, N, C, contrast_sigma=0.01)
print(f"squeezed state: xi2_R = {t.estimate.xi2_R:.3f} +/- "
      f"{t.estimate.xi2_R_sigma:.3f}, p-value {t.p_value:.4f}, "
      f"95 % upper bound {t.xi2_R_upper:.3f} (gain at least "
      f"{t.gain_db_lower:.2f} dB)")
```

```
unsqueezed state, 200 runs: squeezing claimed by the error-bar rule 61 times, by squeezing_test 10 times
squeezed state: xi2_R = 0.765 +/- 0.089, p-value 0.0100, 95 % upper bound 0.946 (gain at least 0.24 dB)
```

The smallest variance that `estimate_squeezing` fits is the smaller of
two noisy numbers, so it comes out low by about one error bar for a
state that is not squeezed. A claim of squeezing read off the error
bar ("`xi2_R` more than 1.645 error bars below 1", one-sided 5 %) is
then made far more often than 5 % of the time: here 61 times in 200
runs of a state at the standard quantum limit. `squeezing_test` (new
in 1.22) calibrates the claim instead. It simulates the experiment many
times (`n_sim`, with the same angles and shots per angle) for a state at
the null value `xi2_null` (default 1) with two equal variances, the
null state most likely to fake squeezing, estimates each copy exactly
as `estimate_squeezing` does, and returns as the p-value the share
that came out at or below the measured `xi2_R`. Here it claims
squeezing 10 times in 200 runs (5 % of 200 is 10). Inverting the test
gives a one-sided upper bound on `xi2_R` at `level`, and so a lower
bound on the metrological gain. A contrast error (`contrast_sigma`) and
a detection-variance error (`detection_variance_sigma`) are drawn anew
in each simulated copy. For shots that are not Gaussian,
`shot_model="resample"` draws the simulated shots from the measured
ones (each angle centered and scaled); see the limits for how well
that works with heavy tails.
