# Tutorials

Three scripts in the `examples/` folder of the source repository (and,
since 1.19, of the source distribution on PyPI) go from data to a final
result with error bars. Each uses only the package and
seeded synthetic "measurements" drawn from known values, so the result
can be compared with the truth. With your own data, replace the
synthetic block with your measurements. Each runs in a few seconds, and
a test checks that it still prints the numbers below.

**From decays to a squeezing prediction**
(`python examples/tutorial_decays_to_model.py`). An echo decay gives
`T2`, and `fit_stretched_decay` checks that the echo is exponential
(stretch exponent `x` = 1, as the model assumes). A Ramsey decay, fitted
with the echo's `T2` and its error bar, gives a Voigt line: its total
FWHM and Lorentzian fraction (truth: 150 Hz and 0.3, `T2` = 5 ms). The
fitted values go into the model, which predicts the squeezing after a
1 ms echo twist of 10^12 spins. The error bar of the prediction comes
from changing each fitted input by its error bar.

```
echo:     T2 = 5.028 +/- 0.038 ms, exponent x = 1.002 +/- 0.016, p(x = 1) = 0.89
Ramsey:   FWHM = 148.8 +/- 1.9 Hz, Lorentzian fraction = 0.315 +/- 0.026, p = 0.61
model:    xi2_R after 1.0 ms = -4.55 +/- 0.06 dB (true line and T2: -4.56 dB)
```

**From shot records to a clock's stability**
(`python examples/tutorial_tomography_to_clock.py`). A fringe file and a
tomography file of a squeezed state of 1000 spins (truth: contrast
0.9989, `xi2_R` = 0.2508, that is 6.01 dB) are loaded, fitted and
checked with their chi-square tests. The squeezing then sets the
projection noise of an illustrative clock (429 THz, 0.4 s Ramsey time in
a 1 s cycle), shown next to the Dick floor of a laser with white
frequency noise `h0 = 1e-35` (a placeholder).

```
contrast: 0.9988 +/- 0.0007 (fringe fit chi2 = 8.8 for 13 dof, p = 0.79)
xi2_R:    0.2473 +/- 0.0096 = 6.07 +/- 0.17 dB (tomography chi2 = 3.5 for 9 dof, p = 0.94)
clock:    projection 1.459e-17 +/- 2.8e-19 (no squeezing 2.933e-17), Dick 2.739e-18, total 1.484e-17 at 1 s
```

**From a detector calibration to corrected squeezing** (new in 1.19;
`python examples/tutorial_detection_noise.py`). Coherent states at six
atom numbers (binomial shots) are read by a detector that adds noise of
variance 25 (spin units squared). `calibrate_projection_noise` checks the
projection noise (`4 c1` = 1) and measures the detector variance with its
error bar. The tomography of a squeezed state of 1000 spins (truth:
`xi2_R` = 0.2508), read by the same detector, is then fitted twice:
without the correction the detector noise makes the state look less
squeezed (0.343); with it the estimate agrees with the truth, and its
error bar includes the error of the calibration. The last line plans the
next run: the errors of the contrast and of the calibration set a floor
under the error bar of `xi2_R` that more tomography shots cannot lower,
and `shots_for_squeezing` gives the shots for a target above it.

```
calibration: detection variance 25.3 +/- 3.2, 4 c1 = 1.014 +/- 0.027 (p = 0.60), fit p = 0.89
squeezing:   xi2_R = 0.3430 +/- 0.0088 raw, 0.2417 +/- 0.0154 = 6.17 +/- 0.28 dB corrected (true 0.2508)
planning:    error-bar floor 0.0127 from contrast and calibration; +/- 0.015 needs 2396 shots per angle
```
