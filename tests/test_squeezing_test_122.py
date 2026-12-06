"""Tests for `squeezing_test` (new in 1.22): a test of squeezing and a
one-sided bound on xi2_R that hold at their stated level, where the
error bar of the biased minimal variance does not."""
import warnings

import numpy as np
import pytest

from cavsqueeze import squeezing_test
from cavsqueeze.measured import _batch_fit, estimate_squeezing

N, C = 1000, 0.9
V0 = N * C * C / 4.0                         # the variance at xi2_R = 1
TH = np.linspace(0.0, np.pi, 9, endpoint=False)


def _shots(rng, v1, v2, m, t_dof=None):
    vt = 0.5 * (v1 + v2) + 0.5 * (v1 - v2) * np.cos(2 * TH)
    if t_dof is None:
        return [rng.normal(0.0, np.sqrt(v), m) for v in vt]
    s = np.sqrt(t_dof / (t_dof - 2.0))
    return [np.sqrt(v) * rng.standard_t(t_dof, m) / s for v in vt]


def test_batch_fit_is_the_estimate():
    """The vectorized fit used in the simulations returns the minimal
    variance of `estimate_squeezing`, also where the model weights fall
    back to sample weights (few shots)."""
    rng = np.random.default_rng(1)
    worst, fallbacks = 0.0, 0
    for m in (3, 5, 30):
        for _ in range(40):
            v1, v2 = rng.uniform(0.2, 3.0, 2)
            vd = float(rng.choice([0.0, 0.1]))
            sh = _shots(rng, v1, v2, m)
            sh = [s + rng.normal(0.0, np.sqrt(vd), m) for s in sh]
            s2 = np.array([[np.var(s, ddof=1) for s in sh]])
            b = _batch_fit(TH, s2, vd, np.full(9, float(m)), "model")[0]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    e = estimate_squeezing(TH, sh, N, C, detection_variance=vd)
                except ValueError:
                    assert b <= 0.0
                    continue
            fallbacks += e.weighting == "sample"
            worst = max(worst, abs(b / e.var_min - 1.0))
            bs = _batch_fit(TH, s2, vd, np.full(9, float(m)), "sample")[0]
            try:
                es = estimate_squeezing(TH, sh, N, C, detection_variance=vd,
                                        weighting="sample")
            except ValueError:
                assert bs <= 0.0
                continue
            assert abs(bs / es.var_min - 1.0) < 1e-10
    assert worst < 1e-10 and fallbacks > 0


def test_false_claims_of_squeezing_stay_at_the_level():
    """Unsqueezed states at the standard quantum limit: the test claims
    squeezing at the 5 % level about as often as it should, the rule
    "xi2_R + 1.645 error bars < 1" several times as often; a state with
    unequal variances at the same limit is claimed less often than the
    equal-variance state the test assumes."""
    rng = np.random.default_rng(2)
    claims, naive, aniso = 0, 0, 0
    runs = 150
    for i in range(runs):
        r = squeezing_test(TH, _shots(rng, V0, V0, 100), N, C, n_sim=300,
                           seed=i)
        claims += r.squeezed
        e = r.estimate
        naive += e.xi2_R + 1.645 * e.xi2_R_sigma < 1.0
        aniso += squeezing_test(TH, _shots(rng, V0, 3 * V0, 100), N, C,
                                n_sim=300, seed=i).squeezed
    # 5 % of 150 is 7.5; 16 or more has probability 0.003
    assert claims <= 15 and aniso <= 15
    assert naive >= 25 and naive > 2 * claims


def test_bound_and_p_value_agree_and_cover_a_squeezed_state():
    rng = np.random.default_rng(3)
    covered = 0
    for i in range(40):
        r = squeezing_test(TH, _shots(rng, 0.7 * V0, 5 * V0, 200), N, C,
                           n_sim=400, seed=i)
        covered += r.xi2_R_upper >= 0.7
        assert r.squeezed and r.p_value < 0.01
        assert r.xi2_R_upper > r.estimate.xi2_R
        assert abs(r.gain_db_lower + 10 * np.log10(r.xi2_R_upper)) < 1e-12
    assert covered >= 34          # 95 % of 40 is 38


def test_inversion():
    rng = np.random.default_rng(4)
    sh = _shots(rng, 0.8 * V0, 2 * V0, 300)
    r = squeezing_test(TH, sh, N, C, n_sim=500, seed=5)
    above = squeezing_test(TH, sh, N, C, n_sim=500, seed=5,
                           xi2_null=1.001 * r.xi2_R_upper)
    below = squeezing_test(TH, sh, N, C, n_sim=500, seed=5,
                           xi2_null=0.999 * r.xi2_R_upper)
    assert above.p_value < 0.05 <= below.p_value
    # same seed, same answer; a contrast error widens the bound
    again = squeezing_test(TH, sh, N, C, n_sim=500, seed=5)
    assert again.xi2_R_upper == r.xi2_R_upper and again.p_value == r.p_value
    wide = squeezing_test(TH, sh, N, C, contrast_sigma=0.03, n_sim=500,
                          seed=5)
    assert wide.xi2_R_upper > r.xi2_R_upper
    vd = squeezing_test(TH, [s + rng.normal(0, 3.0, s.size) for s in sh], N,
                        C, detection_variance=9.0,
                        detection_variance_sigma=2.0, n_sim=500, seed=5)
    assert np.isfinite(vd.xi2_R_upper) and vd.xi2_R_upper > 0.8


def test_resampled_shots_for_heavy_tails():
    """Heavy-tailed shots (Student t, 5 degrees of freedom) of an
    unsqueezed state: the Gaussian shot model claims squeezing often,
    resampling the shots far less often."""
    rng = np.random.default_rng(6)
    gauss = resample = 0
    for i in range(60):
        sh = _shots(rng, V0, V0, 400, t_dof=5)
        gauss += squeezing_test(TH, sh, N, C, n_sim=300, seed=i).squeezed
        resample += squeezing_test(TH, sh, N, C, n_sim=300, seed=i,
                                   shot_model="resample").squeezed
    assert resample <= 10 and gauss >= 2 * resample + 5


def test_refusals():
    sh = _shots(np.random.default_rng(7), V0, V0, 50)
    for kw, msg in ((dict(level=0.4), "level"), (dict(level=1.0), "level"),
                    (dict(n_sim=100), "n_sim"), (dict(n_sim=True), "n_sim"),
                    (dict(xi2_null=0.0), "xi2_null"),
                    (dict(shot_model="t"), "shot_model")):
        with pytest.raises(ValueError, match=msg):
            squeezing_test(TH, sh, N, C, **kw)
    with pytest.raises(ValueError):
        squeezing_test(TH[:2], sh[:2], N, C)
