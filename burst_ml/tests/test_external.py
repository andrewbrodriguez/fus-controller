"""bml.external: the pieces that don't need a fit."""

import numpy as np
import pandas as pd
from scipy.special import logit

from bml.external import _thin, contrasts
from bml.loao import predict
from bml.models import MODELS


def _targets(mouse, frac, dose):
    return pd.DataFrame({"mouse": mouse, "target": range(1, 7), "frac": frac, "dose": dose})


def test_contrast_is_zero_when_dose_explains_everything():
    """Delivery exactly on a shared logit-log line: every adjusted contrast is 0."""
    dose = np.array([0.5, 1.0, 2.0, 1.5, 0.8, 3.0])
    frac = 1 / (1 + np.exp(-(-1.0 + 1.2 * np.log(dose))))
    c = contrasts(_targets(7, frac, dose), beta1=1.2)
    assert np.allclose(c.adjusted_logit_diff, 0, atol=1e-3)


def test_contrast_sign_and_mouse_offset_cancels():
    dose = np.ones(6)
    frac = np.array([0.10, 0.2, 0.40, 0.30, 0.2, 0.15])     # T4 > T1, T3 > T6
    a = contrasts(_targets(7, frac, dose), beta1=1.0)
    shifted = 1 / (1 + np.exp(-(logit(frac) - 1.5)))           # same mouse, lower level
    b = contrasts(_targets(8, shifted, dose), beta1=1.0)
    assert a.as_predicted.all() and b.as_predicted.all()
    assert np.allclose(a.adjusted_logit_diff.values, b.adjusted_logit_diff.values, atol=1e-3)


def test_thinned_draws_give_the_same_prediction():
    """Freezing the thinned draws must not change what loao.predict computes."""
    rng = np.random.default_rng(0)
    S = 4000
    s = {"beta0": rng.normal(-1.4, 0.2, S), "beta1": rng.normal(1.0, 0.1, S),
         "log_phi": rng.normal(np.log(10), 0.1, S), "sigma_a": np.abs(rng.normal(0.6, 0.1, S)),
         "z": rng.normal(size=(S, 6))}
    d = {"mouse": np.full(2, 7), "target": np.array([1, 2]), "animal": np.zeros(2, int),
         "n_animals": 1, "k": np.array([100, 300]), "n": np.array([1000, 1000]),
         "dose": np.array([0.5, 2.0]), "h2": np.ones((2, 2)), "t": np.zeros((2, 2)),
         "mask": np.ones((2, 2), bool), "Z": np.zeros((2, 2, 3)), "h_ref": 1.0}
    full = predict(MODELS["m3a"], s, d, n_a=20, seed=3)
    thin = predict(MODELS["m3a"], _thin(s), d, n_a=20, seed=3)
    assert np.isclose(full["joint"], thin["joint"])
    assert np.allclose(full["frac"], thin["frac"])
