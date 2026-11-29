import sys
from pathlib import Path

import numpy as np
import pytest

import fus  # noqa: F401  (fus.extract the attribute is the function; the module is below)

extract_mod = sys.modules["fus.extract"]


def _recording(n_bursts=12, n_baseline=5, seed=0):
    """Synthetic recording: a frequency axis around 2 f0 and positive random spectra."""
    freq = np.arange(1.60e6, 1.75e6, 19.07)
    spectra = np.random.default_rng(seed).uniform(1.0, 2.0, (n_bursts, freq.size))
    return extract_mod.Recording(
        path=Path("Mouse_Cntr_99_Target1.mat"), spectra=spectra, freq_axis=freq,
        sample_rate_hz=5e6, carrier_hz=837e3, prf_hz=1.0, n_baseline=n_baseline,
        harmonic_goal=None, current_harmonic_goal=None, programmed_bursts=None,
        control_gain=None, drive_voltage=None, raw=None)


def test_normalised_baseline_mean_is_one_and_cumulative_sums_it(monkeypatch):
    monkeypatch.setattr(extract_mod, "load_recording", lambda path: _recording())
    ex = extract_mod.extract("unused.mat")
    norm, cum = ex.metrics.normalised(), ex.metrics.cumulative()
    for name in ("peak_2nd", "area_2nd", "peak_wb", "area_wb"):
        assert np.mean(getattr(norm, name)[:5]) == pytest.approx(1.0)
        assert getattr(cum, name)[-1] == pytest.approx(getattr(norm, name).sum())
    assert len(ex.harmonic_window) == 41 and len(ex.wideband_window) == 121


@pytest.mark.parametrize("n_baseline", [0, 12, 20])
def test_extract_rejects_unusable_baseline_counts(monkeypatch, n_baseline):
    monkeypatch.setattr(extract_mod, "load_recording", lambda path: _recording())
    with pytest.raises(ValueError, match="n_baseline"):
        extract_mod.extract("unused.mat", n_baseline=n_baseline)
