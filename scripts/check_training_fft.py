"""Were the training spectra made by the FFT that NewScopeTool runs on the lab's scope? (assumption A2)

Every training recording was acquired with ``niscope.Scope = 'PicoScope3403Dn'``, ``ffttype`` 2 and
``fftaddwindow`` 1 (``results/online_dose/acquisition_settings.csv``). NewScopeTool computes that scope's
spectrum in MATLAB, ``Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m``: a periodic Hann window, an FFT
zero-padded to the next power of two, divided by the record length, times sqrt(2), one-sided, ``abs``
for ``ffttype`` 2. This recomputes each stored spectrum (``data.niscope.ff(k).data0``) from its stored
waveform (``data.niscope.wf(k).data0``, volts; the scope code works in mV, hence a factor 1000) and
reports how far they differ, over every burst, zero-volt ones included.

    .venv/bin/python scripts/check_training_fft.py     # ~1 min per recording (reads the zip)

Writes ``results/online_dose/training_fft_check.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.signal

from fus import archive

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/online_dose/training_fft_check.csv"
# first and last mouse, and the two external-test mice: (mouse, recording)
PICKS = [(1, "Target1"), (7, "Target1"), (8, "Target1"), (24, "Target6")]
F0 = 837e3
HALF = 20


def pico_spectrum(wf_volts: np.ndarray) -> np.ndarray:
    """``MyniScopeReadFFTnew.m`` (PicoScope3403Dn), ``ffttype`` 2, on a waveform in mV."""
    x = np.asarray(wf_volts, float).ravel() * 1e3
    n = x.size
    nfft = 1 << int(np.ceil(np.log2(n)))
    y = np.fft.fft(scipy.signal.get_window("hann", n, fftbins=True) * x, nfft) / n
    return np.abs(np.sqrt(2) * y[: nfft // 2])


def main() -> None:
    rows = []
    for mouse, rec in PICKS:
        m = archive.find(mouse, rec)
        with archive.local_path(m) as p:
            data = scipy.io.loadmat(p, struct_as_record=False, squeeze_me=True, variable_names=["data"])["data"]
        ns = data.niscope
        wf, ff = np.atleast_1d(ns.wf), np.atleast_1d(ns.ff)
        n = min(wf.size, ff.size)
        fs = float(ns.SampleRate)
        worst_all, worst_win, n_ok = 0.0, 0.0, 0
        for k in range(n):
            got = np.asarray(ff[k].data0, float).ravel()
            want = pico_spectrum(wf[k].data0)
            if got.size != want.size or not np.isfinite(got).all():
                continue
            df = fs / (2 * want.size)
            i0 = int(round(2 * F0 / df))
            w = slice(i0 - HALF, i0 + HALF + 1)
            scale = np.maximum(np.abs(got), np.finfo(float).tiny)
            worst_all = max(worst_all, float(np.median(np.abs(got - want) / scale)))
            worst_win = max(worst_win, float(np.max(np.abs(got[w] - want[w]) / scale[w])))
            n_ok += 1
        rows.append(dict(mouse=mouse, recording=rec, scope=str(ns.Scope), sample_rate_hz=fs,
                         num_samples=int(ns.NumSamples), ffttype=int(ns.ffttype), fftaddwindow=int(ns.fftaddwindow),
                         n_bursts=n, n_compared=n_ok, df_hz=fs / (2 * pico_spectrum(wf[0].data0).size),
                         max_median_rel_diff=worst_all, max_rel_diff_2nd_harmonic_window=worst_win))
        print(rows[-1])
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(f"wrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
