"""Per-burst band energies from the raw waveforms.

Each recording stores the received time-domain waveform for every burst
(``data.niscope.wf[i].data0``: 150,000 samples at 5 MHz, 30 ms). The lab's script
and :mod:`fus.extract` only use the scope's precomputed spectrum in two narrow
windows. Here every burst is re-transformed and integrated over the bands that
carry distinct physics:

========  ===============  =============================================
band      frequency        what it indicates
========  ===============  =============================================
``f0``    837 kHz          received drive (transmission through skull)
``h2``    2 f0             stable, nonlinear bubble oscillation
``sub``   f0 / 2           subharmonic: stronger, period-doubled oscillation
``ultra`` 3 f0/2, 5 f0/2   ultraharmonics: as above
``bb``    between lines    broadband: inertial cavitation (bubble collapse)
========  ===============  =============================================

Each band's per-burst energy is divided by its mean over the zero-drive
baseline bursts (the receiver's noise floor), as :mod:`fus.extract` does for the
harmonic. :func:`burst_bands` is what ``burst_ml/bml/cache.py`` caches per burst.

The target-level feature screen that used to live here (``FEATURES`` and
``target_features``) was removed on 2026-11-29 together with its script; see the git
tag ``pre-simplification-2026-11-29`` and ``results/acoustic_features/``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: Half-width of each harmonic line's integration band. The line is a few bins
#: wide at 33 Hz resolution; AWG2 runs 31 Hz above AWG1, so both sit inside.
LINE_HALF_WIDTH_HZ = 500.0

#: Broadband is everything in this range that is at least this far from any
#: multiple of f0/2, so no harmonic or its skirt leaks in.
BROADBAND_RANGE_HZ = (0.3e6, 2.4e6)
BROADBAND_CLEARANCE_HZ = 20e3


@dataclass
class BurstBands:
    """Per-burst band energies for one recording, sonicating bursts only."""

    f0: np.ndarray
    h2: np.ndarray
    sub: np.ndarray
    ultra: np.ndarray
    bb: np.ndarray
    voltage: np.ndarray


def _masks(freqs: np.ndarray, f0: float) -> dict[str, np.ndarray]:
    def line(mult: float) -> np.ndarray:
        return np.abs(freqs - mult * f0) <= LINE_HALF_WIDTH_HZ

    halves = np.arange(1, int(freqs[-1] / (f0 / 2)) + 2) * f0 / 2
    clear = np.min(np.abs(freqs[:, None] - halves[None, :]), axis=1) > BROADBAND_CLEARANCE_HZ
    lo, hi = BROADBAND_RANGE_HZ
    return {"f0": line(1), "h2": line(2), "sub": line(0.5),
            "ultra": line(1.5) | line(2.5), "bb": clear & (freqs >= lo) & (freqs <= hi)}


def burst_bands(rec) -> BurstBands:
    """Band energies per sonicating burst, as fold over the zero-drive baseline bursts."""
    wf = [np.asarray(b.data0, dtype=float) for b in np.atleast_1d(rec.raw.niscope.wf)]
    n = min(len(w) for w in wf)
    x = np.vstack([w[:n] for w in wf])
    x -= x.mean(axis=1, keepdims=True)
    power = np.abs(np.fft.rfft(x * np.hanning(n), axis=1)) ** 2
    freqs = np.fft.rfftfreq(n, 1.0 / rec.sample_rate_hz)
    bands = {k: power[:, m].sum(axis=1) for k, m in _masks(freqs, rec.carrier_hz).items()}
    nb = rec.n_baseline
    folds = {k: v[nb:] / v[:nb].mean() for k, v in bands.items()}
    volt = rec.drive_voltage[nb:, 0] if rec.drive_voltage is not None else np.full(len(wf) - nb, np.nan)
    return BurstBands(voltage=volt, **folds)
