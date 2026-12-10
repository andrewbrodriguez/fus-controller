"""Causal, per-burst dose and delivery readout for the lab's NewScopeTool.

The Python reference for ``docs/newscopetool-integration/``. The MATLAB tool in ``matlab/``
(``dose_update.m``, ``predict_delivery_core.m``) implements the same arithmetic and is held to
this module by ``matlab/verify_parity.m`` and ``tests/test_online_dose.py``.

**Dose** (``integration-spec.md`` section 2) is what the models were fit on, ``cum_2nd_harmonic_xlsx``
in :mod:`fus.extract`: for one recording, ``A_j`` is the sum of the linear magnitude spectrum over
the 41-bin window around ``2 * f0``, ``B`` the mean of ``A_j`` over the first ``n_baseline`` (zero-volt)
bursts, and ``dose = (sum over ALL bursts of A_j / B) / 1e4 = (n_baseline + sum over the
sonicating bursts of A_j / B) / 1e4``. No logarithm, no clipping, no time integral.

Two baseline conventions:

* :class:`RunDose`: the training definition. Every recording carries its own first five bursts.
* :class:`SessionEngine`: what NewScopeTool can do. It acquires zero-volt bursts once, before the
  first target, and the controller zeroes ``NMPREs`` again before every later target, so the
  engine captures ``B`` once and keeps it. Stage 0 (``scripts/dose_parity_check.py``) measures how
  far the two differ.

**Prediction** is a table lookup: ``matlab/delivery_models.json`` (written by
``scripts/export_delivery_models.py``) holds predictive quantiles of the GFP+ fraction on a
log-dose grid, so neither language samples anything.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from fus.extract import HARMONIC_HALF_WIN_BINS, XLSX_HARMONIC_SCALE

ROOT = Path(__file__).resolve().parents[2]
MODELS_JSON = ROOT / "matlab" / "delivery_models.json"

#: Zero-volt bursts every training recording starts with (``DummyBursts``; 5 in all 145 files).
N_BASELINE_TRAIN = 5
#: Fewest valid baseline bursts the live engine accepts.
MIN_BASELINE = 3
QUANTILE_LEVELS = (0.05, 0.25, 0.50, 0.75, 0.95)
HALF_WINDOW_BINS = HARMONIC_HALF_WIN_BINS
DOSE_SCALE = XLSX_HARMONIC_SCALE


# ---------------------------------------------------------------------------
# Dose
# ---------------------------------------------------------------------------


def window_indices(f: np.ndarray, f0_hz: float, half: int = HALF_WINDOW_BINS) -> np.ndarray:
    """Indices of the ``2 * half + 1`` bins centred on the bin nearest ``2 * f0``.

    The MATLAB twin is ``[~,i0] = min(abs(f - 2*f_0)); W = (i0-half):(i0+half);``.
    """
    f = np.asarray(f, float)
    i0 = int(np.argmin(np.abs(f - 2.0 * f0_hz)))
    if i0 - half < 0 or i0 + half >= f.size:
        raise ValueError("the 2nd-harmonic window runs off the frequency axis")
    return np.arange(i0 - half, i0 + half + 1)


def band_area(band: np.ndarray) -> float:
    """Sum of the linear magnitudes in the window (the bin width cancels in ``A_j / B``)."""
    return float(np.sum(np.asarray(band, float)))


def _usable(area: float) -> bool:
    return math.isfinite(area) and area > 0.0


@dataclass
class RunDose:
    """The training definition for one recording, fed burst by burst.

    The first ``n_baseline`` bursts set ``B``; after that every burst adds ``A_j / B``. A burst
    whose window sum is NaN or not positive is skipped and counted. The dose is ``nan`` until the
    baseline exists. With the file's own baseline and no skipped burst, ``dose`` after the last
    burst equals ``extract(...).to_dict()["cum_2nd_harmonic_xlsx"]``.
    """

    n_baseline: int = N_BASELINE_TRAIN
    baseline: float | None = None  # preset B (a session-level baseline); then no burst is baseline
    offset: float | None = None  # constant added to the sum; defaults to the baseline bursts seen
    n_seen: int = 0
    n_skipped: int = 0
    sum_area: float = 0.0
    _base: list = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.baseline is not None:
            self.n_baseline = 0

    @property
    def B(self) -> float:
        if self.baseline is not None:
            return float(self.baseline)
        return float(np.mean(self._base)) if len(self._base) >= 1 else math.nan

    @property
    def in_baseline(self) -> bool:
        return self.baseline is None and self.n_seen < self.n_baseline

    def add(self, band: np.ndarray) -> float:
        """Feed one burst's window values; returns the dose so far (``nan`` while in baseline)."""
        area = band_area(band)
        was_baseline = self.in_baseline
        self.n_seen += 1
        if was_baseline:
            if _usable(area):
                self._base.append(area)
            else:
                self.n_skipped += 1
        elif _usable(area):
            self.sum_area += area
        else:
            self.n_skipped += 1
        return self.dose

    @property
    def dose(self) -> float:
        b = self.B
        if self.in_baseline or not _usable(b):
            return math.nan
        offset = self.offset if self.offset is not None else float(len(self._base))
        return (offset + self.sum_area / b) / DOSE_SCALE


def recording_dose(spectra: np.ndarray, freq_axis: np.ndarray, f0_hz: float,
                   n_baseline: int = N_BASELINE_TRAIN, half: int = HALF_WINDOW_BINS,
                   baseline: float | None = None) -> float:
    """Dose of a whole recording through :class:`RunDose` (what Stage 0 compares with ``extract``)."""
    w = window_indices(freq_axis, f0_hz, half)
    run = RunDose(n_baseline=n_baseline, baseline=baseline,
                  offset=float(N_BASELINE_TRAIN) if baseline is not None else None)
    start = 0 if baseline is None else n_baseline
    for k in range(start, spectra.shape[0]):
        run.add(spectra[k, w])
    return run.dose


@dataclass
class _Ssn:
    sum_area: float = 0.0
    n: int = 0
    skipped: int = 0
    last_burst: float = 0.0

    def clear(self) -> None:
        self.sum_area, self.n, self.skipped, self.last_burst = 0.0, 0, 0, 0.0


class SessionEngine:
    """The live algorithm (NewScopeTool semantics), driven from ``parameters``-style arrays.

    ``P`` is a mapping with the NewScopeTool fields the tool reads: ``NMs`` (bins by bursts, filled
    left to right as ``bigindex`` grows), ``NMPREs`` and ``NMpresonication_N`` (zero-volt bursts,
    valid only during the first target), ``f``, ``f_0``, ``Sub_Sonication_Index`` and
    ``Burst_Number`` (one entry per burst column). Nothing in ``P`` is modified.

    ``update(P, big)`` catches up on columns ``last_big .. big`` (0-based), so a skipped call loses
    nothing. If ``big`` falls below what was already processed (a target was re-run), everything
    except the baseline is rebuilt from the columns. ``B`` is captured once, as soon as enough
    baseline bursts exist, and never re-derived: the controller zeroes ``NMPREs`` before the next
    target.
    """

    def __init__(self, half: int = HALF_WINDOW_BINS, offset: float = N_BASELINE_TRAIN,
                 min_baseline: int = MIN_BASELINE) -> None:
        self.half, self.offset, self.min_baseline = half, float(offset), min_baseline
        self.B = math.nan
        self.n_baseline = 0
        self.f0_used = math.nan
        self.window: np.ndarray | None = None
        self.last_big = 0
        self.ssn: dict[int, _Ssn] = {}
        self.err = ""  # why the engine cannot produce a dose (empty: nothing wrong)

    # -- state ---------------------------------------------------------
    def reset(self, keep_baseline: bool = True) -> None:
        if not keep_baseline:
            self.B, self.n_baseline = math.nan, 0
        self.last_big = 0
        self.ssn = {}

    def _window(self, P: Mapping[str, Any]) -> np.ndarray | None:
        f0 = float(P["f_0"])
        if self.window is None or f0 != self.f0_used:
            try:
                self.window = window_indices(np.asarray(P["f"], float), f0, self.half)
            except ValueError as e:
                self.window, self.err = None, str(e)
                return None
            self.f0_used, self.err = f0, ""
            self.reset(keep_baseline=False)  # a changed carrier invalidates everything
        return self.window

    def _baseline_now(self, P: Mapping[str, Any], w: np.ndarray) -> tuple[float, int] | None:
        """``(B, n)`` from the zero-volt bursts ``NMPREs`` holds right now; None if fewer than ``min_baseline``."""
        n = int(P.get("NMpresonication_N", 0) or 0)
        pre = np.asarray(P["NMPREs"], float)
        n = min(n, pre.shape[1])
        if n < self.min_baseline:
            return None
        areas = pre[w, :n].sum(axis=0)
        good = np.isfinite(areas) & (areas > 0)
        if good.sum() < self.min_baseline:
            return None
        return float(areas[good].mean()), int(good.sum())

    def capture_baseline(self, P: Mapping[str, Any]) -> bool:
        """Keep ``B`` current. True once a usable baseline is held.

        ``NMPREs`` carries the zero-volt bursts during the first target only, so ``B`` is kept after that.
        A *different* usable baseline in ``NMPREs`` (a new run) replaces it and restarts everything.
        """
        w = self._window(P)
        if w is None:
            return False
        got = self._baseline_now(P, w)
        if got is not None:
            b, nb = got
            if not _usable(self.B) or abs(b - self.B) > 1e-9 * self.B:
                self.reset(keep_baseline=False)
                self.B, self.n_baseline = b, nb
        return _usable(self.B)

    # -- per-burst -----------------------------------------------------
    def update(self, P: Mapping[str, Any], big: int) -> None:
        if not self.capture_baseline(P):
            return
        w = self.window
        assert w is not None
        nms = np.asarray(P["NMs"], float)
        ssn_col = np.asarray(P["Sub_Sonication_Index"], float).ravel()
        bn_col = np.asarray(P["Burst_Number"], float).ravel()
        big = int(min(big, nms.shape[1], ssn_col.size, bn_col.size))
        if big < self.last_big:
            self.reset(keep_baseline=True)
        for j in range(self.last_big, big):
            s = ssn_col[j]
            if not math.isfinite(s) or s < 1:
                continue
            st = self.ssn.setdefault(int(round(s)), _Ssn())
            bn = bn_col[j]
            if math.isfinite(bn):
                if bn <= st.last_burst:  # the same target again: start it over
                    st.clear()
                st.last_burst = bn
            area = float(np.sum(nms[w, j]))
            st.n += 1
            if _usable(area):
                st.sum_area += area
            else:
                st.skipped += 1
        self.last_big = big

    # -- readout -------------------------------------------------------
    def dose(self, ssn: int) -> float:
        st = self.ssn.get(int(ssn))
        if st is None or not _usable(self.B):
            return math.nan
        return (self.offset + st.sum_area / self.B) / DOSE_SCALE

    def n_bursts(self, ssn: int) -> int:
        st = self.ssn.get(int(ssn))
        return 0 if st is None else st.n

    def n_skipped(self, ssn: int) -> int:
        st = self.ssn.get(int(ssn))
        return 0 if st is None else st.skipped

    @property
    def targets(self) -> list[int]:
        return sorted(self.ssn)


# ---------------------------------------------------------------------------
# Settings guard
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Settings:
    f0_hz: float
    df_hz: float
    n_baseline: int
    interleave_low: float = 0.0


def check_settings(s: Settings, requires: Mapping[str, Any]) -> list[str]:
    """Reasons the dose is not validated for these acquisition settings (empty list: fine)."""
    problems = []
    f0, tol = float(requires["f0_hz"]), float(requires["f0_rel_tol"])
    if not (abs(s.f0_hz - f0) <= tol * f0):
        problems.append(f"carrier {s.f0_hz / 1e3:.1f} kHz is not {f0 / 1e3:.0f} kHz (+/-{tol:.0%})")
    df, tol = float(requires["df_hz"]), float(requires["df_rel_tol"])
    if not (abs(s.df_hz - df) <= tol * df):
        problems.append(f"bin width {s.df_hz:.2f} Hz is not {df:.2f} Hz (+/-{tol:.0%})")
    if s.n_baseline < int(requires["min_baseline_bursts"]):
        problems.append(f"only {s.n_baseline} zero-volt baseline bursts "
                        f"(need {int(requires['min_baseline_bursts'])})")
    if s.interleave_low != float(requires["interleave_low"]):
        problems.append("interleaved low-voltage bursts are on")
    return problems


# ---------------------------------------------------------------------------
# Prediction
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Prediction:
    model: str
    dose: float
    status: str  # ok | below_range | above_range | no_dose | not_validated
    q: tuple[float, float, float, float, float] | None = None  # fractions: q05 q25 q50 q75 q95

    @property
    def ok(self) -> bool:
        return self.status == "ok"

    def percent(self) -> tuple[float, ...] | None:
        return None if self.q is None else tuple(100.0 * v for v in self.q)


@dataclass(frozen=True)
class Relative:
    """Odds of a target relative to a reference target: ``(D / D_ref) ** beta1``."""

    ratio_median: float
    ratio_lo: float  # 5th-percentile end of the beta1 interval, whichever way it falls
    ratio_hi: float


class DeliveryModels:
    """``delivery_models.json``: predictive-quantile tables and the rules around them."""

    def __init__(self, doc: Mapping[str, Any]) -> None:
        self.doc = dict(doc)
        self.requires = self.doc["requires"]
        lo, hi = self.doc["dose"]["range"]
        self.dose_range = (float(lo), float(hi))
        self.grid = np.asarray(self.doc["grid"]["log_dose"], float)
        self.names = list(self.doc["models"])
        self.sha256 = ""
        self._tables = {m: np.asarray(v["table"], float) for m, v in self.doc["models"].items()}

    @classmethod
    def load(cls, path: str | Path = MODELS_JSON) -> "DeliveryModels":
        raw = Path(path).read_bytes()
        self = cls(json.loads(raw))
        self.sha256 = hashlib.sha256(raw).hexdigest()
        return self

    def predict(self, model: str, dose: float) -> Prediction:
        if model not in self._tables:
            raise KeyError(f"unknown model {model!r}; have {self.names}")
        if dose is None or not math.isfinite(dose) or dose <= 0:
            return Prediction(model, math.nan, "no_dose")
        lo, hi = self.dose_range
        if dose < lo:
            return Prediction(model, dose, "below_range")
        if dose > hi:
            return Prediction(model, dose, "above_range")
        x = math.log(dose)
        tab = self._tables[model]
        q = tuple(float(np.interp(x, self.grid, tab[:, k])) for k in range(tab.shape[1]))
        return Prediction(model, dose, "ok", q)  # type: ignore[arg-type]

    def relative(self, model: str, dose: float, dose_ref: float) -> Relative | None:
        """``(dose / dose_ref) ** beta1`` at beta1's 5th, 50th and 95th percentiles.

        Under M3a the mouse offset is shared by a mouse's targets, so it cancels. Both doses must be
        inside the training range. Not offered for M2 (no mouse offset to cancel).
        """
        if model != "M3a":
            return None
        lo, hi = self.dose_range
        if not all(math.isfinite(d) and lo <= d <= hi for d in (dose, dose_ref)):
            return None
        b05, b50, b95 = self.doc["models"][model]["slope_quantiles"]["values"]
        r = dose / dose_ref
        a, m, b = r ** b05, r ** b50, r ** b95
        return Relative(ratio_median=m, ratio_lo=min(a, b), ratio_hi=max(a, b))


def _fmt(x: float) -> str:
    return f"{x:.0f}" if x >= 9.5 else f"{x:.1f}"


def percent_text(p: Prediction) -> str:
    """"25% GFP+  (50%: 13-41%, 90%: 2.6-67%)" as the readout prints it."""
    if not p.ok:
        return {"below_range": "outside the range the models were fit on (dose too low)",
                "above_range": "outside the range the models were fit on (dose too high)",
                "not_validated": "not validated for these acquisition settings",
                "no_dose": "no dose yet"}[p.status]
    q = p.percent()
    assert q is not None
    return (f"{_fmt(q[2])}% GFP+  (50%: {_fmt(q[1])}-{_fmt(q[3])}%, "
            f"90%: {_fmt(q[0])}-{_fmt(q[4])}%)")
