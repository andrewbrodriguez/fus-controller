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
* :class:`SessionEngine`: what NewScopeTool can do. It acquires zero-volt bursts only for the first
  target of each SONICATE press, and the controller zeroes ``NMPREs`` again before every later
  target, so the engine keeps the latest baseline and gives each target the one current when it
  started. Stage 0 (``scripts/dose_parity_check.py``) measures how far the two differ.

**Prediction** is a table lookup: ``matlab/delivery_models.json`` (written by
``scripts/export_delivery_models.py``) holds predictive quantiles of the GFP+ fraction on a
log-dose grid, so neither language samples anything. BubbleBeat (exploratory, the file's first and
default model) is looked up on a grid of its linear predictor instead: ``beta0 + beta1 * log(dose)``
plus the level and sync terms of :mod:`fus.bubble`, passed in as ``shift``.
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
from fus.modelfile import require_valid

ROOT = Path(__file__).resolve().parents[2]
MODELS_JSON = ROOT / "matlab" / "delivery_models.json"

#: Zero-volt bursts every training recording starts with (``DummyBursts``; 5 in all 145 files).
N_BASELINE_TRAIN = 5
#: Fewest valid baseline bursts the live engine accepts.
MIN_BASELINE = 3
NEGATIVE_BASELINE = ("zero-volt spectra have negative 2nd-harmonic sums: dB, not linear amplitude? "
                     "(niscope.ffttype must be 2)")  # SessionEngine.err; matlab/dose_update.m has the same text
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
    B: float = math.nan  # the baseline this target's dose is divided by, fixed at its first burst
    nb: int = 0  # zero-volt bursts behind B
    first: float = math.nan  # window sum of its first burst: tells unchanged columns apart in a rebuild
    start: float = math.nan  # parameters.StartTime of its firing: tells a replay with identical spectra apart

    def clear(self) -> None:
        self.sum_area, self.n, self.skipped, self.last_burst = 0.0, 0, 0, 0.0
        self.B, self.nb, self.first, self.start = math.nan, 0, math.nan, math.nan


def dose_f0(P: Mapping[str, Any]) -> float:
    """The carrier the dose window is centred on: ``NMDoseF0`` when it is a positive number, else ``f_0``.

    The training files stored the first AWG's frequency as f_0; the lab's two-AWG Controller Scripts store the mean of
    the two (F and F + 31 Hz), which moves the window 2 bins. ``NMDoseF0 = AWG.AWG1.Frequency`` puts it back. The
    MATLAB twin is ``dose_update('f0', P)``.
    """
    v = P.get("NMDoseF0")
    if v is not None and np.size(v) == 1:
        try:
            x = float(np.asarray(v, dtype=float).ravel()[0])
        except (TypeError, ValueError):
            x = math.nan
        if math.isfinite(x) and x > 0:
            return x
    return float(P["f_0"])


def _start(P: Mapping[str, Any], k: int) -> float:
    """When the controller started target ``k``'s current firing (``StartTime[k-1]`` = now as its timer starts, 0
    before): tells the same firing processed again from a new one with identical spectra. nan when unknown."""
    v = P.get("StartTime")
    if v is None:
        return math.nan
    a = np.asarray(v, dtype=float).ravel()
    if a.size < k or not np.isfinite(a[k - 1]) or a[k - 1] <= 0:
        return math.nan
    return float(a[k - 1])


def _current(P: Mapping[str, Any], k: int) -> bool:
    """Whether the per-target fields ScopeTool_Decider_Dose stored for target ``k`` (``NMDoseBaseline``, ``NMDoseBaselineN``,
    ``NMDoseStopBurst``, its ``NMDose`` columns) belong to the firing the controller has now. The decider stamps them with
    that firing's ``StartTime`` (``NMDoseStart``); fields left from an earlier firing, or from before another decider was
    selected (the controller's Initialize sets the plain one back), carry another stamp. True when it cannot be told: no
    ``NMDoseStart`` (a session stored before the stamp existed) or ``StartTime`` unknown."""
    st = _start(P, k)
    stamp = P.get("NMDoseStart")
    if math.isnan(st) or stamp is None:
        return True
    a = np.asarray(stamp, dtype=float).ravel()
    return bool(a.size >= k and a[k - 1] == st)


def _record(P: Mapping[str, Any], k: int) -> tuple[float, int]:
    """The baseline ScopeTool_Decider_Dose recorded for target ``k`` (``NMDoseBaseline``), if usable and current."""
    rec = P.get("NMDoseBaseline")
    if rec is None:
        return math.nan, 0
    r = np.asarray(rec, float).ravel()
    if r.size < k or not _usable(float(r[k - 1])) or not _current(P, k):
        return math.nan, 0
    nb = 0
    nrec = P.get("NMDoseBaselineN")
    if nrec is not None:
        nn = np.asarray(nrec, float).ravel()
        if nn.size >= k:
            nb = int(nn[k - 1])
    return float(r[k - 1]), nb


def _records(P: Mapping[str, Any]) -> tuple[bool, int]:
    """Whether the decider recorded any usable baseline, and the largest burst count behind one."""
    rec = P.get("NMDoseBaseline")
    if rec is None:
        return False, 0
    r = np.asarray(rec, float).ravel()
    good = np.isfinite(r) & (r > 0)
    for k in np.flatnonzero(good):
        good[k] = _current(P, int(k) + 1)
    if not good.any():
        return False, 0
    nb = 0
    nrec = P.get("NMDoseBaselineN")
    if nrec is not None:
        nn = np.asarray(nrec, float).ravel()
        if nn.size == r.size:
            nb = int(nn[good].max())
    return True, nb


class SessionEngine:
    """The live algorithm (NewScopeTool semantics), driven from ``parameters``-style arrays.

    ``P`` is a mapping with the NewScopeTool fields the tool reads: ``NMs`` (bins by bursts, filled
    left to right as ``bigindex`` grows), ``NMPREs`` and ``NMpresonication_N`` (zero-volt bursts,
    valid only during the first target), ``f``, ``f_0``, ``Sub_Sonication_Index`` and
    ``Burst_Number`` (one entry per burst column). Nothing in ``P`` is modified.

    ``update(P, big)`` catches up on columns ``last_big .. big`` (0-based), so a skipped call loses
    nothing.

    Baselines (``matlab/dose_update.m`` does the same): the controller zeroes ``NMPREs`` before every
    target and records zero-volt bursts only for the first target of each SONICATE press. ``B`` is the
    latest usable ``NMPREs``; each target's own baseline is fixed when its first burst is processed: the
    decider's record for it (``NMDoseBaseline``) if there is one, else ``B``. A later, different
    ``NMPREs`` applies to the targets that start after it and never changes one that has started. A
    target fired again (``Burst_Number`` restarts with a different first burst) starts over and takes the
    baseline current then. New zero-volt bursts are in ``NMPREs`` only while the first target of a press
    runs, so a call that finds them gives them to that target only; another target first seen in the same
    call (a catch-up) was fired before them and gets the baseline before them, or none: no dose rather
    than a wrong one. With no ``B`` and no record the columns wait. If ``big`` falls below what was
    already processed (a re-run or a new run), all the columns are processed again: up to ``big``, and the
    other targets' later columns (the controller clears only the fired target's block; a new run clears
    them all). A target whose first burst is unchanged keeps its baseline.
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
        self.prev: dict[int, tuple[float, int, float, float]] = {}  # (B, nb, first burst's sum, StartTime) before the index went back
        self.err = ""  # why the engine cannot produce a dose (empty: nothing wrong)
        # this call: did NMPREs bring a new baseline, the one before it, and the target at column `big`
        self._fresh, self._B0, self._nb0, self._cur = False, math.nan, 0, -1

    # -- state ---------------------------------------------------------
    def reset(self, keep_baseline: bool = True) -> None:
        if not keep_baseline:
            self.B, self.n_baseline = math.nan, 0
            self.prev = {}
        self.last_big = 0
        self.ssn = {}

    def _window(self, P: Mapping[str, Any]) -> np.ndarray | None:
        f0 = dose_f0(P)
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
        """``(B, n)`` from the zero-volt bursts ``NMPREs`` holds right now; None if fewer than ``min_baseline``.

        Negative window sums, which a linear amplitude spectrum cannot give (a dB one does), set ``err``.
        """
        n = int(P.get("NMpresonication_N", 0) or 0)
        pre = np.asarray(P["NMPREs"], float)
        n = min(n, pre.shape[1])
        if n < self.min_baseline:
            return None
        areas = pre[w, :n].sum(axis=0)
        if (areas < 0).any():
            self.err = NEGATIVE_BASELINE
        elif self.err == NEGATIVE_BASELINE:
            self.err = ""
        good = np.isfinite(areas) & (areas > 0)
        if good.sum() < self.min_baseline:
            return None
        return float(areas[good].mean()), int(good.sum())

    def capture_baseline(self, P: Mapping[str, Any]) -> bool:
        """Keep ``B``, the latest usable zero-volt bursts, current. True once there is something to divide by.

        A *different* usable baseline in ``NMPREs`` replaces ``B`` for the targets that start after it; the
        targets already started keep theirs. The decider's per-target records count too.
        """
        w = self._window(P)
        if w is None:
            return False
        got = self._baseline_now(P, w)
        self._fresh, self._B0, self._nb0 = False, self.B, self.n_baseline
        if got is not None:
            b, nb = got
            if not _usable(self.B) or abs(b - self.B) > 1e-9 * self.B:
                self.B, self.n_baseline = b, nb
                self._fresh = True
        if _usable(self.B):
            return True
        rec, nrec = _records(P)
        if rec:
            self.n_baseline = max(self.n_baseline, nrec)
        return rec

    def _fix_baseline(self, P: Mapping[str, Any], k: int, st: _Ssn, area: float) -> None:
        """A target's first burst: fix the baseline its dose is divided by.

        The same first burst of the same firing as before (the same columns processed again) keeps the baseline it
        had; a new firing (the target fired again, or recorded data replayed with identical spectra) does not.
        """
        prev = self.prev.get(k)
        start = _start(P, k)
        if (prev is not None and _usable(area) and _usable(prev[0]) and prev[2] == area
                and (math.isnan(prev[3]) or math.isnan(start) or prev[3] == start)):
            st.B, st.nb = prev[0], prev[1]
        else:
            rb, rn = _record(P, k)
            if _usable(rb):
                st.B, st.nb = rb, rn  # what the decider recorded for this target
            elif self._fresh and k != self._cur:
                st.B, st.nb = self._B0, self._nb0  # fired before the zero-volt bursts this call found
            else:
                st.B, st.nb = self.B, self.n_baseline  # the latest zero-volt bursts (nan if none)
        st.first, st.start = area, start

    # -- per-burst -----------------------------------------------------
    def update(self, P: Mapping[str, Any], big: int) -> None:
        if not self.capture_baseline(P):
            return
        w = self.window
        assert w is not None
        nms = np.asarray(P["NMs"], float)
        ssn_col = np.asarray(P["Sub_Sonication_Index"], float).ravel()
        bn_col = np.asarray(P["Burst_Number"], float).ravel()
        n_col = int(min(nms.shape[1], ssn_col.size, bn_col.size))
        big = int(min(big, n_col))
        at_big = ssn_col[big - 1] if big >= 1 else math.nan
        self._cur = int(round(at_big)) if math.isfinite(at_big) else -1
        rebuild = big < self.last_big
        if rebuild:  # a target was run again, or a new run began: process the columns again
            self.prev.update({k: (st.B, st.nb, st.first, st.start) for k, st in self.ssn.items() if st.n > 0})
            self.reset(keep_baseline=True)
        for j in range(self.last_big, big):
            self._column(P, nms, ssn_col, bn_col, w, j)
        self.last_big = big
        if rebuild:
            # The controller clears only the fired target's block, so the other targets' later columns still
            # hold their last firing (a new run has cleared them). The fired target's own later columns wait.
            for j in range(big, n_col):
                q = ssn_col[j]
                if math.isfinite(q) and round(q) == self._cur:
                    continue
                self._column(P, nms, ssn_col, bn_col, w, j)

    def _column(self, P: Mapping[str, Any], nms: np.ndarray, ssn_col: np.ndarray, bn_col: np.ndarray,
                w: np.ndarray, j: int) -> None:
        """One column (0-based): add its 2nd-harmonic area to its target's dose."""
        s = ssn_col[j]
        if not math.isfinite(s) or s < 1:
            return
        k = int(round(s))
        st = self.ssn.setdefault(k, _Ssn())
        area = float(np.sum(nms[w, j]))
        bn = bn_col[j]
        if math.isfinite(bn):
            if bn <= st.last_burst:  # the same target again: start it over
                if st.n > 0:
                    self.prev[k] = (st.B, st.nb, st.first, st.start)
                st.clear()
            st.last_burst = bn
        if st.n == 0:
            self._fix_baseline(P, k, st, area)
        elif not _usable(st.B):
            rb, rn = _record(P, k)  # started without a baseline: the decider's record, once there is one
            if _usable(rb):
                st.B, st.nb = rb, rn
        st.n += 1
        if _usable(area):
            st.sum_area += area
        else:
            st.skipped += 1

    # -- readout -------------------------------------------------------
    def dose(self, ssn: int) -> float:
        st = self.ssn.get(int(ssn))
        if st is None or st.n == 0 or not _usable(st.B):
            return math.nan
        return (self.offset + st.sum_area / st.B) / DOSE_SCALE

    def baseline(self, ssn: int) -> tuple[float, int]:
        """The baseline target ``ssn``'s dose is divided by, and the zero-volt bursts behind it."""
        st = self.ssn.get(int(ssn))
        return (math.nan, 0) if st is None else (st.B, st.nb)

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
    fft_type: int | None = None  # NewScopeTool's niscope.ffttype when known: 2 linear amplitude, 1 dB, 3 phase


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
    if s.fft_type is not None and s.fft_type != 2:
        problems.append(f"spectra are not linear amplitude (niscope.ffttype {s.fft_type:g}; 2 is linear, 1 dB)")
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
    status: str  # ok | below_range | above_range | no_dose | not_validated | out_of_range (BubbleBeat's features)
    q: tuple[float, float, float, float, float] | None = None  # fractions: q05 q25 q50 q75 q95
    eta: float = math.nan  # BubbleBeat: the linear predictor looked up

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
        self.default = self.names[0]  # the readout's default: the first model in the file
        self.sha256 = ""
        self._tables = {m: np.asarray(v["table"], float) for m, v in self.doc["models"].items()}
        self._kind = {m: str(v.get("kind", "dose")) for m, v in self.doc["models"].items()}
        self._eta = {m: np.asarray(v["eta_grid"], float) for m, v in self.doc["models"].items() if self._kind[m] == "eta"}

    def kind(self, model: str) -> str:
        """``dose`` (a table over log dose) or ``eta`` (BubbleBeat: a table over its linear predictor)."""
        return self._kind[model]

    def spec(self, model: str):
        """The model's :class:`fus.bubble.BubbleSpec` (``eta`` models only)."""
        from fus.bubble import BubbleSpec
        return BubbleSpec.from_model(self.doc["models"][model])

    @classmethod
    def load(cls, path: str | Path = MODELS_JSON) -> "DeliveryModels":
        raw = Path(path).read_bytes()
        doc = json.loads(raw)
        require_valid(doc, Path(path).name)   # the rules matlab/load_delivery_models.m applies (src/fus/modelfile.py)
        self = cls(doc)
        self.sha256 = hashlib.sha256(raw).hexdigest()
        return self

    def predict(self, model: str, dose: float, shift: float | None = None, in_range: bool = True) -> Prediction:
        """The predicted GFP+ fraction at ``dose``. For BubbleBeat also ``shift`` (level + sync, from
        :func:`fus.bubble.features`) and ``in_range``; the MATLAB twin is ``predict_bubble_core``."""
        if model not in self._tables:
            raise KeyError(f"unknown model {model!r}; have {self.names}")
        if self._kind[model] == "eta":
            return self._predict_eta(model, dose, shift, in_range)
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

    def _predict_eta(self, model: str, dose: float, shift: float | None, in_range: bool) -> Prediction:
        if shift is None:
            raise ValueError(f"{model} needs its features: pass shift and in_range (fus.bubble.features)")
        if dose is None or not math.isfinite(dose) or dose <= 0:
            return Prediction(model, math.nan, "no_dose")
        m = self.doc["models"][model]
        lo, hi = (float(v) for v in m["dose_range"])
        if dose < lo:
            return Prediction(model, dose, "below_range")
        if dose > hi:
            return Prediction(model, dose, "above_range")
        c = m["coefficients"]
        eta = float(c["beta0"]) + float(c["beta1"]) * math.log(dose) + float(shift)
        g = self._eta[model]
        if not in_range or not math.isfinite(eta) or eta < g[0] or eta > g[-1]:
            return Prediction(model, dose, "out_of_range", eta=eta)
        tab = self._tables[model]
        q = tuple(float(np.interp(eta, g, tab[:, k])) for k in range(tab.shape[1]))
        return Prediction(model, dose, "ok", q, eta=eta)  # type: ignore[arg-type]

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
                "out_of_range": "outside the range the model was fit on (harmonic/wideband terms)",
                "no_dose": "no dose yet"}[p.status]
    q = p.percent()
    assert q is not None
    return (f"{_fmt(q[2])}% GFP+  (50%: {_fmt(q[1])}-{_fmt(q[3])}%, "
            f"90%: {_fmt(q[0])}-{_fmt(q[4])}%)")
