"""Saved recordings replayed as a live NewScopeTool session.

Used by the readout's Stage 1 (``scripts/sim_delivery_popup.py``), Stage 2 (``matlab/``) and Stage 0
(``scripts/dose_parity_check.py``). Recordings come out of ``data/acoustic/US_Data.zip`` through
:mod:`fus.archive` (never unpacked). Reading one costs several seconds, so the few hundred numbers
the readout needs are cached per recording in ``data/processed/online_replay/`` (git-ignored).

A recording, as cached (:class:`ReplayRecording`): the 241 bins around ``2 * f0`` for every burst
(the readout needs 41; Stage 0 also tries wider windows), the 121 wideband bins, the controller's
own per-burst ``HH`` / ``WB`` / voltage series, and one number from the full spectrum of the
zero-volt bursts (the geometric-mean level ``NewScopeTool`` calls ``fdivider``, for the Stage 0 dB
comparison).

A session (:class:`ReplayStruct`): the ``parameters`` fields the readout reads, built the way
NewScopeTool holds them. ``NMs`` has only the sonicating bursts (the controller never acquires
zero-volt bursts after the first target), ``NMPREs`` the first target's baseline, and
``Sub_Sonication_Index`` counts recordings in firing order. The harmonic and wideband levels BubbleBeat
reads (``NMCavH2``, ``NMCavWB``) and the goals (``NMgoalsSSN``) are the older controller's own ``HH``,
``WB`` and goal times 20, the factor ``ConvertOldScopeToolFiles.m`` applies; the settings BubbleBeat checks
(``FreqRatios``, ``ReceiverFreq``, ``usebl``) are given the values of ``ScriptTemplate_H3.m``.
"""

from __future__ import annotations

import json
import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from fus import archive
from fus.extract import band_window, extract
from fus.online import (HALF_WINDOW_BINS, N_BASELINE_TRAIN, RunDose, SessionEngine, recording_dose,
                        window_indices)

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "data/processed/online_replay"
RECORDINGS_CSV = ROOT / "results/acoustic_eda/recordings.csv"
TRUTH_CSV = ROOT / "results/histology/slices/cumulative_dose_delivery.csv"

#: Bins each side of ``2 * f0`` kept per burst: covers the +/-2000 Hz window of ScriptTemplate.m (105 bins).
CACHE_HALF_BINS = 120
WB_CENTRE_HZ = 1_700_000.0
WB_HALF_BINS = 60
#: NewScopeTool saves 0.6 f0 .. 3.9 f0 (ConvertOldScopeToolFiles.m lines 82-83).
SHOW_LO, SHOW_HI = 0.6, 3.9
#: dB per unit of the older controller's HH / WB / goal: ConvertOldScopeToolFiles.m multiplies them by 20.
LEVEL_DB = 20.0
#: The acquisition settings of ScriptTemplate_H3.m that BubbleBeat's settings check reads.
H3_SETTINGS = {"FreqRatios": np.array([2.0, 2.0, 2.5, 1.5]), "ReceiverFreq": 1.7e6, "usebl": 0.0}

# Mouse 1's recording -> position, and the one misnamed file (scripts/sonication_eda.py).
_MOUSE1_POSITION = {"Target1": 1, "Target2": 1, "Target3": 1, "Target2_Repeat": 2,
                    "Target4": 4, "Target5": 5, "Target6": 6}
_MISNAMED = {(17, "Target5Repeat"): 6}


def recording_position(mouse: int, name: str) -> int:
    """Recording -> brain position: ``TargetN`` is position N except Mouse 1 (``data/README.md``)."""
    if (mouse, name) in _MISNAMED:
        return _MISNAMED[(mouse, name)]
    return _MOUSE1_POSITION[name] if mouse == 1 else int(name[len("Target")])


def good_bins(f: np.ndarray, f0_hz: float) -> np.ndarray:
    """``parameters.goodij`` of ``ScopeToolController('getDummys')`` (lines 680-697), as a boolean mask.

    Everything within 2.5 kHz of a half-integer multiple of the carrier, and everything at or below
    ``f0 + 2 kHz``, is excluded; ``fdivider`` is the geometric mean level of what is left.
    """
    keep = np.ones(f.size, bool)
    for r in np.arange(0.5, 10.01, 0.5) * f0_hz:
        keep &= ~((f >= r - 2500.0) & (f <= r + 2500.0))
    keep &= ~((f >= 0.0) & (f <= f0_hz + 2000.0))
    return keep


# ---------------------------------------------------------------------------
# One recording
# ---------------------------------------------------------------------------


@dataclass
class ReplayRecording:
    mouse: int
    recording: str
    position: int
    f0_hz: float
    df_hz: float
    sample_rate_hz: float
    n_freq: int
    prf_hz: float
    n_baseline: int
    n_bursts: int
    band: np.ndarray            # (n_bursts, 2 * CACHE_HALF_BINS + 1) linear magnitudes around 2 f0
    band_freq: np.ndarray
    wb_band: np.ndarray         # (n_bursts, 121) around 1.7 MHz
    volt: np.ndarray            # (n_bursts,) AWG1 voltage, NaN where not logged
    hh: np.ndarray              # the older controller's own per-burst harmonic metric
    wb_ctrl: np.ndarray         # its per-burst wideband metric
    goal_lo: float
    goal_hi: float
    goal_end_lo: float
    goal_end_hi: float
    interlock: bool
    wb_thresh: float
    fdivider_log10: float       # mean log10 of the good bins of the zero-volt bursts (Stage 0 only)
    tracktime: float
    meta: dict = field(default_factory=dict)

    @property
    def centre(self) -> int:
        return CACHE_HALF_BINS

    def window(self, half: int = HALF_WINDOW_BINS) -> np.ndarray:
        """Columns of ``band`` for the ``2 * half + 1`` bins around ``2 * f0`` (half <= 120)."""
        return np.arange(self.centre - half, self.centre + half + 1)

    def area(self, half: int = HALF_WINDOW_BINS) -> np.ndarray:
        return self.band[:, self.window(half)].sum(axis=1)

    @property
    def wb_norm(self) -> np.ndarray:
        a = self.wb_band.sum(axis=1)
        return a / a[: self.n_baseline].mean()


def _scalars(obj, prefix: str = "", depth: int = 2) -> dict:
    """Short scalar fields of a loadmat struct, for the Stage 0 settings table."""
    out: dict = {}
    for name in getattr(obj, "_fieldnames", []):
        v = getattr(obj, name)
        key = f"{prefix}{name}"
        if hasattr(v, "_fieldnames"):
            if depth > 0:
                out.update(_scalars(v, key + ".", depth - 1))
            continue
        arr = np.atleast_1d(v)
        if arr.dtype.kind in "fiub" and 0 < arr.size <= 8:
            out[key] = [float(x) for x in arr.ravel()] if arr.size > 1 else float(arr.ravel()[0])
        elif arr.dtype.kind in "US" and arr.size == 1 and len(str(arr.ravel()[0])) <= 40:
            out[key] = str(arr.ravel()[0])
    return out


def _series(last, name: str, n: int) -> np.ndarray:
    v = np.full(n, np.nan)
    got = np.asarray(getattr(last, name, np.array([])), float).ravel()
    v[: min(n, got.size)] = got[:n]
    return v


def _cache_path(member: archive.Member) -> Path:
    return CACHE / f"Mouse_{member.mouse:02d}_{member.recording}.npz"


def _save(rec: ReplayRecording, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = {k: getattr(rec, k) for k in ("band", "band_freq", "wb_band", "volt", "hh", "wb_ctrl")}
    scalars = {k: getattr(rec, k) for k in (
        "mouse", "position", "f0_hz", "df_hz", "sample_rate_hz", "n_freq", "prf_hz", "n_baseline",
        "n_bursts", "goal_lo", "goal_hi", "goal_end_lo", "goal_end_hi", "interlock", "wb_thresh",
        "fdivider_log10", "tracktime")}
    np.savez_compressed(path, recording=rec.recording, meta=json.dumps(rec.meta), **arrays, **scalars)


def _load(path: Path) -> ReplayRecording:
    z = np.load(path, allow_pickle=False)
    kw = {k: z[k] for k in ("band", "band_freq", "wb_band", "volt", "hh", "wb_ctrl")}
    num = {k: float(z[k]) for k in ("f0_hz", "df_hz", "sample_rate_hz", "prf_hz", "goal_lo", "goal_hi",
                                    "goal_end_lo", "goal_end_hi", "wb_thresh", "fdivider_log10", "tracktime")}
    ints = {k: int(z[k]) for k in ("mouse", "position", "n_freq", "n_baseline", "n_bursts")}
    return ReplayRecording(recording=str(z["recording"]), interlock=bool(z["interlock"]),
                           meta=json.loads(str(z["meta"])), **kw, **num, **ints)


def read_recording(member: archive.Member, cache: bool = True, force: bool = False) -> ReplayRecording:
    """One recording reduced to what the readout needs; cached on disk after the first read."""
    path = _cache_path(member)
    if cache and path.exists() and not force:
        return _load(path)
    with archive.local_path(member) as p, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ex = extract(p)
    r = ex.recording
    n = r.n_bursts
    f0 = r.carrier_hz
    i0 = int(np.argmin(np.abs(r.freq_axis - 2.0 * f0)))
    lo, hi = i0 - CACHE_HALF_BINS, i0 + CACHE_HALF_BINS + 1
    wb = band_window(r.freq_axis, WB_CENTRE_HZ, WB_HALF_BINS, "wideband").indices
    last = np.atleast_1d(r.raw.posx.data)[-1]
    volt = np.full(n, np.nan)
    if r.drive_voltage is not None:
        v = r.drive_voltage[:, 0]
        volt[: min(n, v.size)] = v[:n]
    goal = np.atleast_1d(r.harmonic_goal).astype(float)
    cur = np.atleast_1d(r.current_harmonic_goal).astype(float)
    show = (r.freq_axis >= SHOW_LO * f0) & (r.freq_axis <= SHOW_HI * f0)
    f_show = r.freq_axis[show]
    good = good_bins(f_show, f0)
    base = r.spectra[: r.n_baseline][:, show][:, good]
    with np.errstate(divide="ignore"):
        fdiv = float(np.mean(np.log10(base)))
    meta = {**_scalars(r.raw.niscope, "niscope."), **_scalars(r.raw.posx, "posx."),
            **_scalars(r.raw.AWG, "AWG.")}
    # Stage 0 parity, computed while the full spectra are in memory: the engine against extract().
    meta["_parity"] = {"dose_extract": float(ex.to_dict()["cum_2nd_harmonic_xlsx"]),
                       "dose_engine_raw": float(recording_dose(r.spectra, r.freq_axis, f0, r.n_baseline))}
    rec = ReplayRecording(
        mouse=member.mouse, recording=member.recording,
        position=recording_position(member.mouse, member.recording),
        f0_hz=f0, df_hz=r.df_hz, sample_rate_hz=r.sample_rate_hz, n_freq=int(r.freq_axis.size),
        prf_hz=r.prf_hz, n_baseline=r.n_baseline, n_bursts=n,
        band=np.array(r.spectra[:, lo:hi]), band_freq=np.array(r.freq_axis[lo:hi]),
        wb_band=np.array(r.spectra[:, wb]), volt=volt,
        hh=_series(last, "HH", n), wb_ctrl=_series(last, "WB", n),
        goal_lo=float(goal[0]), goal_hi=float(goal[-1]), goal_end_lo=float(cur[0]), goal_end_hi=float(cur[-1]),
        interlock=bool(r.goal_was_reduced), wb_thresh=float(getattr(r.raw.posx, "WBthresh", np.nan)),
        fdivider_log10=fdiv, tracktime=float(np.atleast_1d(r.raw.niscope.tracktime)[0]), meta=meta)
    if cache:
        _save(rec, path)
    return rec


def mouse_recordings(mouse: int) -> pd.DataFrame:
    """The mouse's recordings in firing order, from the committed per-recording table."""
    t = pd.read_csv(RECORDINGS_CSV)
    t = t[t["mouse"] == mouse].sort_values("order")
    if t.empty:
        raise KeyError(f"no recordings for mouse {mouse}")
    return t.reset_index(drop=True)


def load_mouse(mouse: int, cache: bool = True) -> list[ReplayRecording]:
    """A mouse's recordings, firing order (reads or caches each)."""
    members = {(m.mouse, m.recording): m for m in archive.recordings() if m.mouse == mouse}
    return [read_recording(members[(mouse, name)], cache=cache) for name in mouse_recordings(mouse)["recording"]]


# ---------------------------------------------------------------------------
# One session, as NewScopeTool's `parameters`
# ---------------------------------------------------------------------------


@dataclass
class ReplayStruct:
    mouse: int
    NMs: np.ndarray
    NMPREs: np.ndarray
    NMpresonication_N: int
    f: np.ndarray
    f_0: float
    Sub_Sonication_Index: np.ndarray
    Burst_Number: np.ndarray
    NMVoltageHistory: np.ndarray
    T_in_Sonication: np.ndarray
    wb_event: np.ndarray          # per burst: the controller's wideband metric crossed its threshold
    wb_ctrl: np.ndarray
    wb_norm: np.ndarray
    ssn_position: dict            # SSN -> brain position
    ssn_recording: dict
    ssn_interlock: dict           # SSN -> the older controller stepped its goal down during the run
    ssn_target_dose: dict         # SSN -> the training definition of that run's dose (own baseline)
    ssn_B_own: dict               # SSN -> that recording's own baseline (window sum), the training convention
    ssn_reference: dict           # SSN -> True for the shared 120-burst, goal 0.7-0.8 treatment
    ssn_programmed: dict          # SSN -> programmed bursts
    ssn_n_bursts: dict            # SSN -> sonicating bursts in the recording
    Cycle: float = 1.0
    interleave_low: float = 0.0
    DummyBursts: int = N_BASELINE_TRAIN
    hh_ctrl: np.ndarray = field(default_factory=lambda: np.zeros(0))  # per burst: the older controller's harmonic level
    ssn_goal: dict = field(default_factory=dict)  # SSN -> (goal_lo, goal_hi) at the start of the recording

    def levels(self) -> dict:
        """What the lab decider would have stored for BubbleBeat (NewScopeTool's units: 20 x the older controller's)."""
        goals = np.array([self.ssn_goal.get(k, (math.nan, math.nan)) for k in range(1, self.n_ssn + 1)], float)
        out = dict(NMCavH2=LEVEL_DB * self.hh_ctrl, NMCavWB=LEVEL_DB * self.wb_ctrl,
                   NMgoalsSSN=LEVEL_DB * goals.reshape(-1, 2))
        out.update(H3_SETTINGS)
        return out

    @property
    def n_ssn(self) -> int:
        return len(self.ssn_position)

    def parameters(self, big: int) -> dict:
        """The ``parameters`` view at burst ``big`` (1-based); the arrays are the full ones, as in NewScopeTool.

        NewScopeTool zeroes ``NMPREs`` before every target and fills it only for the first
        (``ScopeToolController.m`` lines 881 and 342), so here it is all zero once the first target is over.
        """
        n = self.Sub_Sonication_Index.size
        ssn = int(self.Sub_Sonication_Index[big - 1]) if 1 <= big <= n else 1
        pre = self.NMPREs if ssn <= 1 else np.zeros_like(self.NMPREs)
        out = dict(NMs=self.NMs, NMPREs=pre, NMpresonication_N=self.NMpresonication_N,
                   f=self.f, f_0=self.f_0, Sub_Sonication_Index=self.Sub_Sonication_Index,
                   Burst_Number=self.Burst_Number, bigindex=big)
        if self.hh_ctrl.size == self.Sub_Sonication_Index.size:
            out.update(self.levels())
        return out


def build_struct(recs: list[ReplayRecording], half: int = HALF_WINDOW_BINS) -> ReplayStruct:
    """Session-level baseline: the first target's zero-volt bursts, then sonicating bursts only."""
    first = recs[0]
    cols, ssn, bnum, volt, tsec, wbe, wbc, wbn, hhc = [], [], [], [], [], [], [], [], []
    ssn_position, ssn_recording, ssn_interlock, ssn_dose = {}, {}, {}, {}
    ssn_b, ssn_ref, ssn_prog, ssn_nb, ssn_goal = {}, {}, {}, {}, {}
    for k, r in enumerate(recs, start=1):
        nb = r.n_baseline
        son = slice(nb, r.n_bursts)
        cols.append(r.band[son].T)
        m = r.n_bursts - nb
        ssn += [k] * m
        bnum += list(range(1, m + 1))
        volt.append(r.volt[son])
        tsec.append(np.arange(1, m + 1) / r.prf_hz)
        wbc.append(r.wb_ctrl[son])
        hhc.append(r.hh[son])
        ssn_goal[k] = (float(r.goal_lo), float(r.goal_hi))
        wbn.append(r.wb_norm[son])
        wbe.append(r.wb_ctrl[son] > r.wb_thresh)
        ssn_position[k], ssn_recording[k], ssn_interlock[k] = r.position, r.recording, bool(r.interlock)
        ssn_dose[k] = _training_dose(r, half)
        ssn_b[k] = float(r.area(half)[:nb].mean())
        ssn_prog[k] = int(r.meta.get("posx.NBursts", 0) or 0)
        ssn_ref[k] = bool(ssn_prog[k] == 120 and (r.goal_lo, r.goal_hi) == (0.7, 0.8))
        ssn_nb[k] = int(m)
    nms = np.concatenate(cols, axis=1)
    return ReplayStruct(
        mouse=first.mouse, NMs=nms, NMPREs=first.band[: first.n_baseline].T.copy(),
        NMpresonication_N=first.n_baseline, f=first.band_freq.copy(), f_0=first.f0_hz,
        Sub_Sonication_Index=np.asarray(ssn, float), Burst_Number=np.asarray(bnum, float),
        NMVoltageHistory=np.concatenate(volt), T_in_Sonication=np.concatenate(tsec),
        wb_event=np.concatenate(wbe), wb_ctrl=np.concatenate(wbc), wb_norm=np.concatenate(wbn),
        ssn_position=ssn_position, ssn_recording=ssn_recording, ssn_interlock=ssn_interlock,
        ssn_target_dose=ssn_dose, ssn_B_own=ssn_b, ssn_reference=ssn_ref, ssn_programmed=ssn_prog,
        ssn_n_bursts=ssn_nb, DummyBursts=first.n_baseline, hh_ctrl=np.concatenate(hhc), ssn_goal=ssn_goal)


def _training_dose(r: ReplayRecording, half: int = HALF_WINDOW_BINS) -> float:
    """The recording's own-baseline dose (the training definition) through :class:`RunDose`."""
    run = RunDose(n_baseline=r.n_baseline)
    w = r.window(half)
    for k in range(r.n_bursts):
        run.add(r.band[k, w])
    return run.dose


# -- faults ---------------------------------------------------------------------------------------


def apply_faults(s: ReplayStruct, gain: float = 1.0, nan_fraction: float = 0.0, drop_fraction: float = 0.0,
                 settings: str = "ok", seed: int = 0) -> ReplayStruct:
    """Return a copy with the stress modes of the Stage 1 spec applied."""
    rng = np.random.default_rng(seed)
    t = ReplayStruct(**{k: (v.copy() if isinstance(v, np.ndarray) else (dict(v) if isinstance(v, dict) else v))
                        for k, v in s.__dict__.items()})
    if gain != 1.0:
        t.NMs = t.NMs * gain
        t.NMPREs = t.NMPREs * gain
        t.ssn_B_own = {k: v * gain for k, v in t.ssn_B_own.items()}
    if drop_fraction > 0:
        keep = rng.random(t.NMs.shape[1]) >= drop_fraction
        for name in ("NMs",):
            setattr(t, name, getattr(t, name)[:, keep])
        for name in ("Sub_Sonication_Index", "Burst_Number", "NMVoltageHistory", "T_in_Sonication",
                     "wb_event", "wb_ctrl", "wb_norm", "hh_ctrl"):
            if getattr(t, name).size == keep.size:
                setattr(t, name, getattr(t, name)[keep])
    if nan_fraction > 0:
        bad = rng.random(t.NMs.shape[1]) < nan_fraction
        t.NMs[:, bad] = np.nan
        if t.hh_ctrl.size == bad.size:  # the decider's levels of a NaN spectrum are NaN too
            t.hh_ctrl[bad] = np.nan
            t.wb_ctrl[bad] = np.nan
    if settings == "wrong-carrier":
        t.f_0 = t.f_0 * 0.5
    elif settings == "wrong-df":
        t.f = t.f[len(t.f) // 2] + (t.f - t.f[len(t.f) // 2]) * 1.5
    elif settings != "ok":
        raise ValueError(f"unknown settings mode {settings!r}")
    return t


# -- the packet stream ------------------------------------------------------------------------------

COLUMNS = ["mouse", "big", "ssn", "position", "recording", "burst", "is_baseline", "t_sec", "voltage",
           "area_h2", "baseline_B", "n_baseline_used", "h2_norm", "dose_k", "n_skipped", "wb_ctrl", "wb_norm",
           "wb_event", "wb_count", "goal_reduced"]


def packets(s: ReplayStruct, half: int = HALF_WINDOW_BINS, baseline_source: str = "session") -> pd.DataFrame:
    """One row per sonicating burst, as the live readout would see it.

    ``baseline_source="session"``: the dose NewScopeTool can compute, through :class:`SessionEngine` and the
    first target's zero-volt bursts. ``"target"``: the training convention, each recording's own baseline
    (not available live; for the A3 comparison).
    """
    if baseline_source not in ("session", "target"):
        raise ValueError("baseline_source must be 'session' or 'target'")
    eng = SessionEngine(half=half)
    n = s.NMs.shape[1]
    try:
        w = window_indices(s.f, s.f_0, half)
    except ValueError:
        w = None
    rows = []
    wb_count: dict[int, int] = {}
    own: dict[int, RunDose] = {}
    for j in range(n):
        ssn = int(s.Sub_Sonication_Index[j])
        if baseline_source == "session":
            eng.update(s.parameters(j + 1), j + 1)
            (b, nb), dose, skipped = eng.baseline(ssn), eng.dose(ssn), eng.n_skipped(ssn)
        else:
            run = own.setdefault(ssn, RunDose(baseline=s.ssn_B_own[ssn], offset=float(N_BASELINE_TRAIN)))
            if w is not None:
                run.add(s.NMs[w, j])
            b, nb, dose, skipped = run.B, s.DummyBursts, (run.dose if w is not None else math.nan), run.n_skipped
        a = float(np.sum(s.NMs[w, j])) if w is not None else math.nan
        wb_count[ssn] = wb_count.get(ssn, 0) + int(s.wb_event[j])
        rows.append(dict(
            mouse=s.mouse, big=j + 1, ssn=ssn, position=s.ssn_position[ssn], recording=s.ssn_recording[ssn],
            burst=int(s.Burst_Number[j]), is_baseline=False, t_sec=float(s.T_in_Sonication[j]),
            voltage=float(s.NMVoltageHistory[j]), area_h2=a, baseline_B=b, n_baseline_used=int(nb),
            h2_norm=a / b if np.isfinite(a) and np.isfinite(b) and b > 0 else np.nan,
            dose_k=dose, n_skipped=skipped, wb_ctrl=float(s.wb_ctrl[j]),
            wb_norm=float(s.wb_norm[j]), wb_event=bool(s.wb_event[j]), wb_count=wb_count[ssn],
            goal_reduced=s.ssn_interlock[ssn]))
    return pd.DataFrame(rows, columns=COLUMNS)


def packets_by_target(recs: list[ReplayRecording], half: int = HALF_WINDOW_BINS) -> pd.DataFrame:
    """The training definition: every recording has its own zero-volt bursts, shown as baseline rows."""
    rows, big = [], 0
    for k, r in enumerate(recs, start=1):
        run = RunDose(n_baseline=r.n_baseline)
        w = r.window(half)
        wbn = r.wb_norm
        cnt = 0
        for i in range(r.n_bursts):
            big += 1
            run.add(r.band[i, w])
            a = float(r.band[i, w].sum())
            ev = bool(r.wb_ctrl[i] > r.wb_thresh) if i >= r.n_baseline else False
            cnt += int(ev)
            rows.append(dict(
                mouse=r.mouse, big=big, ssn=k, position=r.position, recording=r.recording, burst=i + 1,
                is_baseline=i < r.n_baseline, t_sec=(i + 1) / r.prf_hz, voltage=float(r.volt[i]),
                area_h2=a, baseline_B=run.B, n_baseline_used=r.n_baseline,
                h2_norm=a / run.B if run.B > 0 else np.nan, dose_k=run.dose, n_skipped=run.n_skipped, wb_ctrl=float(r.wb_ctrl[i]), wb_norm=float(wbn[i]), wb_event=ev,
                wb_count=cnt, goal_reduced=bool(r.interlock)))
    return pd.DataFrame(rows, columns=COLUMNS)


def ground_truth(mouse: int) -> dict[int, float]:
    """Measured GFP+ fraction (pipeline B) by position, for the replay's reveal. Never fed to a model."""
    t = pd.read_csv(TRUTH_CSV)
    t = t[t["mouse"] == mouse]
    return {int(r.target): float(r.gfp_fraction) for r in t.itertuples()}


def event_demo_recordings(mouse: int | None = None) -> list[ReplayRecording]:
    """A session that ends with a recording whose older controller stepped its goal down (``interlock``).

    The first-fired recording of the same mouse comes first, because it holds the baseline; per-target doses
    do not depend on the other targets' bursts. Imaged mice first, the lowest mouse number, then the first
    interlocked recording in firing order.
    """
    t = pd.read_csv(RECORDINGS_CSV).sort_values(["mouse", "order"])
    ilk = t[t["interlock"]]
    if mouse is not None:
        ilk = ilk[ilk["mouse"] == mouse]
    if ilk.empty:
        raise KeyError("no interlocked recording" + (f" for mouse {mouse}" if mouse is not None else ""))
    pick = ilk[ilk["mouse"] <= 8].head(1) if (ilk["mouse"] <= 8).any() else ilk.head(1)
    row = pick.iloc[0]
    order = t[t["mouse"] == row["mouse"]].sort_values("order")["recording"].tolist()
    members = {(m.mouse, m.recording): m for m in archive.recordings() if m.mouse == int(row["mouse"])}
    names = [order[0]] if order[0] == row["recording"] else [order[0], row["recording"]]
    return [read_recording(members[(int(row["mouse"]), n)]) for n in names]
