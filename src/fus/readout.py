"""What the delivery readout shows after each burst, with no GUI in it.

Stage 1's window (``scripts/sim_delivery_popup.py``), its headless mode and the tests all use this class, and
``matlab/DeliveryPredictorTool.m`` shows the same quantities. Layout and wording: ``integration-spec.md`` section 5.

A :class:`ReadoutSession` replays one :class:`fus.replay.ReplayStruct` burst by burst. The dose comes from the
engine (:mod:`fus.online`), the prediction from ``matlab/delivery_models.json`` only, and the measured GFP+
fraction is a sidecar that is shown after a target ends and never reaches the models. The default model is the
file's first, BubbleBeat (exploratory), whose level and sync terms come from :mod:`fus.bubble`; being causal, its
features at a burst depend only on the bursts up to it, so they are computed once for the whole replay.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fus import bubble, replay
from fus.online import (DeliveryModels, Prediction, Relative, Settings, check_settings, percent_text)

BADGE_NOTE = "dose-only, tested on 2 mice (AAV9, 837 kHz)"
BADGE_NOTE_BUBBLE = "EXPLORATORY: fit on Mice 1-8, leave-one-mouse-out only (AAV9, 837 kHz)"
IF_STOPPED = "If stopped now"  # mandatory wording: the models were fit on end-of-target dose
Q_COLUMNS = ["q05", "q25", "q50", "q75", "q95"]


@dataclass
class Shown:
    """The readout after ``pos`` bursts."""

    pos: int
    total: int
    ssn: int | None = None
    position: int | None = None
    burst: int = 0
    burst_total: int = 0
    dose: float = math.nan
    prediction: Prediction | None = None
    text: str = "waiting for the first burst"
    guard: list[str] = field(default_factory=list)
    engine_error: str = ""
    wb_count: int = 0
    n_skipped: int = 0
    goal_reduced_known: bool = False
    relative: Relative | None = None
    relative_text: str = ""
    reference_ssn: int | None = None
    baseline_text: str = ""
    parts_text: str = ""  # BubbleBeat: its level and sync terms (logit) on a line of their own


def parts_text(F: bubble.BubbleFeatures, j: int, min_sync: int) -> str:
    """BubbleBeat's two terms at column ``j`` (0-based), as the readout prints them (``DeliveryPredictorTool.m``)."""
    lv = f"level {round(float(F.level[j]), 2) + 0.0:+.2f}" if F.level_on[j] else "level --"   # + 0.0: no '-0.00'
    sy = f"sync {round(float(F.sync[j]), 2) + 0.0:+.2f}" if F.sync_on[j] else f"sync off ({int(F.n_valid[j])}/{min_sync} bursts)"
    return f"   BubbleBeat terms (logit):  {lv}  |  {sy}"


class ReadoutSession:
    def __init__(self, struct: replay.ReplayStruct, models: DeliveryModels, model: str | None = None,
                 baseline_source: str = "session", show_relative: bool = False,
                 truth: dict[int, float] | None = None, reveal: str = "end") -> None:
        model = models.default if model is None else model
        if model not in models.names:
            raise KeyError(f"unknown model {model!r}; have {models.names}")
        if reveal not in ("end", "never", "always"):
            raise ValueError("reveal must be end, never or always")
        self.struct, self.models = struct, models
        self.baseline_source, self.show_relative = baseline_source, show_relative
        self.truth, self.reveal = truth or {}, reveal
        self.packets = replay.packets(struct, baseline_source=baseline_source)
        self.pos = 0
        df = float(np.median(np.diff(struct.f))) if struct.f.size > 1 else math.nan
        self._df, self._f0 = df, float(struct.f_0)
        ssn = self.packets["ssn"].to_numpy()
        self._last_index = {int(s): int(np.flatnonzero(ssn == s).max()) for s in np.unique(ssn)}
        self._cache: dict[tuple, Prediction] = {}
        self._bubble_cache: dict[str, bubble.BubbleFeatures] = {}
        self.bubble: bubble.BubbleFeatures | None = None
        self._min_sync = 0
        self.model = model

    @property
    def model(self) -> str:
        return self._model

    @model.setter
    def model(self, name: str) -> None:
        """Switch the model (the window's drop-down); BubbleBeat's features are computed once per session."""
        if name not in self.models.names:
            raise KeyError(f"unknown model {name!r}; have {self.models.names}")
        self._model = name
        self.bubble, self._min_sync = None, 0
        if self.models.kind(name) == "eta":
            spec = self.models.spec(name)
            if name not in self._bubble_cache:
                n = int(self.struct.Sub_Sonication_Index.size)
                self._bubble_cache[name] = bubble.features(self.struct.parameters(n), n, spec)
            self.bubble, self._min_sync = self._bubble_cache[name], spec.min_sync_bursts

    @property
    def badge_note(self) -> str:
        return BADGE_NOTE_BUBBLE if self.bubble is not None else BADGE_NOTE

    # -- playback ---------------------------------------------------------------------------------
    @property
    def total(self) -> int:
        return len(self.packets)

    @property
    def done(self) -> bool:
        return self.pos >= self.total

    def step(self, n: int = 1) -> int:
        self.pos = min(self.pos + max(int(n), 0), self.total)
        return self.pos

    def reset(self) -> None:
        self.pos = 0

    def seek(self, pos: int) -> None:
        self.pos = int(min(max(pos, 0), self.total))

    # -- guards and predictions -------------------------------------------------------------------
    def _cursor_big(self) -> int:
        return int(self.packets["big"].iloc[min(max(self.pos - 1, 0), self.total - 1)]) if self.total else 0

    def problems(self, n_baseline_used: int | None = None, big: int | None = None) -> list[str]:
        """Why no number is shown: the acquisition settings, and for BubbleBeat its own settings and the column
        ``big``'s target (default: the cursor's)."""
        nb = int(self.packets["n_baseline_used"].iloc[min(max(self.pos - 1, 0), self.total - 1)]) \
            if n_baseline_used is None and self.total else int(n_baseline_used or 0)
        probs = check_settings(Settings(self._f0, self._df, nb), self.models.requires)
        if self.bubble is not None:
            b = self._cursor_big() if big is None else int(big)
            probs = probs + list(self.bubble.problems) + self.bubble.column_problems(b - 1)
        return probs

    def predict(self, dose: float, problems: list[str] | None = None, big: int | None = None) -> Prediction:
        if problems is None:
            problems = self.problems(big=big)
        if problems:
            return Prediction(self.model, dose, "not_validated")
        if self.bubble is None:
            key: tuple = (self.model, dose)
            if key not in self._cache:
                self._cache[key] = self.models.predict(self.model, dose)
            return self._cache[key]
        j = (self._cursor_big() if big is None else int(big)) - 1
        return self.models.predict(self.model, dose, shift=float(self.bubble.shift[j]),
                                   in_range=bool(self.bubble.in_range[j]))

    def target_done(self, ssn: int) -> bool:
        return self.pos > self._last_index.get(int(ssn), 1 << 60)

    def reference_dose(self) -> tuple[int | None, float]:
        """The reference target's final dose once it has finished (replay: the shared 120-burst treatment)."""
        for ssn in sorted(self.struct.ssn_reference):
            if self.struct.ssn_reference[ssn]:
                return (ssn, self._final_dose(ssn)) if self.target_done(ssn) else (ssn, math.nan)
        return None, math.nan

    def _final_dose(self, ssn: int) -> float:
        return float(self.packets.loc[self._last_index[int(ssn)], "dose_k"])

    # -- what is on screen ------------------------------------------------------------------------
    def shown(self) -> Shown:
        if self.pos == 0:
            return Shown(pos=0, total=self.total)
        row = self.packets.iloc[self.pos - 1]
        ssn = int(row["ssn"])
        big = int(row["big"])
        probs = self.problems(int(row["n_baseline_used"]), big)
        dose = float(row["dose_k"])
        pred = self.predict(dose, probs, big)
        out = Shown(
            pos=self.pos, total=self.total, ssn=ssn, position=int(row["position"]), burst=int(row["burst"]),
            burst_total=int(self.struct.ssn_n_bursts.get(ssn, 0)), dose=dose, prediction=pred,
            text=percent_text(pred), guard=probs, wb_count=int(row["wb_count"]), n_skipped=int(row["n_skipped"]),
            goal_reduced_known=self.target_done(ssn) and bool(row["goal_reduced"]),
            baseline_text=(f"baseline: {'first target' if self.baseline_source == 'session' else 'own target (training)'}, "
                           f"{int(row['n_baseline_used'])} bursts"))
        if not np.isfinite(dose):
            out.text = "no dose yet (no usable baseline)" if probs == [] else out.text
        if self.bubble is not None:
            out.parts_text = parts_text(self.bubble, big - 1, self._min_sync)
        if self.show_relative and self.model == "M3a":
            ref_ssn, ref_dose = self.reference_dose()
            out.reference_ssn = ref_ssn
            if ref_ssn is not None and ssn != ref_ssn and np.isfinite(ref_dose) and not probs:
                rel = self.models.relative(self.model, dose, ref_dose)
                if rel is not None:
                    out.relative = rel
                    out.relative_text = (f"vs reference SSN {ref_ssn} (dose {ref_dose:.2f}):  odds x{rel.ratio_median:.2f}  "
                                         f"(90%: {rel.ratio_lo:.2f}-{rel.ratio_hi:.2f})")
        return out

    def measured(self, position: int, ssn: int) -> float | None:
        """Measured GFP+ percent for a target if the reveal mode allows it now."""
        if self.reveal == "never" or position not in self.truth:
            return None
        if self.reveal == "end" and not self.target_done(ssn):
            return None
        return 100.0 * self.truth[position]

    def session_table(self) -> list[dict]:
        """One row per target of the session, as the pop-up's table: seen so far, blank for those to come."""
        rows = []
        pk = self.packets.iloc[: self.pos]
        probs = self.problems()
        last_of_position: dict[int, int] = {}
        for ssn in sorted(self.struct.ssn_position):
            last_of_position[self.struct.ssn_position[ssn]] = ssn
        current = int(pk["ssn"].iloc[-1]) if len(pk) else None
        for ssn in sorted(self.struct.ssn_position):
            sub = pk[pk["ssn"] == ssn]
            pos = self.struct.ssn_position[ssn]
            row = dict(ssn=ssn, position=pos, current=ssn == current, bursts=len(sub), dose=math.nan,
                       events=None, prediction="--", q05=math.nan, q50=math.nan, q95=math.nan, measured=None,
                       goal_reduced=False, done=self.target_done(ssn))
            if len(sub):
                dose = float(sub["dose_k"].iloc[-1])
                b = int(sub["big"].iloc[-1])
                pred = self.predict(dose, self.problems(big=b) if self.bubble is not None else probs, b)
                row.update(dose=dose, events=int(sub["wb_count"].iloc[-1]))
                if pred.ok:
                    q = pred.percent()
                    row.update(q05=q[0], q50=q[2], q95=q[4],
                               prediction=f"{_short(q[2])}%  ({_short(q[0])}-{_short(q[4])}%)")
                elif pred.status != "no_dose":
                    row["prediction"] = {"below_range": "out of range", "above_range": "out of range",
                                         "out_of_range": "out of range",
                                         "not_validated": "not validated"}[pred.status]
                row["goal_reduced"] = bool(self.target_done(ssn) and sub["goal_reduced"].iloc[-1])
            if last_of_position[pos] == ssn:
                row["measured"] = self.measured(pos, ssn)
            rows.append(row)
        return rows

    def trajectory(self, ssn: int) -> pd.DataFrame:
        """Burst, dose and predicted quantiles (%) for one target up to the cursor; for the plot."""
        sub = self.packets.iloc[: self.pos]
        sub = sub[sub["ssn"] == ssn]
        probs = self.problems()
        qs = []
        for d, b in zip(sub["dose_k"], sub["big"]):
            p = self.predict(float(d), self.problems(big=int(b)) if self.bubble is not None else probs, int(b))
            qs.append(p.percent() if p.ok else (math.nan,) * 5)
        out = pd.DataFrame(qs, columns=Q_COLUMNS, index=sub.index)
        return pd.concat([sub[["burst", "dose_k", "wb_event"]], out], axis=1)

    # -- export -----------------------------------------------------------------------------------
    def to_frame(self, upto: int | None = None) -> pd.DataFrame:
        """The CSV the pop-up exports: one row per burst shown so far, with the models-file hash on every row."""
        n = self.total if upto is None else int(upto)
        pk = self.packets.iloc[:n]
        probs = self.problems()
        rows = []
        F = self.bubble
        for r in pk.itertuples():
            b = int(r.big)
            p = self.predict(float(r.dose_k), self.problems(big=b) if F is not None else probs, b)
            q = p.percent() if p.ok else (math.nan,) * 5
            rows.append(dict(
                mouse=r.mouse, ssn=r.ssn, position=r.position, burst=r.burst, t_sec=r.t_sec, dose=r.dose_k,
                model=self.model, **dict(zip(Q_COLUMNS, q)), status=p.status, in_range=p.ok,
                n_skipped=r.n_skipped, wb_count=r.wb_count, goal_reduced=r.goal_reduced,
                baseline_source=self.baseline_source, models_sha256=self.models.sha256,
                bb_level=float(F.level[b - 1]) if F is not None and F.level_on[b - 1] else math.nan,
                bb_sync=float(F.sync[b - 1]) if F is not None and F.sync_on[b - 1] else math.nan))
        return pd.DataFrame(rows)

    def summary(self) -> pd.DataFrame:
        """One row per target at the end of the replay, with the measured value alongside (post-replay only)."""
        probs = self.problems(int(self.packets["n_baseline_used"].iloc[-1]))
        rows = []
        for ssn in sorted(self._last_index):
            last = self.packets.loc[self._last_index[ssn]]
            b = int(last["big"])
            p = self.predict(float(last["dose_k"]), self.problems(int(last["n_baseline_used"]), b)
                             if self.bubble is not None else probs, b)
            q = p.percent() if p.ok else (math.nan,) * 5
            pos = int(last["position"])
            meas = 100.0 * self.truth[pos] if pos in self.truth else math.nan
            rows.append(dict(ssn=ssn, position=pos, recording=last["recording"], bursts=int((self.packets.ssn == ssn).sum()),
                             dose=float(last["dose_k"]), status=p.status, **dict(zip(Q_COLUMNS, q)),
                             measured_pct=meas, inside_90=bool(q[0] <= meas <= q[4]) if p.ok and np.isfinite(meas) else None,
                             events=int(last["wb_count"]), goal_reduced=bool(last["goal_reduced"]),
                             n_skipped=int(last["n_skipped"])))
        return pd.DataFrame(rows)

    def info_text(self) -> str:
        """The 'Model info / limits' text: the test record and the limits, from the file."""
        m = self.models.doc["models"][self.model]
        lines = [m["title"], "", m["summary"], ""] + record_lines(m) + ["", "Limits:"]
        lines += [f"  - {s}" for s in m.get("limits", self.models.doc["limits"])]
        lines += ["", f"delivery_models.json sha256 {self.models.sha256[:16]}  (built {self.models.doc['created']})"]
        return "\n".join(lines)


def record_lines(m: dict) -> list[str]:
    """The model's test record as the info page words it (``DeliveryPredictorTool.m`` info_lines_)."""
    if "record" in m:
        r, d = m["record"], m["record"]["dose_only"]
        return [f"Record ({r['label']}): RMSE {r['rmse_points']:.1f} points (dose alone {d['rmse_points']:.1f}), "
                f"median 90% band {r['median_width90_points']:.0f} points wide, {r['inside_90']}/{r['n_targets']} "
                f"targets inside the 90% band, {r['inside_50']}/{r['n_targets']} inside the 50% band."]
    rec = m["test_mice_7_8"]
    return [f"Test record (Mice 7-8, scored once): RMSE {rec['rmse_points']:.1f} points, median 90% band "
            f"{rec['median_width90_points']:.0f} points wide, {rec['inside_90']}/{rec['n_targets']} targets inside "
            f"the 90% band, {rec['inside_50']}/{rec['n_targets']} inside the 50% band."]


def _short(x: float) -> str:
    return f"{x:.0f}" if x >= 9.5 else f"{x:.1f}"
