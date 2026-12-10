"""What the delivery readout shows after each burst, with no GUI in it.

Stage 1's window (``scripts/sim_delivery_popup.py``), its headless mode and the tests all use this class, and
``matlab/DeliveryPredictorTool.m`` shows the same quantities. Layout and wording: ``integration-spec.md`` section 5.

A :class:`ReadoutSession` replays one :class:`fus.replay.ReplayStruct` burst by burst. The dose comes from the
engine (:mod:`fus.online`), the prediction from ``matlab/delivery_models.json`` only, and the measured GFP+
fraction is a sidecar that is shown after a target ends and never reaches the models.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fus import replay
from fus.online import (DeliveryModels, Prediction, Relative, Settings, check_settings, percent_text)

BADGE_NOTE = "dose-only, tested on 2 mice (AAV9, 837 kHz)"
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


class ReadoutSession:
    def __init__(self, struct: replay.ReplayStruct, models: DeliveryModels, model: str = "M3a",
                 baseline_source: str = "session", show_relative: bool = False,
                 truth: dict[int, float] | None = None, reveal: str = "end") -> None:
        if model not in models.names:
            raise KeyError(f"unknown model {model!r}; have {models.names}")
        if reveal not in ("end", "never", "always"):
            raise ValueError("reveal must be end, never or always")
        self.struct, self.models = struct, models
        self.model, self.baseline_source, self.show_relative = model, baseline_source, show_relative
        self.truth, self.reveal = truth or {}, reveal
        self.packets = replay.packets(struct, baseline_source=baseline_source)
        self.pos = 0
        df = float(np.median(np.diff(struct.f))) if struct.f.size > 1 else math.nan
        self._df, self._f0 = df, float(struct.f_0)
        ssn = self.packets["ssn"].to_numpy()
        self._last_index = {int(s): int(np.flatnonzero(ssn == s).max()) for s in np.unique(ssn)}
        self._cache: dict[tuple[str, float], Prediction] = {}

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
    def problems(self, n_baseline_used: int | None = None) -> list[str]:
        nb = int(self.packets["n_baseline_used"].iloc[min(max(self.pos - 1, 0), self.total - 1)]) \
            if n_baseline_used is None and self.total else int(n_baseline_used or 0)
        return check_settings(Settings(self._f0, self._df, nb), self.models.requires)

    def predict(self, dose: float, problems: list[str] | None = None) -> Prediction:
        if problems is None:
            problems = self.problems()
        if problems:
            return Prediction(self.model, dose, "not_validated")
        key = (self.model, dose)
        if key not in self._cache:
            self._cache[key] = self.models.predict(self.model, dose)
        return self._cache[key]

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
        probs = self.problems(int(row["n_baseline_used"]))
        dose = float(row["dose_k"])
        pred = self.predict(dose, probs)
        out = Shown(
            pos=self.pos, total=self.total, ssn=ssn, position=int(row["position"]), burst=int(row["burst"]),
            burst_total=int(self.struct.ssn_n_bursts.get(ssn, 0)), dose=dose, prediction=pred,
            text=percent_text(pred), guard=probs, wb_count=int(row["wb_count"]), n_skipped=int(row["n_skipped"]),
            goal_reduced_known=self.target_done(ssn) and bool(row["goal_reduced"]),
            baseline_text=(f"baseline: {'first target' if self.baseline_source == 'session' else 'own target (training)'}, "
                           f"{int(row['n_baseline_used'])} bursts"))
        if not np.isfinite(dose):
            out.text = "no dose yet (no usable baseline)" if probs == [] else out.text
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
                pred = self.predict(dose, probs)
                row.update(dose=dose, events=int(sub["wb_count"].iloc[-1]))
                if pred.ok:
                    q = pred.percent()
                    row.update(q05=q[0], q50=q[2], q95=q[4],
                               prediction=f"{_short(q[2])}%  ({_short(q[0])}-{_short(q[4])}%)")
                elif pred.status != "no_dose":
                    row["prediction"] = {"below_range": "out of range", "above_range": "out of range",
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
        for d in sub["dose_k"]:
            p = self.predict(float(d), probs)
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
        for r in pk.itertuples():
            p = self.predict(float(r.dose_k), probs)
            q = p.percent() if p.ok else (math.nan,) * 5
            rows.append(dict(
                mouse=r.mouse, ssn=r.ssn, position=r.position, burst=r.burst, t_sec=r.t_sec, dose=r.dose_k,
                model=self.model, **dict(zip(Q_COLUMNS, q)), status=p.status, in_range=p.ok,
                n_skipped=r.n_skipped, wb_count=r.wb_count, goal_reduced=r.goal_reduced,
                baseline_source=self.baseline_source, models_sha256=self.models.sha256))
        return pd.DataFrame(rows)

    def summary(self) -> pd.DataFrame:
        """One row per target at the end of the replay, with the measured value alongside (post-replay only)."""
        probs = self.problems(int(self.packets["n_baseline_used"].iloc[-1]))
        rows = []
        for ssn in sorted(self._last_index):
            last = self.packets.loc[self._last_index[ssn]]
            p = self.predict(float(last["dose_k"]), probs)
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
        rec = m["test_mice_7_8"]
        lines = [m["title"], "", m["summary"], "",
                 f"Test record (Mice 7-8, scored once): RMSE {rec['rmse_points']:.1f} points, median 90% band "
                 f"{rec['median_width90_points']:.0f} points wide, {rec['inside_90']}/{rec['n_targets']} targets inside "
                 f"the 90% band, {rec['inside_50']}/{rec['n_targets']} inside the 50% band.", "", "Limits:"]
        lines += [f"  - {s}" for s in self.models.doc["limits"]]
        lines += ["", f"delivery_models.json sha256 {self.models.sha256[:16]}  (built {self.models.doc['created']})"]
        return "\n".join(lines)


def _short(x: float) -> str:
    return f"{x:.0f}" if x >= 9.5 else f"{x:.1f}"
