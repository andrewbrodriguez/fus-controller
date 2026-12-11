"""Stage 1: the delivery readout on replayed recordings (this Mac, Python), before any MATLAB.

    .venv/bin/python scripts/sim_delivery_popup.py                      # window, Mouse 7, 10x
    .venv/bin/python scripts/sim_delivery_popup.py --mouse 8 --speed 30 --relative
    .venv/bin/python scripts/sim_delivery_popup.py --event-demo        # a target whose goal the older controller stepped down
    .venv/bin/python scripts/sim_delivery_popup.py --headless --mouse 7 8 --dump-csv /tmp/replay.csv
    .venv/bin/python scripts/sim_delivery_popup.py --headless --mouse 7 --inject-nans 0.05 --drop-bursts 0.02
    .venv/bin/python scripts/sim_delivery_popup.py --headless --mouse 7 --settings wrong-carrier

Replays the saved recordings of a mouse in firing order (``fus.replay``, read out of ``data/acoustic/US_Data.zip``)
through the same engine and table the MATLAB tool uses (``fus.online``, ``matlab/delivery_models.json``). The
measured GFP+ fraction is a sidecar, shown after a target ends if the reveal setting allows; it never reaches a model.
Spec: ``docs/newscopetool-integration/local-simulation-spec.md`` section 5. The window needs a display; ``--headless``
and the tests do not (``fus.readout`` has no Qt in it).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from fus import replay
from fus.online import DeliveryModels
from fus.readout import IF_STOPPED, ReadoutSession

SPEEDS = {"1x": 1.0, "5x": 5.0, "10x": 10.0, "30x": 30.0, "100x": 100.0, "Max": 1e6}
TICK_S = 0.05
MAX_PER_TICK = 40


def parse(argv=None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("\n", 2)[2])
    ap.add_argument("--mouse", type=int, nargs="+", default=[7], help="mouse number(s); the window shows the first")
    ap.add_argument("--model", default=None, choices=["BubbleBeat", "M3a", "M2"],
                    help="default: the models file's first, BubbleBeat (exploratory)")
    ap.add_argument("--speed", default="10x", choices=list(SPEEDS), help="replay speed (1x = one burst per second)")
    ap.add_argument("--baseline-source", default="session", choices=["session", "target"],
                    help="session: the first target's zero-volt bursts, as when the whole session is fired in one press; target: each recording's own (training)")
    ap.add_argument("--reveal", default="end", choices=["end", "never", "always"], help="when the measured GFP+ fraction shows")
    ap.add_argument("--relative", action="store_true", help="show the odds against the reference target (M3a only)")
    ap.add_argument("--spectra-gain", type=float, default=1.0, metavar="K", help="multiply every spectrum by K (dose must not change)")
    ap.add_argument("--inject-nans", type=float, default=0.0, metavar="P", help="set a fraction P of bursts to NaN")
    ap.add_argument("--drop-bursts", type=float, default=0.0, metavar="P", help="remove a fraction P of bursts (a BusyMode 'drop' overrun)")
    ap.add_argument("--settings", default="ok", choices=["ok", "wrong-carrier", "wrong-df"], help="pretend the acquisition differs")
    ap.add_argument("--event-demo", action="store_true", help="replay a session that ends in an interlocked recording")
    ap.add_argument("--seed", type=int, default=0, help="seed of the fault injection")
    ap.add_argument("--headless", action="store_true", help="no window; print the per-target result")
    ap.add_argument("--dump-csv", type=Path, help="write every burst's readout to this CSV (headless, or on exit)")
    return ap.parse_args(argv)


def make_session(mouse: int, args: argparse.Namespace, models: DeliveryModels) -> ReadoutSession:
    recs = replay.event_demo_recordings(mouse if mouse in {7, 8} and args.event_demo else None) if args.event_demo \
        else replay.load_mouse(mouse)
    struct = replay.build_struct(recs)
    struct = replay.apply_faults(struct, gain=args.spectra_gain, nan_fraction=args.inject_nans,
                                 drop_fraction=args.drop_bursts, settings=args.settings, seed=args.seed)
    truth = replay.ground_truth(struct.mouse) if struct.mouse <= 8 else {}
    return ReadoutSession(struct, models, model=args.model, baseline_source=args.baseline_source,
                          show_relative=args.relative, truth=truth, reveal=args.reveal)


# ---------------------------------------------------------------------------
# headless
# ---------------------------------------------------------------------------


def run_headless(args: argparse.Namespace) -> int:
    models = DeliveryModels.load()
    frames = []
    for mouse in args.mouse:
        s = make_session(mouse, args, models)
        s.seek(s.total)
        summ = s.summary()
        frames.append(s.to_frame())
        shown = s.shown()
        print(f"Mouse {s.struct.mouse} - {s.model} - baseline {args.baseline_source} - {len(summ)} targets, {s.total} bursts "
              f"- models sha256 {models.sha256[:12]}")
        if shown.guard:
            print("  settings check: " + "; ".join(shown.guard))
        view = summ[["ssn", "position", "bursts", "dose", "status", "q05", "q50", "q95", "measured_pct", "inside_90",
                     "events", "goal_reduced", "n_skipped"]]
        print(view.to_string(index=False, float_format=lambda x: f"{x:.3g}", na_rep="--"))
        ok = summ["status"] == "ok"
        meas = summ["measured_pct"].notna() & ok
        if meas.any():
            err = (summ.loc[meas, "q50"] - summ.loc[meas, "measured_pct"])
            print(f"  against the measured GFP+ (post-replay only): RMSE {math.sqrt((err ** 2).mean()):.1f} points over {int(meas.sum())} targets, "
                  f"{int(summ.loc[meas, 'inside_90'].sum())}/{int(meas.sum())} inside the 90% band")
        print()
    if args.dump_csv:
        args.dump_csv.parent.mkdir(parents=True, exist_ok=True)
        pd.concat(frames, ignore_index=True).to_csv(args.dump_csv, index=False)
        print(f"wrote {args.dump_csv}")
    return 0


# ---------------------------------------------------------------------------
# the window
# ---------------------------------------------------------------------------


def build_window(args: argparse.Namespace):
    """The Qt window (created, not shown). Imports Qt here so the rest of this file needs no display."""
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    from matplotlib.figure import Figure
    from PyQt6 import QtCore, QtWidgets

    models = DeliveryModels.load()

    class Window(QtWidgets.QMainWindow):
        def __init__(self) -> None:
            super().__init__()
            self.args, self.models = args, models
            self.setWindowTitle("Delivery readout - replay (Stage 1)")
            self.resize(980, 860)
            self.session = make_session(args.mouse[0], args, models)
            self.playing, self._acc = False, 0.0
            self.speed = SPEEDS[args.speed]
            self.timer = QtCore.QTimer(self)
            self.timer.setInterval(int(TICK_S * 1000))
            self.timer.timeout.connect(self.tick)
            self._build()
            self.refresh()

        # -- layout -------------------------------------------------------
        def _build(self) -> None:
            W = QtWidgets
            root = W.QWidget()
            self.setCentralWidget(root)
            col = W.QVBoxLayout(root)

            bar = W.QGroupBox("REPLAY BAR (not part of the production pop-up)")
            row = W.QHBoxLayout(bar)
            self.mouse_box = W.QComboBox()
            self.mouse_box.addItems([f"Mouse {m}" for m in range(1, 25)])
            self.mouse_box.setCurrentIndex(self.session.struct.mouse - 1)
            self.speed_box = W.QComboBox()
            self.speed_box.addItems(list(SPEEDS))
            self.speed_box.setCurrentText(args.speed)
            self.base_box = W.QComboBox()
            self.base_box.addItems(["session", "target"])
            self.base_box.setCurrentText(args.baseline_source)
            self.reveal_box = W.QComboBox()
            self.reveal_box.addItems(["end", "never", "always"])
            self.reveal_box.setCurrentText(args.reveal)
            self.play_btn, self.pause_btn = W.QPushButton("Play"), W.QPushButton("Pause")
            self.step_btn, self.reset_btn = W.QPushButton("Step"), W.QPushButton("Reset")
            for lab, w in (("Mouse:", self.mouse_box), ("Speed:", self.speed_box), ("Baseline:", self.base_box),
                           ("Ground truth shown at:", self.reveal_box)):
                row.addWidget(W.QLabel(lab))
                row.addWidget(w)
            for b in (self.play_btn, self.pause_btn, self.step_btn, self.reset_btn):
                row.addWidget(b)
            col.addWidget(bar)

            box = W.QGroupBox("DELIVERY READOUT   [Replay]")
            self.box = box
            inner = W.QVBoxLayout(box)
            top = W.QHBoxLayout()
            self.model_box = W.QComboBox()
            for n in models.names:
                self.model_box.addItem(models.doc["models"][n]["title"], n)
            self.model_box.setCurrentIndex(models.names.index(args.model or models.default))
            self.badge = W.QLabel()
            self.badge.setStyleSheet("font-weight: bold; color: #8a4b00;")
            top.addWidget(W.QLabel("Model:"))
            top.addWidget(self.model_box, 1)
            top.addWidget(self.badge)
            inner.addLayout(top)
            self.settings_lbl, self.events_lbl = W.QLabel(), W.QLabel()
            inner.addWidget(self.settings_lbl)
            inner.addWidget(self.events_lbl)
            self.target_lbl = W.QLabel()
            self.target_lbl.setStyleSheet("font-weight: bold; margin-top: 6px;")
            self.dose_lbl, self.pred_lbl, self.rel_lbl = W.QLabel(), W.QLabel(), W.QLabel()
            self.pred_lbl.setStyleSheet("font-size: 15px;")
            for w in (self.target_lbl, self.dose_lbl, self.pred_lbl, self.rel_lbl):
                inner.addWidget(w)
            self.fig = Figure(figsize=(8, 3.2), tight_layout=True)
            self.canvas = FigureCanvasQTAgg(self.fig)
            self.ax_dose = self.fig.add_subplot(2, 1, 1)
            self.ax_pred = self.fig.add_subplot(2, 1, 2, sharex=self.ax_dose)
            inner.addWidget(self.canvas, 1)
            self.table = W.QTableWidget(0, 7)
            self.table.setHorizontalHeaderLabels(["", "SSN", "Bursts", "Dose", "Events", "If stopped now (90% band)", "Measured*"])
            self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
            self.table.verticalHeader().setVisible(False)
            self.table.horizontalHeader().setSectionResizeMode(5, W.QHeaderView.ResizeMode.Stretch)
            self.table.setMaximumHeight(220)
            inner.addWidget(self.table)
            foot = W.QHBoxLayout()
            self.export_btn, self.info_btn = W.QPushButton("Export CSV"), W.QPushButton("Model info / limits")
            self.note = W.QLabel("* measured GFP+ fraction (anti-GFP, pipeline B): a sidecar, never a model input")
            self.note.setStyleSheet("color: gray;")
            foot.addWidget(self.export_btn)
            foot.addWidget(self.info_btn)
            foot.addWidget(self.note, 1)
            inner.addLayout(foot)
            col.addWidget(box, 1)
            self.status = W.QLabel("")
            col.addWidget(self.status)

            self.play_btn.clicked.connect(self.play)
            self.pause_btn.clicked.connect(self.pause)
            self.step_btn.clicked.connect(lambda: self.advance(1))
            self.reset_btn.clicked.connect(self.reset)
            self.speed_box.currentTextChanged.connect(lambda t: setattr(self, "speed", SPEEDS[t]))
            self.model_box.currentIndexChanged.connect(self.model_changed)
            self.mouse_box.activated.connect(self.mouse_changed)
            self.base_box.activated.connect(lambda _=None: self.rebuild())
            self.reveal_box.activated.connect(self.reveal_changed)
            self.export_btn.clicked.connect(self.export_dialog)
            self.info_btn.clicked.connect(self.show_info)

        # -- playback -----------------------------------------------------
        def play(self) -> None:
            if self.session.done:
                self.session.reset()
            self.playing = True
            self.timer.start()

        def pause(self) -> None:
            self.playing = False
            self.timer.stop()

        def reset(self) -> None:
            self.pause()
            self.session.reset()
            self.refresh()

        def tick(self) -> None:
            t = self.session.struct.T_in_Sonication
            sec_per_burst = float(t[1] - t[0]) if t.size > 1 and t[1] > t[0] else 1.0
            rate = self.speed / sec_per_burst  # bursts per second of wall time
            self._acc += rate * TICK_S
            n = int(min(self._acc, MAX_PER_TICK))
            self._acc -= int(self._acc) if self._acc < MAX_PER_TICK else self._acc
            if n:
                self.advance(n)
            if self.session.done:
                self.pause()

        def advance(self, n: int) -> None:
            self.session.step(n)
            self.refresh()

        def rebuild(self) -> None:
            """New session (mouse or baseline source changed), same fault settings."""
            self.pause()
            self.args.baseline_source = self.base_box.currentText()
            self.session = make_session(int(self.mouse_box.currentText().split()[1]), self.args, self.models)
            self.session.model = self.model_box.currentData()
            self.session.reveal = self.reveal_box.currentText()
            self.refresh()

        def mouse_changed(self, _=None) -> None:
            self.rebuild()

        def model_changed(self, _=None) -> None:
            self.session.model = self.model_box.currentData()
            self.session._cache.clear()
            self.refresh()

        def reveal_changed(self, _=None) -> None:
            self.session.reveal = self.reveal_box.currentText()
            self.refresh()

        # -- drawing ------------------------------------------------------
        def refresh(self) -> None:
            s = self.session
            st = s.shown()
            info = models.doc["models"][s.model]
            self.badge.setText(info["badge"])
            kind = "BubbleBeat" if s.bubble is not None else "dose-only"
            self.box.setTitle(f"DELIVERY READOUT   [Replay]   {kind} | AAV9 | 837 kHz")
            self.rel_lbl.setToolTip("BubbleBeat's level and sync terms (logit). The sync term rises with wideband events: "
                                    "information, not something to aim for." if s.bubble is not None else "")
            if st.pos == 0:
                self.settings_lbl.setText("Settings check: --")
                self.events_lbl.setText("Safety events this target: --")
                self.target_lbl.setText(f"CURRENT TARGET   (mouse {s.struct.mouse}, {s.total} bursts to replay)")
                self.dose_lbl.setText("   Dose so far:      --")
                self.pred_lbl.setText(f"   {IF_STOPPED}:   --")
                self.rel_lbl.setText("")
            else:
                req = models.requires
                self.settings_lbl.setText("Settings check: " + (
                    f"OK   (f0 {self.session._f0 / 1e3:.0f} kHz | df {self.session._df:.2f} Hz | {st.baseline_text})" if not st.guard
                    else "NOT VALIDATED - " + "; ".join(st.guard)))
                self.settings_lbl.setStyleSheet("color: #b00020; font-weight: bold;" if st.guard else "")
                flag = "   (the older controller stepped its goal down in this run)" if st.goal_reduced_known else ""
                skipped = f"   |   {st.n_skipped} bursts skipped (bad data)" if st.n_skipped else ""
                self.events_lbl.setText(f"Safety events this target: {st.wb_count}   (wideband proxy){flag}{skipped}")
                self.target_lbl.setText(f"CURRENT TARGET   SSN {st.ssn} (position {st.position}) | burst {st.burst} / {st.burst_total}")
                self.dose_lbl.setText("   Dose so far:      " + ("--" if not np.isfinite(st.dose) else f"{st.dose:.2f}"))
                self.pred_lbl.setText(f"   {IF_STOPPED}:   {st.text}")
                if st.parts_text:                                   # BubbleBeat: its two terms on a line of their own
                    self.rel_lbl.setText(st.parts_text)
                else:
                    self.rel_lbl.setText("   " + st.relative_text if st.relative_text else "")
                _ = req
            self._plot(st)
            self._fill_table()
            self.status.setText(f"burst {st.pos} / {st.total}   |   {s.badge_note}   |   models file {models.sha256[:12]}")

        def _plot(self, st) -> None:
            ax1, ax2 = self.ax_dose, self.ax_pred
            ax1.clear()
            ax2.clear()
            if st.ssn is not None:
                tr = self.session.trajectory(st.ssn)
                lo, hi = models.dose_range
                ax1.axhspan(lo, hi, color="#e8f0e8", zorder=0)
                ax1.plot(tr["burst"], tr["dose_k"], color="#1f3a5f", lw=1.8)
                ev = tr[tr["wb_event"]]
                ax1.plot(ev["burst"], np.full(len(ev), ax1.get_ylim()[0]), "|", color="#b00020", ms=10, mew=2)
                ax2.fill_between(tr["burst"], tr["q05"], tr["q95"], color="#cfd8e6", lw=0, label="90%")
                ax2.fill_between(tr["burst"], tr["q25"], tr["q75"], color="#9fb3cf", lw=0, label="50%")
                ax2.plot(tr["burst"], tr["q50"], color="#1f3a5f", lw=1.6)
                meas = self.session.measured(st.position, st.ssn)
                if meas is not None:
                    ax2.axhline(meas, color="#2e8b57", ls="--", lw=1.6)
                    ax2.text(0.99, 0.95, f"measured {meas:.0f}%", transform=ax2.transAxes, ha="right", va="top",
                             color="#2e8b57", fontsize=9)
            ax1.set_ylabel("dose")
            ax2.set_ylabel("GFP+ (%)")
            ax2.set_xlabel("burst")
            ax2.set_ylim(0, 100)
            for ax in (ax1, ax2):
                ax.grid(alpha=0.25)
                for sp in ("top", "right"):
                    ax.spines[sp].set_visible(False)
            self.canvas.draw_idle()

        def _fill_table(self) -> None:
            rows = self.session.session_table()
            self.table.setRowCount(len(rows))
            for i, r in enumerate(rows):
                cells = [">" if r["current"] else "", f"S{r['ssn']} (p{r['position']})", str(r["bursts"]),
                         "--" if not np.isfinite(r["dose"]) else f"{r['dose']:.2f}",
                         "--" if r["events"] is None else f"{r['events']}{' *goal down' if r['goal_reduced'] else ''}",
                         r["prediction"], "" if r["measured"] is None else f"{r['measured']:.0f}%"]
                for j, text in enumerate(cells):
                    self.table.setItem(i, j, QtWidgets.QTableWidgetItem(text))

        # -- buttons ------------------------------------------------------
        def export_csv(self, path) -> Path:
            path = Path(path)
            self.session.to_frame(self.session.pos).to_csv(path, index=False)
            return path

        def export_dialog(self) -> None:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export CSV", "readout.csv", "CSV (*.csv)")
            if path:
                self.export_csv(path)

        def show_info(self) -> None:
            QtWidgets.QMessageBox.information(self, "Model info / limits", self.session.info_text())

    return Window()


def main(argv=None) -> int:
    args = parse(argv)
    if args.headless:
        return run_headless(args)
    from PyQt6 import QtWidgets
    app = QtWidgets.QApplication(sys.argv[:1])
    win = build_window(args)
    win.show()
    code = app.exec()
    if args.dump_csv:
        win.export_csv(args.dump_csv)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
