"""Write replayed sessions as .mat files for the MATLAB side (Stage 2): ``matlab/replay_data/replay_mouseNN.mat``.

    .venv/bin/python scripts/export_replay_mat.py              # Mice 1-8, the imaged ones (~1 min first time)
    .venv/bin/python scripts/export_replay_mat.py --mouse 7 8

Each file holds one mouse's session in firing order, reduced to what ``DeliveryPredictorTool`` reads from
``parameters``: the 241 bins around 2 * f0 (``NMs``, ``f``), the first target's zero-volt bursts (``NMPREs``), the carrier
and the per-burst indices. ``matlab/sim_replay_newscopetool.m`` lays them out the way ScopeToolController does (blocks of
``NBurstsForSonication`` columns per target, ``NMPREs`` zeroed after the first target) and feeds them to the tool burst by burst.

The mapping is ours, not the lab's: ``ConvertOldScopeToolFiles.m`` reads a different file layout (companion spec section 6).
The ``py_*`` fields are the Python engine's answers for the same session, so the MATLAB checks can compare against them
without Python in the loop. ``*.mat`` is git-ignored; this script regenerates the files.

For BubbleBeat the files also carry the harmonic and wideband levels the lab decider would store (``NMCavH2``,
``NMCavWB``: the older controller's HH and WB x20), the goals (``NMgoalsSSN``), ScriptTemplate_H3.m's ``FreqRatios``,
``ReceiverFreq`` and ``usebl``, and Python's features and quantiles at every burst (``py_bb_*``, ``py_q_bb_by_burst``).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.io import savemat

from fus import bubble, replay
from fus.online import DeliveryModels

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "matlab/replay_data"
STATUS = {"ok": 0, "below_range": 1, "above_range": 2, "no_dose": 3, "out_of_range": 4}


def export(mouse: int, out: Path, models: DeliveryModels) -> Path:
    recs = replay.load_mouse(mouse)
    s = replay.build_struct(recs)
    pk = replay.packets(s)
    last = pk.groupby("ssn").tail(1).set_index("ssn")
    ssns = sorted(last.index)
    names = [m for m in models.names if models.kind(m) == "dose"]
    q = {m: np.full((len(ssns), 5), np.nan) for m in names}
    status = {m: np.zeros(len(ssns)) for m in names}
    for i, k in enumerate(ssns):
        for m in names:
            p = models.predict(m, float(last.loc[k, "dose_k"]))
            status[m][i] = STATUS[p.status]
            if p.ok:
                q[m][i] = p.q
    ref = [k for k in ssns if s.ssn_reference.get(k)]
    doc = dict(
        mouse=mouse, f=s.f.reshape(-1, 1), f_0=s.f_0, NMPREs=s.NMPREs, DummyBursts=float(s.DummyBursts),
        NMs=s.NMs, Sub_Sonication_Index=s.Sub_Sonication_Index.reshape(1, -1),
        Burst_Number=s.Burst_Number.reshape(1, -1), NMVoltageHistory=s.NMVoltageHistory.reshape(1, -1),
        T_in_Sonication=s.T_in_Sonication.reshape(1, -1), wb_event=s.wb_event.astype(float).reshape(1, -1),
        ssn_position=np.array([s.ssn_position[k] for k in ssns], float).reshape(1, -1),
        ssn_interlock=np.array([s.ssn_interlock[k] for k in ssns], float).reshape(1, -1),
        ssn_reference=np.array([bool(s.ssn_reference[k]) for k in ssns], float).reshape(1, -1),
        ssn_programmed=np.array([s.ssn_programmed[k] for k in ssns], float).reshape(1, -1),
        ssn_recording=np.array([s.ssn_recording[k] for k in ssns], dtype=object),
        Cycle=1.0, interleave_low=0.0,
        py_dose_by_burst=pk["dose_k"].to_numpy().reshape(1, -1),
        py_dose_final=last["dose_k"].to_numpy().reshape(1, -1),
        py_B=float(pk["baseline_B"].iloc[0]),
        py_q_M3a=q["M3a"], py_q_M2=q["M2"],
        py_status_M3a=status["M3a"].reshape(1, -1), py_status_M2=status["M2"].reshape(1, -1),
        py_reference_ssn=float(ref[0]) if ref else 0.0,
        models_sha256=models.sha256,
    )
    lv = s.levels()
    doc.update(NMCavH2=lv["NMCavH2"].reshape(1, -1), NMCavWB=lv["NMCavWB"].reshape(1, -1), NMgoalsSSN=lv["NMgoalsSSN"],
               FreqRatios=lv["FreqRatios"].reshape(1, -1), ReceiverFreq=float(lv["ReceiverFreq"]), usebl=float(lv["usebl"]))
    for m in (m for m in models.names if models.kind(m) == "eta"):   # BubbleBeat
        n = s.Sub_Sonication_Index.size
        F = bubble.features(s.parameters(n), n, models.spec(m))
        qb = np.full((n, 5), np.nan)
        sb = np.zeros(n)
        for j in range(n):
            p = models.predict(m, float(pk["dose_k"].iloc[j]), shift=float(F.shift[j]), in_range=bool(F.in_range[j]))
            sb[j] = STATUS[p.status]
            if p.ok:
                qb[j] = p.q
        lastj = [int(last.loc[k, "big"]) - 1 for k in ssns]
        doc.update({f"py_bb_{a}": np.asarray(getattr(F, a), float).reshape(1, -1)
                    for a in ("shift", "level", "sync", "sync_on", "level_on", "in_range", "u3c", "dz7", "dz8", "n_valid")})
        doc.update(py_q_bb_by_burst=qb, py_status_bb_by_burst=sb.reshape(1, -1),
                   **{f"py_q_{m}": qb[lastj], f"py_status_{m}": sb[lastj].reshape(1, -1)},
                   py_bb_problems=np.array(F.problems, dtype=object))
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"replay_mouse{mouse:02d}.mat"
    savemat(path, {"R": doc}, do_compression=True, oned_as="row")
    return path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mouse", type=int, nargs="+", default=list(range(1, 9)))
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    models = DeliveryModels.load()
    for m in a.mouse:
        p = export(m, a.out, models)
        print(f"wrote {p.relative_to(ROOT) if p.is_relative_to(ROOT) else p}  ({p.stat().st_size / 1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
