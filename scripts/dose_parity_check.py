"""Stage 0 of the NewScopeTool readout: is the online dose the dose the models were fit on?

    .venv/bin/python scripts/dose_parity_check.py            # all 145 recordings; ~7 min the first time, ~10 s after
    .venv/bin/python scripts/dose_parity_check.py --limit 8  # first 8 recordings, for a quick look

Reads every recording through ``fus.replay`` (zip -> per-recording cache in ``data/processed/online_replay``)
and writes ``results/online_dose/``. ``docs/newscopetool-integration/local-simulation-spec.md`` section 4 has the
tests and criteria:

* **T0.1 parity**: the online engine's dose against ``extract().to_dict()["cum_2nd_harmonic_xlsx"]`` on every
  recording, and per target (repeats summed) against ``results/histology/slices/doses.csv``. Relative error <= 1e-9.
* **T0.2 gain**: spectra x 0.1 and x 10 leave the dose alone. <= 1e-12.
* **T0.3 NMCavH2**: NewScopeTool's per-burst dB number (``ScopeTool_Decider.m`` lines 51-62, with ``fdivider`` and
  ``Hcorrection`` from the recording's zero-volt bursts) against dose. Reported, no criterion.
* **T0.4 baseline source**: dose with the mouse's first-fired target's baseline (all NewScopeTool has) against each
  target's own. Rule A3: median |change in log dose| < 0.05, maximum < 0.15.
* **T0.5 window**: +/-381 Hz (training), +/-900 Hz (ControlTool.m), +/-2000 Hz (ScriptTemplate.m). Reported.
* **T0.5b window centre**: the training window centred on the bin nearest 2 f0 + 31 Hz. The lab's two-AWG Controller
  Scripts drive the AWGs at F and F + 31 Hz and set ``parameters.f_0`` to their mean; the training files stored F as f0
  (their ``Tracker.FreqRatios(1)`` = (2F + 31)/F shows the same two tones). Reported.
* **T0.6 settings**: what each recording says about its own acquisition, for comparison with a live session.
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from fus import archive, replay
from fus.online import DOSE_SCALE, N_BASELINE_TRAIN, DeliveryModels, RunDose

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/online_dose"
HALF = {"w381": 20, "w900": 47, "w2000": 105}
TWO_AWG_OFFSET_HZ = 31.0  # 2 x the 15.5 Hz between the lab scripts' f_0 (mean of F and F + 31 Hz) and the training files' F
RULE_A3 = {"median": 0.05, "max": 0.15}
TOL_PARITY, TOL_GAIN = 1e-9, 1e-12
SETTING_KEYS = ["niscope.SampleRate", "niscope.NumSamples", "niscope.DecimateN", "niscope.ffttype",
                "niscope.fftaddwindow", "niscope.Tracker.ReceiverFreq", "niscope.Tracker.AreaSize",
                "niscope.Tracker.FreqRatios", "niscope.NAcquireBeforeUpdate", "AWG.AWG1.Frequency",
                "posx.DummyBursts", "posx.curPRF", "posx.NBursts", "posx.WBthresh", "posx.PcontrolKp"]


def load(limit: int | None) -> list[replay.ReplayRecording]:
    members = archive.recordings()[:limit]
    out = []
    for k, m in enumerate(members, 1):
        if not replay._cache_path(m).exists():
            print(f"  [{k}/{len(members)}] reading {m.filename}", flush=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(replay.read_recording(m))
    return out


def dose_with(rec: replay.ReplayRecording, half: int, gain: float = 1.0, baseline: float | None = None) -> float:
    """Dose through the engine from the cached window, own baseline unless ``baseline`` (a window sum) is given."""
    w = rec.window(half)
    run = RunDose(n_baseline=rec.n_baseline, baseline=baseline,
                  offset=float(N_BASELINE_TRAIN) if baseline is not None else None)
    for k in range(rec.n_baseline if baseline is not None else 0, rec.n_bursts):
        run.add(gain * rec.band[k, w])
    return run.dose


def dose_centred(rec: replay.ReplayRecording, shift_hz: float, half: int = HALF["w381"]) -> tuple[float, int]:
    """Dose with the window moved to the bin nearest ``2 * f0 + shift_hz`` (own baseline), and the shift in bins."""
    c = int(np.argmin(np.abs(rec.band_freq - (2 * rec.f0_hz + shift_hz))))
    w = np.arange(c - half, c + half + 1)
    run = RunDose(n_baseline=rec.n_baseline)
    for k in range(rec.n_bursts):
        run.add(rec.band[k, w])
    return run.dose, int(c - rec.window(half)[half])


def nm_db(rec: replay.ReplayRecording, w1_hz: float) -> np.ndarray:
    """``NMCavH2`` for every burst (ScopeTool_Decider.m 51-62, getDummys 740-747); H3 is the H2 band."""
    f, f0 = rec.band_freq, rec.f0_hz
    i1 = int(np.argmin(np.abs(f - (2 * f0 - w1_hz))))
    i2 = int(np.argmin(np.abs(f - (2 * f0 + w1_hz))))
    cb = np.arange(i1, i2 + 1)
    with np.errstate(divide="ignore"):
        cav2 = np.log10(rec.band[:, cb]).sum(axis=1) / len(cb)
    cav2[~np.isfinite(cav2)] = 0.0
    bl0 = rec.fdivider_log10
    hcorr = 20.0 * np.mean(cav2[: rec.n_baseline] - bl0)
    return 20.0 * (cav2 - bl0) - hcorr


def per_recording(recs: list[replay.ReplayRecording]) -> pd.DataFrame:
    meta = pd.read_csv(replay.RECORDINGS_CSV)[["mouse", "recording", "order", "session", "interlock"]]
    rows = []
    for r in recs:
        par = r.meta["_parity"]
        ext, eng = par["dose_extract"], par["dose_engine_raw"]
        d1, d01, d10 = dose_with(r, 20), dose_with(r, 20, 0.1), dose_with(r, 20, 10.0)
        rows.append(dict(
            mouse=r.mouse, recording=r.recording, position=r.position, n_bursts=r.n_bursts, n_baseline=r.n_baseline,
            dose_extract=ext, dose_engine_raw=eng, rel_err_raw=abs(eng - ext) / ext,
            dose_engine_cached=d1, rel_err_cached=abs(d1 - ext) / ext,
            rel_err_gain_0p1=abs(d01 - d1) / d1, rel_err_gain_10=abs(d10 - d1) / d1,
            carrier_hz=r.f0_hz, df_hz=r.df_hz, wb_thresh=r.wb_thresh))
    df = pd.DataFrame(rows).merge(meta, on=["mouse", "recording"], how="left")
    return df


def per_target(rec_df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    t = rec_df.groupby(["mouse", "position"], as_index=False)[cols].sum()
    doses = pd.read_csv(ROOT / "results/histology/slices/doses.csv").rename(columns={"target": "position"})
    t = t.merge(doses[["mouse", "position", "dose", "n_sonications"]], on=["mouse", "position"], how="left")
    t["rel_err_vs_doses_csv"] = np.where(t["dose"] > 0, (t["dose_engine_raw"] - t["dose"]).abs() / t["dose"], np.nan)
    return t


def nmcav_table(recs: list[replay.ReplayRecording], rec_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for r in recs:
        row = dict(mouse=r.mouse, recording=r.recording, position=r.position)
        for tag, w1 in (("w2000", 2000.0), ("w900", 900.0)):
            v = nm_db(r, w1)[r.n_baseline:]
            row[f"mean_db_{tag}"], row[f"sum_db_{tag}"] = float(np.mean(v)), float(np.sum(v))
            hh = 20.0 * r.hh[r.n_baseline:]
            ok = np.isfinite(hh) & np.isfinite(v)
            row[f"corr_with_20hh_{tag}"] = float(np.corrcoef(v[ok], hh[ok])[0, 1]) if ok.sum() > 3 else np.nan
        rows.append(row)
    return pd.DataFrame(rows).merge(rec_df[["mouse", "recording", "dose_extract"]], on=["mouse", "recording"])


def baseline_source(recs: list[replay.ReplayRecording], rec_df: pd.DataFrame, models: DeliveryModels) -> pd.DataFrame:
    by_key = {(r.mouse, r.recording): r for r in recs}
    rows = []
    for mouse, g in rec_df.groupby("mouse"):
        g = g.sort_values("order")
        first = by_key[(mouse, g.iloc[0]["recording"])]
        b_session = float(first.area(20)[: first.n_baseline].mean())
        for row in g.itertuples():
            r = by_key[(mouse, row.recording)]
            own = dose_with(r, 20)
            ses = dose_with(r, 20, baseline=b_session)
            rows.append(dict(mouse=mouse, recording=row.recording, position=r.position, order=row.order,
                             first_fired=bool(row.order == g["order"].min()), dose_own=own, dose_session=ses,
                             delta_log=float(np.log(ses / own)),
                             B_own=float(r.area(20)[: r.n_baseline].mean()), B_session=b_session))
    df = pd.DataFrame(rows)
    pts = []
    for r in df.itertuples():
        a, b = models.predict("M3a", r.dose_own), models.predict("M3a", r.dose_session)
        pts.append(100 * (b.q[2] - a.q[2]) if a.ok and b.ok else np.nan)
    df["delta_m3a_median_points"] = pts
    return df


def window_table(recs: list[replay.ReplayRecording]) -> pd.DataFrame:
    rows = []
    for r in recs:
        row = dict(mouse=r.mouse, recording=r.recording, position=r.position)
        for tag, h in HALF.items():
            row[f"dose_{tag}"] = dose_with(r, h)
        row["dose_w381_centre_plus31hz"], row["centre_shift_bins"] = dose_centred(r, TWO_AWG_OFFSET_HZ)
        rows.append(row)
    return pd.DataFrame(rows)


def settings_table(recs: list[replay.ReplayRecording]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for r in recs:
        row = dict(mouse=r.mouse, recording=r.recording, f0_hz=r.f0_hz, df_hz=r.df_hz, n_freq=r.n_freq,
                   sample_rate_hz=r.sample_rate_hz, prf_hz=r.prf_hz, n_baseline=r.n_baseline)
        for k in SETTING_KEYS:
            v = r.meta.get(k)
            row[k] = json.dumps(v) if isinstance(v, list) else v
        rows.append(row)
    df = pd.DataFrame(rows)
    flat = {r.recording + f"_{r.mouse}": r.meta for r in recs}
    keys = sorted({k for m in flat.values() for k in m if not k.startswith("_")})
    varying = []
    for k in keys:
        vals = {json.dumps(m.get(k)) for m in flat.values()}
        if len(vals) > 1 and not any(s in k.lower() for s in ("time", "name", "dir", "date", "path", "file")):
            varying.append(dict(key=k, n_distinct=len(vals), examples="; ".join(sorted(vals)[:3])))
    return df, pd.DataFrame(varying)


def spearman(a, b) -> float:
    ok = np.isfinite(a) & np.isfinite(b)
    return float(spearmanr(a[ok], b[ok])[0]) if ok.sum() > 3 else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    recs = load(a.limit)
    models = DeliveryModels.load()
    rec_df = per_recording(recs)
    tgt = per_target(rec_df, ["dose_extract", "dose_engine_raw"])
    nmc = nmcav_table(recs, rec_df)
    base = baseline_source(recs, rec_df, models)
    win = window_table(recs)
    sett, varying = settings_table(recs)

    rec_df.to_csv(OUT / "parity.csv", index=False)
    tgt.to_csv(OUT / "parity_targets.csv", index=False)
    nmc.to_csv(OUT / "nmcav_vs_dose.csv", index=False)
    base.to_csv(OUT / "baseline_source.csv", index=False)
    win.to_csv(OUT / "window_sensitivity.csv", index=False)
    sett.to_csv(OUT / "acquisition_settings.csv", index=False)
    varying.to_csv(OUT / "acquisition_settings_varying.csv", index=False)

    # ---- summaries ---------------------------------------------------------------------------------
    s: dict = {}
    s["n_recordings"], s["n_targets"] = len(rec_df), len(tgt)
    s["t01_max_rel_err_raw"] = float(rec_df["rel_err_raw"].max())
    s["t01_max_rel_err_cached"] = float(rec_df["rel_err_cached"].max())
    imaged = tgt[tgt["dose"] > 0]
    s["t01_n_imaged_targets"] = len(imaged)
    s["t01_max_rel_err_vs_doses_csv"] = float(imaged["rel_err_vs_doses_csv"].max()) if len(imaged) else float("nan")
    s["t02_max_rel_err_gain"] = float(max(rec_df["rel_err_gain_0p1"].max(), rec_df["rel_err_gain_10"].max()))
    s["t01_pass"] = s["t01_max_rel_err_raw"] <= TOL_PARITY and s["t01_max_rel_err_cached"] <= TOL_PARITY and (
        not len(imaged) or s["t01_max_rel_err_vs_doses_csv"] <= TOL_PARITY)
    s["t02_pass"] = s["t02_max_rel_err_gain"] <= TOL_GAIN

    tdose = nmc.groupby(["mouse", "position"], as_index=False).agg(
        dose=("dose_extract", "sum"), mean_db_w2000=("mean_db_w2000", "mean"), sum_db_w2000=("sum_db_w2000", "sum"),
        mean_db_w900=("mean_db_w900", "mean"), sum_db_w900=("sum_db_w900", "sum"))
    for tag in ("w2000", "w900"):
        s[f"t03_spearman_dose_vs_mean_db_{tag}"] = spearman(tdose["dose"].to_numpy(), tdose[f"mean_db_{tag}"].to_numpy())
        s[f"t03_spearman_dose_vs_sum_db_{tag}"] = spearman(tdose["dose"].to_numpy(), tdose[f"sum_db_{tag}"].to_numpy())
        s[f"t03_median_corr_with_20hh_{tag}"] = float(nmc[f"corr_with_20hh_{tag}"].median())
    s["t03_spearman_dose_vs_mean_db_min"] = min(s["t03_spearman_dose_vs_mean_db_w2000"], s["t03_spearman_dose_vs_mean_db_w900"])

    nf = base[~base["first_fired"]]
    s["t04_n_compared"] = len(nf)
    s["t04_median_abs_delta_log"] = float(nf["delta_log"].abs().median())
    s["t04_p90_abs_delta_log"] = float(nf["delta_log"].abs().quantile(0.9))
    s["t04_max_abs_delta_log"] = float(nf["delta_log"].abs().max())
    s["t04_median_delta_log_signed"] = float(nf["delta_log"].median())
    pts = nf["delta_m3a_median_points"].abs().dropna()
    s["t04_median_abs_points"], s["t04_max_abs_points"] = (float(pts.median()), float(pts.max())) if len(pts) else (np.nan, np.nan)
    s["t04_rule_a3_met"] = bool(s["t04_median_abs_delta_log"] < RULE_A3["median"] and s["t04_max_abs_delta_log"] < RULE_A3["max"])
    by_mouse = nf.groupby("mouse")["delta_log"].apply(lambda v: v.abs().median())
    s["t04_worst_mouse"], s["t04_worst_mouse_median"] = int(by_mouse.idxmax()), float(by_mouse.max())

    wt = win.groupby(["mouse", "position"], as_index=False)[["dose_w381", "dose_w900", "dose_w2000", "dose_w381_centre_plus31hz"]].sum()
    for tag in ("w900", "w2000"):
        d = np.log(win[f"dose_{tag}"] / win["dose_w381"])
        s[f"t05_median_abs_delta_log_{tag}"], s[f"t05_max_abs_delta_log_{tag}"] = float(d.abs().median()), float(d.abs().max())
        s[f"t05_spearman_targets_{tag}_vs_w381"] = spearman(wt[f"dose_{tag}"].to_numpy(), wt["dose_w381"].to_numpy())
    truth = pd.read_csv(replay.TRUTH_CSV)[["mouse", "target", "gfp_fraction"]].rename(columns={"target": "position"})
    wj = wt.merge(truth, on=["mouse", "position"])
    wj = wj[wj["dose_w381"] > 0.05]
    for tag in HALF:
        s[f"t05_spearman_with_gfp_{tag}"] = spearman(wj[f"dose_{tag}"].to_numpy(), wj["gfp_fraction"].to_numpy())
    s["t05_n_targets_with_gfp"] = len(wj)
    d = np.log(win["dose_w381_centre_plus31hz"] / win["dose_w381"])
    s["t05b_shift_bins"] = sorted({int(x) for x in win["centre_shift_bins"]})
    s["t05b_median_abs_delta_log"], s["t05b_max_abs_delta_log"] = float(d.abs().median()), float(d.abs().max())
    s["t05b_median_delta_log_signed"] = float(d.median())
    dt = np.log(wt["dose_w381_centre_plus31hz"] / wt["dose_w381"])
    s["t05b_targets_median_abs_delta_log"], s["t05b_targets_max_abs_delta_log"] = float(dt.abs().median()), float(dt.abs().max())
    pts = []
    for d0, d1 in zip(wt["dose_w381"], wt["dose_w381_centre_plus31hz"]):
        pa, pb = models.predict("M3a", float(d0)), models.predict("M3a", float(d1))
        pts.append(abs(100 * (pb.q[2] - pa.q[2])) if pa.ok and pb.ok else np.nan)
    pts = pd.Series(pts).dropna()
    s["t05b_n_targets_in_range"] = len(pts)
    s["t05b_median_abs_points"], s["t05b_max_abs_points"] = float(pts.median()), float(pts.max())

    s["t06_carriers_hz"] = sorted({float(x) for x in sett["f0_hz"]})
    s["t06_df_hz"] = sorted({round(float(x), 4) for x in sett["df_hz"]})
    s["t06_n_freq"] = sorted({int(x) for x in sett["n_freq"]})
    s["t06_n_baseline"] = sorted({int(x) for x in sett["n_baseline"]})
    s["t06_n_varying_keys"] = len(varying)
    (OUT / "summary.json").write_text(json.dumps(s, indent=2, default=float) + "\n")
    write_readme(s, base, sett, varying, a.limit)
    print(json.dumps({k: v for k, v in s.items() if k.endswith("pass") or "max" in k or "median" in k or k.endswith("met")},
                     indent=1, default=float))
    return 0 if s["t01_pass"] and s["t02_pass"] else 1


def write_readme(s: dict, base: pd.DataFrame, sett: pd.DataFrame, varying: pd.DataFrame, limit: int | None) -> None:
    ok = lambda b: "PASS" if b else "FAIL"  # noqa: E731
    first = sett.iloc[0] if len(sett) else {}
    text = f"""# Online dose, Stage 0 ({s['n_recordings']} recordings, {s['n_targets']} targets{', LIMITED RUN' if limit else ''})

Written by `scripts/dose_parity_check.py`; spec: `docs/newscopetool-integration/local-simulation-spec.md` section 4.
Does the dose a live tool can compute equal the dose the models were fit on, and how far do the live
tool's conveniences (one baseline per session, the controller's band) move it?

| Test | Criterion | Result | |
|---|---|---|---|
| T0.1 parity, every recording | relative error <= {TOL_PARITY:g} | max {s['t01_max_rel_err_raw']:.2e} (raw spectra), {s['t01_max_rel_err_cached']:.2e} (cached window) | {ok(s['t01_max_rel_err_raw'] <= TOL_PARITY and s['t01_max_rel_err_cached'] <= TOL_PARITY)} |
| T0.1 parity, per target against `doses.csv` | relative error <= {TOL_PARITY:g} | max {s['t01_max_rel_err_vs_doses_csv']:.2e} over {s['t01_n_imaged_targets']} imaged sonicated targets (Mouse 1 T1 = its 3 recordings summed) | {ok(s['t01_max_rel_err_vs_doses_csv'] <= TOL_PARITY) if s['t01_n_imaged_targets'] else 'n/a'} |
| T0.2 gain (x0.1, x10) | <= {TOL_GAIN:g} | max {s['t02_max_rel_err_gain']:.2e} | {ok(s['t02_pass'])} |
| T0.4 session baseline vs own | rule A3: median |change in log dose| < {RULE_A3['median']}, max < {RULE_A3['max']} | median {s['t04_median_abs_delta_log']:.3f}, 90th percentile {s['t04_p90_abs_delta_log']:.3f}, max {s['t04_max_abs_delta_log']:.3f} over {s['t04_n_compared']} non-first targets | {ok(s['t04_rule_a3_met'])} |

## T0.4 baseline source

`NewScopeTool` acquires zero-volt bursts once, for the first target, and zeroes `NMPREs` again before every later target
(`ScopeToolController.m` lines 881 and 342), so a live dose can only use that one baseline. Each mouse's first-fired
recording sets `B`; every other recording's dose is recomputed with it and compared with its own-baseline dose.
Signed median change in log dose {s['t04_median_delta_log_signed']:+.3f}. Through the M3a median prediction that is a
median {s['t04_median_abs_points']:.1f} points of GFP+ and at most {s['t04_max_abs_points']:.1f} points. Worst mouse:
Mouse {s['t04_worst_mouse']} (median |change| {s['t04_worst_mouse_median']:.3f}). Per recording: `baseline_source.csv`.

## T0.3 the controller's dB number is not dose

Port of `ScopeTool_Decider.m` lines 51-62 (`NMCavH2`) with `fdivider` and `Hcorrection` from each recording's own
zero-volt bursts and `FreqRatios = [2 2 2.5 1.5]`, so H3 is the H2 band. Across targets, Spearman correlation of dose with
the mean of `NMCavH2` over the sonicating bursts: {s['t03_spearman_dose_vs_mean_db_w2000']:+.2f} (band +/-2000 Hz, `ScriptTemplate.m`) and
{s['t03_spearman_dose_vs_mean_db_w900']:+.2f} (+/-900 Hz, `ControlTool.m`); with the sum: {s['t03_spearman_dose_vs_sum_db_w2000']:+.2f} and {s['t03_spearman_dose_vs_sum_db_w900']:+.2f}.
While the controller is regulating, `NMCavH2` sits near the goal, so its mean says little about dose. Median within-recording
correlation of the port with the older controller's own stored `HH` (x20): {s['t03_median_corr_with_20hh_w2000']:.2f} (+/-2000 Hz) and
{s['t03_median_corr_with_20hh_w900']:.2f} (+/-900 Hz); a value near 1 would mean the old and new controllers compute the same number.
Per recording: `nmcav_vs_dose.csv`.

## T0.5 window width

Median |change in log dose| against the training window (+/-381 Hz, 41 bins): {s['t05_median_abs_delta_log_w900']:.3f} at +/-900 Hz,
{s['t05_median_abs_delta_log_w2000']:.3f} at +/-2000 Hz (max {s['t05_max_abs_delta_log_w900']:.3f} and {s['t05_max_abs_delta_log_w2000']:.3f}). Target ranks agree
(Spearman {s['t05_spearman_targets_w900_vs_w381']:.3f} and {s['t05_spearman_targets_w2000_vs_w381']:.3f}), but the numbers do not, and the models were fit
on the narrow one. Descriptive only: Spearman of dose with GFP+ fraction over the {s['t05_n_targets_with_gfp']} imaged targets is
{s['t05_spearman_with_gfp_w381']:.2f} / {s['t05_spearman_with_gfp_w900']:.2f} / {s['t05_spearman_with_gfp_w2000']:.2f} for the three windows (not a model comparison).
`NMbandH2` indices must not be reused for the dose window. Per recording: `window_sensitivity.csv`.

**Window centre (T0.5b).** The lab's two-AWG Controller Scripts drive the AWGs at F and F + 31 Hz and set
`parameters.f_0` to their mean, F + 15.5 Hz; the training files stored F (their `Tracker.FreqRatios(1)` = (2F + 31)/F
shows the same two tones). 2 f_0 is then 31 Hz higher than in training, which moves the window's centre bin up by
{', '.join(str(b) for b in s['t05b_shift_bins'])} bins. Median |change in log dose| {s['t05b_median_abs_delta_log']:.4f} per recording (signed median {s['t05b_median_delta_log_signed']:+.4f}; max
{s['t05b_max_abs_delta_log']:.4f}); per target {s['t05b_targets_median_abs_delta_log']:.4f} (max {s['t05b_targets_max_abs_delta_log']:.4f}); M3a median
moves {s['t05b_median_abs_points']:.2f} points (max {s['t05b_max_abs_points']:.2f}) over the {s['t05b_n_targets_in_range']} targets in the models' range.
Per recording: `window_sensitivity.csv` (`dose_w381_centre_plus31hz`, `centre_shift_bins`). The readout centres on
`parameters.NMDoseF0` when the session sets it and on `f_0` otherwise; the decider's header and `matlab/README.md` give the
Controller Script line, `parameters.NMDoseF0 = AWG.AWG1.Frequency`, that puts the window where training had it. The NewScopeTool
trial (`newscopetool_trial.json`) ran with it and compared the window with 2 f_0.

## T0.6 acquisition settings of the recordings

Carrier {s['t06_carriers_hz']} Hz; bin width {s['t06_df_hz']} Hz; spectrum length {s['t06_n_freq']} bins; zero-volt bursts {s['t06_n_baseline']}.
FFT type / window (`niscope.ffttype`, `niscope.fftaddwindow`) and the tracker settings are in `acquisition_settings.csv`; the
{s['t06_n_varying_keys']} fields that differ between recordings are in `acquisition_settings_varying.csv`. Compare them with a live
session before trusting a live dose (integration-spec assumption A2; `matlab/check_session_file.m` does it for one file saved
by NewScopeTool). First recording: ffttype {first.get('niscope.ffttype', '?')}, window {first.get('niscope.fftaddwindow', '?')}, sample rate {first.get('niscope.SampleRate', '?')}.

## Not written by this script

`training_fft_check.csv` (`scripts/check_training_fft.py`): the stored spectra of four recordings (Mice 1, 7, 8 and 24)
recomputed from their stored waveforms with the formula of the PicoScope code NewScopeTool runs
(`Devices/PicoScope3403Dn/MyniScopeReadFFTnew.m`, `ffttype` 2); the columns give how far they differ. That is the part of
assumption A2 that can be settled from the recordings: the scale of a spectrum NewScopeTool computes for that scope is the
training scale. What the lab's PC is set to at the moment is not in any recording.

`newscopetool_trial.json` (`scripts/newscopetool_trial.py`): the lab's NewScopeTool run on this Mac with emulated devices and
the readout installed (`matlab/harness_only/newscopetool_trial/README.md` says what is emulated).

### The MATLAB readout's results

`matlab/run_checks.m` replays Mice 1-8 through the MATLAB code (`dose_update.m`, `predict_delivery_core.m`,
`DeliveryPredictorTool.m`) and writes `matlab_checks.json` (every check, with the SHA-256 of the models file it ran
against) and `matlab_parity_out.csv` (per recording: session-baseline dose, both models' quantiles, the table text).
`tests/test_delivery_models_parity.py` compares them with the Python engine and with `baseline_source.csv` here.
"""
    (OUT / "README.md").write_text(text)


if __name__ == "__main__":
    raise SystemExit(main())
