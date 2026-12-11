"""BubbleBeat in the readout (``fus.bubble``, the ``BubbleBeat`` entry of ``matlab/delivery_models.json``).

Exploratory, post hoc (``final_model/live.py``). These tests hold the live features to the training features: the
running versions must equal ``final_model``'s definitions after every burst, see only the bursts up to the one being
shown, and at the end of each target reproduce the values the model was fit on. ``matlab/check_bubblebeat.m`` holds
the MATLAB twin to the same numbers (``py_bb_*`` in the replay files).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from fus import bubble, online, replay

needs_models = pytest.mark.skipif(not online.MODELS_JSON.exists(), reason="matlab/delivery_models.json not built")


@pytest.fixture(scope="module")
def models():
    return online.DeliveryModels.load()


@pytest.fixture(scope="module")
def spec(models):
    return models.spec("BubbleBeat")


def _plain_spec(**kw) -> bubble.BubbleSpec:
    """Round constants, so the arithmetic of a test can be followed by hand."""
    base = dict(beta0=-1.5, beta1=1.5, gamma=0.2, u_mean=-0.5, theta7=0.1, theta8=0.2, mu_u=0.9, sd_u=0.05,
                mu_z7=0.35, sd_z7=0.15, mu_z8=0.03, sd_z8=0.02, min_sync_bursts=45, min_level_bursts=10)
    base.update(kw)
    return bubble.BubbleSpec(**base)


def _session(n_per=(60, 70, 50), seed=0, goal=(15.0, 17.0)):
    """A made-up NewScopeTool session: per-burst harmonic and wideband levels (dB, x20 units) for three targets."""
    rng = np.random.default_rng(seed)
    ssn, H, W = [], [], []
    for k, m in enumerate(n_per, start=1):
        ramp = np.minimum(np.arange(m) / 8.0, 1.0)            # the controller ramps up to the goal
        h = goal[0] * ramp + rng.normal(0.6, 0.4, m)
        w = 0.05 * h + rng.normal(1.0, 0.1 * k, m)
        ssn += [k] * m
        H.append(h)
        W.append(w)
    return dict(Sub_Sonication_Index=np.asarray(ssn, float), NMCavH2=np.concatenate(H), NMCavWB=np.concatenate(W),
                NMgoalsSSN=np.tile(goal, (len(n_per), 1)), FreqRatios=[2, 2, 2.5, 1.5], ReceiverFreq=1.7e6, usebl=0)


# ---------------------------------------------------------------------------
# the running features
# ---------------------------------------------------------------------------


def test_running_sync_is_the_training_definition_after_every_burst():
    rng = np.random.default_rng(1)
    h = 20 + rng.normal(0, 1, 90)
    w = 0.4 * h + rng.normal(0, 0.7, 90)
    z7, z8 = bubble.running_sync(h, w)
    for n in range(3, 91):          # final_model.features: corrcoef, and cov (ddof 1) over var (ddof 0) + EPS
        assert z7[n - 1] == pytest.approx(np.corrcoef(h[:n], w[:n])[0, 1], abs=1e-9)
        assert z8[n - 1] == pytest.approx(np.cov(h[:n], w[:n])[0, 1] / (np.var(h[:n]) + 1e-12), abs=1e-9)
    assert np.all(z7[:2] == 0) and np.all(z8[:2] == 0)
    z7, z8 = bubble.running_sync(np.full(10, 3.0), rng.normal(size=10))   # no spread in one series: 0, as in training
    assert np.all(z7 == 0) and np.all(z8 == 0)


def test_running_sync_does_not_see_a_scale_or_an_offset():
    rng = np.random.default_rng(2)
    h, w = rng.normal(0.8, 0.05, 60), rng.normal(0.1, 0.02, 60)
    a7, a8 = bubble.running_sync(h, w)
    b7, b8 = bubble.running_sync(20 * h + 3, 20 * w - 1)   # NewScopeTool's x20 dB, and any constant correction
    assert np.allclose(a7, b7, atol=1e-9) and np.allclose(a8, b8, atol=1e-6)


def test_running_hh_rel_starts_at_the_first_burst_at_the_goal():
    rel, cnt = bubble.running_hh_rel(np.array([0.5, 0.6, 0.8, 0.9, 0.7]), 0.7, 0.8)
    assert np.all(np.isnan(rel[:2])) and list(cnt) == [0, 0, 1, 2, 3]
    assert rel[2:] == pytest.approx([0.8 / 0.75, 0.85 / 0.75, 0.8 / 0.75])
    rel, cnt = bubble.running_hh_rel(np.array([0.1, 0.2]), 0.7, 0.8)
    assert np.all(np.isnan(rel)) and np.all(cnt == 0)


# ---------------------------------------------------------------------------
# a session's features
# ---------------------------------------------------------------------------


def test_features_are_causal_later_bursts_change_nothing_before_them():
    sp = _plain_spec()
    P = _session()
    n = P["Sub_Sonication_Index"].size
    full = bubble.features(P, n, sp)
    rng = np.random.default_rng(5)
    for j in (1, 20, 44, 45, 59, 60, 100, 129, 130, 179):
        Q = {k: (np.array(v, float, copy=True) if isinstance(v, np.ndarray) else v) for k, v in P.items()}
        Q["NMCavH2"][j + 1:] = rng.normal(30, 5, n - j - 1)   # anything at all after burst j
        Q["NMCavWB"][j + 1:] = rng.normal(5, 2, n - j - 1)
        later = bubble.features(Q, n, sp)
        upto = bubble.features(P, j + 1, sp)                    # the decider's call at burst j + 1
        for k, v in full.at(j).items():
            assert later.at(j)[k] == pytest.approx(v, nan_ok=True), (j, k)
            assert upto.at(j)[k] == pytest.approx(v, nan_ok=True), (j, k)


def test_sync_waits_for_its_bursts_and_is_zero_for_a_mouses_first_target():
    sp = _plain_spec()
    P = _session()
    F = bubble.features(P, P["Sub_Sonication_Index"].size, sp)
    first = np.flatnonzero(P["Sub_Sonication_Index"] == 1)
    assert not F.sync_on[first[:44]].any() and F.sync_on[first[44:]].all()
    assert np.all(F.sync[first] == 0) and np.all(F.dz7[first] == 0) and np.all(F.dz8[first] == 0)
    second = np.flatnonzero(P["Sub_Sonication_Index"] == 2)
    assert not F.sync_on[second[:44]].any() and F.sync_on[second[44:]].all()
    assert np.any(F.sync[second[44:]] != 0)
    # the second target against the mean of both: dz7 = (z2 - z1) / 2 at its last burst
    z1, z2 = F.per_target[1]["z7"], F.per_target[2]["z7"]
    assert F.dz7[second[-1]] == pytest.approx(z2 - (z1 + z2) / 2)
    # a target of fewer than 45 bursts never counts, for itself or for the later ones
    P2 = _session(n_per=(60, 30, 50))
    G = bubble.features(P2, P2["Sub_Sonication_Index"].size, sp)
    assert not G.per_target[2]["sync_on"]
    z1, z3 = G.per_target[1]["z7"], G.per_target[3]["z7"]
    assert G.dz7[-1] == pytest.approx(z3 - (z1 + z3) / 2)


def test_level_is_the_mean_goal_ratio_of_the_targets_so_far():
    sp = _plain_spec()
    P = _session()
    F = bubble.features(P, P["Sub_Sonication_Index"].size, sp)
    s = P["Sub_Sonication_Index"]
    rel = [F.per_target[k]["hh_rel"] for k in (1, 2, 3)]
    for k in (1, 2, 3):
        j = F.per_target[k]["last_col"]
        u = (np.mean(rel[:k]) - sp.mu_u) / sp.sd_u
        assert F.u3c[j] == pytest.approx(u) and F.level[j] == pytest.approx(sp.gamma * (u - sp.u_mean))
    # before the first target has 10 bursts after its crossing there is no level; the second target starts from the first's
    first = np.flatnonzero(s == 1)
    h = P["NMCavH2"][first]
    cross = int(np.flatnonzero(h >= 15.0)[0])
    assert not F.level_on[first[: cross + 9]].any() and F.level_on[first[cross + 9:]].all()
    second = np.flatnonzero(s == 2)
    assert F.u3c[second[0]] == pytest.approx((rel[0] - sp.mu_u) / sp.sd_u)


def test_missing_levels_are_skipped_and_a_target_with_none_says_so():
    sp = _plain_spec()
    P = _session()
    P["NMCavH2"] = P["NMCavH2"].copy()
    P["NMCavH2"][5:15] = np.nan
    F = bubble.features(P, P["Sub_Sonication_Index"].size, sp)
    assert F.n_valid[14] == 5 and F.n_valid[15] == 6
    assert F.column_problems(14) == []
    P["NMCavWB"] = P["NMCavWB"].copy()
    P["NMCavWB"][np.flatnonzero(P["Sub_Sonication_Index"] == 3)] = np.nan
    F = bubble.features(P, P["Sub_Sonication_Index"].size, sp)
    j = F.per_target[3]["last_col"]
    assert F.n_valid[j] == 0 and not F.sync_on[j]
    assert F.column_problems(j) == ["no finite harmonic/wideband level in the 50 bursts of this target so far"]
    third = np.flatnonzero(P["Sub_Sonication_Index"] == 3)
    assert F.column_problems(third[8]) == []                    # nine bursts: not yet


def test_settings_that_change_the_levels_are_flagged():
    sp = _plain_spec()
    P = _session()
    assert bubble.settings_problems(P, sp) == []
    for change, words in ((dict(usebl=1), "usebl is on"), (dict(FreqRatios=[3, 2, 2.5, 1.5]), "FreqRatios(1:2) = [3 2]"),
                          (dict(ReceiverFreq=0.66e6), "ReceiverFreq 0.66 MHz")):
        probs = bubble.settings_problems({**P, **change}, sp)
        assert len(probs) == 1 and words in probs[0], probs
    probs = bubble.settings_problems({k: v for k, v in P.items() if k != "NMCavWB"}, sp)
    assert len(probs) == 1 and "no NMCavH2 / NMCavWB" in probs[0]


def test_a_feature_outside_the_training_range_is_out_of_range():
    sp = _plain_spec(range_u3c=(-1.0, 1.0))
    P = _session()
    F = bubble.features(P, P["Sub_Sonication_Index"].size, sp)
    j = F.per_target[3]["last_col"]
    assert not (-1.0 <= F.u3c[j] <= 1.0) and not F.in_range[j]


# ---------------------------------------------------------------------------
# the model: its table, its lookup, and the training targets
# ---------------------------------------------------------------------------


@needs_models
def test_the_entry_is_the_default_and_exploratory(models):
    m = models.doc["models"]["BubbleBeat"]
    assert models.default == "BubbleBeat" and m["kind"] == "eta"
    assert "EXPLORATORY" in m["badge"] and "record" in m and "test_mice_7_8" not in m
    assert m["record"]["kind"] == "loao_mice_1_8" and m["fit"]["mice"] == list(range(1, 9))
    assert any("not something to aim for" in s for s in m["limits"])
    assert any("Not a controller input" in s for s in m["limits"])
    t = np.asarray(m["table"])
    g = np.asarray(m["eta_grid"])
    assert t.shape == (g.size, 5) and np.all(np.diff(g) > 0) and np.all(np.diff(t, axis=1) >= 0)
    lo, hi = m["fit"]["eta_fit_range"]
    fit = (g >= lo) & (g <= hi)
    assert np.all(np.diff(t[fit, 2]) > 0), "median rises with eta where the model was fit"
    assert np.all(np.diff(t[:, 2]) >= -1e-3), "and does not fall elsewhere (0 at the low end: counts of 0 cells)"
    assert m["mc_standard_error_max_points"] < 1.0


def _same(a, b, where=""):
    if isinstance(a, dict):
        assert isinstance(b, dict) and set(a) == set(b), where
        for k in a:
            _same(a[k], b[k], f"{where}.{k}")
    elif isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), where
        for i, (x, y) in enumerate(zip(a, b)):
            _same(x, y, f"{where}[{i}]")
    elif isinstance(a, float) or isinstance(b, float):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-12), where
    else:
        assert a == b, where


def test_the_entry_carries_the_committed_refit(models):
    """The file's constants are ``final_model/live.py``'s last fit and its record is that run's scores, so a refit
    without a re-export (or an export from another fit) fails here."""
    import json
    from pathlib import Path

    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    params = json.loads((root / "final_model" / "results" / "live_bubblebeat_params.json").read_text())
    m = models.doc["models"]["BubbleBeat"]
    for part in ("coefficients", "features", "fit"):
        _same(m[part], params[part], part)
    rec = m["record"]
    scores = pd.read_csv(root / rec["source"]).set_index("model")
    for key, row in (("", "BubbleBeat_live"), ("dose_only", "B0_linear_dose"), ("as_fitted", "BubbleBeat_as_fitted")):
        r, s = (rec[key] if key else rec), scores.loc[row]
        assert r["logit_rmse"] == pytest.approx(s["rmse"], rel=1e-12), row
        assert r["rmse_points"] == pytest.approx(s["rmse_points"], rel=1e-12), row
        assert r["d_elpd_vs_dose_only"] == pytest.approx(s["d_elpd_vs_b0"], abs=1e-12), row
        assert (r["inside_90"], r["inside_50"]) == (s["inside_90"], s["inside_50"]), row
        assert r["mice_better_than_dose_only"] == s["mice_better_rmse_than_b0"], row


@needs_models
def test_predict_uses_eta_and_its_own_dose_range(models, spec):
    lo, hi = models.doc["models"]["BubbleBeat"]["dose_range"]
    with pytest.raises(ValueError):
        models.predict("BubbleBeat", 1.0)                        # the terms are needed
    assert models.predict("BubbleBeat", lo * 0.99, shift=0.0).status == "below_range"
    assert models.predict("BubbleBeat", hi * 1.01, shift=0.0).status == "above_range"
    assert models.predict("BubbleBeat", float("nan"), shift=0.0).status == "no_dose"
    p = models.predict("BubbleBeat", 1.0, shift=0.0, in_range=False)
    assert p.status == "out_of_range" and not p.ok and "outside the range" in online.percent_text(p)
    a, b = models.predict("BubbleBeat", 1.0, shift=0.0), models.predict("BubbleBeat", 1.0, shift=0.5)
    assert a.ok and b.ok and b.q[2] > a.q[2]
    assert a.eta == pytest.approx(spec.beta0) and b.eta == pytest.approx(spec.beta0 + 0.5)
    g = np.asarray(models.doc["models"]["BubbleBeat"]["eta_grid"])
    t = np.asarray(models.doc["models"]["BubbleBeat"]["table"])
    i = 150
    node = models.predict("BubbleBeat", math.exp((g[i] - spec.beta0) / spec.beta1), shift=0.0)
    assert node.q == pytest.approx(tuple(t[i]), abs=1e-9)


def _training_targets():
    pytest.importorskip("final_model")
    from final_model.live import load
    d, _ = load()
    return d


@needs_models
@pytest.mark.parametrize("mouse", range(1, 9))
def test_end_of_target_features_are_the_ones_the_model_was_fit_on(models, spec, mouse):
    """Replaying the mouse's session, BubbleBeat's features at each target's last burst are its training features.

    The replay's harmonic and wideband levels are the older controller's (x20), its goals the recording's first; each
    recording is one SSN. Mouse 1's first target is three recordings in training, so its sync terms are compared for
    Mice 2-8 only (its level, a mean over recordings, compares for all).
    """
    try:
        recs = replay.load_mouse(mouse)
    except Exception as e:  # noqa: BLE001  no zip and no cache on this machine
        pytest.skip(f"replay recordings not available: {e}")
    d = _training_targets()
    s = replay.build_struct(recs)
    n = s.Sub_Sonication_Index.size
    F = bubble.features(s.parameters(n), n, spec)
    assert F.problems == []
    rows = d[d.mouse == mouse]
    assert len(rows)
    for r in rows.itertuples():
        t = F.per_target[int(r.ord)]                    # the target's last recording, in firing order
        j = t["last_col"]
        assert F.level_on[j] and F.u3c[j] == pytest.approx(r.u3_causal, abs=1e-9), (mouse, r.target)
        assert F.sync_on[j] and F.in_range[j], (mouse, r.target)
        if mouse != 1:
            assert t["z7"] == pytest.approx(r.z7_hh_wb_corr, abs=1e-9), (mouse, r.target)
            assert t["z8"] == pytest.approx(r.z8_wb_on_hh_slope, abs=1e-6), (mouse, r.target)
            assert F.dz7[j] == pytest.approx(r.z7_cc, abs=1e-9) and F.dz8[j] == pytest.approx(r.z8_cc, abs=1e-6)
            eta = spec.beta0 + spec.beta1 * math.log(r.dose) + F.shift[j]
            want = (spec.beta0 + spec.beta1 * math.log(r.dose) + spec.gamma * (r.u3_causal - spec.u_mean)
                    + spec.theta7 * r.z7_cc + spec.theta8 * r.z8_cc)
            assert eta == pytest.approx(want, abs=1e-6)
