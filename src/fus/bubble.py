"""Live BubbleBeat: the features the NewScopeTool readout computes during a session, and its prediction.

EXPLORATORY, POST HOC. BubbleBeat (``final_model/``, alias ``M8_comod_animal_ridge``) was built after the Mice 7-8
labels existed. The readout runs a causal refit of it (``final_model/live.py``): every feature uses only the targets
fired so far, so it can be computed at each burst.

    eta = beta0 + beta1 * log(dose) + level + sync
    level = gamma * (u3c - u_mean)          the mouse's level, from how well the controller held its harmonic goal
    sync  = theta7 * dz7 + theta8 * dz8      how the harmonic and wideband levels moved together, against this mouse's
                                             earlier targets

* ``hh_rel`` of a target: mean harmonic level (``NMCavH2``) from the first burst at or above the goal's lower edge,
  divided by the goal's midpoint (``NMgoalsSSN``). ``u3c`` = (mean ``hh_rel`` of the targets so far - mu_u) / sd_u. The
  current target's own ``hh_rel`` joins once ``min_level_bursts`` bursts follow the crossing; before any target has
  one, ``level`` is 0.
* ``z7`` = corr(harmonic, wideband), ``z8`` = cov(harmonic, wideband) / var(harmonic) over a target's bursts (numpy's
  ``cov`` with ddof 1 over ``var`` with ddof 0, as ``final_model.features``), standardised with the 24-mouse means and
  sds. ``dz`` = z minus the mean of z over this mouse's targets so far, this one included: 0 for the first target. A
  target counts once it has ``min_sync_bursts`` bursts with both levels finite; before that, ``sync`` is 0.

Inputs are the lab decider's own per-burst levels in ``parameters`` (dB, 20 x the older controller's ``HH`` / ``WB``,
as ``ConvertOldScopeToolFiles.m`` converts them; a correlation, a slope and a ratio do not see the factor 20). The
function is stateless: everything comes from the columns up to ``big``, so a Reset, a reopened window or a target
fired again needs nothing special. ``matlab/bubble_update.m`` is the MATLAB twin; ``tests/test_bubble.py`` holds the
two to each other and to the training features.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping

import numpy as np

EPS = 1e-12  # final_model.features.EPS


# ---------------------------------------------------------------------------
# Running features of one target (vectors over its bursts)
# ---------------------------------------------------------------------------


def running_sync(h: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Raw z7 and z8 after each of the bursts ``h``, ``w`` (all finite), as ``final_model.features`` defines them.

    ``z7 = corr(h, w)`` and ``z8 = cov(h, w, ddof=1) / (var(h, ddof=0) + EPS)``, both 0 while there are fewer than 3
    bursts or either series has no spread. Running sums on values shifted by the first burst (the features do not
    depend on a shift), so one pass gives every prefix.
    """
    h = np.asarray(h, float).ravel()
    w = np.asarray(w, float).ravel()
    m = h.size
    if m == 0:
        return np.zeros(0), np.zeros(0)
    x, y = h - h[0], w - w[0]
    n = np.arange(1, m + 1, dtype=float)
    sx, sy = np.cumsum(x), np.cumsum(y)
    cxx = np.cumsum(x * x) - sx * sx / n
    cyy = np.cumsum(y * y) - sy * sy / n
    cxy = np.cumsum(x * y) - sx * sy / n
    cxx, cyy = np.maximum(cxx, 0.0), np.maximum(cyy, 0.0)
    ok = (n > 2) & (np.sqrt(cxx / n) > EPS) & (np.sqrt(cyy / n) > EPS)
    z7 = np.zeros(m)
    z8 = np.zeros(m)
    z7[ok] = cxy[ok] / np.sqrt(cxx[ok] * cyy[ok])
    z8[ok] = (cxy[ok] / (n[ok] - 1.0)) / (cxx[ok] / n[ok] + EPS)
    return z7, z8


def running_hh_rel(h: np.ndarray, lo: float, hi: float) -> tuple[np.ndarray, np.ndarray]:
    """``hh_rel`` after each burst of ``h`` (all finite) and the bursts behind it.

    From the first burst at or above ``lo`` on, the mean of ``h`` divided by ``(lo + hi) / 2``
    (``scripts/sonication_eda.py``); NaN and 0 before that burst.
    """
    h = np.asarray(h, float).ravel()
    m = h.size
    rel = np.full(m, math.nan)
    cnt = np.zeros(m)
    g = 0.5 * (float(lo) + float(hi))
    hit = np.flatnonzero(h >= lo)
    if hit.size == 0 or not math.isfinite(g) or g == 0.0:
        return rel, cnt
    r = int(hit[0])
    k = np.arange(1, m - r + 1, dtype=float)
    rel[r:] = np.cumsum(h[r:]) / k / g
    cnt[r:] = k
    return rel, cnt


def _ffill(values: np.ndarray, at: np.ndarray, m: int, fill: float) -> np.ndarray:
    """Spread ``values`` (given at positions ``at``, ascending) over ``m`` positions: each holds the latest value at or
    before it; ``fill`` before the first."""
    out = np.full(m, fill, dtype=float)
    if at.size:
        idx = np.searchsorted(at, np.arange(m), side="right") - 1
        has = idx >= 0
        out[has] = values[idx[has]]
    return out


# ---------------------------------------------------------------------------
# The model's constants (the BubbleBeat entry of delivery_models.json)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BubbleSpec:
    beta0: float
    beta1: float
    gamma: float
    u_mean: float
    theta7: float
    theta8: float
    mu_u: float
    sd_u: float
    mu_z7: float
    sd_z7: float
    mu_z8: float
    sd_z8: float
    min_sync_bursts: int = 45
    min_level_bursts: int = 10
    range_u3c: tuple[float, float] = (-math.inf, math.inf)
    range_dz7: tuple[float, float] = (-math.inf, math.inf)
    range_dz8: tuple[float, float] = (-math.inf, math.inf)
    receiver_hz: float = 1.7e6
    receiver_rel_tol: float = 0.05
    freq_ratios: tuple[float, float] = (2.0, 2.0)

    @classmethod
    def from_model(cls, m: Mapping[str, Any]) -> "BubbleSpec":
        c, f = m["coefficients"], m["features"]
        r, q = f["range"], f["requires"]
        return cls(beta0=float(c["beta0"]), beta1=float(c["beta1"]), gamma=float(c["gamma"]), u_mean=float(c["u_mean"]),
                   theta7=float(c["theta"][0]), theta8=float(c["theta"][1]),
                   mu_u=float(f["mu_u"]), sd_u=float(f["sd_u"]), mu_z7=float(f["mu_z7"]), sd_z7=float(f["sd_z7"]),
                   mu_z8=float(f["mu_z8"]), sd_z8=float(f["sd_z8"]), min_sync_bursts=int(f["min_sync_bursts"]),
                   min_level_bursts=int(f["min_level_bursts"]), range_u3c=tuple(map(float, r["u3c"])),
                   range_dz7=tuple(map(float, r["dz7"])), range_dz8=tuple(map(float, r["dz8"])),
                   receiver_hz=float(q["receiver_hz"]), receiver_rel_tol=float(q["receiver_rel_tol"]),
                   freq_ratios=tuple(map(float, q["freq_ratios"])))


# ---------------------------------------------------------------------------
# A session's features, from `parameters`
# ---------------------------------------------------------------------------


@dataclass
class BubbleFeatures:
    """Per column (``0 .. big-1``) and per target. Columns of no target hold NaN / 0."""

    big: int
    level: np.ndarray
    sync: np.ndarray
    shift: np.ndarray            # level + sync: the logit added to beta0 + beta1 * log(dose)
    sync_on: np.ndarray          # bool
    level_on: np.ndarray         # bool
    u3c: np.ndarray
    dz7: np.ndarray
    dz8: np.ndarray
    n_valid: np.ndarray          # bursts of the column's target so far with both levels finite
    pos: np.ndarray              # bursts of the column's target so far (its columns up to this one)
    in_range: np.ndarray         # bool: every feature in use lies inside the range the model was fit on
    problems: list[str] = field(default_factory=list)
    per_target: dict = field(default_factory=dict)   # ssn -> dict of its final values

    def at(self, j: int) -> dict:
        """The column ``j`` (0-based) as a dict."""
        return {k: (getattr(self, k)[j].item() if hasattr(getattr(self, k)[j], "item") else getattr(self, k)[j])
                for k in ("level", "sync", "shift", "sync_on", "level_on", "u3c", "dz7", "dz8", "n_valid", "pos",
                          "in_range")}

    def column_problems(self, j: int) -> list[str]:
        """Problems of the column ``j``'s target (0-based): ten or more bursts and no finite harmonic/wideband level."""
        if 0 <= j < self.big and self.pos[j] >= 10 and self.n_valid[j] == 0:
            return [f"no finite harmonic/wideband level in the {int(self.pos[j])} bursts of this target so far"]
        return []


def _vec(P: Mapping[str, Any], name: str) -> np.ndarray | None:
    v = P.get(name)
    if v is None:
        return None
    a = np.asarray(v, dtype=float).ravel()
    return a


def goal_for(P: Mapping[str, Any], k: int) -> tuple[float, float] | None:
    """Target ``k``'s harmonic goal [lo, hi]: row k of ``NMgoalsSSN``, else ``NMHgoal`` (one row, or one per target)."""
    for name in ("NMgoalsSSN", "NMHgoal"):
        v = P.get(name)
        if v is None:
            continue
        a = np.atleast_2d(np.asarray(v, dtype=float))
        if a.shape[1] != 2 and a.shape[0] == 2 and a.shape[1] == 1:
            a = a.T
        if a.shape[1] != 2:
            continue
        row = a[k - 1] if a.shape[0] >= k else (a[0] if a.shape[0] == 1 else None)
        if row is not None and np.all(np.isfinite(row)) and row[1] >= row[0]:
            return float(row[0]), float(row[1])
    return None


def settings_problems(P: Mapping[str, Any], spec: BubbleSpec) -> list[str]:
    """Why BubbleBeat's harmonic/wideband terms do not apply to this session (empty: nothing found). Fields that are
    absent are not judged."""
    probs = []
    if P.get("NMCavH2") is None or P.get("NMCavWB") is None:
        probs.append("no NMCavH2 / NMCavWB in parameters (BubbleBeat reads the lab decider's harmonic and wideband levels)")
    ub = P.get("usebl")
    if ub is not None and np.size(ub) >= 1 and float(np.asarray(ub, float).ravel()[0]) != 0.0:
        probs.append("usebl is on: the harmonic level has a voltage baseline taken off, which training did not have")
    fr = P.get("FreqRatios")
    if fr is not None:
        a = np.asarray(fr, float).ravel()
        if a.size < 2 or not np.allclose(a[:2], spec.freq_ratios):
            probs.append(f"FreqRatios(1:2) = [{' '.join(f'{v:g}' for v in a[:2])}], not "
                         f"[{' '.join(f'{v:g}' for v in spec.freq_ratios)}] (the harmonic level BubbleBeat was fit on)")
    rf = P.get("ReceiverFreq")
    if rf is not None:
        x = float(np.asarray(rf, float).ravel()[0])
        if not abs(x - spec.receiver_hz) <= spec.receiver_rel_tol * spec.receiver_hz:
            probs.append(f"wideband band at ReceiverFreq {x / 1e6:.2f} MHz, not {spec.receiver_hz / 1e6:.2f} MHz")
    return probs


def features(P: Mapping[str, Any], big: int, spec: BubbleSpec) -> BubbleFeatures:
    """BubbleBeat's live features for columns ``1 .. big`` of a NewScopeTool session (``parameters`` as a mapping).

    Targets are taken in SSN order, each from its columns up to ``big`` (the controller's layout puts a later SSN in
    later columns). A target's earlier columns see only the earlier targets' final values and its own bursts so far.
    """
    ssn_col = _vec(P, "Sub_Sonication_Index")
    nc = 0 if ssn_col is None else int(max(min(int(big), ssn_col.size), 0))
    H = _vec(P, "NMCavH2")
    W = _vec(P, "NMCavWB")
    Hc = np.full(nc, math.nan)
    Wc = np.full(nc, math.nan)
    if H is not None:
        Hc[: min(nc, H.size)] = H[:nc]
    if W is not None:
        Wc[: min(nc, W.size)] = W[:nc]
    z = lambda: np.zeros(nc)  # noqa: E731
    F = BubbleFeatures(big=nc, level=z(), sync=z(), shift=z(), sync_on=np.zeros(nc, bool), level_on=np.zeros(nc, bool),
                       u3c=np.full(nc, math.nan), dz7=np.zeros(nc), dz8=np.zeros(nc), n_valid=z(), pos=z(),
                       in_range=np.ones(nc, bool), problems=settings_problems(P, spec))
    if nc == 0:
        return F
    s = ssn_col[:nc]
    good = np.isfinite(s) & (s >= 1)
    ks = np.unique(np.round(s[good])).astype(int)
    rel_sum, rel_n = 0.0, 0          # earlier targets' hh_rel
    z7_sum, z8_sum, z_n = 0.0, 0.0, 0  # earlier targets' standardised z7, z8
    lo_u, hi_u = spec.range_u3c
    lo7, hi7 = spec.range_dz7
    lo8, hi8 = spec.range_dz8
    for k in ks:
        cols = np.flatnonzero(good & (np.round(s) == k))
        m = cols.size
        h, w = Hc[cols], Wc[cols]
        # the goal ratio, over the bursts with a finite harmonic level
        fh = np.flatnonzero(np.isfinite(h))
        rel_c, cnt_c = np.full(m, math.nan), np.zeros(m)
        goal = goal_for(P, int(k))
        if goal is not None and fh.size:
            r, c = running_hh_rel(h[fh], *goal)
            rel_c = _ffill(r, fh, m, math.nan)
            cnt_c = _ffill(c, fh, m, 0.0)
        # the sync features, over the bursts with both levels finite
        fv = np.flatnonzero(np.isfinite(h) & np.isfinite(w))
        nv = _ffill(np.arange(1, fv.size + 1, dtype=float), fv, m, 0.0)
        z7c, z8c = np.zeros(m), np.zeros(m)
        if fv.size:
            a7, a8 = running_sync(h[fv], w[fv])
            z7c = (_ffill(a7, fv, m, 0.0) - spec.mu_z7) / max(spec.sd_z7, EPS)
            z8c = (_ffill(a8, fv, m, 0.0) - spec.mu_z8) / max(spec.sd_z8, EPS)
        # level: earlier targets plus this one once enough bursts follow its crossing
        own = np.isfinite(rel_c) & (cnt_c >= spec.min_level_bursts)
        num = rel_sum + np.where(own, rel_c, 0.0)
        den = rel_n + own.astype(float)
        u3 = np.full(m, math.nan)
        has = den > 0
        u3[has] = (num[has] / den[has] - spec.mu_u) / spec.sd_u
        level = np.where(has, spec.gamma * (u3 - spec.u_mean), 0.0)
        # sync: this target against the mean of every target so far that counts, this one included
        on = nv >= spec.min_sync_bursts
        d7 = np.where(on, z7c - (z7_sum + z7c) / (z_n + 1.0), 0.0)
        d8 = np.where(on, z8c - (z8_sum + z8c) / (z_n + 1.0), 0.0)
        sync = np.where(on, spec.theta7 * d7 + spec.theta8 * d8, 0.0)
        inr = np.ones(m, bool)
        inr &= ~has | ((u3 >= lo_u) & (u3 <= hi_u))
        inr &= ~on | ((d7 >= lo7) & (d7 <= hi7) & (d8 >= lo8) & (d8 <= hi8))
        F.level[cols], F.sync[cols], F.shift[cols] = level, sync, level + sync
        F.sync_on[cols], F.level_on[cols], F.u3c[cols] = on, has, u3
        F.dz7[cols], F.dz8[cols], F.n_valid[cols], F.in_range[cols] = d7, d8, nv, inr
        F.pos[cols] = np.arange(1, m + 1)
        F.per_target[int(k)] = dict(n_bursts=int(m), n_valid=int(nv[-1]), hh_rel=float(rel_c[-1]),
                                    n_after_crossing=int(cnt_c[-1]), z7=float(z7c[-1]), z8=float(z8c[-1]),
                                    level=float(level[-1]), sync=float(sync[-1]), sync_on=bool(on[-1]),
                                    level_on=bool(has[-1]), in_range=bool(inr[-1]), last_col=int(cols[-1]))
        # this target's final values count for the later ones
        if own[-1]:
            rel_sum, rel_n = rel_sum + float(rel_c[-1]), rel_n + 1
        if on[-1]:
            z7_sum, z8_sum, z_n = z7_sum + float(z7c[-1]), z8_sum + float(z8c[-1]), z_n + 1
    return F
