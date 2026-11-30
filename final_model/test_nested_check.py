"""Unit tests for final_model/nested_check.py on synthetic data (no project data needed)."""

from __future__ import annotations

import numpy as np

from final_model.nested_check import Frame, inner, nested, null_gains, reading, suff


def _frame(seed: int = 0, mice=(1, 2, 3, 4, 5), per: int = 6, k: int = 4) -> Frame:
    """Candidate c0 truly drives y; the others are noise."""
    rng = np.random.default_rng(seed)
    mouse = np.repeat(mice, per)
    ld = rng.normal(size=mouse.size)
    X = rng.normal(size=(mouse.size, k))
    level = np.repeat(rng.normal(size=len(mice)), per)
    y = level + 1.5 * ld + 0.8 * X[:, 0] + rng.normal(scale=0.5, size=mouse.size)
    return Frame.build(mouse, y, ld, X, [f"c{j}" for j in range(k)])


def _fold_sse(fr: Frame, train: list[int], test: int, c: int | None) -> float:
    """Brute force: least squares on the training mice's centred data, squared error on the test mouse."""
    def cols(i: np.ndarray) -> np.ndarray:
        return np.column_stack([fr.ld[i]] + ([] if c is None else [fr.X[i, c]]))

    i_tr = np.concatenate([fr.idx[m] for m in train])
    b = np.linalg.lstsq(cols(i_tr), fr.y[i_tr], rcond=None)[0]
    i_te = fr.idx[test]
    return float(np.sum((fr.y[i_te] - cols(i_te) @ b) ** 2))


def test_inner_matches_brute_force() -> None:
    fr = _frame()
    ms = fr.mice
    rmse, rmse0 = inner(fr, suff(fr, fr.y), ms)
    n = fr.n_points(ms)
    for c in range(len(fr.names)):
        sse = sum(_fold_sse(fr, [m for m in ms if m != mt], mt, c) for mt in ms)
        assert np.isclose(rmse[c], np.sqrt(sse / n))
    sse0 = sum(_fold_sse(fr, [m for m in ms if m != mt], mt, None) for mt in ms)
    assert np.isclose(rmse0, np.sqrt(sse0 / n))


def test_nested_matches_brute_force() -> None:
    fr = _frame(seed=3)
    ms = fr.mice
    base, sel, picks = nested(fr, suff(fr, fr.y), ms)
    sse_base = sse_sel = 0.0
    want = []
    for m0 in ms:
        tr = [m for m in ms if m != m0]
        scores = [sum(_fold_sse(fr, [m for m in tr if m != mt], mt, c) for mt in tr) for c in range(len(fr.names))]
        c = int(np.argmin(scores))
        want.append(c)
        sse_sel += _fold_sse(fr, tr, m0, c)
        sse_base += _fold_sse(fr, tr, m0, None)
    n = fr.n_points(ms)
    assert picks == want
    assert np.isclose(base, np.sqrt(sse_base / n)) and np.isclose(sel, np.sqrt(sse_sel / n))


def test_a_real_feature_is_picked_and_the_null_is_reproducible() -> None:
    fr = _frame(seed=5, per=8)
    base, sel, picks = nested(fr, suff(fr, fr.y), fr.mice)
    assert sel < base and set(picks) == {0}
    a = null_gains(fr, fr.mice, n_perm=40, seed=1)
    b = null_gains(fr, fr.mice, n_perm=40, seed=1)
    assert np.array_equal(a, b)
    assert np.mean(a < base - sel) > 0.9  # an effect this size sits far above the permutation null


def test_reading_rule_is_the_one_written_before_the_first_run() -> None:
    assert reading(0.059, 0.047) == "survives selection"
    assert reading(0.059, 0.066) == "inconclusive"
    assert reading(0.013, 0.146) == "does not survive"
    assert reading(-0.010, 0.010) == "does not survive"
