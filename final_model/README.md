# BubbleBeat & BubbleGPS (`final_model`): Exploratory Post-Hoc Models vs. 2nd-Harmonic AUC

> [!IMPORTANT]
> **Exploratory, post-hoc status (2026-11-29).** Both models in this folder were designed and selected *after* the Mice 7–8 histology labels existed. Their Mice 7–8 split refits only the regression coefficients on Mice 1–6 — it is **not** an independent external test (see [`burst_ml/plan_external.md`](../burst_ml/plan_external.md) for the pre-registered external test). Treat `BubbleBeat` and `BubbleGPS` as **exploratory leads awaiting prospective validation on new mice**, not confirmed results.

For the pre-registered baseline, cumulative **2nd-harmonic AUC** (`B0_linear_dose`) explains **36.9%** of out-of-sample logit delivery variance across all 8 imaged mice ($N = 47$ sonicated targets; `% GFP+` RMSE = **17.0%**, within-mouse RMSE = **0.910**, 90% interval coverage = **89%**).

To investigate whether anything beyond 2nd-harmonic AUC improves prediction without memorizing mouse identity, we built two three-level decomposed models that separate animal-level baseline shifts from within-mouse target contrasts: **BubbleBeat** (purely acoustic) and **BubbleGPS** (acoustics + stereotactic target slot).

![Comparison vs 2nd-Harmonic AUC](results/figures/simple_comparison_vs_auc.png)

---

## 1. What the Two Models Use

### BubbleBeat — Purely Acoustic (`M8_comod_animal_ridge`)
Uses only the online controller's burst logs ([`data/processed/acoustic/bursts.csv`](../data/processed/acoustic/bursts.csv)):
1. **Cumulative 2nd-harmonic log-dose** ($\log d_{ij}$).
2. **Within-mouse centered harmonic–wideband correlation & slope** (`dz7_hh_wb_corr`, `dz8_wb_on_hh_slope`): the burst-to-burst correlation and regression slope between the controller's online harmonic (`1.674 MHz`) and wideband (`1.700 MHz`) readings, centered on each mouse's 6-target mean.
3. **Animal post-ramp plateau tracking** (`u3_mean_hh_rel`): the animal's session-mean ratio of post-ramp harmonic emission to the programmed goal midpoint ($N = 8$ mice, $r = +0.63, p = 0.09$).

### BubbleGPS — Acoustics + Brain Target Slot (`M11_full_pls1`)
Takes everything in **BubbleBeat** and adds a training-fold **Empirical-Bayes stereotactic target-position prior** for the 6 fixed target slots (`T1..T6`), blending `dz7`, `dz8`, and the site prior into a single 1D latent axis via 1-component Partial Least Squares (`PLS1`). Because `T1..T6` are always sonicated in the same order, the site prior is confounded with firing order and cannot be applied to arbitrary new coordinates.

---

## 2. Quantitative Comparison (8-Fold LOAO on Mice 1–8, $N = 47$)

| Metric (8-Fold LOAO) | `B0_linear_dose` (2nd-Harmonic AUC) | `BubbleBeat` (Purely Acoustic) | `BubbleGPS` (Acoustics + Site) |
|---|---|---|---|
| **Logit RMSE ($R^2$)** | `1.176` (`36.9%`) | `1.049` (`49.8%`) | `0.999` (`54.5%`) |
| **% GFP+ Neurons RMSE** | `17.0%` | `15.1%` (`-1.9` pts) | `14.1%` (`-2.9` pts) |
| **Within-Mouse Logit RMSE** | `0.910` | `0.836` | `0.772` |
| **Within-Mouse Spearman $\rho$** | `+0.721` | `+0.686` | `+0.838` |
| **Mice Better vs. `B0` (RMSE / elpd)** | baseline | `7/8` / `6/8` | `7/8` / `6/8` |
| **$\Delta\text{elpd}$ vs. `B0` (± SE)** | `+0.00` | `+3.88 ± 2.76` *(1.4 SE)* | `+5.96 ± 3.06` *(1.9 SE)* |
| **90% Interval Coverage** | `89%` | `85%` | `83%` |

---

## 3. Critical Caveats & Controller-Confound Findings

Before citing or deploying either model, five empirical limitations from the 11/29 audit must be kept front and center:

1. **Wideband safety-interlock confound (`dz7`/`dz8` is not steady-state cavitation sync):**
   - Across the 47 targets, 9 tripped the controller's wideband safety `interlock`. That binary 0/1 flag alone correlates with `dz7` ($r = +0.597$), `dz8` ($r = +0.659$), and the within-mouse dose-adjusted delivery residual ($r = +0.400, p = 0.005$; interlock targets over-deliver by `+0.72` logit above the dose line vs. `-0.17` logit for non-interlock targets).
   - In 8-fold LOAO, **`dose + interlock` alone achieves within-mouse RMSE = `0.830`**, slightly *beating* `dose + dz7` (`0.837`). Controlling for `interlock` drops `dz7`'s partial correlation from `+0.413` ($p = 0.0039$) to `+0.237` ($p = 0.109$).
   - Restricting `corr(HH, WB)` to post-ramp bursts below the wideband threshold (`wb < 0.1`) collapses the correlation to $r = +0.166$ ($p = 0.265$); controlling for drive voltage `volt_t` burst-by-burst collapses it to $r = +0.192$ ($p = 0.195$, LOAO within-RMSE `0.904` vs. `0.910` dose-only); first differences collapse to $r = +0.222$ ($p = 0.134$, LOAO within-RMSE `0.908`).
   - **Takeaway:** `dz7`/`dz8` is primarily capturing **wideband-interlock / near-interlock voltage-ramp events** (where strong cavitation pushes wideband up with voltage and trips the interlock, cutting cumulative 2nd-harmonic dose short while still driving strong BBB opening) — not steady-state burst-to-burst cavitation sync at fixed voltage.
2. **Nested feature-selection check (`nested_check.py`):**
   - Selecting inside the training folds from the 41-feature pool (`33` earlier level/shape features + `dz1..dz8`) picks `dz7` or `dz8` in 8/8 folds and cuts within-mouse RMSE from `0.910 → 0.851` (`p_perm = 0.066`, inconclusive by the pre-specified `0.05` rule; `p_perm = 0.047` on the 8-feature `dz` pool alone).
3. **Small gains vs. noise & concentration in a few mice:**
   - Neither model clears `burst_ml`'s `> 2 SE` bar on $\Delta\text{elpd}$ (`1.4 SE` and `1.9 SE`).
   - Mice 2 and 6 account for ~70% of `BubbleBeat`'s squared-error gain; Mice 2, 3, and 6 account for ~80% of `BubbleGPS`'s.
4. **Weak animal-level term (`u3`) & degraded interval coverage:**
   - Over half (54%) of `BubbleBeat`'s gain comes from `u3_mean_hh_rel` fitted on just 8 mice ($p = 0.09$, best of 3 candidates), which also pulls 90% interval coverage down from `89%` (`B0`) to `85%` / `83%`.
5. **Not online-ready:**
   - Both models center `dz7`/`dz8` on the mouse's entire 6-target session. Using uncentered `z7`/`z8` preserves within-mouse RMSE (`0.837` / `0.851`) but worsens total LOAO RMSE (`1.190` / `1.258` vs. `1.176` dose-only).

---

## 4. What Would Settle It
1. **Prospective test on new mice (e.g., Mice 9–12 if imaged):** Freeze predictions *before* histology is measured — including a simpler, `u3`-free `dose + interlock` / `dose + dz7` model alongside `B0_linear_dose` — and score against `burst_ml`'s `> 2 SE` bar.
2. **Lab discussion on interlock events:** Ask Dr. Todd whether wideband-interlock targets represent deliberate high-cavitation BBB opening (with the interlock truncating the harmonic integral) or an unwanted regime to avoid.

---

## 5. The live (causal) refit behind the NewScopeTool readout (2026-12-10)

`BubbleBeat` as fitted cannot run during a session: it centres `dz7`/`dz8` on the mean over the whole session, and its
level term `u3` averages the goal ratio over all of a mouse's recordings. [`live.py`](live.py) refits it on causal
features, the ones a readout can compute at each burst (`src/fus/bubble.py`, `matlab/bubble_update.m`):

- `u3c`: the mean goal ratio (`hh_rel`) of the mouse's recordings fired up to and including this one, standardised as `u3`;
- `dz7`, `dz8`: this target's standardised `z7`, `z8` minus their mean over the mouse's targets so far, this one included
  (0 for the first target);
- the same three-level structure, ridge penalties chosen by leave-one-mouse-out inside each fold, and the same predictive.

Live, a target's own goal ratio joins `u3c` once 10 bursts follow its first burst at the goal, and its sync terms switch on
at 45 bursts. Every recording of Mice 1–8 has at least 52 sonicating bursts and at least 41 from its first burst at the
goal on ([`recordings.csv`](../results/acoustic_eda/recordings.csv): `n_bursts`, which counts the 5 zero-volt bursts
too, and `ramp_bursts`). So at the end of every target the live features are the ones fitted here
(`tests/test_bubble.py`).

| 8-fold LOAO, N = 47 ([`live_bubblebeat_scores.csv`](results/live_bubblebeat_scores.csv)) | `B0_linear_dose` | `BubbleBeat` as fitted | `BubbleBeat` live |
|---|---|---|---|
| log-odds RMSE | 1.176 | 1.049 | 1.119 |
| R² | 0.369 | 0.498 | 0.429 |
| within-mouse RMSE | 0.910 | 0.836 | 0.899 |
| Δelpd vs `B0` (SE) | — | +3.88 (2.76) | +1.18 (1.65) |
| mice better than `B0` | — | 7 / 8 | 4 / 8 |
| GFP+ RMSE, points (predictive median) | 17.5 | 15.4 | 16.4 |
| median 90% band, points | 49.3 | 41.3 | 46.8 |
| inside the 90% / 50% band | 42 / 22 | 40 / 21 | 42 / 20 |

The `B0` and as-fitted rows reproduce `ablation_scores.csv` (the script checks this). The points row uses the predictive
median against the measured fraction, as the readout shows it; the 17.0% in the summary above is computed another way.
**The live version keeps less than half of the fitted model's gain in log-odds RMSE (1.176 → 1.119, against 1.049 as fitted) and is within noise of dose alone.** It is
the readout's default model at the project's request, labelled exploratory, its terms shown apart; the frozen constants
go to `matlab/delivery_models.json` through `scripts/export_delivery_models.py`
([`integration-spec.md`](../docs/newscopetool-integration/integration-spec.md) §3–§4).

```bash
.venv/bin/python -m final_model.live    # writes results/live_bubblebeat_{scores,targets}.csv and live_bubblebeat_params.json
```
