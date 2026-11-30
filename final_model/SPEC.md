# Technical Specification: BubbleBeat & BubbleGPS vs. 2nd-Harmonic AUC (`final_model`)

**Status:** Exploratory / Post-Hoc Specification (2026-11-29; not pre-registered)  
**Target Outcome:** Fraction of GFP+ neurons per target ($p_{ij} = k_{ij} / n_{ij}$, where $k_{ij} = \Sigma\text{GFP+}$ and $n_{ij} = \Sigma\text{NeuN}$ from Pipeline B)  
**Cohort:** 47 sonicated targets across Mice 1–8 ([`results/histology/slices/cumulative_dose_delivery.csv`](../results/histology/slices/cumulative_dose_delivery.csv)); 143 sonicated targets across all 24 mice for label-free acoustic standardization ([`data/processed/acoustic/bursts.csv`](../data/processed/acoustic/bursts.csv)).

> **Caveat (Controller-Confound Audit, 2026-11-29):** Follow-up checks showed that `dz7`/`dz8` is heavily confounded with the controller's wideband safety `interlock` ($r = +0.597$ / $+0.659$; `interlock` alone achieves $r = +0.400, p = 0.005$ and LOAO within-mouse RMSE `0.830` vs. `0.837` for `dz7`) and drive-voltage ramping (restricting to post-ramp bursts with `wb < 0.1` or controlling for `volt_t` collapses the correlation to $r = +0.17\text{–}0.19$). See [`final_model/README.md`](README.md) and [`notes/current.md`](../notes/current.md) for the full audit.

---

## 1. Problem Formulation & Three-Level Orthogonal Decomposition

Across Mice 1–8 ($N = 47$ sonicated targets; Mouse 1 T3 is the unsonicated control at 1.0% GFP+), between-mouse baseline variation accounts for **26.6%** of total logit delivery variance ($\text{SD} = 0.69$ logit), while within-mouse target contrasts account for **73.4%**. Standard ML models trained on pooled, uncentered acoustic features memorize mouse identity rather than blood–brain barrier (BBB) opening and fail on unseen animals.

To guarantee that within-brain target contrasts are never confounded with animal baseline shifts, both **BubbleBeat** and **BubbleGPS** decompose predicted log-odds of neuronal transduction $\eta_{ij} = \text{logit}(p_{ij})$ for target $i \in \{1,\dots,n_j\}$ in mouse $j \in \{1,\dots,J\}$ into three orthogonal levels:

$$\eta_{ij} = \underbrace{\beta_0 + \hat{a}_j(u_{3,j})}_{\substack{\text{Level 1: Between-mouse} \\ \text{bolus/plateau tracking}}} + \underbrace{\beta_1 \log(d_{ij})}_{\substack{\text{Level 2: Cumulative 2nd-harmonic} \\ \text{acoustic dose (AUC)}}} + \underbrace{g\big(\Delta\mathbf{x}_{ij}\big)}_{\substack{\text{Level 3: Within-mouse centered} \\ \text{sideband sync & site residual}}}$$

Probabilistic cell-count predictions are scored via a hierarchical Beta-Binomial observation model:

$$k_{ij} \mid a_{j,\text{resid}} \sim \text{BetaBinomial}\Big(n_{ij},\; p_{ij}\phi,\; (1 - p_{ij})\phi\Big), \qquad p_{ij} = \sigma\big(\eta_{ij} + a_{j,\text{resid}}\big), \qquad a_{j,\text{resid}} \sim \mathcal{N}\big(0, \sigma_{a,\text{resid}}^2\big)$$

---

## 2. Baseline Model: `B0_linear_dose` (2nd-Harmonic AUC Only)

The baseline model uses only cumulative 2nd-harmonic dose $d_{ij}$ (`cum_2nd_harmonic_xlsx`):

$$\hat{\eta}_{ij}^{\text{B0}} = \beta_0 + \beta_1 \log(d_{ij}), \qquad a_{j,\text{resid}} \sim \mathcal{N}(0, \sigma_a^2)$$

where $\beta_1$ is the shared within-mouse slope fitted by centered OLS across training mice and $\beta_0$ is the mean animal intercept.

---

## 3. Model 1: `BubbleBeat` (Purely Acoustic / Coordinate-Free Model)

### 3.1 Overview
**BubbleBeat** relies **100% on the ultrasound controller's per-burst waveform logs** and works at any brain coordinate without a spatial lookup table. It augments 2nd-harmonic AUC with two physical signals:
1. **Within-Brain Harmonic–Sideband Burst Synchronization ($\Delta z_{7,ij}, \Delta z_{8,ij}$):**
   From active sonicating bursts ($V_t > 0.005\text{ V}$) in [`data/processed/acoustic/bursts.csv`](../data/processed/acoustic/bursts.csv), we extract the burst-to-burst Pearson correlation and coupling slope between the online 2nd harmonic ($\text{HH}_t$ at $1.674\text{ MHz}$) and the immediate upper sideband monitor ($\text{WB}_t$ at $1.700\text{ MHz}$):
   $$z_{7,ij}^{\text{raw}} = \text{corr}_t\big(\text{HH}_{ijt},\, \text{WB}_{ijt}\big), \qquad z_{8,ij}^{\text{raw}} = \log_{10}\!\left(\max\!\left(\frac{\text{Cov}_t(\text{HH}_{ijt},\, \text{WB}_{ijt})}{\text{Var}_t(\text{HH}_{ijt}) + 10^{-12}},\, 10^{-6}\right)\right)$$
   After label-free standardization across all 143 targets (24 mice), both features are centered within each mouse:
   $$\Delta z_{k,ij} = z_{k,ij} - \frac{1}{n_j}\sum_{m=1}^{n_j} z_{k,mj}, \qquad k \in \{7, 8\}$$
   - *Physical mechanism:* Genuine nonlinear microbubble cavitation broadens the $1.674\text{ MHz}$ harmonic line into its immediate sidebands ($1.652\text{–}1.709\text{ MHz}$), causing $\text{HH}_t$ and $\text{WB}_t$ to pulse synchronously across bursts ($r = +0.413, p = 0.0039$ with within-mouse dose-adjusted delivery residual; positive slope in **8/8 mice**). Uncorrelated fluctuations indicate background receiver noise.
2. **Between-Mouse Post-Ramp Plateau Tracking ($u_{3,j}$):**
   $$u_{3,j}^{\text{raw}} = \frac{1}{n_j}\sum_{i=1}^{n_j} \left(\frac{1}{|\mathcal{T}_{\text{plateau}}(j,i)|}\sum_{t \in \mathcal{T}_{\text{plateau}}(j,i)} \frac{\text{HH}_{ijt}}{\text{goal\_mid}_{ij}}\right)$$
   measuring how effectively mouse $j$'s systemic microbubble bolus and skull transmission sustain the requested harmonic plateau after the 10-burst ramp ($r = +0.643$ with animal intercept $a_j$).

### 3.2 Estimation & Prediction Equation
- **Level 1:** Nested-LOAO Ridge regression ($\alpha_a \in \{1, 2, 5, 10, 20, 50\}$) fits $\hat{\gamma}_3$ on the training mice's dose-adjusted intercepts $\tilde{a}_j$.
- **Level 3:** Nested-LOAO Ridge regression ($\alpha_\theta \in \{2, 5, 10, 20, 40, 80\}$) fits $\hat{\boldsymbol{\theta}}_{\text{comod}} = [\hat{\theta}_7, \hat{\theta}_8]^\top$ on the within-mouse dose-adjusted residuals $r_{ij} = (y_{ij} - \bar{y}_j) - \beta_1(\log d_{ij} - \overline{\log d}_j)$.
- **Full-Cohort Fitted Equation ($N = 47$):**
  $$\hat{\eta}_{ij}^{\text{BubbleBeat}} = -1.467 + 0.373\,(u_{3,j} - \bar{u}_3) + 1.496\,\log(d_{ij}) + 0.179\,\Delta z_{7,ij} + 0.170\,\Delta z_{8,ij}$$

---

## 4. Model 2: `BubbleGPS` (Acoustics + Stereotactic Brain Site via 1-Component PLS)

### 4.1 Overview
**BubbleGPS** is the best overall model for the standard 6-site stereotactic protocol (`T1..T6`). It combines **BubbleBeat**'s acoustic features with an **Empirical-Bayes stereotactic target-position prior** ($\Delta\hat{\delta}_{\text{pos}(ij)}$) and projects the three within-mouse predictors onto a **single 1D latent axis** via **1-Component Partial Least Squares (`PLS1`)**.

### 4.2 Empirical-Bayes Stereotactic Site Prior & `PLS1` Projection
1. **Training-Fold Empirical-Bayes Site Effect ($\hat{\delta}_p$):**
   For each stereotactic target position $p \in \{1,\dots,6\}$ on the training mice $\mathcal{M}_{\text{train}}$ (with shrinkage $\lambda_{\text{pos}} = 4.0$):
   $$\hat{\delta}_p = \frac{n_{p,\text{train}}}{n_{p,\text{train}} + \lambda_{\text{pos}}} \bar{r}_{p,\text{train}} - \bar{\delta}_{\text{train}}$$
   Centered within each mouse $j$: $\Delta\hat{\delta}_{\text{pos}(ij)} = \hat{\delta}_{\text{pos}(ij)} - \frac{1}{n_j}\sum_{m=1}^{n_j} \hat{\delta}_{\text{pos}(mj)}$.
2. **1-Component Partial Least Squares (`PLS1`):**
   On the standardized within-mouse matrix $\widetilde{\mathbf{X}} = [\Delta z_7,\, \Delta z_8,\, \Delta\hat{\delta}_{\text{pos}}] \mathbf{D}_\sigma^{-1}$, `PLS1` computes the single unit-norm direction $\mathbf{w}_1 = \widetilde{\mathbf{X}}^\top \mathbf{r} / \|\widetilde{\mathbf{X}}^\top \mathbf{r}\|_2 = [+0.497,\; +0.491,\; +0.716]^\top$ maximizing covariance with $r_{ij}$, and fits one scalar slope along $\mathbf{t} = \widetilde{\mathbf{X}}\mathbf{w}_1$.
- **Full-Cohort Fitted Equation ($N = 47$):**
  $$\hat{\eta}_{ij}^{\text{BubbleGPS}} = -1.467 + 0.373\,(u_{3,j} - \bar{u}_3) + 1.496\,\log(d_{ij}) + 0.225\,\Delta z_{7,ij} + 0.178\,\Delta z_{8,ij} + 0.862\,\Delta\hat{\delta}_{\text{pos}(ij)}$$

---

## 5. Module Layout in `final_model/`

```text
final_model/
├── README.md                 # Plain-prose guide to BubbleBeat & BubbleGPS vs. 2nd-Harmonic AUC
├── SPEC.md                   # This technical specification
├── __init__.py               # Package constants and feature column definitions
├── contracts.py              # Piece 1: Data contracts, variance decomposition, within-mouse centering
├── features.py               # Piece 2: Label-free 24-mouse feature extraction (z1..z8, dz1..dz8, u1..u3)
├── dose_and_animal.py        # Piece 3: Dose curve & animal intercept calibration
├── trajectory_learner.py     # Piece 4: Within-mouse residual learners & Beta-Binomial predictive scorer
├── evaluate.py               # Piece 5: 8-fold LOAO + External M7-8 evaluation and comparison figures
├── nested_check.py           # Selection check: does the sync gain survive choosing the feature inside the training folds (added 2026-11-29)
└── results/
    ├── README.md             # Auto-generated quantitative summary report
    ├── ablation_scores.csv   # 8-fold LOAO headline metrics (B0 vs. BubbleBeat vs. BubbleGPS)
    ├── best_models_comparison.csv
    ├── best_models_fitted_params.json
    ├── nested_check_A.csv    # Selection check, leave-one-mouse-out over Mice 1-8, with a permutation null
    ├── nested_check_B.csv    # Selection check, choose on Mice 1-6, score Mice 7 and 8
    └── figures/              # Generated comparison plots (simple_comparison_vs_auc.png, fig1..fig4)
```

---

## 6. Does the sync gain survive selection? (`nested_check.py`, added 2026-11-29)

`dz7` and `dz8` were found by screening 8 features on all 47 targets, so the LOAO numbers above do not pay for that
choice. `python -m final_model.nested_check` repeats the within-mouse comparison with the feature chosen *inside the
training folds*. The design and the reading rule are in the module docstring and were fixed before the first run. The
numbers are in `results/nested_check_A.csv` (leave one mouse out over Mice 1-8, with a within-mouse permutation null of
the whole procedure, 300 draws) and `results/nested_check_B.csv` (choose on Mice 1-6, score Mice 7 and 8).

| Candidate pool | Within-mouse RMSE, dose only | + inner-selected | Gain | Permutation p | Reading (fixed in advance) |
|---|---|---|---|---|---|
| 41: the 33 earlier level/shape features + dz1-dz8 | 0.910 | 0.851 | +0.059 | 0.066 | inconclusive |
| 8: dz1-dz8 | 0.910 | 0.851 | +0.059 | 0.047 | survives selection |
| 33: the earlier features alone | 0.910 | 0.897 | +0.013 | 0.146 | does not survive |

- `dz7` is chosen in 6 of the 8 outer folds and `dz8` in the other 2, in both pools that contain them.
- The best single feature judged on the same data it was chosen on (`dz7`) scores 0.837, so selection costs about 0.014
  here. For the earlier features on Mice 1-6 it cost 0.110 (best apparent 0.890, chosen inside the loop 1.000).
- Chosen from Mice 1-6 alone among the 41, `dz8` ranks first and `dz7` second, and adding `dz8` improves both held-out
  mice (Mouse 7 0.947 to 0.849, Mouse 8 0.849 to 0.780). The earlier features' pick (`log_h2_top10`) gets worse in both.

**Scope.** This tests the choice of *feature*. It does not test the search over model forms (M6-M13), the ridge
settings, the animal-level `u3` term or the site prior, and the dz family entered the pool because it had been flagged
after looking at all eight mice. The gain is modest: within-mouse RMSE falls 6.5%.
