# BubbleBeat & BubbleGPS: Predicting AAV Delivery Beyond 2nd-Harmonic AUC

For a long time, our best predictor of how many neurons focused ultrasound (FUS) transduced at a target was a single number: **cumulative 2nd-harmonic AUC**—the sum of the $1.674\text{ MHz}$ harmonic emissions over the course of the treatment.

Across all 8 imaged mice ($47$ sonicated targets), 2nd-harmonic AUC alone explains **36.9%** of the variation in AAV delivery to a new animal (with a prediction error of **17.0% GFP+ neurons**). Every standard machine learning model we tried on raw acoustic features actually did *worse* than that simple line, because the models used spectral quirks to memorize *which mouse* a recording came from rather than how well the blood–brain barrier opened.

To beat 2nd-harmonic AUC on unseen animals, we built two sibling models that separate **animal-wide baseline efficiency** from **target-to-target contrast inside the same brain**: **BubbleBeat** (purely acoustic) and **BubbleGPS** (acoustics + brain coordinates).

![How Much Better BubbleBeat and BubbleGPS Predict AAV Delivery](../final_model/results/figures/simple_comparison_vs_auc.png)

---

## 1. BubbleBeat — The Purely Acoustic Model (`M8_comod_animal_ridge`)

**What it is:** A 100% coordinate-free model that listens only to the ultrasound controller's waveform logs. You can point the transducer anywhere in the brain and run **BubbleBeat** without knowing the stereotactic coordinates.

**How it works in plain English:**
2nd-harmonic AUC just adds up the $1.674\text{ MHz}$ signal across every burst, which means it cannot tell the difference between **true cavitating microbubbles** and **background receiver noise or skull reflections**. **BubbleBeat** checks whether the bubbles are actually dancing to the same beat:

1. **Sideband Sync (Within the Brain):** When microbubbles in the focal zone genuinely oscillate and pry open the blood–brain barrier, their $1.674\text{ MHz}$ harmonic emission spills over into the immediate neighboring frequencies—specifically the controller's $1.700\text{ MHz}$ wideband monitor window. When real bubbles are cavitating, the $1.674\text{ MHz}$ harmonic and the $1.700\text{ MHz}$ sideband pulse up and down **in sync** from burst to burst. When the signal is mostly electronic noise or a static reflection, the two bands wander independently. Checking how tightly those two bands beat together (relative to the mouse's own average) predicts extra AAV delivery in **8 out of 8 mice** ($r = +0.41, p = 0.0039$).
2. **Plateau Lock (Across Animals):** Some mice get a richer microbubble bolus or have more transparent skulls than others. Instead of guessing an animal's baseline from raw spectra, **BubbleBeat** looks at how close the controller's post-ramp harmonic emissions stayed to the requested goal plateau across the whole session ($r = +0.64$ with the mouse's overall delivery level).

**How much better it is than 2nd-Harmonic AUC:**
- Explains **49.8%** of delivery variance on unseen mice (up from **36.9%**—**1.35×** as much variance explained).
- Cuts `% GFP+` prediction error from **17.0% $\to$ 15.1%** (**11.6% lower error**).
- Beats 2nd-harmonic AUC in **7 out of 8 mice**, and beats it on both external test animals (Mice 7 and 8).

---

## 2. BubbleGPS — The Acoustics + Brain-Coordinates Model (`M11_full_pls1`)

**What it is:** Our best overall model for the standard 6-site study. It takes everything in **BubbleBeat** and gives it a map of the brain—a built-in prior for which of the 6 stereotactic target slots (`T1` through `T6`) was sonicated.

**How it works in plain English:**
Even when two brain targets receive the exact same acoustic dose, neighborhood matters: across our 8 mice, the medial posterior targets (`T3` and `T4`) consistently transduce more neurons per unit of acoustic dose than the anterior (`T1`) or far-posterior (`T5`) targets.

For a new mouse, **BubbleGPS** looks up the average dose-adjusted performance of each target slot (`T1..T6`) across the *other* mice in the training set (shrunk toward zero via Empirical Bayes so it never over-trusts small samples). It then blends **BubbleBeat**'s two acoustic sync scores and this brain-coordinate score into **one single combined dial** using 1-component Partial Least Squares (`PLS1`). Blending them into a single dial prevents the model from overfitting when sample sizes are small.

**How much better it is than 2nd-Harmonic AUC:**
- Explains **54.5%** of delivery variance on unseen mice (up from **36.9%**—nearly **1.5×** as much variance explained).
- Cuts `% GFP+` prediction error from **17.0% $\to$ 14.1%** (**17.4% lower error**, and **Logit RMSE drops below 1.00**).
- Boosts target-ranking accuracy inside a single mouse's brain from **Spearman $\rho = 0.72 \to 0.84$**.
- Beats 2nd-harmonic AUC in **7 out of 8 mice** and across the external Mice 7–8 test split.

---

## Side-by-Side Scorecard (Tested Out-of-Sample on Unseen Mice, $N = 47$)

| Metric | 2nd-Harmonic AUC Only | **BubbleBeat** *(Purely Acoustic)* | **BubbleGPS** *(Acoustics + Brain Site)* |
|---|---|---|---|
| **What goes into it?** | Cumulative $1.674\text{ MHz}$ dose | Dose + $1.674/1.700\text{ MHz}$ burst sync + plateau lock | **BubbleBeat** + stereotactic target slot (`T1..T6`) |
| **Works at brand-new brain coordinates?** | Yes | **Yes** | No (uses `T1..T6` coordinate prior) |
| **Delivery Variance Explained ($R^2$)** | **36.9%** | **49.8%** *(+12.9 pts / **1.35×**)* | **54.5%** *(+17.6 pts / **1.48×**)* |
| **Prediction Error (% GFP+ RMSE)** | **17.0%** | **15.1%** *(**-11.6%** error)* | **14.1%** *(**-17.4%** error)* |
| **Log-Odds Error (Logit RMSE)** | **1.18** | **1.05** *(**-10.8%** error)* | **1.00** *(**-15.1%** error)* |
| **Within-Brain Error (Logit RMSE)** | **0.91** | **0.84** *(**-8.1%** error)* | **0.77** *(**-15.2%** error)* |
| **Within-Brain Target Ranking ($\rho$)** | **0.72** | **0.69** *(Pearson $r = 0.74$)* | **0.84** *(**+0.12** rank gain)* |
| **Mice Improved vs. 2nd-Harmonic AUC** | *Baseline* | **7 / 8 mice** | **7 / 8 mice** |

### Which One Should You Use?
- Use **BubbleGPS** whenever you are predicting or analyzing the standard 6-target mouse protocol (`T1..T6`)—it explains **54.5%** of delivery variance and ranks targets within a brain at **$\rho = 0.84$**.
- Use **BubbleBeat** whenever you want a pure ultrasound biomarker that works anywhere in the brain without knowing the stereotactic target slot—it still explains **49.8%** of delivery variance using the acoustic waveform alone.
