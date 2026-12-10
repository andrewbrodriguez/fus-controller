# Implementation Review & Next Additions — `NewScopeTool` Delivery Readout

> **Reviewed:** 2026-12-09  
> **Scope:** `src/fus/{online,replay,readout}.py`, `scripts/{dose_parity_check,export_delivery_models,export_replay_mat,sim_delivery_popup,install_newscopetool_readout}.py`, `matlab/{DeliveryPredictorTool,ScopeTool_Decider_Dose,dose_update,predict_delivery_core,delivery_guard,delivery_text,load_delivery_models,run_checks}.m`, and `results/online_dose/`.  
> **Test run verified:** `pytest tests -q` → **154 passed, 2 skipped** (MATLAB-gated); `results/online_dose/matlab_checks.json` shows all 33 MATLAB R2026b checks passing (`4.2e-16` parity, `< 1.3 ms` max burst overhead).

---

## 1. What's Really Strong Here

This is a remarkably clean, defensive piece of engineering — honestly much better than typical lab MATLAB integrations:

- **Exact, honest dose math (`dose_update.m` ↔ `src/fus/online.py`):** Rather than misusing `NMCavH2` (dB of a mean of logs over wider `H2+H3` bands), it computes the exact linear-magnitude 41-bin window sum around `2*f_0` normalized by baseline `B` (`(5 + sum(A_j / B)) / 1e4`). Stage 0 verified `1.56e-15` relative error vs. `fus.extract`, and MATLAB vs. Python parity is `4.19e-16` across all 49 recordings of Mice 1–8.
- **Fast, deterministic, zero-dependency lookup (`predict_delivery_core.m`):** Exporting precomputed predictive quantile tables into `delivery_models.json` and doing inline vectorized linear interpolation (avoiding `interp1`'s per-call overhead) gives **14.5 µs median / 1.27 ms max** in the pop-up and **47.7 µs median / 1.28 ms max** in the decider — ~0.1% of a 1 s burst cycle, with zero randomness and zero Python needed on the lab PC.
- **Real safety isolation:**
  - `DeliveryPredictorTool` is strictly read-only (`isequaln` verified on `parameters`, `niscope`, `AWG`, `graphics`), uses `HandleVisibility: 'off'` so it never steals `gcf`/`gca`, and disables itself cleanly on any error (plus the `try ... catch` hook).
  - `ScopeTool_Decider_Dose` calls the lab's `ScopeTool_Decider` first, returns its voltage unchanged unless `NMmaxDose` is explicitly armed with a valid positive finite number, refuses to apply `NMmaxDose` if `delivery_guard` fails, and never catches/hides errors inside the lab's own decider.
  - `install_newscopetool_readout.py` preserves CRLF line endings, writes a backup, refuses ambiguous anchors, and supports byte-identical `--revert`.
- **Scientific restraint:** Keeping `BubbleBeat`/`BubbleGPS` out of the live tool until prospectively validated, refusing to show numbers outside `0.34–3.33` or when carrier/bin-width/interleaving don't match training (`delivery_guard.m`), and leading with the 50%/90% uncertainty bands instead of a false point estimate.

---

## 2. Subtle Issues & Edge Cases to Watch Out For

### A. Multi-target `status = 4` behavior when `NMmaxDose` triggers (`ScopeTool_Decider_Dose.m:213`)
- When `NMmaxDose` is reached, `ScopeTool_Decider_Dose` sets `v = 0` and `parameters.status = 4` — mirroring `ScopeToolController.m:596` (`NMmaxHsum`).
- **Watch out:** In `NewScopeTool/ScopeToolController.m`, setting `parameters.status = 4` appears to stop the **entire sonication timer** rather than just finishing the current sub-sonication (`SSN`) and continuing to the remaining targets. `matlab/README.md` already flags that `status = 4` from a decider has never been run inside `NewScopeTool`, which is good — before anyone ever arms `NMmaxDose` in a **multi-target** session, verify on the lab PC whether `status = 4` skips the remaining targets (and consider asking Nathan McDannold how per-SSN early stopping is supposed to work in `NewScopeTool`).

### B. Stage 0 `T0.4` (one baseline per session) failed its strict threshold — easy hardware-side question
- Because `NewScopeTool` only runs `getDummys` before Target 1 and zeroes `NMPREs` before later targets, reusing Target 1's baseline shifted later targets' log-dose by a median `0.065` (max `0.230`, ~1.2 pts median / 5.7 pts max on M3a).
- Against a 62-point 90% band that's small, **but** worth asking Dr. Todd / Nathan: is there any reason not to run 5 zero-volt dummy bursts (~5 s) before *each* target? If `NMPREs` is populated per target, `dose_update.m` already detects a new baseline (`abs(Bn - s.B) > 1e-9 * s.B`) — wait, careful! Right now `dose_update.m:109–112` calls `reset_(s, false)` when `Bn` changes, which would **wipe Target 1's stored dose** if Target 2 ever acquired its own fresh `NMPREs`!
- **Takeaway:** If the lab ever enables per-target dummy bursts, `dose_update.m` should store `B` **per SSN** (instead of resetting the whole session when `NMPREs` changes). That's a subtle latent interaction worth noting.

### C. Mid-session pop-up recovery if `ScopeTool_Decider_Dose` is active
- Right now, if someone clicks **Reset** or opens/re-initializes `DeliveryPredictorTool` after Target 1, `NMPREs` has already been zeroed by `NewScopeTool`, so the pop-up shows `no dose` for the rest of the session.
- **Easy fix:** Have `ScopeTool_Decider_Dose` also write `parameters.NMDoseBaseline = S.eng.B` and `parameters.NMDoseBaselineN = S.eng.n_baseline`. Then `dose_update.m` can fall back to `parameters.NMDoseBaseline` when `NMPREs` is empty — making mid-session pop-up recovery seamless whenever the dose decider is running.

### D. Assumption A2 (`NMs` scaling on the real lab PC) is the #1 unverified risk
- `T0.2` proved our dose is invariant to a linear gain factor (`×0.1`, `×10`), **only if `NMs` is linear magnitude** (like the legacy recordings).
- If `NewScopeTool` on the lab PC stores **power** (`|X|^2`) or **dB** in `NMs`, then `A_j / B` will be squared or nonsensical and `delivery_guard` will still say `OK` (because `f_0` and `df` match!).
- **Action:** Before trusting any live number, run a 30-second check on **one real `.mat` file saved by `NewScopeTool`** on the lab PC to confirm `NMs` is linear magnitude and compare `ffttype` / `fftaddwindow` against `results/online_dose/acquisition_settings.csv`.

### E. Older MATLAB compatibility (`jsondecode` / Java SHA-256)
- `load_delivery_models.m` uses `jsondecode` (MATLAB R2016b+) and `java.security.MessageDigest` (gracefully degrades to `'unavailable'` if Java is absent).
- Check `ver` on the lab PC first. If the lab PC runs anything older than R2016b, add a 10-line `.mat` fallback (`delivery_models.mat`) alongside `delivery_models.json`.

---

## 3. Practical Things Worth Adding Next

### Quick UI / UX polish in `matlab/DeliveryPredictorTool.m`
1. **Clickable Reference-Target dropdown:** `DeliveryPredictorTool('SetReference', ssn)` and the `H.rel` odds line are already implemented, which is awesome because comparing two targets in the same mouse cancels the 5× mouse-to-mouse baseline spread! Right now, though, you can only set it from the MATLAB command window — there's no UI dropdown for it. Adding a small `Ref target: [Off | S1 | S2 | ...]` popupmenu next to the model selector makes it actually usable during a live experiment.
2. **Scrollable session/info panel:** `H.table` is a static `Style: 'text'` box (`~172 px` tall). When `Model info / limits` is toggled on (or if a session has >10 targets), text can clip at the bottom. Switching `H.table` to a `Style: 'listbox'` (with `'Max', 2, 'Value', []`) gives automatic scrollbars with zero extra complexity.
3. **Smarter default export folder:** `DeliveryPredictorTool('Export')` currently writes to `pwd`. Defaulting to `parameters.workingdirectory` (when it exists and is a directory, falling back to `pwd`) puts the readout CSV right beside the lab's saved session files.
4. **Show `NMDoseStopBurst` in the session table:** If `ScopeTool_Decider_Dose` stopped a target early via `NMmaxDose`, tagging that row in the table (e.g., `103*` or `[STOP]`) gives instant visual confirmation.

### Testing & Lab-Handoff Additions
5. **One-file A2 verification script (`scripts/check_live_newscopetool_mat.py` or MATLAB equivalent):** Given any real `.mat` file recorded by `NewScopeTool` on the lab PC, print `f_0`, `df`, `size(NMs)`, `ffttype`, `fftaddwindow`, min/max/scale of `NMs` (flagging if negative/dB or squared power), and whether `delivery_guard` passes.
6. **Versioned 8-mouse model export (later, post-meeting):** `delivery_models.json` is currently built from the frozen **Mice 1–6** fits (the right choice for matching the pre-registered Mice 7–8 test). Once Dr. Todd is ready to use the tool prospectively on Mice 9+, consider offering a clearly versioned `M3a_8mice` export (fitted on all 8 mice, `N=47`) alongside the frozen Mice 1–6 record.
7. **Exploratory models (`BubbleBeat` / `BubbleGPS`):** Keep them **out** of `DeliveryPredictorTool` for now — the decision to ship dose-only `M3a`/`M2` first is the right call until a larger prospective cohort separates `dz7` from the wideband safety interlock.
