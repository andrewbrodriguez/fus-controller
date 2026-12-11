# Follow-Up Review — Response to `review-response.md` & Stage 2b Implementation

> **Date:** 2026-12-10  
> **Follows up on:** [`review-response.md`](review-response.md) and [`implementation-review.md`](implementation-review.md)  
> **Verified:** `pytest tests -q` → **163 passed, 2 skipped**; audited `matlab/dose_update.m`, `matlab/ScopeTool_Decider_Dose.m`, `matlab/DeliveryPredictorTool.m`, `matlab/check_session_file.m`, `results/online_dose/training_fft_check.csv`, and `results/online_dose/newscopetool_trial.json`.

---

## 1. Response to the Verdicts

- **2A (`status = 4` in a multi-target press) — Conceded:** Running the actual `ScopeToolController` in Stage 2b settled this empirically. Targets 1, 3, and 5 stopped cleanly at bursts `[44, 26, 27]` with `0 V` and `NMDoseStopBurst = [44 0 26 0 27 0]`, while targets 2, 4, and 6 continued to burst 52. Static reading missed that `start_stop` resets `status = 1` and starts a fresh timer per target.
- **2B & 2C (per-target baselines, `StartTime`, `NMDoseBaseline` recovery) — Verified solid:** Fixing the old `reset_` bug (which silently rewrote Target 1's dose on a second SONICATE press), disambiguating identical replayed spectra with `parameters.StartTime`, and writing `NMDoseBaseline` / `NMDoseBaselineN` in `ScopeTool_Decider_Dose.m` (including the `P = parameters;` refresh at line 220 right after burst-1 clearing) are cleanly implemented and backed by `check_baselines.m` and the 6-press Stage 2b trial (`5.3e-16` max relative error).
- **2D (A2 linear-amplitude verification & new catches) — Major wins:**
  - `training_fft_check.csv` proves the stored training spectra match `PicoScope3403Dn/MyniScopeReadFFTnew.m` to `8e-14` across 576 bursts.
  - Catching `ScriptTemplate_H3.m`'s `6.25 MHz × 187,500` (`23.84 Hz` bins) mismatch and the 2-bin `NMDoseF0` offset on two-AWG scripts (`AWG.AWG1.Frequency` vs. mean `f_0`) saves real lab-day debugging.
  - Catching `NewScopeToolStart`'s `warning off` and adding the red-text `fprintf(2, ...)` fallback in `ScopeTool_Decider_Dose.m` ensures silent failures won't happen on the rig.
- **3.1–3.5 & 3.6–3.7 — Agreed:** The UI polish (`H.ref` dropdown enabled for M3a only, scrollable `listbox`, `parameters.workingdirectory` default export folder, `[dose stop at burst N]` tag) and `check_session_file.m` are all cleanly wired. Declining the 8-mouse refit (3.6) until the lab requests a prospective versioned export is the right call.

---

## 2. Two Tiny Non-Blocking Nits in the New Code

1. **`matlab/DeliveryPredictorTool.m:524–528` (`listbox` `ListboxTop` clamp):**  
   If a user scrolls down inside the longer `Model info / limits` view and toggles back to a shorter session table, MATLAB's `listbox` can warn or blank out when `ListboxTop > numel(String)`. Setting `'ListboxTop', min(get(H.table, 'ListboxTop'), max(1, numel(lines)))` (or resetting `'ListboxTop', 1` on `ToggleInfo`) prevents that quirk.
2. **`matlab/check_session_file.m:75–80` (empty `models` guard):**  
   If `load_delivery_models()` returns `[]` (missing/corrupted `delivery_models.json` or MATLAB `< R2016b`), line 80 passes `[]` into `delivery_guard` and throws an uncaught field error instead of surfacing `msg`. A 2-line `if isempty(models)` check makes it fail cleanly with the load reason.

---

## 3. Readiness & Next Step

Everything testable off the lab PC is done and verified. A run on the lab PC was dropped on 2026-12-11 (the lab cannot be reached for it), so what needs that rig stays undone. The remaining open items belong to a human / the lab:
- Visual check of the Stage 1 and MATLAB pop-up windows (especially the new `H.ref` dropdown and `listbox` layout).
- Running the 5 lab handoff checks from [`review-response.md`](review-response.md#questions-for-the-lab): one-target vs. multi-target presses, `5 MHz` vs. `6.25 MHz` Controller Script, lab PC MATLAB version (`ver`), whether to add `parameters.NMDoseF0 = AWG.AWG1.Frequency;`, and running `check_session_file` on one real saved session file.
