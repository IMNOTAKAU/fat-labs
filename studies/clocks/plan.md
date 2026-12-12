# Frozen plan: early cell-cycle predictability and normalization-leakage audit in cycling RPE1 movies

Written 2026-12-13, before any duration summary, feature-outcome correlation, or model score was computed.

## Prior exposure and scope

This study tests whether early post-mitotic cell-cycle dynamics predict remaining time to the next mitosis across held-out movies in an independent normal mammalian dataset: unperturbed human diploid hTERT-RPE1 cells from [Leger et al. (2025), Zenodo 14774038](https://doi.org/10.5281/zenodo.14774038) ([arXiv:2502.02182](https://arxiv.org/abs/2502.02182)).

Before writing this plan, we inspected only:
1. Zenodo 14774038 metadata and Appendix A of `arXiv:2502.02182` for acquisition cadence (5 minutes/frame), cell line (hTERT-RPE1 expressing H2B-iRFP and FUCCI Cdt1/Geminin), and preprocessing description.
2. The ZIP central directories of `train.zip` and `test.zip` to verify well counts, track counts, array shapes `(2, T, 1)` (`float16`), and absence of NaN/Inf values.
3. Two individual label arrays (`test/labels/0303.2352.npy`, `test/labels/0303.517.npy`) and two image arrays for channel semantics and value ranges only. Both inspected label arrays had exact `min = 0.0` and `max = 1.0` in both FUCCI channels, revealing a per-track `[0, 1]` rescaling over the entire future cycle that is not accounted for by a global background floor alone.

We did not compute track duration distributions, feature-outcome correlations, crossover times, or held-out errors before freezing this file.

**Scope boundaries:**
- **No interventions.** `test_drugged.zip` (10 nM Palbociclib) is strictly excluded. Only unperturbed observational cycling wells enter.
- **No sister-cell or 3D nuclear volume replication.** Zenodo 14774038 consists of 2D widefield (20x/0.80) single-cell tracks without mother/sister lineage annotations and without 3D nuclear volumes. It cannot replicate the Allen Institute hiPSC sister-cell 3D nuclear volume breakdown-order test in `studies/sisters/` (and 2D nuclear area proxies from `images/*.npy` are not exact replication). To keep verification lightweight and reproducible without downloading 17.8 GB of image crops, this study operates on the contiguous label-and-directory byte ranges (9.47 MB total) covering all 5,546 unperturbed tracks across all 9 wells.

## Pinned public inputs

Both inputs come directly from Zenodo record `14774038` (`https://zenodo.org/records/14774038`) via deterministic HTTP byte-range slices that contain all `labels/*.npy` entries plus the ZIP central directory:

- `train.zip` (16,586,463,179 bytes; Zenodo MD5 `c9f44b10794bb796644838c27a35d820`): bytes `16577601814–16586463178` (`8,861,365` bytes, SHA-256 `307360238b1a3e6a449c3c7be9e42597d2ab79689f28c61c62eec994d7349fae`), containing 5,188 complete M-to-M tracks across 8 wells: `0403` (381), `0503` (316), `0603` (359), `0607` (655), `0608` (311), `0609` (979), `0610` (1,768), `0611` (419).
- `test.zip` (1,210,320,902 bytes; Zenodo MD5 `734352f2df732e3efce1b967110d506b`): bytes `1209710001–1210320901` (`610,901` bytes, SHA-256 `506d17a59fdfc3184b9f35205d0c83d5ac8ee604152f26016c22a869c0e3ea09`), containing 358 complete M-to-M tracks in control well `0303`.

Total: 5,546 complete unperturbed M-to-M RPE1 tracks across 9 independent wells. Raw slices are cached outside Git (in the system temp directory or a user-supplied cache path) and verified by SHA-256 on every run.

## Leakage and duration-rescaling audit

Before evaluating predictors, check two structural properties across all 5,546 tracks:
1. **Duration rescaling.** Verify that track frame counts `T` vary physically at 5 minutes/frame rather than being rescaled to a fixed number of frames. Report min, quartiles, median, max, and unique frame counts.
2. **Per-track future normalization.** Count the exact number and share of tracks where both `ch0` and `ch1` hit `min = 0` and `max = 1` within `1e-6` over `[0, T-1]`. If per-track `[0, 1]` rescaling was applied over the entire future trajectory, any raw early intensity level or slope in `labels/*.npy` depends on future peaks and troughs and leaks future-cycle information backward into early frames.

## Units, observation clock, and target

- **Unit of validation:** One imaging well (9 independent wells: `0303`, `0403`, `0503`, `0603`, `0607`, `0608`, `0609`, `0610`, `0611`). All tracks from one well are held out together in 9-fold leave-one-well-out cross-validation. Primary summaries weight each held-out well equally; track-weighted pooled metrics and the authors' 8-well `train` to 1-well `test` (`0303`) split are reported alongside.
- **Fixed causal early clock:** Primary window `t = 0..12` (first 60 minutes after mitosis, 13 frames at 5-minute intervals, `K = 12`). Require `T >= 14` so remaining time is strictly positive. Count and report any excluded tracks.
- **Outcome:** Remaining time from 60 minutes to the next mitosis,
  `Y = 5 * (T - 1 - 12)` minutes.
  This target depends solely on raw track frame count `T` and is independent of FUCCI intensity scaling.

## Predictors (fixed, no tuning)

Within each leave-one-well-out fold (8 training wells, 1 held-out well), standardize every feature using the training mean and standard deviation (zeroing any column with training std `<= 1e-12`). Fit ridge regression with unpenalized intercept (training mean of `Y`) and fixed penalty `lambda = 1.0` on standardized features. Evaluate mean absolute error (MAE, minutes) and root mean squared error (RMSE, minutes) on the held-out well.

1. **Baseline (`baseline`):** Constant prediction equal to the mean of `Y` across all tracks in the 8 training wells. (A well-equal training-mean baseline is logged as a sensitivity check.)
2. **Primary causal model (`shape_1h` — strictly positive-affine-invariant early shape):**
   Using only frames `t = 0..12`, compute 11 features that are algebraically invariant to any per-track positive affine transformation `y -> a*y + b` (`a > 0`):
   For each channel `c in {0, 1}` over `t = 0..12`:
   - Pearson correlation with time `corr(t, y_c[0..12])` (`0.0` if early window std `<= 1e-12`).
   - Quadratic curvature correlation `corr((t - 6)^2, y_c[0..12])` (`0.0` if early window std `<= 1e-12`).
   - Upward-step fraction `mean(1[y_c[t+1] > y_c[t]] for t = 0..11)`.
   - First argmax time `argmax(y_c[0..12]) / 12`.
   - First argmin time `argmin(y_c[0..12]) / 12`.
   Plus cross-channel early correlation:
   - `corr(y_0[0..12], y_1[0..12])` (`0.0` if either early window std `<= 1e-12`).
   An automated invariance check in `replay.py` verifies on real tracks that arbitrary positive affine rescalings leave all 11 features unchanged within `1e-12`.
3. **Leakage-contrast model (`raw_1h` — raw per-track-normalized early levels):**
   Using only frames `t = 0..12`, compute 10 raw features directly exposed to per-track `[0, 1]` normalization: for each channel `c in {0, 1}`, `y_c[0]`, `y_c[12]`, `mean(y_c[0..12])`, `y_c[12] - y_c[0]`, and `std(y_c[0..12])`. Fitted with the identical ridge rule (`lambda = 1.0`) on the identical 9 folds. This model is explicitly **not** a valid causal predictor if per-track `[0, 1]` normalization holds; it measures the error inflation caused by future-track normalization leakage.

## Frozen claims and decision rules

For each held-out well `w`, define `gain_shape(w) = MAE_base(w) - MAE_shape(w)` and `leakage_gap(w) = MAE_shape(w) - MAE_raw(w)`. Uncertainty on 9-well means uses a deterministic well-cluster bootstrap (`10,000` resamples of the 9 well-level values with replacement, Python `random.Random(20261213)`, percentile 95% interval).

1. **Per-track normalization audit (`per-track-norm`):** Strictly more than 95% of tracks have both channels hitting `min = 0` and `max = 1` over `[0, T-1]`.
2. **Primary point test (`shape-beats-base-mean`):** Mean well-level `MAE_base > MAE_shape` across the 9 held-out wells.
3. **Primary uncertainty test (`shape-beats-base-ci`):** The 95% well-bootstrap interval for mean `gain_shape` lies strictly above 0.
4. **Well consistency (`shape-majority-wells`):** `shape_1h` lowers MAE relative to `baseline` in more than 50% of the 9 held-out wells (at least 5 of 9).
5. **Designated control well (`shape-test-well`):** On well `0303` (`test.zip`, trained on the 8 `train.zip` wells), `MAE_base(0303) > MAE_shape(0303)`.
6. **Primary conjunction (`primary-confirmed`):** `all(shape-beats-base-mean, shape-beats-base-ci, shape-majority-wells, shape-test-well)`.
7. **Normalization leakage inflation (`raw-beats-shape-ci`):** The 95% well-bootstrap interval for mean `leakage_gap = MAE_shape - MAE_raw` lies strictly above 0, demonstrating that per-track `[0, 1]` normalization inflates apparent 1-hour predictability beyond affine-invariant early shape.
8. **Two-hour causal clock (`shape-2h-beats-base-ci`):** Repeating the identical leave-one-well-out procedure at `K = 24` (first 120 minutes, requiring `T >= 26`, target `5 * (T - 1 - 24)` minutes), the 95% well-bootstrap interval for mean well-level `MAE_base - MAE_shape_2h` lies strictly above 0.

## Additional leakage and sensitivity diagnostics (descriptive, no verdict)

- **Well-mixing (random-split) leakage check:** Assign 9 folds by `int(sha256(f"{well}.{track_id}"), 16) % 9` (allowing tracks from the same well in both train and test) and compare pooled MAE against leave-one-well-out pooled MAE for `baseline`, `shape_1h`, and `raw_1h`.
- **Forbidden duration-rescaling check:** Compute the exact same 11 affine-invariant shape features over a duration-rescaled window `t = 0..max(2, floor(0.10 * (T - 1)))` (first 10% of each track) and report its leave-one-well-out MAE vs `shape_1h` to show how rescaling the observation window by future duration alters apparent predictability.
- **Channel ablation:** `ch0`-only (5 features) and `ch1`-only (5 features) affine-invariant 1-hour models.
- **Well-equal training baseline:** Average of the 8 training well means instead of pooled training mean.
- **RMSE alongside MAE** for all primary and secondary models.

## Limitations fixed in advance

- **No sister lineage or 3D nuclear volume.** This study does not test sister-cell ordering or 3D nuclear volume; it cannot replicate or refute `studies/sisters/`.
- **Survivorship / complete-track selection.** Zenodo 14774038 keeps only complete M-to-M tracks selected by K-Means clustering of interpolated FUCCI curves from 72-hour movies, which preferentially excludes very long cycles and truncated trajectories.
- **Potential residual non-affine preprocessing coupling.** Appendix A.3 of Leger et al. applies a Softplus-log2 background transform using a 1st-percentile floor before storage; if that floor was computed per track rather than globally, nonlinear Softplus curvature could still couple weakly to full-track range even in affine-invariant features. Conversely, genuine early biological information carried purely by absolute FUCCI protein abundance is removed by affine invariance.
- **Single lab, cell line, and assay.** Results from 9 unperturbed EPFL hTERT-RPE1 wells measure predictive information under one microscope and reporter system, not causal control or generalization across mammalian cell types.
- **Failure rule.** If any pinned SHA-256 digest fails, any array is malformed, or any fold is empty, the script aborts and reports an incomplete result. Any deviation from this plan is documented in `studies/clocks/README.md`.
