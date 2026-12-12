# How much does the first hour tell us about time to the next mitosis?

The shape of two fluorescent reporter signals reduced absolute timing
error by **5.71 minutes** on average across nine held-out wells. The
training-mean baseline missed by 178.50 minutes and the shape model by
172.79. It improved seven wells, including the original control test
well, and worsened the two largest, which account for 49.5% of cells.
Giving each track equal weight reduced the advantage to **2.60 minutes**.

The [analysis plan](plan.md) predates model scoring according to its
author. It has no independent timestamp from before analysis. All four
planned primary checks passed. The data come from a separate human RPE1
study with neither sister links nor 3D volumes. They cannot replicate
or refute the [sister timing result](../sisters/README.md).

## A stronger baseline

After reviewing the results we also used the training median, which
minimizes absolute error for a constant predictor on the training data.
The improvement over this baseline is uncertain. Positive numbers below
mean less error with the shape model. Values are minutes.

| Observation window | Baseline | Mean gain across wells | 95% interval | Gain across cells | Wells improved |
| --- | --- | ---: | ---: | ---: | ---: |
| First hour | Mean | 5.71 | 2.17 to 8.85 | 2.60 | 7/9 |
| First hour | Median | 4.28 | −4.61 to 13.28 | 0.45 | 5/9 |
| First two hours | Mean | 11.56 | 6.03 to 16.79 | 6.57 | 8/9 |
| First two hours | Median | 10.14 | −0.19 to 20.96 | 4.42 | 6/9 |

The two median checks are post hoc. Intervals resample the nine held-out
well differences 10,000 times with seed 20261213. Training sets overlap.
These intervals condition on the fitted models and do not account for
refitting, a new laboratory or another cell line.

## Why full-track preprocessing matters

Each of 5,546 complete cycles has a minimum of zero and maximum of one in
both released FUCCI channels. A level scaled using the whole cycle can
depend on future values. Taking its first 13 frames as an input gives an
apparent 34.14-minute improvement over the mean. We would not have those
full-track extrema at forecast time.

The shape model uses correlations, fractions of rising steps and the
positions of extrema inside the observation window. These features cancel
positive linear scaling and offsets in exact arithmetic. We checked 200
real tracks after artificial rescaling (largest change 1.03 × 10⁻¹³ or less).
The 28.44-minute difference between the models cannot be attributed to
leakage alone. Changing features also discards potentially useful absolute
intensity information. Quantization, nonlinear preprocessing and selection
of complete tracks can still matter. See [Leger et al., Appendix A.3](https://arxiv.org/pdf/2502.02182).
Their original prediction task used images to predict reporter signals.
We reuse the labels to ask a different question.

## Replay

```sh
fat run studies/clocks.fat --lean
python studies/clocks/replay.py
```

The first command checks the offline aggregate snapshot. The standard
library replay fetches 9.47 MB of pinned ZIP ranges into the system temp
directory or a supplied `--cache-dir PATH`. It verifies each hash before
reading arrays and recomputes all metrics. The two time windows include
frames 0–12 and 0–24. We assume five minutes per interval. Tracks range
from 80 to 868 frames. At that cadence the longest slightly exceeds the
nominal 72 hours, so the reported durations are frame-based estimates.
No track was too short. Only complete cycles selected by the original
authors are present.

## Held-out well results (first hour, minutes)

Models predict remaining minutes `5·(T − 1 − 12)` from `t = 60 min` to the next mitosis using either a constant or ridge regression (`λ = 1.0`) standardized strictly on the 8 training wells.

| Well | Split | Tracks | Mean cycle | Baseline MAE | `shape_1h` MAE | `raw_1h` MAE (full-track scaling) | `rescaled_10%` MAE | Gain (`base − shape`) | Model gap (`shape − raw`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0303` | test | 358 | 1,216.0 | 191.99 | 184.76 | 154.55 | 186.70 | +7.23 | +30.21 |
| `0403` | train | 381 | 1,184.0 | 197.36 | 184.52 | 151.26 | 193.38 | +12.84 | +33.26 |
| `0503` | train | 316 | 1,229.6 | 195.64 | 185.48 | 148.31 | 182.77 | +10.16 | +37.17 |
| `0603` | train | 359 | 1,189.8 | 180.79 | 173.14 | 145.08 | 173.30 | +7.65 | +28.06 |
| `0607` | train | 655 | 1,124.4 | 158.87 | 154.85 | 130.67 | 147.22 | +4.02 | +24.18 |
| `0608` | train | 311 | 1,077.0 | 177.70 | 167.94 | 141.79 | 169.02 | +9.76 | +26.14 |
| `0609` | train | 979 | 1,112.9 | 163.85 | 167.44 | 141.84 | 153.04 | -3.59 | +25.60 |
| `0610` | train | 1,768 | 1,169.8 | 154.85 | 156.73 | 145.53 | 150.12 | -1.88 | +11.20 |
| `0611` | train | 419 | 1,083.8 | 185.40 | 180.25 | 140.13 | 166.98 | +5.15 | +40.12 |
| **Mean (9 wells)** | — | **5,546** | **1,151.3** | **178.50** | **172.79** | **144.35** | **169.17** | **+5.71** | **+28.44** |

### Summary across models and sensitivity checks

| Model | Mean well MAE (min) | Mean well RMSE (min) | Pooled MAE (min) | Pooled RMSE (min) |
| --- | ---: | ---: | ---: | ---: |
| `baseline` (track-weighted train mean) | 178.50 | 252.53 | 169.83 | 244.04 |
| `baseline_well_equal` (well-equal train mean) | 179.50 | 253.00 | 170.53 | 244.11 |
| `shape_1h` (11 affine-invariant features, 0–60 min) | 172.79 | 246.26 | 167.22 | 240.12 |
| `ch0_shape_1h` (5 features, ch0 only) | 174.32 | 247.55 | 167.79 | 241.05 |
| `ch1_shape_1h` (5 features, ch1 only) | 176.51 | 251.84 | 168.09 | 242.84 |
| `raw_1h` (10 raw levels/slopes, full-track scaling) | 144.35 | 210.97 | 143.61 | 210.83 |
| `rescaled_10pct` (first 10% of future cycle, **duration-rescaled**) | 169.17 | 240.97 | 161.32 | 233.45 |
| `shape_2h` (11 affine-invariant features, 0–120 min) | 166.93 | 239.29 | 163.25 | 235.53 |
| `raw_2h` (10 raw levels/slopes, 0–120 min, full-track scaling) | 115.63 | 180.07 | 117.77 | 180.72 |

## Pinned data provenance

Source: Leger, L.-A., Leonardi, M., Salati, A., Naef, F., & Weigert, M. (2025). *Time-Lapse Microscopy of Cycling RPE1 Cells with Brightfield and H2B Imaging, Annotated with Cell Cycle States from integrated FUCCI Intensities.* Zenodo record `14774038`, DOI [10.5281/zenodo.14774038](https://doi.org/10.5281/zenodo.14774038). `test_drugged.zip` (Palbociclib) is excluded.

- `train.zip` (16,586,463,179 bytes; Zenodo MD5 `c9f44b10794bb796644838c27a35d820`): byte range `16577601814–16586463178` (`8,861,365` bytes), SHA-256 `307360238b1a3e6a449c3c7be9e42597d2ab79689f28c61c62eec994d7349fae`.
- `test.zip` (1,210,320,902 bytes; Zenodo MD5 `734352f2df732e3efce1b967110d506b`): byte range `1209710001–1210320901` (`610,901` bytes), SHA-256 `506d17a59fdfc3184b9f35205d0c83d5ac8ee604152f26016c22a869c0e3ea09`.
- Snapshot `studies/clocks/metrics.json`: SHA-256 `b85685ca334fe8e1a92494c035b97a3ad382286ac65b15dae3513a99c4a9eaae`.
- The source is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The aggregate analyses and derived comparisons are ours.
