# Plan: which organelle scaling law predicts an unseen imaging plate?

Written on 13 December 2026, before any volume column in the pinned table was analysed. The file was not timestamped by a third party. `metrics.json` records its SHA-256.

## What was already known

This is a retrospective test on published data. [Viana et al. 2023](https://doi.org/10.1038/s41586-022-05563-7) fitted straight lines to these volumes within the full dataset. Their text says mitochondria grow 84% per doubling of cell volume and the nucleus 93%. It says peroxisomes, both nucleolar compartments and microtubules nearly double. It reports lower rates for the nuclear envelope, speckles, endosomes and centrioles, and rates of at least 60% for most structures. We read those statements and did not open the per-structure source values. Their supplement states that explained variance was computed on the fitted data, with no external validation set.

Before writing this plan we read column names, one example row, and counts of cells by structure, plate, microscope, pipeline and imaging mode.

## Data

Allen Institute for Cell Science, WTC-11 hiPSC Single-Cell Image Dataset v1, `metadata.csv`, pinned by S3 version and SHA-256 in `analyze.py`. Keep cells with `cell_stage` M0 and `outlier` No. This must return the 202,847 baseline interphase cells of the paper. Use the 15 structures that the authors validated for volume analysis. Use natural logs of segmented volumes.

## Laws

Each law predicts ln(structure volume) = a + b ln(cell volume). The exponent b is fixed in advance. Only a is estimated, so all laws have one free parameter.

| Law | b | Assigned in advance to |
| --- | --- | --- |
| Constant | 0 | Centrioles (a counted structure) |
| Surface | 2/3 | Plasma membrane, nuclear envelope (sheets imaged at fixed thickness) |
| Proportional | 1 | The 12 others, called bulk: microtubules, Golgi, lysosomes, mitochondria, endosomes, peroxisomes, ER (Sec61 beta), ER (SERCA2), histones, speckles, nucleoli (GC), nucleoli (DFC) |

## Held-out test

The held-out unit is a whole imaging plate (`PlateId`). For each structure, remove one plate, set a to the equal-plate-weight mean of ln(structure) − b ln(cell) over the other plates, then score mean squared error over the cells of the removed plate. The loss is the average over plates, each weighted equally.

The contrast is the loss of one law minus the loss of another. Its 95% interval is the estimate ± t(0.975, plates − 1) times a delete-one-plate jackknife standard error. The jackknife repeats the full held-out procedure without each plate.

## Decision rules

1. **Primary.** Proportional scaling generalizes as the bulk rule if more than half of the 12 bulk structures have an interval for loss(surface) − loss(proportional) entirely above zero. Seven are needed. Intervals that include zero count against the rule.
2. Sheets: loss(proportional) − loss(surface) has an interval above zero, for plasma membrane and for nuclear envelope separately.
3. Centrioles: loss(surface) − loss(constant) has an interval above zero.
4. Nucleus: using all 202,847 cells and all plates, loss(surface) − loss(proportional) has an interval above zero for nuclear volume.
5. The assigned map holds only if rules 1 to 4 all hold.

## Reported without a decision rule

- Loss of every law and of a law whose exponent is fitted on training plates.
- Skill: 1 − loss/loss(constant).
- Fitted exponent, and the exponent fitted within plates only.
- Sensitivity: hold out a whole microscope instead of a plate where a structure used at least two. Weight plates by cell count. For the four structures inside the nucleus, use nuclear volume as the size measure.

No structure, plate or cell will be dropped after results are seen. Any addition will be labelled post hoc.

## Amendment 1, before any result

The first run stopped on a blank volume, before computing any statistic. A count of blanks showed that the public table has no structure volume for any of the 7,669 plasma membrane cells, nor for nine of the ten structures the authors did not validate. The other 14 planned structures and all cell and nuclear volumes are complete and positive.

The plasma membrane part of rule 2 therefore cannot be tested and stays unresolved. No structure replaces it. Rule 5 can still fail, but it cannot be confirmed. The other rules are unchanged. Before this section was added, this file had SHA-256 `e4f4fad44c64fe364306948fb02af5a853e5adde46467f01823082d7b51fe991`.

## Addition 2, post hoc

After seeing that rule 1 failed, we added one diagnostic. It gives each held-out plate its own offset a, which removes shifts between plates and leaves only the slope within a plate. This uses the held-out plate's own data, so it is not a prediction test. It cannot change any decision above.
