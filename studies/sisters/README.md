# Which sister reaches nuclear envelope breakdown first?

In two WTC-11 human iPSC colonies the sister with the larger nucleus one
hour after both nuclei formed reached the next breakdown first in **158 of
251** decisive pairs (62.9%). The proportion was 73/114 and 85/137 by
colony. Among pairs with at least a 10% gap it was 61/76. The gap bands
were chosen during exploration. The colonies share a cell background and
a study. Neither is independent confirmation.

[Dixon et al., Cell Systems (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12221235/)
already discuss size compensation, inheritance, sister asymmetry and colony
position. Our question concerns the *ordering* of the next breakdown under
a shared measurement clock. Priority for this question has not been established.

## Replay

Run at the repository root. The first command only needs Fat. The second
uses Python 3.14 and uv, downloads the [1.27 GB trajectory table](https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/hipsc_single_nuclei_timelapse_analysis_datasets/lineage-annotated_analysis_dataset.csv)
once to ignored storage and verifies SHA-256 before analysis. Supply
`--source PATH` for your own copy. A mismatch or changed snapshot fails.

```sh
fat run studies/sisters.fat --lean
uv run --no-project --with numpy==2.5.5 --with polars==2.2.0 python studies/sisters/replay.py
```

The raw source is the Allen Institute for Cell Science [nuclear morphology
release](https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/README.md). See its
[field definitions](https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/hipsc_single_nuclei_timelapse_analysis_datasets/dataset_feature_documentation.csv)
and [terms](https://www.allencell.org/terms-of-use.html). This repository
contains aggregate calculations. Researchers obtain the data from Allen.

## Pair construction

We use 783 distinct tracks flagged `is_full_track`. A shared, nonnegative
curated parent within one movie defines a pair. We cross-check family and
the reciprocal sister annotations against the published growth-start volumes.
There are 249 parents with one eligible daughter and 257 with two. One
pair lacks the precise frame (medium, tracks 8528 and 8607, frame 109).
The other 256 pairs come from 168 families. Five outcomes tie at the
five-minute resolution and no volumes tie. All 256 enter timing models.
Incomplete trajectories can preferentially exclude long cycles.

Measure raw segmented nuclear volume at frame max(Ff1, Ff2) + 12.
In voxel counts the percentage gap is 200 × (V1 − V2)/(V1 + V2).
The signed endpoint is 5 × (Fb1 − Fb2) minutes. Fb marks the onset
of lamin shell breakdown, distinct from completion of cell division.

| Absolute gap | Larger first | Decisive pairs |
| --- | ---: | ---: |
| Under 5% | 47 | 99 |
| 5% to under 10% | 50 | 76 |
| At least 10% | 61 | 76 |

A zero-intercept fit gives 6.196 minutes earlier per percentage point.
Resampling whole families within each movie (12,000 draws, seed 799)
gives percentile 95% intervals of 57.0–68.8% for direction and 4.73–7.64
minutes per point for the slope. These intervals condition on the two movies.
Sisters that formed in the same frame alone give 122/187. Measurement
noise could explain poor ordering for small gaps. No threshold or causal
effect follows. The [future protocol](plan.md) fixes the independent test.

## Transfer checks

We [fixed the comparisons](https://github.com/IMNOTAKAU/fat-labs/commit/10c6419)
after exploring size and before fitting the other models. Ordinary least
squares trains on one colony and predicts the other. Values below are mean
absolute errors in minutes, with lower values better. Multiple comparisons
and shared imaging conditions make these exploratory.

| Predict signed timing differences | Test small (118) | Test medium (138) |
| --- | ---: | ---: |
| Simultaneous breakdown | 84.79 | 94.13 |
| Volume gap | 72.80 | 85.06 |
| Volume plus differences in radial position and depth | 74.14 | 83.85 |

The volume prediction improves both directions. Position differences help
only one. There is considerable unexplained variation, which may include
measurement error. The data do not identify irreducible randomness.

| Predict pair mean time remaining | Test small (56) | Test medium (52) |
| --- | ---: | ---: |
| Mean volume and movie frame | 65.79 | 80.76 |
| Add maternal interphase duration | 63.17 | 76.05 |
| Add radial position and depth instead | 72.93 | 89.14 |
| Add all three | 77.54 | 85.54 |

Radial position is normalised distance from the colony centre. Depth counts
layers inward from the boundary. These two summaries miss other local effects.
In a post hoc sensitivity analysis resampling families separately in both
movies and refitting each draw (4,000 draws, seed 20261213), 95% intervals
for maternal error reduction span zero in both directions (−8.56 to 10.33
and −3.16 to 12.75 minutes). Only one small-colony and three medium-colony
pairs have complete grandmother histories. Those models remain unscored.

## Test a simulation

Use the same selection and timestamps for observed and simulated pairs.
Export one CSV row per pair with headers `gap_percent,delta_minutes` as
defined above. Keep the signs consistent. Swapping both labels changes
neither the fit nor the score. Run `python studies/sisters/compare.py pairs.csv`.

The output compares ordering accuracy, slope and mean absolute timing
difference against the discovery intervals. A missing statistic stays null.
These are descriptive diagnostics. They ignore simulated sample uncertainty
and can expose simple model failures even when one statistic matches.
Matching all three does not establish biological realism. Lean checks
the decisions on the pinned summary. It does not prove the measurements,
regression or simulation correct.
