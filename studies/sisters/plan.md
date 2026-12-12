# Sister cells and the next nuclear breakdown

## Discovery and independent test

The Allen Institute small and medium movies were already explored together.
They are one discovery sample. The following test is fixed for a future,
independently acquired series. Require curated common mothers, 3D nuclear
volume, formation times and the onset of the next nuclear envelope breakdown.
Use all complete pairs with a simultaneous measurement 60 minutes after the
later formation (nearest frame within 2.5 minutes, earlier on a tie).
Exclude ties in order or volume from directional fractions. Report every
exclusion and the proportion of pairs with complete observations.

Predict that the larger nucleus reaches breakdown first in more than half
of decisive pairs. Require a two-sided 95% bootstrap lower limit above 0.5
resampling independent movies, preserving families, with at least five
movies for a confirmatory verdict. Report the 0–<5%, 5–<10% and ≥10% gaps
relative to pair mean, with increasing accuracy as a secondary prediction.
Use the frozen prediction of 6.2 minutes earlier per percentage point of
signed volume excess. Compare mean absolute error (MAE) against simultaneous
breakdown. A 2D area measurement, a single cell without its sister or the
time of cytokinesis tests a different question. Log such tests separately.

## New analyses within the discovery movies

These tests use known movies and remain exploratory. Do not tune on either.
Fit ordinary least squares on one colony and score the other, then reverse.
Use only complete daughter pairs, with both volumes observed in the exact
one-hour frame. Use minutes from that common frame to breakdown as outcome.
Use the two daughters' mean for each pair-level predictor and outcome.

1. **Memory.** Among pairs with a complete mother, does adding mother's
   interphase duration to a baseline of pair mean volume and elapsed movie
   time lower MAE in both directions? Also count complete grandmother links
   and report the same incremental check beyond mother when supported.
2. **Neighbourhood.** On the same mother-complete pairs, compare adding
   normalised distance from colony centre and colony depth at the observation
   frame against adding mother's duration. Predict lower MAE with position
   in both directions. Report the combined model too.
3. **Individuality.** Predict signed within-pair differences in remaining
   time from signed differences in volume (percent of pair mean), then add
   differences in normalised radial position and colony depth. Use no
   intercept so reversing sisters reverses the prediction. Does position
   reduce MAE beyond size in both directions? Include pairs with tied times.
   Compare with a zero-difference predictor.

Never impute missing frames. Do not score an underdetermined model or an
empty fold. Report all directions even if they disagree. Distinguish
measurement noise and selection on complete tracks from biological variation.
These comparisons measure predictive information, not causality or intrinsic
randomness. The two colonies do not establish generalization across labs.
