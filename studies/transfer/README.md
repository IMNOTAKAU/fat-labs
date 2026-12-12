# A frozen timing rule tested in a third colony

The [sister study](../sisters/README.md) estimated a timing difference of
6.2 minutes per percentage point of nuclear volume difference. We took
that number unchanged to a third colony. The [plan](plan.md) was
[committed before reading the trajectories](https://github.com/IMNOTAKAU/fat-labs/commit/3a3c83f).
The movie comes from the same [Dixon et al. study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12221235/).
Kinship here is unknown. This tests transfer of a forecast within one
study, without establishing a sister effect or independent replication.

## Result

The large colony supplied 402 tracks with both event labels. Matching
only within the same five-minute formation frame left 134 tracks without
partners and gave 134 disjoint pairs. Both one-hour volumes were present
for every assigned pair. One breakdown time tied. The larger nucleus
reached breakdown first in 89 of 133 decisive pairs.

| Absolute gap | Larger first | Decisive pairs |
| --- | ---: | ---: |
| Under 5% | 21 | 35 |
| 5% to under 10% | 22 | 40 |
| At least 10% | 46 | 58 |

The two lower bands reversed order relative to the discovery set. No
sharp threshold follows. The slope fitted afterwards was 7.87 minutes
per point. The prediction used the original 6.2 throughout.

Predicting simultaneous breakdown gave 158.32 minutes mean absolute error.
The fixed rule gave 135.08 minutes, a 14.7% reduction. All 100 alternative
pairings improved on their own simultaneous baseline, with median reduction
28.64 minutes (range 19.33 to 35.93). Re-pairing measures sensitivity to
the pairing rule, not variability between experiments.

## Replay

```sh
fat run studies/transfer.fat --lean
uv run --no-project --with polars==2.2.0 python studies/transfer/replay.py
```

[Allen Institute for Cell Science](https://www.allencell.org/terms-of-use.html)
provides the [full-interphase export](https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/timelapse_feature_explorer_datasets/full-interphase_dataset/large/manifest.json).
The replay downloads five SHA-256 pinned Parquet columns into ignored
storage, joins by row position and converts hours to five-minute frames.
Tracks require consistent event times. Volume is read by track and frame,
even when the event labels are blank on that row. This affects one
track (98317) left unpaired by the primary rule. Requiring labels on
the same row also improved 100/100 alternative matchings.

The signed gap is 200 × (V1 − V2)/(V1 + V2). Predict the difference in
minutes between onsets of nuclear envelope breakdown as −6.2 × gap.
Allowing only complete tracks and pairing by simultaneous formation
changes the population. Appearance in one frame can itself select sisters.
The Fat claims check descriptive comparisons on these observations.
