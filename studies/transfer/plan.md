# A third colony and a different question

Written after the sister results and before inspecting the large movie's
trajectories. The public manifest lists the fields. Dixon et al. already
analysed this colony and discussed size compensation. We know the reported
direction. We have no curated sister relationships here.

**Test.** Does the frozen sister timing coefficient reduce mean absolute
error when two cells formed around the same time in the *large* movie?
This is transfer across populations within one study. It cannot replicate
a claim about sisters. Some pairs could be relatives.

Use the Allen full-interphase viewer export for the large movie only.
Use every track with valid expansion start and end-of-growth timestamps.
Group by the exact formation frame (five-minute intervals). Sort within
a frame by the SHA-256 digest of the ASCII string `pair-v1-<track ID>`.
Pair consecutive tracks once. Drop the last in an odd group. Require both
nuclear volumes exactly 12 frames later, strictly before either breakdown.
Never replace missing observations or rematch excluded pairs.

Compute signed gap x = 200 × (V1 − V2)/(V1 + V2) at that shared frame.
Measure y in minutes from breakdown 2 to breakdown 1. Compare MAE of
y predicted as −6.2 x with the zero baseline, including ties. Primary
prediction is strict reduction in MAE. Secondary predictions are greater
than 50% directional accuracy overall and at least 10% absolute gap,
excluding ties in x or y. Report the other two discovery bands too.
Describe the zero-intercept slope without refitting the prediction.

Report a matching sensitivity analysis using prefixes pair-v2- through
pair-v101-. These reuse the same tracks and are not independent experiments.
No confidence claim across colonies can follow from one new movie.
