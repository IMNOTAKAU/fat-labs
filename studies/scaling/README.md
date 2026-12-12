# Which organelle scaling law predicts an unseen imaging plate?

**No single rule covered the organelles we called bulk.** We [fixed the test](plan.md) before computing results. It asked whether organelle volume grows in proportion to cell volume (exponent 1) or like a surface (exponent 2/3) when a whole imaging plate is held out. Proportional scaling needed clear support in 7 of 12 bulk structures and got it in **4**: mitochondria, microtubules and both nucleolar compartments. Two favored 2/3 (ER marked by Sec61 beta, and nuclear speckles). Six were unresolved.

Two geometric predictions held. The nucleus scaled in proportion to the cell across 412 plates. The nuclear envelope followed 2/3.

The cells are normal, live human iPS cells in interphase. Nothing was perturbed, so these are associations across cells of different sizes.

## Results

Each law has a fixed exponent and one fitted offset. Loss is mean squared error in ln(volume) on held-out plates, with plates weighted equally. A positive difference favors proportional scaling. Fitted exponents are descriptive.

| Structure | Cells | Plates | Fitted exponent | Loss, constant | Loss, 2/3 | Loss, 1 | Loss(2/3) − loss(1), 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Bulk, predicted 1** | | | | | | | |
| nucleoli (DFC) | 9,955 | 21 | 0.98 | 0.1016 | 0.0453 | 0.0389 | +0.0064 [+0.0042, +0.0086] |
| microtubules | 9,120 | 27 | 0.96 | 0.1486 | 0.0741 | 0.0665 | +0.0076 [+0.0031, +0.0122] |
| nucleoli (GC) | 11,827 | 23 | 0.92 | 0.1291 | 0.0777 | 0.0739 | +0.0038 [+0.0019, +0.0056] |
| mitochondria | 23,062 | 52 | 0.89 | 0.1219 | 0.0672 | 0.0646 | +0.0026 [+0.0007, +0.0046] |
| Golgi | 6,178 | 14 | 0.89 | 0.1732 | 0.1213 | 0.1186 | +0.0027 [−0.0003, +0.0057] |
| peroxisomes | 1,853 | 4 | 1.02 | 0.3740 | 0.3164 | 0.3078 | +0.0086 [−0.0140, +0.0311] |
| ER (SERCA2) | 9,706 | 9 | 0.83 | 0.2014 | 0.1609 | 0.1614 | −0.0004 [−0.0046, +0.0038] |
| histones | 15,091 | 19 | 0.79 | 0.2704 | 0.2318 | 0.2347 | −0.0029 [−0.0084, +0.0026] |
| lysosomes | 10,121 | 22 | 0.77 | 0.1329 | 0.0904 | 0.0938 | −0.0034 [−0.0071, +0.0002] |
| endosomes | 2,411 | 5 | 0.35 | 0.5279 | 0.5358 | 0.5617 | −0.0259 [−0.0702, +0.0184] |
| ER (Sec61 beta) | 6,410 | 17 | 0.72 | 0.1303 | 0.0962 | 0.1016 | −0.0054 [−0.0093, −0.0015] |
| nuclear speckles | 2,837 | 6 | 0.54 | 0.1108 | 0.0963 | 0.1161 | −0.0197 [−0.0357, −0.0038] |
| **Other predictions** | | | | | | | |
| nucleus, predicted 1 | 202,847 | 412 | 0.96 | 0.0872 | 0.0263 | 0.0200 | +0.0063 [+0.0060, +0.0066] |
| nuclear envelope, predicted 2/3 | 11,865 | 25 | 0.59 | 0.0488 | 0.0254 | 0.0369 | −0.0114 [−0.0142, −0.0087] |
| centrioles, predicted 0 | 7,123 | 17 | 0.43 | 0.3303 | 0.3226 | 0.3432 | see below |
| plasma membrane, predicted 2/3 | 7,669 | 13 | | | | | not released |

- **Centrioles** were predicted to stay constant. Loss(2/3) − loss(constant) was −0.0077 [−0.0206, +0.0053], so that rule failed without a clear winner.
- **Plasma membrane** volumes are blank in the public table. That prediction remains untested.
- For the nucleus, proportional scaling cut held-out loss by 24% relative to 2/3. For mitochondria the cut was 4%. Support for a law does not mean a large predictive gain.
- For endosomes, neither size law beat a constant volume.

## Checks

- **Plate offsets.** Added after seeing the result: giving every plate its own offset raises the count from 4 to 6 of 12, still short of 7. Histones and peroxisomes join, and the two reversals become unresolved. Endosomes then favor 2/3. Shifts between plates explain part of the failure. This check uses each plate's own data and is not a prediction.
- **Plates weighted by cells.** Proportional scaling has the lower point loss in 7 of 12, against 6 with equal weights. ER (SERCA2) changes by a margin of 0.00004. The decision rule uses intervals, which were not computed under this weighting.
- **Unseen microscope.** Ten bulk structures used at least two microscopes. Proportional scaling has the lower point loss in 5. Mitochondria switch to 2/3 by 0.0001. The nucleus and nuclear envelope keep their laws.
- **Nuclear volume as the size measure.** For the four structures inside the nucleus, the winning law is unchanged.
- **Agreement with the paper.** Straight-line fits to the same cells give mitochondrial R² 0.54 and 84% growth per doubling, nucleolar DFC R² 0.68 against cell volume and 0.77 against nuclear volume, and endosomal R² 0.02. [Viana et al.](https://doi.org/10.1038/s41586-022-05563-7) report the same values.

## Limits

- This is a retrospective test. We had read the paper's scaling summary, including rates for mitochondria and the nucleus, before choosing the laws. The plan has no independent timestamp. The new part is the held-out comparison. The paper states that its explained variance was computed on the fitted data.
- With small plate shifts, the comparison asks whether the slope is above or below 5/6. It does not show that an exponent equals 1 or 2/3.
- The predictor is *measured* cell volume. Random error in it pulls exponents down. Errors in the cell outline can also pull cytoplasmic exponents toward 1, because the same outline decides which organelle pixels belong to the cell. Neither effect is corrected.
- Segmented volume depends on the tag, threshold and optical blur. The two ER markers differ in protein, pipeline and plates.
- The nuclear envelope has nearly fixed imaged thickness, so its result mainly reflects nuclear surface area.
- Each structure comes from its own edited line of one donor line (WTC-11), imaged at one institute. Most structures used one imaging pipeline. Unseen plates do not represent new donors, laboratories or cell types.
- Endosomes, peroxisomes and speckles have 5, 4 and 6 plates. Their intervals rest on few groups.
- Intervals are not adjusted for testing several structures. Cell cycle position is not separated from size.

## Reproduce

From the repository root, with Python 3.11+ and only Fat installed:

```sh
fat run studies/scaling.fat
python studies/scaling/analyze.py --from-plates
python studies/scaling/analyze.py
```

The second command recomputes every loss and interval from the per-plate moments in [metrics.json](metrics.json), without a download. The third downloads the 1.69 GB source table to the ignored folder `studies/scaling/build/`, checks its hash, rebuilds the moments and compares all metrics. `--write` regenerates the snapshot. `plates` in the snapshot holds microscope, cell count, mean ln(size), mean ln(structure), both variances and their covariance for each plate.

## Data and terms

Allen Institute for Cell Science, WTC-11 hiPSC Single-Cell Image Dataset v1. The analysis reads one pinned file, [metadata.csv](https://allencell.s3.amazonaws.com/aics/hipsc_single_cell_image_dataset/metadata.csv?versionId=qZse7rusbKefqkYQt1Ansuntcdr1hK7I), SHA-256 `2f8cb56015a4e74d7c40ea542356c123012ff96130cac3068b9dc5908971f8b0`. It lists 215,081 cells. The baseline interphase filter returns the paper's 202,847.

Cite [Viana et al., *Nature* 613, 345–354 (2023)](https://doi.org/10.1038/s41586-022-05563-7) and the [dataset](https://open.quiltdata.com/b/allencell/packages/aics/hipsc_single_cell_image_dataset). The [Allen Institute terms](https://www.allencell.org/terms-of-use.html) permit use, redistribution and derivative works for research or other noncommercial purposes, with [citation](https://alleninstitute.org/legal/citation-policy). Commercial use needs the Institute's written permission. The per-plate aggregates in `metrics.json` derive from that data and keep those terms. The repository's Apache 2.0 license covers the code and text only.
