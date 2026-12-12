# Can nuclear geometry predict speckle volume on another imaging plate?

**Measured nuclear surface area beat both fixed volume rules on all six held-out plates.** The target was segmented SON-positive speckle volume in 2,837 human iPS cells. This is a comparison within one published dataset.

## How the Archive led here

[Viana et al., Extended Data Fig. 8 and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9834050/#Fig13) had already linked nuclear surface area with speckle volume. [FAT-000006](https://imnotakau.github.io/fat-atlas/?id=FAT-000006&claim=speckles) compared two powers of cell volume on those same data. The two-thirds power did better for speckles. That proxy ignores how the actual nucleus is shaped.

We [published a comparison plan](https://github.com/IMNOTAKAU/fat-archive/blob/39b1e80397566d26a0b9f35fe1235957b3f3f001/plans/speckles.md) before computing these paired errors. All three rules fitted only a constant offset on log scale. For each held-out plate, the five training plates contributed equally to the offset. Cells contributed equally within a plate. The primary rule required lower average loss and at least four wins against the cell proxy. The same rule against nuclear volume was secondary.

| Held-out plate | Cells | Nuclear area | Cell volume to power 2/3 | Nuclear volume |
| --- | ---: | ---: | ---: | ---: |
| 3500003829 | 532 | 0.07610 | 0.11444 | 0.12189 |
| 3500003831 | 532 | 0.06462 | 0.11304 | 0.10870 |
| 3500003854 | 278 | 0.04147 | 0.06643 | 0.06745 |
| 3500003855 | 475 | 0.04170 | 0.06878 | 0.05757 |
| 3500003872 | 550 | 0.07033 | 0.11016 | 0.12188 |
| 3500003897 | 470 | 0.06785 | 0.10509 | 0.09241 |
| **Equal plate mean** | **2,837 total** | **0.06035** | **0.09632** | **0.09499** |

Values are mean squared differences in **natural log** volume. Compared with the primary proxy, the area rule reduced this loss by 37.35%. The reduction versus nuclear volume was 36.47%. These percentages do not describe errors in physical volume. A separate computation using observation weights inversely proportional to training plate size matched all 18 losses to the displayed snapshot precision.

The segmentation pipeline can induce shared errors. The six plates use one marker and one parental cell line. We tested fixed slopes, so a freely fitted volume model might behave differently. This reanalysis does not establish a causal mechanism, novelty or independent replication. Testing the locked rules on another independently segmented series would address a different question.

## Replay

```sh
fat run studies/speckles.fat --lean
python studies/speckles/replay.py
```

The second command verifies the same source hash and reuses the ignored 1.69 GB cache of [the scaling study](../scaling/README.md). It downloads the pinned table if absent. The standard library script selects SON, M0, non-outlier rows, uses the surface area field from the 3D nuclear segmentation and recomputes the aggregate snapshot. Lean checks the verdicts on that snapshot. No individual records are distributed here.

Data from the [Allen Institute for Cell Science](https://www.allencell.org/terms-of-use.html), WTC-11 hiPSC Single-Cell Image Dataset v1, [Viana et al. (2023)](https://doi.org/10.1038/s41586-022-05563-7). The derived measurements retain the source terms.
