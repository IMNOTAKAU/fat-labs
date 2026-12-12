# Fat Labs

Research by [IMNOTAKAU](https://github.com/IMNOTAKAU) using [Fat](https://github.com/IMNOTAKAU/fat). Explore the [public findings](https://imnotakau.github.io/fat-atlas/). To start your own experiment, install Fat and run `fat init my-experiment` in a separate directory. You can publish directly from your own GitHub repository.

| Study | Evidence | Primary finding |
| --- | --- | --- |
| [001 · Cancer replication](studies/cancer/README.md) | 97 effects across 19 papers | The predictor’s advantage remains uncertain. |
| [002 · Acarbose](studies/longevity/README.md) | 1,778 mice in two cohorts | Both sexes met the pooled survival rule. |
| [003 · Control survival](studies/comovement/README.md) | 10,185 controls across 17 cohorts | The 2021 result contradicted the [frozen prediction](studies/comovement/plan.md). |
| [004 · Sister cells](studies/sisters/README.md) | 257 pairs in two human stem cell colonies | The larger nucleus reached breakdown first in 158 of 251 decisive pairs. |
| [005 · Third colony](studies/transfer/README.md) | 134 pairs of unknown relatedness | The frozen timing rule reduced mean absolute error from 158 to 135 minutes. |
| [006 · Organelle scaling](studies/scaling/README.md) | 202,847 human cells across 412 plates | Only 4 of 12 bulk structures clearly favored proportional over two-thirds scaling on held-out plates. |
| [007 · Early cell-cycle forecasts](studies/clocks/README.md) | 5,546 human RPE1 cycles across nine wells | First-hour signal shape beat the training mean. The comparison with the median was inconclusive. |
| [008 · Clone fate](studies/fate/README.md) | 212 paired mouse cell clones | Early gene expression and later family observations both predicted fate. Neither clearly outperformed the other. |
| [009 · Nuclear speckles](studies/speckles/README.md) | 2,837 cells on six plates reused from 006 | Measured nuclear surface area outperformed both volume rules on all six plates. |

The two mouse analyses share controls. Counts across studies are not additive.

The Allen Institute for Cell Science datasets and derived measurements, including the [plate summaries](studies/scaling/metrics.json), retain the [Allen terms](https://www.allencell.org/terms-of-use.html) for research or other noncommercial use with attribution. See [Dixon et al.](https://doi.org/10.1016/j.cels.2025.101265) for trajectories and [Viana et al.](https://doi.org/10.1038/s41586-022-05563-7) for cell structure measurements.

The [cell studies](studies/sisters/README.md) use separate, hash-checked downloads for raw replay. See each study for data terms, optional dependencies and commands. To compare simulator output with observed sister timing, follow the [pair format](studies/sisters/README.md#test-a-simulation).

## Check a finding

Use Python 3.11+ in a fresh virtual environment. The two wheels are pinned by digest. Only Fat is required for the portable studies.

```sh
python -m pip install -r requirements.txt
fat run studies/cancer.fat
fat run studies/longevity.fat
fat run studies/comovement.fat
fat run studies/sisters.fat
fat run studies/transfer.fat
fat run studies/scaling.fat
fat run studies/clocks.fat
fat run studies/fate.fat
fat run studies/speckles.fat
```

Each definition pins a local metrics snapshot. Add `--lean` with Lean 4.35.0 to check the verdicts. The combined [48-claim collection](studies/fatlib.fat) preserves the original cancer and longevity questions.

## Recompute the evidence

```sh
python replay.py --check
python -m unittest discover -s tests -v
```

[replay.py](replay.py) checks the raw data hashes, calls the three local analyses, compares all metrics with the published snapshots, then checks the generated definitions. Integer and string values must agree exactly. Float tolerance is 1e-11 relative and 1e-13 absolute for platform math differences. The pinned snapshots keep portable verification deterministic. To intentionally regenerate outputs from the original `*.source.txt` definitions, use `python replay.py --write` and review the diff. The templates use the historical source adapters and serve as inputs to this script only.

The code originated in [Fat 0.5.0](https://github.com/IMNOTAKAU/fat/tree/v0.5.0). Apache 2.0 covers our code and documentation. Data retain separate terms and citations in each study. Cancer statistics adapt [Errington et al.](https://doi.org/10.7554/eLife.71601) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Mouse records derive from [MPD:ITP1](https://phenome.jax.org/projects/ITP1), The Jackson Laboratory, RRID:SCR_003212.
