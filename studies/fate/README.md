# Does a day-2 transcriptome or a separated sister say more about a clone's later fate?

**The frozen prediction was not confirmed.** We [fixed the test](plan.md) in commit `d38af51` before opening the expression matrix. It predicted that a sister grown in a separate well would predict a clone's neutrophil-or-monocyte fate better than the clone's own day-2 transcriptome. Across 212 mouse blood-progenitor clones the two scored the same: AUC 0.877 for the sister and 0.876 for the transcriptome, a difference of +0.001 (95% interval −0.043 to +0.047). The verdict is inconclusive. Each source alone beat chance by a wide margin.

Run from the repository root. The first command needs only Fat. The second also needs Lean.

```sh
python -m fat studies/fate.fat
python -m fat studies/fate.fat --lean
```

## What was measured

The data are the LARRY in vitro time course of [Weinreb et al. 2020](https://doi.org/10.1126/science.aaw3381). Each progenitor received a heritable barcode at day 0. Part of the culture was sequenced at day 2. The rest was split across two sets of wells and sequenced at days 4 and 6. A clone is every cell carrying one barcode.

- **Label.** A clone's later fate is the majority among its day-4 and day-6 cells annotated `Neutrophil` or `Monocyte`. Ties are dropped and counted.
- **State.** Logistic regression on 50 principal components of the clone's day-2 `Undifferentiated` cells. Each clone is scored by a model fitted on the other four folds of clones. The components come from 21,376 day-2 cells that belong to no clone.
- **Family.** The neutrophil share among the clone's fate cells in the other set of wells. Nothing is fitted.
- **Baselines.** Chance, and the sort gate alone (Lin-Kit+Sca1+ or Lin-Kit+Sca1−).

Every interval is a percentile 95% interval over 2,000 resamples of clones.

## Frozen results

| Claim | Clones | Estimate | 95% interval | Verdict |
| --- | ---: | ---: | --- | --- |
| Family AUC − state AUC, same clones | 212 | +0.001 | −0.043 to +0.047 | Inconclusive |
| State AUC above 0.5 | 955 | 0.863 | 0.838 to 0.885 | Supported |
| Family AUC above 0.5 | 520 | 0.879 | 0.849 to 0.907 | Supported |
| State AUC − sort-gate AUC | 955 | +0.296 | +0.257 to +0.336 | Supported |

- **State cohort.** 976 clones have a day-2 undifferentiated cell and a later fate cell. 21 tie. Of the 955 labelled clones, 505 are neutrophil-majority and 450 monocyte-majority. At a 0.5 threshold the state score is right for 79.2% of clones; always guessing the majority gives 52.9%. The sort gate alone reaches AUC 0.567 (0.530 to 0.603).
- **Family cohort.** 520 clones have fate cells in both sets of wells. 498 carry a label in both, and 423 of those (84.9%) have the same label in both.
- **Paired cohort.** The 212 clones in both cohorts. Predicting well set 1: family 0.880, state 0.856. Predicting well set 2: family 0.874, state 0.896. The interval excludes a gap larger than 0.05 AUC in either direction.

## Clone versus individual cell

Every number above describes clones. Sequencing destroys a cell, so no cell's own fate is observed. A day-2 cell is scored against what its sisters became.

- **Clones are mixed.** Of 718 state-cohort clones with at least two later fate cells, 157 (21.9%) contain both fates. For those clones the majority label is wrong for some of their own cells.
- **Scoring single cells.** The same model fitted on individual day-2 cells, with clone-grouped folds, gives AUC 0.849 (0.823 to 0.871) over 1,422 cells from 955 clones. 777 of those cells have a scored sister carrying the same label, so the cell count overstates the independent evidence.
- **Sibling leakage is measurable.** With folds assigned per cell, 691 cells have a sister in another fold. AUC rises by 0.008 (0.002 to 0.013) over all cells and by 0.013 (0.005 to 0.021) among the 777 cells with a scored sister. Every reported result uses clone-grouped folds.
- **Shuffled labels.** The state pipeline on 20 label shuffles gives a mean AUC of 0.498 (range 0.450 to 0.526).

## Exploratory: do the two sources overlap?

This analysis was added after the primary result was known. It carries no verdict.

A logistic model on two features, the state score and the sister's share, was fitted in the same clone folds on the same 212 clones. It reaches AUC 0.913 (0.873 to 0.945). That is +0.037 over state alone (0.010 to 0.068) and +0.036 over family alone (0.017 to 0.058). Here a separated sister carried fate information that this summary of the day-2 transcriptome lacked, and the transcriptome carried information that the sampled sister lacked. The first half matches the heritable fate bias that Weinreb et al. reported. An independent dataset should test it with this model fixed in advance.

## Sensitivity

No verdicts. The paired column repeats the primary comparison under each variant.

| Variant | Labelled clones | State AUC | Paired clones | Family − state (95% interval) |
| --- | ---: | ---: | ---: | --- |
| 20 components | 955 | 0.865 | 212 | −0.003 (−0.046 to +0.042) |
| 100 components | 955 | 0.830 | 212 | +0.044 (−0.007 to +0.101) |
| Day-2 cells of any annotation | 986 | 0.868 | 215 | −0.002 (−0.040 to +0.041) |
| Clones with a unanimous later fate | 819 | 0.888 | n/a | n/a |
| Lin-Kit+Sca1+ clones only | 507 | 0.834 | 60 | +0.069 (−0.007 to +0.165) |
| Day-6 fate cells only | 681 | 0.807 | 105 | +0.041 (−0.029 to +0.120) |

Every paired interval includes zero. A clone with a unanimous fate agrees across wells by construction, so that row has no paired comparison.

## Deviations from the plan

1. The first rebuild stopped with a non-convergence error before writing any output. The step-halving rule in the Newton solver now ignores increases at rounding-noise level. The model and its optimum are unchanged, and scikit-learn reproduces every state score to within 6.2×10⁻⁷.
2. The joint model and the shuffled-label control were added after the primary result.
3. The plan left three details open. Resample indices come from `RandomState(20261213).randint(0, n, size=n, dtype=int64)`, restarted for each block of statistics. Scores are stored to six decimals. "Lin-Kit+Sca1+ clones" means clones whose day-2 cohort cells all came from that gate (520 of 976).

## Limits

- **Timing.** The sister is read two to four days after the day-2 transcriptome. That favours family.
- **Few cells per clone.** State-cohort clones have a median of 3 later fate cells, and 258 have exactly one. Sampling noise weakens the family score and both targets.
- **One state model.** Fifty linear components, which hold 15.8% of the variance of the 2,000 selected genes, and a logistic regression. The state AUC is a lower bound on what the transcriptome holds.
- **`Undifferentiated` is a cluster label.** It includes progenitors already committed to one lineage. The nearest stratum to early progenitors here, Lin-Kit+Sca1+ clones only, has 60 paired clones.
- **Clone calls are imperfect.** Five state-cohort clones hold day-2 cells from both sorted populations, which were sequenced as separate libraries. Doublets and annotation errors also enter the labels.
- **Scope.** One mouse dataset from one laboratory, cultured in one cytokine cocktail. The analysis is observational. It tests no cause and no intervention.
- **Retrospective.** The predicted direction was already published. Fixing the plan first limits analytic flexibility and nothing else.

## Data, licence and verification

Sample [GSM4185642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4185642) of GEO series GSE140802, public since 2019-11-22. Cite Weinreb C, Rodriguez-Fraticelli A, Camargo FD, Klein AM. *Science* 367, eaaw3381 (2020).

| GEO file `GSM4185642_stateFate_inVitro_…` | Bytes | SHA-256 |
| --- | ---: | --- |
| `metadata.txt.gz` | 2,215,288 | `d98f67d01aa5d9aa3f8000466d6bf19bdb0596ecdc3eb7ef896b6f6ff49b55a2` |
| `clone_matrix.mtx.gz` | 197,607 | `3ec9c54e9b1b53697f2a247609014c903e6670cc28a5cf0d8016810a101a7148` |
| `gene_names.txt.gz` | 66,130 | `0e4513b828461b9ea1c48740a14686d417f06ff0137c4ae61a780a2c4ae0303d` |
| `normed_counts.mtx.gz` | 2,065,697,092 | `f0736087e71f039baaa3d735f6fde87f391eb8df89c6a8223593e37ab48e2564` |

[NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/) places no restrictions on the use or distribution of the data and notes that submitters may claim rights in it. The authors' [data page](https://github.com/AllonKleinLab/paper-data/tree/master/Lineage_tracing_on_transcriptional_landscapes_links_state_to_fate_during_differentiation) states no licence. This repository holds no GEO file. [clones.csv](clones.csv) (1,312 clones) and [cells.csv](cells.csv) (1,461 cells) hold derived counts, fold numbers and model scores. Cells are identified by their row number in the GEO matrix. The data come from mouse cells and contain nothing personal. The authors' own mirror serves the metadata, clone matrix and gene names with the same decompressed content. Its copy of the expression matrix was not compared.

```sh
python -m pip install -r studies/fate/requirements.txt
python studies/fate/analyze.py --check
python -m unittest studies/fate/test_fate.py -v
python -I studies/fate/rebuild.py --check
python -I studies/fate/crosscheck.py
```

[analyze.py](analyze.py) recomputes [metrics.json](metrics.json) from the two tables. [rebuild.py](rebuild.py) downloads the four GEO files (2.1 GB) into `studies/fate/.cache/raw`, which Git ignores, and regenerates the tables and [sources.json](sources.json). Both scripts gave byte-identical output on Python 3.14 with numpy 2.5.5 and on Python 3.11 with numpy 2.4.4, on Windows x86-64. [crosscheck.py](crosscheck.py) is an optional second implementation of the state score that needs scipy and scikit-learn. It returns the same state AUC, 0.8632.

Python computes the scores, AUCs and intervals. Lean checks the comparison of each stored interval with zero and the conjunction in [the study](../fate.fat). Source accuracy and statistical assumptions remain outside the proof.
