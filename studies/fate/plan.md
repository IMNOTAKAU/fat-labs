# Frozen plan: does a day-2 transcriptome or a separated sister say more about a clone's later fate?

Written 2026-12-13, before any outcome was computed. The expression matrix had not been opened when this file was committed.

## Prior exposure

This is a retrospective re-test of a published direction. [Weinreb et al. 2020](https://doi.org/10.1126/science.aaw3381) reported that early transcriptional state predicts later fate better than chance, and that sister cells predict it better than the transcriptome does. We know that claim. We have not computed either quantity on these files. The pipeline, cohorts, labels and decision rules below are our own and are fixed here.

Before writing this plan we read the metadata and clone matrix for design counts only: cells per time point and well, annotation totals, clone membership, and how many clones meet each cohort definition below. We did not tabulate fate against day-2 state, fate in one well against fate in the other, or class balance of any label.

## Data

Sample [GSM4185642](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4185642) of GEO series GSE140802: the LARRY in vitro time course. Mouse bone-marrow progenitors (Lin-Kit+ and Lin-Kit+Sca1+) were barcoded at day 0 and cultured in one broad cytokine cocktail. Part of the culture was sequenced at day 2 (well label 0). The rest was split into two sets of wells (labels 1 and 2) and sequenced at days 4 and 6. The file holds 130,887 cells and 5,864 clones; 49,302 cells carry a clone label and no cell carries two. The cytokine-perturbation and transplantation samples of the same series are out of scope.

Inputs, pinned by SHA-256 of the GEO files: `metadata.txt.gz`, `clone_matrix.mtx.gz`, `gene_names.txt.gz`, `normed_counts.mtx.gz`.

## Units

- **Clone.** All cells sharing one barcode. Every label and every verdict in this study is a clone-level quantity.
- **Cell.** One sequenced cell. Sequencing destroys it, so its own later fate is never observed. A day-2 cell is scored against what its sisters became.
- A day-2 cell and its later sisters share an ancestor barcoded at day 0. They are relatives a few divisions apart, and a clone can contain both fates.

## Labels

A later fate cell is a clone member sequenced at day 4 or 6 and annotated `Neutrophil` or `Monocyte`. For any set of later fate cells the label is 1 when neutrophils outnumber monocytes, 0 when monocytes outnumber neutrophils, and undefined on a tie. Undefined labels are dropped from that calculation and counted.

- **Pooled label**: all later fate cells of the clone.
- **Well label**: later fate cells of the clone in one well set (1 or 2), days 4 and 6 pooled.

## Cohorts

- **State cohort**: clones with at least one day-2 cell annotated `Undifferentiated` and at least one later fate cell. 976 clones, 1,461 day-2 cells, 319 clones with more than one such cell.
- **Family cohort**: clones with later fate cells in both well sets. 520 clones.
- **Paired cohort**: the intersection. 212 clones.
- **Reference cells**: day-2 `Undifferentiated` cells that belong to no clone. They define the expression space and never receive a label.

## Predictors

**Baseline.** Prevalence: AUC 0.5 by construction, accuracy equal to the majority share. A second baseline uses the sort gate alone: a one-feature logistic model on the share of the clone's day-2 cohort cells that came from the Lin-Kit+Sca1+ population, fitted in the same folds as the state model.

**State.** For each cell, rescale normalized counts to sum 10,000 and take log(1+x). On the reference cells only, pick the 2,000 genes with the highest variance of that quantity, centre them, and keep the top 50 principal components. Project the cohort cells with the reference means and loadings. A clone's feature vector is the mean over its day-2 cohort cells. Fit logistic regression on the pooled label with features z-scored on the training clones, an unpenalized intercept and penalty (1/2)·‖w‖², by Newton iterations to convergence. No tuning. The state score is the out-of-fold probability of a neutrophil majority.

**Family.** The neutrophil share among the clone's later fate cells in the other well set. No fitting. The direction (same fate as the sister) is fixed here.

## Leakage controls

- Five folds, assigned by `int(sha256("clone-<j>"), 16) % 5`, where `j` is the 0-based clone column. Every cell of a clone falls in one fold, so no clone informs its own score.
- Gene selection and principal components come from reference cells that share no clone with any scored cell. They are the same for every fold.
- Standardization and regression coefficients use training clones only.
- Family predictor cells and target cells are disjoint and were cultured in separate wells after day 2.

## Primary prediction

On the paired cohort, for each target well set t with the other set as predictor, compute AUC of the family score and AUC of the state score against the well-t label. Let

Δ = mean over t ∈ {1, 2} of [AUC_family(t) − AUC_state(t)].

**Prediction: Δ > 0. A separated sister says more about a clone's later fate than the clone's day-2 transcriptome does.**

Uncertainty: 2,000 bootstrap resamples of clones (`numpy.random.RandomState(20261213)`), percentile 95% interval, recomputing both AUCs in both directions on each resample. Ties in a score get midranks. Supported when the interval lies above 0, contradicted when it lies below 0, inconclusive otherwise. A resample without both classes in either direction is skipped and counted.

## Secondary checks, each with its own verdict

1. **State beats chance.** State cohort, pooled label: interval of AUC_state − 0.5 above 0.
2. **Family beats chance.** Family cohort: interval of the two-direction mean AUC_family − 0.5 above 0.
3. **State beats the sort gate.** State cohort: interval of AUC_state − AUC_gate above 0.

## Descriptive, no verdict

- Accuracy of the state score at threshold 0.5 against the majority share. Share of family-cohort clones whose two well labels agree.
- **Cell-level view.** Fit the same model on individual day-2 cells, each carrying its clone's pooled label, with clone-grouped folds. Report the cell-level AUC with a clone bootstrap interval. Cell counts overstate the independent evidence because sisters share a label.
- **Sibling-leakage check.** Refit the cell-level model with folds assigned per cell (`sha256("cell-<i>")`), which lets sisters straddle train and test. Report AUC_per-cell-folds − AUC_clone-folds on all cohort cells and on cells from clones with more than one cohort cell.
- **Mixed clones.** Among state-cohort clones with at least two later fate cells, the share containing both fates.

## Sensitivity, no verdict

20 and 100 components; day-2 cells of any annotation; clones whose later fate cells are unanimous; Lin-Kit+Sca1+ clones only; day-6 fate cells only.

## Limits fixed in advance

- The family score is read two to four days after the state score. The comparison favours family on timing.
- Fate labels come from the authors' cluster annotation. Clone labels can be wrong through barcode collisions or doublets.
- Culture in one cytokine cocktail is a model of differentiation. Nothing here tests a cause or an intervention.
- If a pinned file changes, or a cohort lacks both classes, the result is reported as incomplete. Any deviation from this plan is listed in the README.
