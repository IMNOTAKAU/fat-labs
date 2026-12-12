"""Optional second implementation of the state score. Requires scipy and scikit-learn.

Reads the files that rebuild.py cached, recomputes the day-2 state score with
scikit-learn and compares it with clones.csv. Run after rebuild.py:

    python -I studies/fate/crosscheck.py [--cache DIR]
"""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
PREFIX = "GSM4185642_stateFate_inVitro_"
CLONES, GENES = 5864, 25289


def main(cache):
    with gzip.open(cache / (PREFIX + "metadata.txt.gz"), "rt", encoding="utf-8") as f:
        meta = [line.rstrip("\n").split("\t") for line in f][1:]
    day = np.array([m[2] for m in meta])
    kind = np.array([m[4] for m in meta])
    clone = np.full(len(meta), -1)
    with gzip.open(cache / (PREFIX + "clone_matrix.mtx.gz"), "rt") as f:
        entries = [line.split() for line in f if not line.startswith("%")][1:]
    for i, j, _ in entries:
        clone[int(i) - 1] = int(j) - 1

    z = np.load(next(cache.glob("day2-*.npz")))
    day2 = np.flatnonzero(day == "2.0")
    x = sp.csr_matrix((z["values"], (z["rows"], z["cols"])), shape=(len(day2), GENES))
    x = sp.csr_matrix(sp.diags(1e4 / np.asarray(x.sum(1)).ravel()) @ x)
    x.data = np.log1p(x.data)

    reference = x[
        np.flatnonzero((kind[day2] == "Undifferentiated") & (clone[day2] == -1))
    ]
    n = reference.shape[0]
    mean = np.asarray(reference.mean(0)).ravel()
    variance = (
        np.asarray(reference.multiply(reference).sum(0)).ravel() - n * mean**2
    ) / (n - 1)
    genes = np.sort(np.argsort(-variance, kind="stable")[:2000])
    pca = PCA(n_components=50, svd_solver="full").fit(reference[:, genes].toarray())

    later = (day != "2.0") & (clone >= 0)
    neu = np.bincount(clone[later & (kind == "Neutrophil")], minlength=CLONES)
    mono = np.bincount(clone[later & (kind == "Monocyte")], minlength=CLONES)
    early = (day == "2.0") & (kind == "Undifferentiated") & (clone >= 0)
    cohort = np.flatnonzero(
        (np.bincount(clone[early], minlength=CLONES) > 0) & (neu + mono > 0)
    )
    cells = np.flatnonzero(early & np.isin(clone, cohort))
    pcs = pca.transform(x[np.searchsorted(day2, cells)][:, genes].toarray())
    features = np.array([pcs[clone[cells] == j].mean(0) for j in cohort])
    y = np.where(
        neu[cohort] > mono[cohort],
        1.0,
        np.where(mono[cohort] > neu[cohort], 0.0, np.nan),
    )
    fold = np.array(
        [int(hashlib.sha256(f"clone-{j}".encode()).hexdigest(), 16) % 5 for j in cohort]
    )

    score = np.full(len(y), np.nan)
    for k in range(5):
        train, test = (fold != k) & ~np.isnan(y), fold == k
        scale = StandardScaler().fit(features[train])
        model = LogisticRegression(C=1.0, tol=1e-12, max_iter=100000)
        model.fit(scale.transform(features[train]), y[train])
        score[test] = model.predict_proba(scale.transform(features[test]))[:, 1]

    with (HERE / "clones.csv").open(encoding="ascii", newline="") as f:
        stored = {
            int(r["clone"]): float(r["state"]) for r in csv.DictReader(f) if r["state"]
        }
    known = ~np.isnan(y)
    print(
        "reference cells",
        n,
        "| cohort clones",
        len(cohort),
        "| day-2 cells",
        len(cells),
    )
    print("scikit-learn state AUC", roc_auc_score(y[known], score[known]))
    print(
        "largest score difference from clones.csv",
        np.abs(score - [stored[j] for j in cohort]).max(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache", type=Path, default=HERE / ".cache" / "raw")
    main(parser.parse_args().cache)
