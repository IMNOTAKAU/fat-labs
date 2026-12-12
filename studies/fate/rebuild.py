"""Online rebuild of clones.csv, cells.csv and sources.json. Requires numpy.

Downloads four hash-pinned GEO files (2.1 GB) into a cache directory, never into
the repository. Follows studies/fate/plan.md. Run from any directory:

    python -I studies/fate/rebuild.py [--cache DIR]
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np

ACCESSION = "GSM4185642"
BASE = (
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4185nnn/GSM4185642/suppl/"
    "GSM4185642_stateFate_inVitro_"
)
PINS = {
    "metadata.txt.gz": "d98f67d01aa5d9aa3f8000466d6bf19bdb0596ecdc3eb7ef896b6f6ff49b55a2",
    "clone_matrix.mtx.gz": "3ec9c54e9b1b53697f2a247609014c903e6670cc28a5cf0d8016810a101a7148",
    "gene_names.txt.gz": "0e4513b828461b9ea1c48740a14686d417f06ff0137c4ae61a780a2c4ae0303d",
    "normed_counts.mtx.gz": "f0736087e71f039baaa3d735f6fde87f391eb8df89c6a8223593e37ab48e2564",
}
CELLS, CLONES, GENES, ENTRIES = 130887, 5864, 25289, 176867560
FOLDS, TOP_GENES, COMPONENTS, PENALTY = 5, 2000, (20, 50, 100), 1.0
SEED, NULL_DRAWS = 20261213, 20
HERE = Path(__file__).resolve().parent


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(1 << 24):
            h.update(block)
    return h.hexdigest()


def fetch(cache):
    cache.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, pin in PINS.items():
        path = cache / f"{ACCESSION}_stateFate_inVitro_{name}"
        if not path.exists():
            print("downloading", name, flush=True)
            request = Request(BASE + name, headers={"User-Agent": "python-urllib"})
            partial = path.with_suffix(".part")
            with urlopen(request, timeout=120) as response, partial.open("wb") as out:
                while block := response.read(1 << 22):
                    out.write(block)
            partial.replace(path)
        if digest(path) != pin:
            raise ValueError(f"input changed: {name}")
        paths[name] = path
    return paths


def fold(kind, index):
    return int(hashlib.sha256(f"{kind}-{index}".encode()).hexdigest(), 16) % FOLDS


def design(paths):
    """Per-cell design columns and clone membership."""
    with gzip.open(paths["metadata.txt.gz"], "rt", encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t", strict=True))
    wanted = [
        "Library",
        "Cell barcode",
        "Time point",
        "Starting population",
        "Cell type annotation",
        "Well",
        "SPRING-x",
        "SPRING-y",
    ]
    if rows[0] != wanted or len(rows) != CELLS + 1:
        raise ValueError("unexpected metadata layout")
    day = np.array([int(float(r[2])) for r in rows[1:]])
    well = np.array([int(r[5]) for r in rows[1:]])
    kind = np.array([r[4] for r in rows[1:]])
    lsk = np.array([r[3] == "Lin-Kit+Sca1+" for r in rows[1:]])
    if set(day) != {2, 4, 6} or set(zip(day == 2, well == 0)) != {
        (True, True),
        (False, False),
    }:
        raise ValueError("unexpected time points or wells")
    if {r[3] for r in rows[1:]} != {"Lin-Kit+Sca1+", "Lin-Kit+Sca1-"}:
        raise ValueError("unexpected starting populations")
    with gzip.open(paths["gene_names.txt.gz"], "rt", encoding="utf-8") as f:
        if len(f.read().split()) != GENES:
            raise ValueError("unexpected gene count")
    clone = np.full(CELLS, -1)
    with gzip.open(paths["clone_matrix.mtx.gz"], "rt", encoding="ascii") as f:
        lines = [line.split() for line in f if not line.startswith("%")]
    if lines[0] != [str(CELLS), str(CLONES), str(len(lines) - 1)]:
        raise ValueError("unexpected clone matrix size")
    for i, j, value in lines[1:]:
        i, j = int(i) - 1, int(j) - 1
        if value != "1" or clone[i] != -1:
            raise ValueError("cell in two clones or non-binary entry")
        clone[i] = j
    return day, well, kind, lsk, clone


def day2_expression(paths, cache, keep):
    """Stream the matrix once. Keep entries of day-2 cells and their totals."""
    store = cache / f"day2-{PINS['normed_counts.mtx.gz'][:12]}.npz"
    if store.exists():
        z = np.load(store)
        return z["rows"], z["cols"], z["values"], z["totals"]
    position = np.full(CELLS, -1)
    position[keep] = np.arange(keep.sum())
    parts, total, seen, tail = [], np.zeros(int(keep.sum())), 0, b""
    kinds = [("r", "i4"), ("c", "i4"), ("v", "f8")]
    with gzip.open(paths["normed_counts.mtx.gz"], "rb") as f:
        if not f.readline().startswith(
            b"%%MatrixMarket matrix coordinate real general"
        ):
            raise ValueError("unexpected matrix format")
        line = f.readline()
        while line.startswith(b"%"):
            line = f.readline()
        if line.split() != [str(n).encode() for n in (CELLS, GENES, ENTRIES)]:
            raise ValueError("unexpected matrix size")
        while block := f.read(1 << 26):
            block = tail + block
            cut = block.rfind(b"\n") + 1
            tail, block = block[cut:], block[:cut]
            if not block:
                continue
            a = np.loadtxt(io.BytesIO(block), dtype=kinds, ndmin=1)
            seen += a.size
            if (
                a["r"].min() < 1
                or a["r"].max() > CELLS
                or a["c"].min() < 1
                or a["c"].max() > GENES
            ):
                raise ValueError("matrix index out of range")
            a = a[keep[a["r"] - 1]]
            rows = position[a["r"] - 1]
            total += np.bincount(rows, weights=a["v"], minlength=total.size)
            parts.append((rows.astype(np.int32), a["c"] - 1, a["v"].copy()))
            print(f"\r{seen / ENTRIES:6.1%}", end="", flush=True)
    print()
    if tail.strip() or seen != ENTRIES:
        raise ValueError("matrix entry count mismatch")
    rows, cols, values = (np.concatenate(x) for x in zip(*parts))
    np.savez(store, rows=rows, cols=cols, values=values, totals=total)
    return rows, cols, values, total


def dense(rows, cols, values, cells, genes, n_rows):
    """Dense block for selected day-2 rows and genes."""
    r = np.full(n_rows, -1)
    r[cells] = np.arange(len(cells))
    c = np.full(GENES, -1)
    c[genes] = np.arange(len(genes))
    pick = (r[rows] >= 0) & (c[cols] >= 0)
    out = np.zeros((len(cells), len(genes)))
    out[r[rows[pick]], c[cols[pick]]] = values[pick]
    return out


def fit(x, y):
    """Logistic regression, z-scored features, penalty (1/2)|w|^2, free intercept."""
    if len(set(y.tolist())) != 2:
        raise ValueError("training fold lacks a class")
    mean, sd = x.mean(0), x.std(0)
    sd[sd == 0] = 1.0
    a = np.column_stack([np.ones(len(x)), (x - mean) / sd])
    ridge = np.eye(a.shape[1]) * PENALTY
    ridge[0, 0] = 0.0
    w = np.zeros(a.shape[1])

    def loss(w):
        eta = a @ w
        return np.logaddexp(0, eta).sum() - y @ eta + 0.5 * w @ ridge @ w

    for _ in range(100):
        p = 1 / (1 + np.exp(-(a @ w)))
        gradient = a.T @ (p - y) + ridge @ w
        if np.abs(gradient).max() < 1e-8:
            break
        step = np.linalg.solve((a * (p * (1 - p))[:, None]).T @ a + ridge, gradient)
        # Halve only on a real increase. Near the optimum the change is rounding noise.
        scale, now = 1.0, loss(w)
        while loss(w - scale * step) > now + 1e-10 * (1 + abs(now)) and scale > 1e-10:
            scale /= 2
        w = w - scale * step
    else:
        raise ValueError("logistic regression did not converge")

    def predict(new):
        return 1 / (
            1 + np.exp(-(np.column_stack([np.ones(len(new)), (new - mean) / sd]) @ w))
        )

    return predict


def out_of_fold(x, y, folds, train=None):
    """Score every row from a model fitted on the other folds. y may hold NaN."""
    known = ~np.isnan(y) if train is None else train & ~np.isnan(y)
    score = np.full(len(y), np.nan)
    for k in range(FOLDS):
        test = folds == k
        if test.any():
            score[test] = fit(x[known & ~test], y[known & ~test])(x[test])
    return score


def auc(score, y):
    """Rank AUC with midranks for tied scores."""
    positive = y.sum()
    _, inverse, counts = np.unique(score, return_inverse=True, return_counts=True)
    rank = (np.cumsum(counts) - (counts - 1) / 2)[inverse]
    return (rank[y == 1].sum() - positive * (positive + 1) / 2) / (
        positive * (len(y) - positive)
    )


def label(n, m):
    return np.where(n > m, 1.0, np.where(m > n, 0.0, np.nan))


def build(cache):
    paths = fetch(cache)
    day, well, kind, lsk, clone = design(paths)
    early = day == 2
    undiff = early & (kind == "Undifferentiated")
    rows, cols, values, totals = day2_expression(paths, cache, early)
    position = np.full(CELLS, -1)
    position[early] = np.arange(early.sum())
    values = np.log1p(values / totals[rows] * 1e4)

    # Expression space from day-2 undifferentiated cells outside every clone.
    reference = position[undiff & (clone == -1)]
    in_ref = np.zeros(int(early.sum()), bool)
    in_ref[reference] = True
    pick = in_ref[rows]
    n = len(reference)
    s = np.bincount(cols[pick], weights=values[pick], minlength=GENES)
    ss = np.bincount(cols[pick], weights=values[pick] ** 2, minlength=GENES)
    variance = (ss - s * s / n) / (n - 1)
    genes = np.sort(np.lexsort((np.arange(GENES), -variance))[:TOP_GENES])
    x = dense(rows, cols, values, reference, genes, int(early.sum()))
    centre = x.mean(0)
    x -= centre
    eigenvalues, vectors = np.linalg.eigh(x.T @ x / (n - 1))
    loadings = vectors[:, ::-1][:, : max(COMPONENTS)]
    loadings *= np.sign(
        loadings[np.abs(loadings).argmax(0), np.arange(loadings.shape[1])]
    )
    del x

    # Per-clone counts. Fate cells: day 4 or 6, annotated Neutrophil or Monocyte.
    def per_clone(mask):
        return np.bincount(clone[mask & (clone >= 0)], minlength=CLONES)

    counts = {
        f"{f}_w{w}d{d}": per_clone((kind == name) & (well == w) & (day == d))
        for w in (1, 2)
        for d in (4, 6)
        for f, name in (("n", "Neutrophil"), ("m", "Monocyte"))
    }
    side = {
        (f, w): counts[f"{f}_w{w}d4"] + counts[f"{f}_w{w}d6"]
        for f in "nm"
        for w in (1, 2)
    }
    neu, mono = side["n", 1] + side["n", 2], side["m", 1] + side["m", 2]
    neu6 = counts["n_w1d6"] + counts["n_w2d6"]
    mono6 = counts["m_w1d6"] + counts["m_w2d6"]
    d2_undiff, d2_any, d2_lsk = (
        per_clone(undiff),
        per_clone(early),
        per_clone(undiff & lsk),
    )
    fated = neu + mono > 0
    both = (side["n", 1] + side["m", 1] > 0) & (side["n", 2] + side["m", 2] > 0)
    state = fated & (d2_undiff > 0)
    anyann = fated & (d2_any > 0)
    listed = np.flatnonzero(anyann | both)

    # Component scores for every day-2 cell of a listed clone.
    scored = np.flatnonzero(early & (clone >= 0) & np.isin(clone, listed))
    pcs = (
        dense(rows, cols, values, position[scored], genes, int(early.sum())) - centre
    ) @ loadings
    is_undiff = undiff[scored]

    def clone_mean(mask, width):
        total = np.zeros((CLONES, width))
        np.add.at(total, clone[scored[mask]], pcs[mask][:, :width])
        return (
            total
            / np.maximum(np.bincount(clone[scored[mask]], minlength=CLONES), 1)[:, None]
        )

    folds = np.array([fold("clone", j) for j in range(CLONES)])
    y = label(neu, mono)
    blank = np.full(CLONES, np.nan)

    def clone_scores(features, members, target=y):
        out = blank.copy()
        idx = np.flatnonzero(members)
        out[idx] = out_of_fold(features[idx], target[idx], folds[idx])
        return out

    means = clone_mean(is_undiff, max(COMPONENTS))
    scores = {
        "state": clone_scores(means[:, :50], state),
        "gate": clone_scores((d2_lsk / np.maximum(d2_undiff, 1))[:, None], state),
        "state_k20": clone_scores(means[:, :20], state),
        "state_k100": clone_scores(means[:, :100], state),
        "state_any": clone_scores(clone_mean(np.ones(len(scored), bool), 50), anyann),
        "state_unan": clone_scores(means[:, :50], state & ((neu == 0) | (mono == 0))),
        "state_lsk": clone_scores(means[:, :50], state & (d2_lsk == d2_undiff)),
        "state_d6": clone_scores(
            means[:, :50], state & (neu6 + mono6 > 0), label(neu6, mono6)
        ),
    }

    # Exploratory, added after the primary result: state and family in one model.
    # Target is the label in well w. Features are the state logit and the other well's share.
    logit = np.log(scores["state"] / (1 - scores["state"]))
    for w, other in ((1, 2), (2, 1)):
        fraction = side["n", other] / np.maximum(side["n", other] + side["m", other], 1)
        scores[f"joint_w{w}"] = clone_scores(
            np.column_stack([logit, fraction]),
            state & both,
            label(side["n", w], side["m", w]),
        )

    # Negative control: the state pipeline on shuffled labels should score near 0.5.
    idx = np.flatnonzero(state & ~np.isnan(y))
    rng, null = np.random.RandomState(SEED), []
    for _ in range(NULL_DRAWS):
        shuffled = rng.permutation(y[idx])
        null.append(auc(out_of_fold(means[idx, :50], shuffled, folds[idx]), shuffled))

    def number(v):
        return "" if np.isnan(v) else f"{v:.6f}"

    clone_rows = [
        [j, folds[j], d2_undiff[j], d2_lsk[j], d2_any[j]]
        + [counts[k][j] for k in counts]
        + [number(scores[k][j]) for k in scores]
        for j in listed
    ]
    header = ["clone", "fold", "d2_undiff", "d2_undiff_lsk", "d2_any", *counts, *scores]

    # Cell-level view: each day-2 cohort cell carries its clone's pooled label.
    cells = scored[is_undiff & state[clone[scored]]]
    cx = pcs[is_undiff & state[clone[scored]]][:, :50]
    cy = y[clone[cells]]
    by_clone = out_of_fold(cx, cy, folds[clone[cells]])
    cell_folds = np.array([fold("cell", i) for i in cells])
    by_cell = out_of_fold(cx, cy, cell_folds)
    cell_rows = [
        [i, clone[i], folds[clone[i]], k, number(a), number(b)]
        for i, k, a, b in zip(cells, cell_folds, by_clone, by_cell)
    ]
    cell_header = [
        "cell",
        "clone",
        "fold_clone",
        "fold_cell",
        "score_clone_folds",
        "score_cell_folds",
    ]

    def table(head, body):
        out = io.StringIO()
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(head)
        writer.writerows(body)
        return out.getvalue().encode("ascii")

    sources = {
        "accession": ACCESSION,
        "series": "GSE140802",
        "files": {
            f"{ACCESSION}_stateFate_inVitro_{name}": {"url": BASE + name, "sha256": pin}
            for name, pin in PINS.items()
        },
        "reference_cells": int(n),
        "genes": TOP_GENES,
        "permuted_label_auc": {
            "draws": NULL_DRAWS,
            "mean": round(float(np.mean(null)), 6),
            "min": round(float(np.min(null)), 6),
            "max": round(float(np.max(null)), 6),
        },
        "variance_explained_50": round(
            float(eigenvalues[::-1][:50].sum() / eigenvalues.sum()), 6
        ),
    }
    return {
        "clones.csv": table(header, clone_rows),
        "cells.csv": table(cell_header, cell_rows),
        "sources.json": (json.dumps(sources, indent=2, sort_keys=True) + "\n").encode(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache", type=Path, default=HERE / ".cache" / "raw")
    parser.add_argument(
        "--check", action="store_true", help="compare with stored tables"
    )
    args = parser.parse_args()
    for name, raw in build(args.cache).items():
        path = HERE / name
        if args.check:
            print(name, "matches" if path.read_bytes() == raw else "DIFFERS")
        else:
            path.write_bytes(raw)
        print(hashlib.sha256(raw).hexdigest(), name)
