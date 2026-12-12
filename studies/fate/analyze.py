"""Offline metrics for the fate study, from clones.csv and cells.csv. Requires numpy.

    python studies/fate/analyze.py --check     compare with metrics.json
    python studies/fate/analyze.py --write     regenerate metrics.json

Every interval is a percentile 95% interval over 2,000 resamples of clones.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

DRAWS, SEED = 2000, 20261213
INPUTS = ("clones.csv", "cells.csv", "sources.json")
COUNTS = [f"{f}_w{w}d{d}" for w in (1, 2) for d in (4, 6) for f in "nm"]
SCORES = [
    "state",
    "gate",
    "state_k20",
    "state_k100",
    "state_any",
    "state_unan",
    "state_lsk",
    "state_d6",
    "joint_w1",
    "joint_w2",
]
PLAN = {
    "state": 976,
    "state_cells": 1461,
    "state_multi": 319,
    "family": 520,
    "paired": 212,
}


def auc(score, y):
    """Probability that a neutrophil-majority clone outranks a monocyte-majority one."""
    positive = int(y.sum())
    negative = len(y) - positive
    if not positive or not negative:
        return math.nan
    _, inverse, counts = np.unique(score, return_inverse=True, return_counts=True)
    rank = (np.cumsum(counts) - (counts - 1) / 2)[inverse]
    return float(
        (rank[y == 1].sum() - positive * (positive + 1) / 2) / (positive * negative)
    )


def bootstrap(n, statistic):
    """Point estimate and percentile interval for each named statistic."""
    rng = np.random.RandomState(SEED)
    point = statistic(np.arange(n))
    draws, skipped = [], 0
    for _ in range(DRAWS):
        values = list(statistic(rng.randint(0, n, size=n, dtype=np.int64)).values())
        if any(math.isnan(v) for v in values):
            skipped += 1
        else:
            draws.append(values)
    low, high = np.percentile(np.array(draws), [2.5, 97.5], axis=0)
    out = {
        k: {"value": v, "interval": [float(a), float(b)]}
        for (k, v), a, b in zip(point.items(), low, high)
    }
    return out, skipped


def label(n, m):
    return np.where(n > m, 1.0, np.where(m > n, 0.0, np.nan))


def share(n, m):
    return np.where(n + m > 0, n / np.maximum(n + m, 1), np.nan)


def read(folder):
    with (folder / "clones.csv").open(encoding="ascii", newline="") as f:
        rows = list(csv.reader(f, strict=True))
    head = ["clone", "fold", "d2_undiff", "d2_undiff_lsk", "d2_any", *COUNTS, *SCORES]
    if rows[0] != head or len({r[0] for r in rows[1:]}) != len(rows) - 1:
        raise ValueError("bad clone table")
    c = {
        k: np.array([int(r[i]) for r in rows[1:]])
        for i, k in enumerate(head[: 5 + len(COUNTS)])
    }
    for i, k in enumerate(SCORES, start=5 + len(COUNTS)):
        c[k] = np.array([float(r[i]) if r[i] else math.nan for r in rows[1:]])
    with (folder / "cells.csv").open(encoding="ascii", newline="") as f:
        rows = list(csv.reader(f, strict=True))
    head = [
        "cell",
        "clone",
        "fold_clone",
        "fold_cell",
        "score_clone_folds",
        "score_cell_folds",
    ]
    if rows[0] != head or len({r[0] for r in rows[1:]}) != len(rows) - 1:
        raise ValueError("bad cell table")
    cells = {k: np.array([int(r[i]) for r in rows[1:]]) for i, k in enumerate(head[:4])}
    for i, k in enumerate(head[4:], start=4):
        cells[k] = np.array([float(r[i]) for r in rows[1:]])
    return c, cells


def wells(c, days=(4, 6)):
    """Neutrophil and monocyte counts for each well set."""
    return {
        w: tuple(sum(c[f"{f}_w{w}d{d}"] for d in days) for f in "nm") for w in (1, 2)
    }


def paired(side, state, members):
    """Family minus state AUC against each well label, averaged over the two wells."""
    idx = np.flatnonzero(members)
    y = {w: label(*side[w])[idx] for w in (1, 2)}
    family = {1: share(*side[2])[idx], 2: share(*side[1])[idx]}
    score = state[idx]

    def statistic(pick):
        out = {}
        for w in (1, 2):
            target = y[w][pick]
            ok = ~np.isnan(target)
            out[f"family_w{w}"] = auc(family[w][pick][ok], target[ok])
            out[f"state_w{w}"] = auc(score[pick][ok], target[ok])
        out["family"] = (out["family_w1"] + out["family_w2"]) / 2
        out["state"] = (out["state_w1"] + out["state_w2"]) / 2
        out["delta"] = out["family"] - out["state"]
        return out

    result, skipped = bootstrap(len(idx), statistic)
    return {
        "clones": len(idx),
        "ties": {f"w{w}": int(np.isnan(y[w]).sum()) for w in (1, 2)},
        "neutrophil": {f"w{w}": int(np.nansum(y[w])) for w in (1, 2)},
        "skipped": skipped,
        "delta": result["delta"]["value"],
        "interval": result["delta"]["interval"],
        "auc": {k: v for k, v in result.items() if k != "delta"},
    }


def against_chance(score, y, members):
    idx = np.flatnonzero(members & ~np.isnan(y))
    s, t = score[idx], y[idx]
    result, skipped = bootstrap(len(idx), lambda pick: {"auc": auc(s[pick], t[pick])})
    low, high = result["auc"]["interval"]
    return {
        "clones": len(idx),
        "neutrophil": int(t.sum()),
        "skipped": skipped,
        "auc": result["auc"]["value"],
        "interval": [low, high],
        "excess": [low - 0.5, high - 0.5],
    }


def run(folder):
    c, cells = read(folder)
    side = wells(c)
    n, m = side[1][0] + side[2][0], side[1][1] + side[2][1]
    y = label(n, m)
    both = (side[1][0] + side[1][1] > 0) & (side[2][0] + side[2][1] > 0)
    state = (c["d2_undiff"] > 0) & (n + m > 0)
    found = {
        "state": int(state.sum()),
        "state_cells": int(c["d2_undiff"][state].sum()),
        "state_multi": int((c["d2_undiff"][state] > 1).sum()),
        "family": int(both.sum()),
        "paired": int((state & both).sum()),
    }
    if found != PLAN or len(cells["cell"]) != PLAN["state_cells"]:
        raise ValueError("cohorts differ from the frozen plan")

    # Secondary 1 and 3: state against chance and against the sort gate.
    idx = np.flatnonzero(state & ~np.isnan(y))
    s, g, t = c["state"][idx], c["gate"][idx], y[idx]

    def state_statistic(pick):
        a, b = auc(s[pick], t[pick]), auc(g[pick], t[pick])
        return {"state": a, "gate": b, "difference": a - b}

    versus, skipped = bootstrap(len(idx), state_statistic)
    low, high = versus["state"]["interval"]
    majority = max(t.mean(), 1 - t.mean())
    report = {
        "bootstrap": {"draws": DRAWS, "seed": SEED},
        "cohorts": {**found, "state_ties": int(np.isnan(y[state]).sum())},
        "primary": paired(side, c["state"], state & both),
        "state": {
            "clones": len(idx),
            "neutrophil": int(t.sum()),
            "skipped": skipped,
            "auc": versus["state"]["value"],
            "interval": [low, high],
            "excess": [low - 0.5, high - 0.5],
            "accuracy": float(((s > 0.5) == (t == 1)).mean()),
            "majority_share": float(majority),
        },
        "gate": {
            "auc": versus["gate"]["value"],
            "auc_interval": versus["gate"]["interval"],
            "accuracy": float(((g > 0.5) == (t == 1)).mean()),
            "state_minus_gate": versus["difference"]["value"],
            "interval": versus["difference"]["interval"],
        },
    }

    # Secondary 2: family against chance on every clone seen in both well sets.
    idx = np.flatnonzero(both)
    labels = {w: label(*side[w])[idx] for w in (1, 2)}
    other = {1: share(*side[2])[idx], 2: share(*side[1])[idx]}

    def family_statistic(pick):
        values = []
        for w in (1, 2):
            target = labels[w][pick]
            ok = ~np.isnan(target)
            values.append(auc(other[w][pick][ok], target[ok]))
        return {"auc": sum(values) / 2}

    result, skipped = bootstrap(len(idx), family_statistic)
    low, high = result["auc"]["interval"]
    defined = ~np.isnan(labels[1]) & ~np.isnan(labels[2])
    report["family"] = {
        "clones": len(idx),
        "skipped": skipped,
        "auc": result["auc"]["value"],
        "interval": [low, high],
        "excess": [low - 0.5, high - 0.5],
        "labelled_in_both": int(defined.sum()),
        "agree": int((labels[1][defined] == labels[2][defined]).sum()),
    }

    # Cell-level view and the sibling-leakage check. Resampling stays on clones.
    row = {j: i for i, j in enumerate(c["clone"])}
    at = np.array([row[j] for j in cells["clone"]])
    keep = ~np.isnan(y[at])
    cy, grouped, naive = (
        y[at][keep],
        cells["score_clone_folds"][keep],
        cells["score_cell_folds"][keep],
    )
    owner, per_cell_fold = cells["clone"][keep], cells["fold_cell"][keep]
    multi = c["d2_undiff"][at][keep] > 1
    ids = np.unique(owner)
    members = [np.flatnonzero(owner == j) for j in ids]

    def cell_statistic(pick):
        take = np.concatenate([members[i] for i in pick])
        sub = take[multi[take]]
        a, b = auc(grouped[take], cy[take]), auc(naive[take], cy[take])
        a2, b2 = auc(grouped[sub], cy[sub]), auc(naive[sub], cy[sub])
        return {
            "clone_folds": a,
            "cell_folds": b,
            "gap": b - a,
            "multi_clone_folds": a2,
            "multi_cell_folds": b2,
            "multi_gap": b2 - a2,
        }

    result, skipped = bootstrap(len(ids), cell_statistic)
    report["cells"] = {
        "cells": int(keep.sum()),
        "clones": len(ids),
        "skipped": skipped,
        "auc": result["clone_folds"]["value"],
        "interval": result["clone_folds"]["interval"],
    }
    report["leakage"] = {
        "cells_in_multi_cell_clones": int(multi.sum()),
        "cells_with_sister_in_other_fold": sum(
            len(i) for i in members if len(set(per_cell_fold[i].tolist())) > 1
        ),
        **{
            k: result[k]
            for k in (
                "cell_folds",
                "gap",
                "multi_clone_folds",
                "multi_cell_folds",
                "multi_gap",
            )
        },
    }

    several = state & (n + m >= 2)
    report["mixed"] = {
        "clones": int(several.sum()),
        "both_fates": int((several & (n > 0) & (m > 0)).sum()),
    }

    # Exploratory, added after the primary result: does either source add to the other?
    idx = np.flatnonzero(state & both)
    targets = {w: label(*side[w])[idx] for w in (1, 2)}
    sister = {1: share(*side[2])[idx], 2: share(*side[1])[idx]}
    alone, joint = c["state"][idx], {w: c[f"joint_w{w}"][idx] for w in (1, 2)}

    def joint_statistic(pick):
        total = {"joint": 0.0, "joint_minus_state": 0.0, "joint_minus_family": 0.0}
        for w in (1, 2):
            target = targets[w][pick]
            ok = ~np.isnan(target)
            both_sources = auc(joint[w][pick][ok], target[ok])
            total["joint"] += both_sources / 2
            total["joint_minus_state"] += (
                both_sources - auc(alone[pick][ok], target[ok])
            ) / 2
            total["joint_minus_family"] += (
                both_sources - auc(sister[w][pick][ok], target[ok])
            ) / 2
        return total

    result, skipped = bootstrap(len(idx), joint_statistic)
    report["exploratory"] = {"clones": len(idx), "skipped": skipped, **result}

    # Sensitivity. Unanimous clones agree across wells by construction, so no paired delta.
    side6 = wells(c, (6,))
    both6 = (side6[1][0] + side6[1][1] > 0) & (side6[2][0] + side6[2][1] > 0)
    y6 = label(side6[1][0] + side6[2][0], side6[1][1] + side6[2][1])
    report["sensitivity"] = {}
    for name, target, sides, pairs in (
        ("state_k20", y, side, both),
        ("state_k100", y, side, both),
        ("state_any", y, side, both),
        ("state_unan", y, None, None),
        ("state_lsk", y, side, both),
        ("state_d6", y6, side6, both6),
    ):
        has = ~np.isnan(c[name])
        entry = against_chance(c[name], target, has)
        entry["paired"] = paired(sides, c[name], has & pairs) if sides else None
        report["sensitivity"][name.removeprefix("state_")] = entry
    report["sources"] = json.loads(
        (folder / "sources.json").read_text(encoding="utf-8")
    )
    return report


def close(a, b):
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-13)
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    return a == b


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    report = run(here)
    report["raw_sha256"] = {
        name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in INPUTS
    }
    raw = (
        json.dumps(report, sort_keys=True, allow_nan=False, separators=(",", ":"))
        + "\n"
    ).encode()
    path = here / "metrics.json"
    if args.check:
        stored = path.read_bytes()
        if not close(json.loads(raw), json.loads(stored)):
            raise SystemExit("metric drift")
        raw = stored
    else:
        path.write_bytes(raw)
    print(hashlib.sha256(raw).hexdigest(), "metrics.json")
