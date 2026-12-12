"""Score the fixed geometry predictions on held-out SON imaging plates."""

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from studies.scaling import analyze

HERE = Path(__file__).resolve().parent
COLUMNS = [
    "structure_name",
    "PlateId",
    "cell_stage",
    "outlier",
    "STR_shape_volume",
    "NUC_roundness_surface_area",
    "MEM_shape_volume",
    "NUC_shape_volume",
]
PREDICTORS = ("surface", "cell_proxy", "nuclear_volume")


def collect():
    analyze.download()
    groups = defaultdict(list)
    csv.field_size_limit(1 << 30)
    with analyze.CACHE.open(encoding="utf8", newline="") as f:
        reader = csv.reader(f, strict=True)
        header = next(reader)
        ids = [header.index(name) for name in COLUMNS]
        for row in reader:
            if row[ids[0]] != "SON" or row[ids[2]] != "M0" or row[ids[3]] != "No":
                continue
            plate = row[ids[1]]
            vals = [math.log(float(row[i])) for i in ids[4:]]
            if not plate or not all(map(math.isfinite, vals)):
                raise ValueError("Missing plate or invalid SON data")
            y, s, c, n = vals
            groups[plate].append((y - s, y - 2 * c / 3, y - n))
    if len(groups) != 6 or sum(map(len, groups.values())) != 2837:
        raise ValueError("Unexpected cohort")
    return groups


def score(groups):
    offsets = {
        k: list(map(fmean, zip(*rows, strict=True))) for k, rows in groups.items()
    }
    losses = {}
    for k in sorted(groups):
        train = [o for key, o in offsets.items() if key != k]
        pred = list(map(fmean, zip(*train, strict=True)))
        losses[k] = {
            name: fmean((r[j] - pred[j]) ** 2 for r in groups[k])
            for j, name in enumerate(PREDICTORS)
        }
    means = {p: fmean(d[p] for d in losses.values()) for p in PREDICTORS}
    wins = {
        p: sum(d["surface"] < d[p] for d in losses.values()) for p in PREDICTORS[1:]
    }
    return {
        "plates": len(groups),
        "cells": sum(map(len, groups.values())),
        "mean": {k: round(v, 10) for k, v in means.items()},
        "wins": wins,
        "loss": {
            k: {"n": len(groups[k]), **{p: round(v, 10) for p, v in d.items()}}
            for k, d in losses.items()
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    metrics = score(collect())
    metrics["raw_sha256"] = analyze.SHA256
    path = HERE / "metrics.json"
    if args.write:
        path.write_text(
            json.dumps(metrics, allow_nan=False, indent=2, sort_keys=True) + "\n",
            encoding="utf8",
            newline="\n",
        )
    elif json.loads(path.read_bytes()) != metrics:
        raise ValueError("Replay differs from snapshot")
    print(hashlib.sha256(path.read_bytes()).hexdigest())
