"""Held-out-plate test of organelle scaling laws. Standard library only.

python studies/scaling/analyze.py            check metrics.json against the raw table
python studies/scaling/analyze.py --write    regenerate metrics.json
"""

import argparse
import csv
import json
import math
import shutil
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
CACHE = HERE / "build" / "metadata.csv"  # ignored by Git, 1.69 GB
URL = (
    "https://allencell.s3.amazonaws.com/aics/hipsc_single_cell_image_dataset/"
    "metadata.csv?versionId=qZse7rusbKefqkYQt1Ansuntcdr1hK7I"
)
SHA256 = "2f8cb56015a4e74d7c40ea542356c123012ff96130cac3068b9dc5908971f8b0"
BASELINE = 202847
VOXEL_UM = 0.108333

LAWS = {"constant": 0.0, "surface": 2 / 3, "proportional": 1.0}
BULK = {
    "TUBA1B": "microtubules",
    "ST6GAL1": "Golgi",
    "LAMP1": "lysosomes",
    "TOMM20": "mitochondria",
    "RAB5A": "endosomes",
    "SLC25A17": "peroxisomes",
    "SEC61B": "ER (Sec61 beta)",
    "ATP2A2": "ER (SERCA2)",
    "HIST1H2BJ": "histones",
    "SON": "nuclear speckles",
    "NPM1": "nucleoli (GC)",
    "FBL": "nucleoli (DFC)",
}
SHEETS = {"LMNB1": "nuclear envelope"}
COUNTED = {"CETN2": "centrioles"}
STRUCTURES = {**BULK, **SHEETS, **COUNTED}
NOT_RELEASED = {"AAVS1": "plasma membrane"}  # blank in the public table
IN_NUCLEUS = ("HIST1H2BJ", "SON", "NPM1", "FBL")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        h = sha256()
        while block := f.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def download():
    if not CACHE.exists():
        CACHE.parent.mkdir(exist_ok=True)
        part = CACHE.with_suffix(".part")
        with urlopen(URL, timeout=60) as response, part.open("wb") as f:
            shutil.copyfileobj(response, f, 1 << 20)
        part.replace(CACHE)
    require(digest(CACHE) == SHA256, "metadata.csv: SHA-256 mismatch")


def cells():
    """Yield structure, plate, microscope and three volumes for baseline cells."""
    csv.field_size_limit(1 << 30)
    names = [
        "structure_name",
        "PlateId",
        "InstrumentId",
        "MEM_shape_volume",
        "NUC_shape_volume",
        "STR_shape_volume",
        "cell_stage",
        "outlier",
        "scale_micron",
    ]
    with CACHE.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, strict=True)
        header = next(reader)
        index = [header.index(n) for n in names]
        for row in reader:
            name, plate, scope, *volumes, stage, outlier, scale = (
                row[i] for i in index
            )
            if stage != "M0" or outlier != "No":
                continue
            require(scale == f"[{VOXEL_UM}, {VOXEL_UM}, {VOXEL_UM}]", "voxel size")
            if name in NOT_RELEASED:
                require(volumes[2] == "", "unexpected volume")
            volumes = [float(v) if v else None for v in volumes]
            needed = volumes if name in STRUCTURES else volumes[:2]
            require(plate and scope and None not in needed, "missing group or volume")
            require(min(needed) > 0, "nonpositive volume")
            yield name, plate, scope, *volumes


def summarize(pairs):
    """n, mean x, mean y, then population variance of x, of y, and covariance."""
    n = len(pairs)
    mx = math.fsum(x for x, _ in pairs) / n
    my = math.fsum(y for _, y in pairs) / n
    return [
        n,
        mx,
        my,
        math.fsum((x - mx) ** 2 for x, _ in pairs) / n,
        math.fsum((y - my) ** 2 for _, y in pairs) / n,
        math.fsum((x - mx) * (y - my) for x, y in pairs) / n,
    ]


def collect(rows):
    """Reduce cells to per-plate moments of natural-log volumes in cubic microns."""
    unit = 3 * math.log(VOXEL_UM)
    groups = defaultdict(list)
    scopes = defaultdict(set)
    total = 0
    for name, plate, scope, cell, nucleus, structure in rows:
        total += 1
        scopes[plate].add(scope)
        x, z = math.log(cell) + unit, math.log(nucleus) + unit
        groups["nucleus", plate].append((x, z))
        if name in STRUCTURES:
            y = math.log(structure) + unit
            groups[name, plate].append((x, y))
            if name in IN_NUCLEUS:
                groups[name + "_by_nucleus", plate].append((z, y))
    require(total == BASELINE, "unexpected number of baseline cells")
    require(all(len(v) == 1 for v in scopes.values()), "plate on two microscopes")
    tables = defaultdict(dict)
    for (name, plate), pairs in sorted(groups.items()):
        tables[name][plate] = [next(iter(scopes[plate])), *summarize(pairs)]
    return dict(tables)


def slope(plates, weights):
    """Ordinary least-squares slope with weights on plates."""
    w = math.fsum(weights)

    def avg(values):
        return math.fsum(a * v for a, v in zip(weights, values)) / w

    mx, my = avg([p[2] for p in plates]), avg([p[3] for p in plates])
    var = avg([p[4] + (p[2] - mx) ** 2 for p in plates])
    return avg([p[6] + (p[2] - mx) * (p[3] - my) for p in plates]) / var


def loss(plates, b=None, group=None, by_cells=False):
    """Held-out mean squared error. b=None fits the exponent on training plates."""
    if b is not None and group is None and not by_cells:
        # With equal plate weights the test offset minus the training
        # mean is n/(n-1) times its deviation from the full mean.
        # This avoids a nested refit for each jackknife omission.
        n = len(plates)
        require(n >= 2, "At least two plates are required")
        offsets = [p[3] - b * p[2] for p in plates]
        center = math.fsum(offsets) / n
        between = math.fsum((value - center) ** 2 for value in offsets) / n
        return own_offset_loss(plates, b) + (n / (n - 1)) ** 2 * between
    labels = group or list(range(len(plates)))
    weights = [p[1] if by_cells else 1 for p in plates]
    total = []
    for held in dict.fromkeys(labels):
        train = [i for i, g in enumerate(labels) if g != held]
        w = [weights[i] for i in train]
        fit = [plates[i] for i in train]
        e = slope(fit, w) if b is None else b
        a = math.fsum(v * (p[3] - e * p[2]) for v, p in zip(w, fit)) / math.fsum(w)
        for i, g in enumerate(labels):
            if g == held:
                _, _, mx, my, vx, vy, cov = plates[i]
                mse = vy - 2 * e * cov + e * e * vx + (my - e * mx - a) ** 2
                total.append(weights[i] * mse)
    return math.fsum(total) / math.fsum(weights)


def t975(df):
    """Student t quantile from the closed-form CDF for integer degrees of freedom."""

    def two_sided(t):
        angle = math.atan2(t, math.sqrt(df))
        c, s = math.cos(angle), math.sin(angle)
        term = total = c if df % 2 else 1.0
        for k in range(3 if df % 2 else 2, df - 1, 2):
            term *= c * c * (k - 1) / k
            total += term
        if df == 1:
            total = 0.0
        return 2 / math.pi * (angle + s * total) if df % 2 else s * total

    low, high = 0.0, 100.0
    for _ in range(200):
        mid = (low + high) / 2
        low, high = (mid, high) if two_sided(mid) < 0.95 else (low, mid)
    return (low + high) / 2


def own_offset_loss(plates, b):
    """Post hoc. Each plate supplies its own offset, so this is not a prediction."""
    return math.fsum(p[5] - 2 * b * p[6] + b * b * p[4] for p in plates) / len(plates)


def contrast(plates, worse, better, score=loss):
    """Loss difference with a delete-one-plate jackknife interval."""

    def difference(subset):
        return score(subset, LAWS[worse]) - score(subset, LAWS[better])

    n = len(plates)
    estimate = difference(plates)
    jack = [difference(plates[:i] + plates[i + 1 :]) for i in range(n)]
    center = math.fsum(jack) / n
    se = math.sqrt((n - 1) / n * math.fsum((v - center) ** 2 for v in jack))
    half = t975(n - 1) * se
    return {"estimate": estimate, "ci95": [estimate - half, estimate + half]}


def study(table, worse, better):
    plates = list(table.values())
    scopes = [p[0] for p in plates]
    losses = {k: loss(plates, b) for k, b in LAWS.items()}
    by_cells = {k: loss(plates, b, by_cells=True) for k, b in LAWS.items()}
    by_scope = None
    if len(set(scopes)) > 1:
        by_scope = {k: loss(plates, b, scopes) for k, b in LAWS.items()}
    within = math.fsum(p[6] for p in plates) / math.fsum(p[4] for p in plates)
    return {
        "cells": sum(p[1] for p in plates),
        "plates": len(plates),
        "microscopes": len(set(scopes)),
        "loss": {**losses, "fitted": loss(plates)},
        "skill": {k: 1 - losses[k] / losses["constant"] for k in LAWS},
        "best": min(losses, key=losses.get),
        "exponent": {
            "pooled": slope(plates, [1] * len(plates)),
            "within_plates": within,
        },
        "contrast": {
            "worse": worse,
            "better": better,
            **contrast(plates, worse, better),
        },
        "post_hoc_own_offset": contrast(plates, worse, better, own_offset_loss),
        "loss_weighted_by_cells": by_cells,
        "loss_unseen_microscope": by_scope,
    }


def analyze(tables):
    """Everything after the per-plate moments. Needs no cell-level data."""
    results = {}
    for name, label in STRUCTURES.items():
        pair = (
            ("surface", "proportional")
            if name in BULK
            else ("proportional", "surface")
            if name in SHEETS
            else ("surface", "constant")
        )
        results[name] = {"label": label, **study(tables[name], *pair)}
    for name, label in NOT_RELEASED.items():
        results[name] = {"label": label, "status": "not released", "lower": None}
    results["nucleus"] = {
        "label": "nucleus",
        **study(tables["nucleus"], "surface", "proportional"),
    }
    by_nucleus = {
        name: study(tables[name + "_by_nucleus"], "surface", "proportional")
        for name in IN_NUCLEUS
    }

    def above(r):
        return r["contrast"]["ci95"][0] > 0

    def prefers(r, key):
        return r[key]["proportional"] < r[key]["surface"]

    bulk = [results[n] for n in BULK]
    scoped = [r for r in bulk if r["loss_unseen_microscope"]]
    return {
        "results": results,
        "nuclear_size": by_nucleus,
        "bulk": {
            "structures": len(bulk),
            "proportional_interval": sum(map(above, bulk)),
            "surface_interval": sum(r["contrast"]["ci95"][1] < 0 for r in bulk),
            "proportional_point": sum(prefers(r, "loss") for r in bulk),
            "proportional_point_by_cells": sum(
                prefers(r, "loss_weighted_by_cells") for r in bulk
            ),
            "post_hoc_own_offset_interval": sum(
                r["post_hoc_own_offset"]["ci95"][0] > 0 for r in bulk
            ),
            "post_hoc_own_offset_surface_interval": sum(
                r["post_hoc_own_offset"]["ci95"][1] < 0 for r in bulk
            ),
            "two_microscopes": len(scoped),
            "proportional_point_unseen_microscope": sum(
                prefers(r, "loss_unseen_microscope") for r in scoped
            ),
        },
    }


def equivalent(a, b):
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(equivalent(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(map(equivalent, a, b))
    return a == b


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--from-plates",
        action="store_true",
        help="recompute from the per-plate moments in metrics.json, without download",
    )
    args = parser.parse_args()
    target = HERE / "metrics.json"
    if args.from_plates:
        require(not args.write, "--from-plates only checks")
        tables = json.loads(target.read_text(encoding="utf-8"))["plates"]
    else:
        download()
        tables = collect(cells())
    report = {
        "source": {"url": URL, "sha256": SHA256, "cells": BASELINE},
        "plan_sha256": digest(HERE / "plan.md"),
        "plate_columns": [
            "microscope",
            "n",
            "mean_x",
            "mean_y",
            "var_x",
            "var_y",
            "cov_xy",
        ],
        "plates": tables,
        **analyze(tables),
    }
    if args.write:
        raw = json.dumps(report, sort_keys=True, allow_nan=False, separators=(",", ":"))
        target.write_bytes((raw + "\n").encode())
    else:
        stored = json.loads(target.read_text(encoding="utf-8"))
        require(equivalent(report, stored), "metrics differ from metrics.json")
    print("metrics.json", "written" if args.write else "verified", digest(target))


if __name__ == "__main__":
    main()
