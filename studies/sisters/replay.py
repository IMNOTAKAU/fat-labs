"""Replay Dixon et al.'s public trajectory table. Raw inputs stay outside Git."""

import argparse
import hashlib
import json
from pathlib import Path
from shutil import copyfileobj
from urllib.request import urlopen

import numpy as np
import polars as pl

ROOT = Path(__file__).resolve().parent
URL = "https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/hipsc_single_nuclei_timelapse_analysis_datasets/lineage-annotated_analysis_dataset.csv"
SHA = "d345fabde17cc2ff965d4c58341ccddb16b75de34dfeb1ffd72e70f8b83be0c1"
FIELDS = [
    "colony",
    "track_id",
    "parent_id",
    "family_id",
    "index_sequence",
    "volume",
    "Ff",
    "Fb",
    "normalized_distance_from_centroid",
    "colony_depth",
    "volume_at_B",
    "sisters_volume_at_B",
    "is_full_track",
]
COLONIES = ("small", "medium")


def source(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        tmp = path.with_suffix(".part")
        with urlopen(URL, timeout=120) as response, tmp.open("wb") as out:
            copyfileobj(response, out, 2**20)
    else:
        tmp = path
    with tmp.open("rb") as data:
        if hashlib.file_digest(data, "sha256").hexdigest() != SHA:
            raise ValueError(f"Unexpected source bytes at {tmp}")
    if tmp != path:
        tmp.replace(path)
    return pl.read_csv(path, columns=FIELDS, infer_schema_length=10000).filter(
        pl.col("is_full_track")
    )


def extract(df):
    tracks = {}
    at = {}
    siblings = {}
    for row in df.select(FIELDS).iter_rows():
        (
            c,
            who,
            parent,
            family,
            frame,
            volume,
            start,
            end,
            radial,
            depth,
            b,
            other,
            _,
        ) = row
        key = (c, who)
        if key not in tracks:
            tracks[key] = (parent, family, start, end, b, other)
            if parent is not None and parent >= 0:
                siblings.setdefault((c, parent), []).append(who)
        if frame >= start + 12:
            if (key, frame) in at:
                raise ValueError("Duplicate track frame")
            at[key, frame] = (volume, radial, depth)

    pairs, missing = [], 0
    for (c, mother), members in sorted(siblings.items()):
        if len(members) == 1:
            continue
        left, right = [(c, i) for i in sorted(members)]
        _, f, start, end, b, other = tracks[left]
        _, g, start2, end2, b2, other2 = tracks[right]
        if f != g or other != b2 or other2 != b:
            raise ValueError("Inconsistent sister annotation")
        t = int(max(start, start2)) + 12
        if t >= min(end, end2) or (left, t) not in at or (right, t) not in at:
            missing += 1
            continue
        v, r, d = at[left, t]
        w, s, e = at[right, t]
        m = tracks.get((c, mother))
        gm = tracks.get((c, m[0])) if m else None
        pairs.append(
            {
                "colony": c,
                "family": int(f),
                "mother": int(mother),
                "frame": t,
                "volume": (v + w) / 2,
                "radial": (r + s) / 2,
                "depth": (d + e) / 2,
                "minutes": 5 * ((end + end2) / 2 - t),
                "maternal": 5 * (m[3] - m[2]) if m else None,
                "grandmaternal": 5 * (gm[3] - gm[2]) if gm else None,
                "gap": 200 * (v - w) / (v + w),
                "delta": 5 * (end - end2),
                "dr": r - s,
                "dd": d - e,
                "same_frame": start == start2,
            }
        )
    return pairs, {
        "complete_tracks": len(tracks),
        "one_complete": sum(len(a) == 1 for a in siblings.values()),
        "missing_frame": missing,
        "paired": len(pairs) + missing,
    }


def directional(pairs):
    valid = [p for p in pairs if p["gap"] and p["delta"]]
    return {
        "total": len(pairs),
        "decisive": len(valid),
        "correct": sum(p["gap"] * p["delta"] < 0 for p in valid),
    }


def forecast(train, test, features, target="minutes"):
    if not test or len(train) <= len(features):
        return None

    def matrix(rows):
        x = np.array([[1 if k == "constant" else p[k] for k in features] for p in rows])
        return x, np.array([p[target] for p in rows])

    x, y = matrix(train)
    coef, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != len(features):
        return None
    z, truth = matrix(test)
    return round(float(np.mean(abs(z @ coef - truth))), 6)


def transfer(pairs, held):
    train = [p for p in pairs if p["colony"] != held]
    test = [p for p in pairs if p["colony"] == held]
    out = directional(test)
    out["zero"] = round(sum(abs(p["delta"]) for p in test) / len(test), 6)
    out["size"] = forecast(train, test, ["gap"], "delta")
    out["joint"] = forecast(train, test, ["gap", "dr", "dd"], "delta")
    baseline = ["constant", "volume", "frame"]
    for k in ["maternal", "grandmaternal"]:
        train = [p for p in train if p[k] is not None]
        test = [p for p in test if p[k] is not None]
        out[k + "_n"] = len(test)
        if k == "maternal":
            out["base"] = forecast(train, test, baseline)
            out["memory"] = forecast(train, test, baseline + [k])
            out["place"] = forecast(train, test, baseline + ["radial", "depth"])
            out["both"] = forecast(train, test, baseline + [k, "radial", "depth"])
            baseline.append(k)
        else:
            out["two"] = forecast(train, test, baseline)
            out["three"] = forecast(train, test, baseline + [k])
    return out


def describe(pairs):
    out = directional(pairs)
    for label, lo, hi in [("near", 0, 5), ("mid", 5, 10), ("wide", 10, 201)]:
        out[label] = directional([p for p in pairs if lo <= abs(p["gap"]) < hi])
    out["same"] = directional([p for p in pairs if p["same_frame"]])
    out["ties"] = sum(p["delta"] == 0 for p in pairs)
    out["volume_ties"] = sum(p["gap"] == 0 for p in pairs)
    out["fixed_mae"] = round(
        sum(abs(p["delta"] + 6.2 * p["gap"]) for p in pairs) / len(pairs), 6
    )
    return out


def intervals(pairs):
    """Resample entire families separately within each movie."""
    rng = np.random.default_rng(799)
    draws = np.zeros((12000, 6))
    totals = np.zeros(6)
    for colony in COLONIES:
        families = {}
        for p in pairs:
            if p["colony"] != colony:
                continue
            gap, y = p["gap"], p["delta"]
            stats = families.setdefault(p["family"], np.zeros(6))
            stats += [gap * y < 0, gap * y != 0, -gap * y, gap**2, abs(y), 1]
        by_family = np.array(list(families.values()))
        n = len(by_family)
        draws += by_family[rng.integers(n, size=(len(draws), n))].sum(axis=1)
        totals += by_family.sum(axis=0)
    out = {}
    for i, name in enumerate(["direction", "minutes_per_point", "mean_abs_minutes"]):
        j = 2 * i
        lo, hi = np.quantile(draws[:, j] / draws[:, j + 1], [0.025, 0.975])
        out[name] = {
            "estimate": round(float(totals[j] / totals[j + 1]), 6),
            "low": round(float(lo), 6),
            "high": round(float(hi), 6),
        }
    return out


def sensitivity(pairs):
    """Post hoc family bootstrap, refitting both models in every draw."""
    rng = np.random.default_rng(20261213)
    samples = {}
    for c in COLONIES:
        groups = {}
        for p in pairs:
            if p["colony"] == c and p["maternal"] is not None:
                groups.setdefault(p["family"], []).append(
                    [1, p["volume"], p["frame"], p["maternal"], p["minutes"]]
                )
        samples[c] = [np.array(rows) for rows in groups.values()]
    gains = {c: [] for c in COLONIES}
    for _ in range(4000):
        draw = {
            c: np.vstack(
                [groups[i] for i in rng.integers(len(groups), size=len(groups))]
            )
            for c, groups in samples.items()
        }
        for c, train_colony in (COLONIES, COLONIES[::-1]):
            train, test = draw[train_colony], draw[c]
            errors = []
            for dim in [3, 4]:
                coef, _, rank, _ = np.linalg.lstsq(
                    train[:, :dim], train[:, -1], rcond=None
                )
                if rank < dim:
                    raise ValueError("Rank-deficient bootstrap fit")
                errors.append(np.mean(abs(test[:, -1] - test[:, :dim] @ coef)))
            gains[c].append(errors[0] - errors[1])
    return {
        c: [round(float(x), 6) for x in np.quantile(gains[c], [0.025, 0.975])]
        for c in COLONIES
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--source", type=Path, default=ROOT.parents[1] / "build/allen/lineage.csv"
    )
    cli.add_argument("--write", action="store_true", help="Replace aggregate snapshot")
    args = cli.parse_args()
    pairs, flow = extract(source(args.source))
    metrics = {
        "raw_sha256": SHA,
        "flow": flow,
        "pooled": describe(pairs),
        "families": len({(p["colony"], p["family"]) for p in pairs}),
        "reference": intervals(pairs),
    }
    for c in COLONIES:
        metrics[c] = transfer(pairs, c)
    metrics["memory_gain"] = sensitivity(pairs)
    path = ROOT / "metrics.json"
    if args.write:
        path.write_text(
            json.dumps(metrics, allow_nan=False, sort_keys=True, indent=2) + "\n",
            encoding="utf8",
            newline="\n",
        )
    elif json.loads(path.read_bytes()) != metrics:
        raise ValueError("Replay differs from snapshot")
    print("Matched", path, hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
