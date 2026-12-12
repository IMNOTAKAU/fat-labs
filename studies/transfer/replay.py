"""Replay the locked timing forecast in the large Allen colony."""

import argparse
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from statistics import fmean, median
from urllib.request import urlopen

import polars as pl

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "build" / "large"
BASE = "https://allencell.s3.amazonaws.com/aics/nuc-morph-dataset/timelapse_feature_explorer_datasets/full-interphase_dataset/large/"
PINS = {
    "tracks.parquet": "4fa17b49e7d77056692bd6727350d4a60eaa8f769464ddc65b732906e5b08772",
    "times.parquet": "c0290b29165fb3b1d8d1c1d6d9e7acb3abc7f1ce85517e3168cbb35d11d4d5c9",
    "feature_0.parquet": "c71503ef715b03e5577a7d82769fcaab4a2936f98694d957446782b52cf0ae4c",
    "feature_19.parquet": "ea9c54bf535d53b41571257df7cc682f99b8edf1a3d2d1c628db6762794164fb",
    "feature_20.parquet": "83c8c51c43c98965fc5cba9df0e4473352cb2026c32336c8edf8bcd02517a8ce",
}


def column(name):
    path = CACHE / name
    if path.exists():
        raw = path.read_bytes()
    else:
        with urlopen(BASE + name, timeout=60) as response:
            raw = response.read()
    if sha256(raw).hexdigest() != PINS[name]:
        raise ValueError(f"Source mismatch {name}")
    if not path.exists():
        path.write_bytes(raw)
    return pl.read_parquet(raw)["data"].to_list()


def load():
    CACHE.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        columns = list(pool.map(column, PINS))
    groups = defaultdict(list)
    times, volumes = {}, {}
    for track, frame, v, a, c in zip(*columns, strict=True):
        if a is None or c is None:
            continue
        start, stop = round(a * 12), round(c * 12)
        if abs(a * 12 - start) > 0.001 or abs(c * 12 - stop) > 0.001 or stop <= start:
            raise ValueError("Bad timeline")
        if track not in times:
            groups[start].append(track)
            times[track] = (start, stop)
        if times[track] != (start, stop):
            raise ValueError("Track changes timestamps")
    # Volume and event labels need not be populated on the same row.
    for track, frame, v in zip(*columns[:3], strict=True):
        if track not in times:
            continue
        start, stop = times[track]
        if frame == start + 12 and frame < stop and v is not None and v > 0:
            if track in volumes:
                raise ValueError("Repeated measurement")
            volumes[track] = v
    return groups, times, volumes


def match(data, version):
    groups, times, volumes = data
    pairs = []

    def key(i):
        return sha256(f"pair-v{version}-{i}".encode("ascii")).digest()

    for ids in groups.values():
        order = sorted(ids, key=key)
        for i, j in zip(order[::2], order[1::2]):
            if i in volumes and j in volumes:
                a, b = volumes[i], volumes[j]
                pairs.append((200 * (a - b) / (a + b), 5 * (times[i][1] - times[j][1])))
    return pairs


def direction(pairs):
    decisive = [x * y < 0 for x, y in pairs if x and y]
    return {"correct": sum(decisive), "decisive": len(decisive), "total": len(pairs)}


def errors(pairs):
    return fmean(abs(y) for x, y in pairs), fmean(abs(y + 6.2 * x) for x, y in pairs)


def report():
    data = load()
    groups, times, _ = data
    pairs = match(data, 1)
    available = sum(len(g) // 2 for g in groups.values())
    zero, model = errors(pairs)
    results = {
        "tracks": len(times),
        "unpaired": len(times) - 2 * available,
        "missing": available - len(pairs),
        "zero": round(zero, 6),
        "model": round(model, 6),
        "all_pairs": direction(pairs),
        "slope": round(-sum(x * y for x, y in pairs) / sum(x * x for x, y in pairs), 6),
        "time_ties": sum(y == 0 for _, y in pairs),
        "volume_ties": sum(x == 0 for x, _ in pairs),
    }
    for name, lo, hi in [("near", 0, 5), ("mid", 5, 10), ("wide", 10, 200)]:
        results[name] = direction([(x, y) for x, y in pairs if lo <= abs(x) < hi])
    gains = []
    for seed in range(2, 102):
        base, pred = errors(match(data, seed))
        gains.append(base - pred)
    results["rematch"] = {
        "improved": sum(x > 0 for x in gains),
        "total": len(gains),
        "min": round(min(gains), 6),
        "median": round(median(gains), 6),
        "max": round(max(gains), 6),
    }
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    path = HERE / "metrics.json"
    metrics = report()
    if cli.parse_args().write:
        path.write_text(
            json.dumps(metrics, sort_keys=True, indent=2, allow_nan=False) + "\n",
            encoding="utf8",
            newline="\n",
        )
    elif json.loads(path.read_bytes()) != metrics:
        raise ValueError("Replay differs from snapshot")
    print(path, sha256(path.read_bytes()).hexdigest())
