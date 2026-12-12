"""Compare paired predictions from a simulator with the discovery movies."""

import argparse
import csv
import json
from math import fsum, isfinite
from pathlib import Path

SNAPSHOT = Path(__file__).with_name("metrics.json")


def compare(rows):
    refs = json.loads(SNAPSHOT.read_bytes())["reference"]
    pairs = []
    for row in rows:
        x, y = float(row["gap_percent"]), float(row["delta_minutes"])
        if not (isfinite(x) and abs(x) < 200 and isfinite(y)):
            raise ValueError(
                "Expected finite timing and a gap strictly between -200 and 200"
            )
        pairs.append((x, y))
    if not pairs:
        raise ValueError("No pairs to score")
    decisive = [x * y < 0 for x, y in pairs if x and y]
    xx = fsum(x * x for x, y in pairs)
    values = {
        "direction": sum(decisive) / len(decisive) if decisive else None,
        "minutes_per_point": -fsum(x * y for x, y in pairs) / xx if xx else None,
        "mean_abs_minutes": fsum(abs(y) for x, y in pairs) / len(pairs),
    }
    results = {"pairs": len(pairs), "decisive": len(decisive)}
    for key, value in values.items():
        limits = refs[key]
        results[key] = {
            "observed": limits,
            "simulated": value,
            "inside": None
            if value is None
            else limits["low"] <= value <= limits["high"],
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=Path)
    args = parser.parse_args()
    with args.pairs.open(newline="", encoding="utf-8") as stream:
        print(json.dumps(compare(csv.DictReader(stream)), allow_nan=False, indent=2))
