"""Recompute raw study metrics and check the portable snapshots."""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

from fat import compile_fat, evaluate

from analyses import cancer, comovement, longevity

ROOT = Path(__file__).resolve().parent / "studies"
METHODS = {"cancer": cancer, "longevity": longevity, "comovement": comovement}


def equivalent(a, b):
    if type(a) is float and type(b) is float:
        return math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-13)
    if type(a) != type(b):
        return False
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(equivalent(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(equivalent(x, y) for x, y in zip(a, b))
    return a == b


def write_or_check(path, raw, check):
    if check:
        if path.read_bytes() != raw:
            raise ValueError(f"unexpected file contents: {path}")
    else:
        path.write_bytes(raw)


def rebuild(name, check):
    source = (ROOT / (name + ".source.txt")).read_text(encoding="utf-8")
    spec = compile_fat(source)
    declarations = {}
    for item in spec["sources"]:
        key = item["id"]
        folder = ROOT / key
        for filename, digest in item["files"].items():
            if hashlib.sha256((folder / filename).read_bytes()).hexdigest() != digest:
                raise ValueError(f"changed raw input: {key}/{filename}")
        report = METHODS[key].run(folder)
        report["raw_sha256"] = item["files"]
        raw = (
            json.dumps(report, sort_keys=True, allow_nan=False, separators=(",", ":"))
            + "\n"
        ).encode()
        path = folder / "metrics.json"
        if check:
            stored = path.read_bytes()
            if not equivalent(json.loads(raw), json.loads(stored)):
                raise ValueError(f"metric drift: {key}")
            raw = stored
        else:
            path.write_bytes(raw)
        digest = hashlib.sha256(raw).hexdigest()
        block = source.split(f"source {key} using {key}\n", 1)[1].split("\n\n", 1)[0]
        declaration = re.sub(
            r"(?:  file .*?\n)+", f'  file "metrics.json" sha256 "{digest}"\n', block
        )
        declarations[key] = f"source {key} using snapshot\n" + declaration
    header = source.splitlines()[0]
    claims = source.split("\n\nclaim ")[1:]

    def emit(stem, keys, blocks):
        text = (
            "\n\n".join(
                [header]
                + [declarations[k] for k in keys]
                + ["claim " + c.strip() for c in blocks]
            )
            + "\n"
        )
        dest = ROOT / (stem + ".fat")
        write_or_check(dest, text.encode(), check)
        result = evaluate(dest)
        print(stem, len(result["results"]), "claims")
        if stem == "fatlib":
            write_or_check(
                dest.with_suffix(".json"),
                (
                    json.dumps(compile_fat(text), indent=2, ensure_ascii=False) + "\n"
                ).encode(),
                check,
            )

    emit(name, declarations, claims)
    if name == "fatlib":
        emit("cancer", ["cancer"], [c for c in claims if c.startswith("rp-")])
        emit("longevity", ["longevity"], [c for c in claims if c.startswith("itp-")])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name in ("fatlib", "comovement"):
        rebuild(name, args.check)
