"""Replay Zenodo 14774038 RPE1 cell-cycle label tracks and audit predictability and leakage.

Pure Python standard library (compatible with .venv Fat). Raw byte-range slices are cached
outside Git in the system temp directory (or --cache-dir) and verified by SHA-256.
"""

import argparse
import ast
import hashlib
import io
import json
import math
import random
import struct
import tempfile
import zipfile
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
ZENODO_RECORD = "14774038"
ZENODO_URL = "https://zenodo.org/records/14774038"
RIDGE_LAMBDA = 1.0
BOOT_DRAWS = 10000
BOOT_SEED = 20261213
EPS = 1e-12

SOURCES = [
    {
        "name": "train_labels_cd.bin",
        "archive": "train.zip",
        "archive_size": 16586463179,
        "archive_md5": "c9f44b10794bb796644838c27a35d820",
        "url": "https://zenodo.org/api/records/14774038/files/train.zip/content",
        "range_start": 16577601814,
        "range_end": 16586463178,
        "slice_bytes": 8861365,
        "slice_sha256": "307360238b1a3e6a449c3c7be9e42597d2ab79689f28c61c62eec994d7349fae",
        "prefix": "train/labels/",
        "split": "train",
    },
    {
        "name": "test_labels_cd.bin",
        "archive": "test.zip",
        "archive_size": 1210320902,
        "archive_md5": "734352f2df732e3efce1b967110d506b",
        "url": "https://zenodo.org/api/records/14774038/files/test.zip/content",
        "range_start": 1209710001,
        "range_end": 1210320901,
        "slice_bytes": 610901,
        "slice_sha256": "506d17a59fdfc3184b9f35205d0c83d5ac8ee604152f26016c22a869c0e3ea09",
        "prefix": "test/labels/",
        "split": "test",
    },
]


def fetch_slice(spec, cache_dir):
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / spec["name"]
    if not path.exists() or path.stat().st_size != spec["slice_bytes"]:
        req = Request(
            spec["url"],
            headers={"Range": f"bytes={spec['range_start']}-{spec['range_end']}"},
        )
        tmp = path.with_suffix(".part")
        with urlopen(req, timeout=180) as response:
            if response.status != 206:
                raise ValueError("Server did not honor the ZIP byte range")
            raw = response.read(spec["slice_bytes"] + 1)
        tmp.write_bytes(raw)
        if len(raw) != spec["slice_bytes"]:
            raise ValueError(
                f"Unexpected slice length for {spec['name']}: {len(raw)} != {spec['slice_bytes']}"
            )
        if hashlib.sha256(raw).hexdigest() != spec["slice_sha256"]:
            raise ValueError(f"SHA-256 mismatch for downloaded {spec['name']}")
        tmp.replace(path)
    raw = path.read_bytes()
    if len(raw) != spec["slice_bytes"]:
        raise ValueError(f"Unexpected cached length for {path}")
    if hashlib.sha256(raw).hexdigest() != spec["slice_sha256"]:
        raise ValueError(f"SHA-256 mismatch for cached {path}")
    return raw


class ArchiveTail(io.BytesIO):
    """Expose a pinned ZIP tail at its original offsets, including ZIP64."""

    def __init__(self, buf, offset):
        super().__init__(buf)
        self.offset = offset

    def tell(self):
        return self.offset + super().tell()

    def seek(self, offset, whence=0):
        if whence == 0:
            offset -= self.offset
        return self.offset + super().seek(offset, whence)


def parse_tracks(buf, spec):
    with zipfile.ZipFile(ArchiveTail(buf, spec["range_start"])) as archive:
        return read_labels(archive, spec)


def read_labels(archive, spec):
    tracks = []
    for name in archive.namelist():
        if not name.startswith(spec["prefix"]) or not name.endswith(".npy"):
            continue
        if "/._" in name or "__MACOSX" in name:
            continue
        raw = archive.read(name)
        if raw[:6] != b"\x93NUMPY":
            raise ValueError(f"Invalid NPY magic in {name}")
        ver = (raw[6], raw[7])
        hlen = (
            struct.unpack("<H", raw[8:10])[0]
            if ver[0] == 1
            else struct.unpack("<I", raw[8:12])[0]
        )
        hdr_start = 10 if ver[0] == 1 else 12
        off = hdr_start + hlen
        meta = ast.literal_eval(raw[hdr_start:off].decode("latin1").strip())
        shape = meta["shape"]
        if len(shape) != 3 or shape[0] != 2 or shape[2] != 1 or meta["descr"] != "<f2":
            raise ValueError(f"Unexpected NPY schema in {name}: {meta}")
        t_len = shape[1]
        vals = struct.unpack(f"<{2 * t_len}e", raw[off : off + 4 * t_len])
        if any(not math.isfinite(v) for v in vals):
            raise ValueError(f"Non-finite value in {name}")
        stem = name.rsplit("/", 1)[-1][:-4]
        well, track_id = stem.split(".", 1)
        tracks.append(
            {
                "well": well,
                "track_id": track_id,
                "split": spec["split"],
                "length": t_len,
                "ch0": vals[:t_len],
                "ch1": vals[t_len : 2 * t_len],
            }
        )
    tracks.sort(key=lambda r: (r["well"], int(r["track_id"])))
    return tracks


def pearson_corr(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = 0.0
    syy = 0.0
    sxy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        dy = y - my
        sxx += dx * dx
        syy += dy * dy
        sxy += dx * dy
    if sxx <= EPS * EPS or syy <= EPS * EPS:
        return 0.0
    return sxy / math.sqrt(sxx * syy)


def shape_features_window(c0, c1, k):
    w0 = c0[: k + 1]
    w1 = c1[: k + 1]
    ts = [float(t) for t in range(k + 1)]
    mid = k / 2.0
    quad = [(t - mid) * (t - mid) for t in ts]
    feats = []
    for w in (w0, w1):
        r_lin = pearson_corr(ts, w)
        r_quad = pearson_corr(quad, w)
        up = sum(1 for i in range(k) if w[i + 1] > w[i]) / k
        argmax = max(range(k + 1), key=lambda i: w[i]) / k
        argmin = min(range(k + 1), key=lambda i: w[i]) / k
        feats.extend([r_lin, r_quad, up, argmax, argmin])
    feats.append(pearson_corr(w0, w1))
    return feats


def raw_features_window(c0, c1, k):
    feats = []
    for w in (c0[: k + 1], c1[: k + 1]):
        mu = sum(w) / (k + 1)
        var = sum((v - mu) * (v - mu) for v in w) / (k + 1)
        feats.extend([w[0], w[k], mu, w[k] - w[0], math.sqrt(var)])
    return feats


def verify_affine_invariance(tracks, k=12):
    """Assert on real tracks that arbitrary positive affine transforms leave shape features invariant."""
    rng = random.Random(14774038)
    max_diff = 0.0
    for tr in tracks[:200]:
        if tr["length"] < k + 2:
            continue
        base = shape_features_window(tr["ch0"], tr["ch1"], k)
        a0 = rng.uniform(0.1, 100.0)
        b0 = rng.uniform(-50.0, 50.0)
        a1 = rng.uniform(0.1, 100.0)
        b1 = rng.uniform(-50.0, 50.0)
        c0_t = [a0 * v + b0 for v in tr["ch0"]]
        c1_t = [a1 * v + b1 for v in tr["ch1"]]
        trans = shape_features_window(c0_t, c1_t, k)
        for u, v in zip(base, trans):
            d = abs(u - v)
            max_diff = max(max_diff, d)
    if max_diff > 1e-12:
        raise ValueError(f"Affine invariance violated: max_diff={max_diff}")
    return max_diff


def cholesky_solve(a_mat, b_vec):
    p = len(b_vec)
    l_mat = [[0.0] * p for _ in range(p)]
    for i in range(p):
        for j in range(i + 1):
            s = a_mat[i][j] - sum(l_mat[i][m] * l_mat[j][m] for m in range(j))
            if i == j:
                if s <= 0.0:
                    raise ValueError("Non-positive-definite ridge matrix")
                l_mat[i][j] = math.sqrt(s)
            else:
                l_mat[i][j] = s / l_mat[j][j]
    y = [0.0] * p
    for i in range(p):
        y[i] = (b_vec[i] - sum(l_mat[i][j] * y[j] for j in range(i))) / l_mat[i][i]
    x = [0.0] * p
    for i in range(p - 1, -1, -1):
        x[i] = (y[i] - sum(l_mat[j][i] * x[j] for j in range(i + 1, p))) / l_mat[i][i]
    return x


def fit_ridge(xs, ys, lam=RIDGE_LAMBDA):
    n = len(xs)
    p = len(xs[0])
    if n <= p:
        raise ValueError("Underdetermined ridge fit")
    y_mean = sum(ys) / n
    means = [sum(row[j] for row in xs) / n for j in range(p)]
    stds = []
    for j in range(p):
        mj = means[j]
        var = sum((row[j] - mj) ** 2 for row in xs) / n
        sd = math.sqrt(var)
        stds.append(sd if sd > EPS else 0.0)
    xtx = [[0.0] * p for _ in range(p)]
    xty = [0.0] * p
    for row, y in zip(xs, ys):
        z = [(row[j] - means[j]) / stds[j] if stds[j] > 0.0 else 0.0 for j in range(p)]
        dy = y - y_mean
        for i in range(p):
            zi = z[i]
            xty[i] += zi * dy
            for j in range(i, p):
                xtx[i][j] += zi * z[j]
    for i in range(p):
        xtx[i][i] += lam
        for j in range(i):
            xtx[i][j] = xtx[j][i]
    weights = cholesky_solve(xtx, xty)
    return y_mean, means, stds, weights


def predict_ridge(model, xs):
    y_mean, means, stds, weights = model
    p = len(weights)
    preds = []
    for row in xs:
        val = y_mean
        for j in range(p):
            if stds[j] > 0.0:
                val += weights[j] * ((row[j] - means[j]) / stds[j])
        preds.append(val)
    return preds


def mae_rmse(ys, preds):
    n = len(ys)
    ae = sum(abs(y - p) for y, p in zip(ys, preds)) / n
    mse = sum((y - p) ** 2 for y, p in zip(ys, preds)) / n
    return ae, math.sqrt(mse)


def well_bootstrap_ci(values, draws=BOOT_DRAWS, seed=BOOT_SEED):
    rng = random.Random(seed)
    n = len(values)
    means = []
    for _ in range(draws):
        means.append(sum(values[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    lo_idx = int(0.025 * (draws - 1))
    hi_idx = int(0.975 * (draws - 1))
    return [means[lo_idx], means[hi_idx]]


def quantile_sorted(arr, q):
    n = len(arr)
    idx = q * (n - 1)
    lo = math.floor(idx)
    hi = math.ceil(idx)
    if lo == hi:
        return float(arr[lo])
    frac = idx - lo
    return arr[lo] * (1.0 - frac) + arr[hi] * frac


def evaluate_lowo(records, feature_key):
    wells = sorted({r["well"] for r in records})
    per_well = {}
    all_y = []
    all_p = []
    for w in wells:
        train = [r for r in records if r["well"] != w]
        test = [r for r in records if r["well"] == w]
        if not train or not test:
            raise ValueError(f"Empty fold for well {w}")
        train_y = [r["y"] for r in train]
        test_y = [r["y"] for r in test]
        if feature_key == "baseline":
            mu = sum(train_y) / len(train_y)
            preds = [mu] * len(test_y)
        elif feature_key == "baseline_median":
            preds = [median(train_y)] * len(test_y)
        elif feature_key == "baseline_well_equal":
            tw = sorted({r["well"] for r in train})
            w_means = [
                sum(r["y"] for r in train if r["well"] == u)
                / sum(1 for r in train if r["well"] == u)
                for u in tw
            ]
            mu = sum(w_means) / len(w_means)
            preds = [mu] * len(test_y)
        else:
            model = fit_ridge([r[feature_key] for r in train], train_y)
            preds = predict_ridge(model, [r[feature_key] for r in test])
        mae, rmse = mae_rmse(test_y, preds)
        per_well[w] = {"n": len(test_y), "mae": mae, "rmse": rmse}
        all_y.extend(test_y)
        all_p.extend(preds)
    pooled_mae, pooled_rmse = mae_rmse(all_y, all_p)
    mean_well_mae = sum(per_well[w]["mae"] for w in wells) / len(wells)
    mean_well_rmse = sum(per_well[w]["rmse"] for w in wells) / len(wells)
    return {
        "per_well": per_well,
        "mean_well_mae": mean_well_mae,
        "mean_well_rmse": mean_well_rmse,
        "pooled_mae": pooled_mae,
        "pooled_rmse": pooled_rmse,
    }


def evaluate_random_folds(records, feature_key, n_folds=9):
    all_y = []
    all_p = []
    for fold in range(n_folds):
        train = [r for r in records if r["rand_fold"] != fold]
        test = [r for r in records if r["rand_fold"] == fold]
        train_y = [r["y"] for r in train]
        test_y = [r["y"] for r in test]
        if feature_key == "baseline":
            mu = sum(train_y) / len(train_y)
            preds = [mu] * len(test_y)
        else:
            model = fit_ridge([r[feature_key] for r in train], train_y)
            preds = predict_ridge(model, [r[feature_key] for r in test])
        all_y.extend(test_y)
        all_p.extend(preds)
    mae, rmse = mae_rmse(all_y, all_p)
    return {"pooled_mae": mae, "pooled_rmse": rmse}


def median_sensitivity(records, shape):
    """Post hoc. MAE is minimized by the training median among constants."""
    baseline = evaluate_lowo(records, "baseline_median")
    gains = [
        baseline["per_well"][w]["mae"] - pred["mae"]
        for w, pred in shape["per_well"].items()
    ]
    return {
        "baseline": baseline,
        "mean_gain": sum(gains) / len(gains),
        "gain_ci": well_bootstrap_ci(gains),
        "pooled_gain": baseline["pooled_mae"] - shape["pooled_mae"],
        "improved": sum(g > 0 for g in gains),
    }


def compute_report(cache_dir):
    tracks = []
    for spec in SOURCES:
        raw = fetch_slice(spec, cache_dir)
        tracks.extend(parse_tracks(raw, spec))

    invariance_max_diff = verify_affine_invariance(tracks, k=12)

    # 1. Structural leakage & duration-rescaling audit
    lengths = sorted(tr["length"] for tr in tracks)
    durations_min = [5.0 * (L - 1) for L in lengths]
    ch0_minmax = 0
    ch1_minmax = 0
    both_minmax = 0
    for tr in tracks:
        c0_ok = abs(min(tr["ch0"])) <= 1e-6 and abs(max(tr["ch0"]) - 1.0) <= 1e-6
        c1_ok = abs(min(tr["ch1"])) <= 1e-6 and abs(max(tr["ch1"]) - 1.0) <= 1e-6
        if c0_ok:
            ch0_minmax += 1
        if c1_ok:
            ch1_minmax += 1
        if c0_ok and c1_ok:
            both_minmax += 1

    wells = sorted({tr["well"] for tr in tracks})
    well_summary = {}
    for w in wells:
        w_durs = sorted(5.0 * (tr["length"] - 1) for tr in tracks if tr["well"] == w)
        well_summary[w] = {
            "n": len(w_durs),
            "mean_duration_min": sum(w_durs) / len(w_durs),
            "median_duration_min": quantile_sorted(w_durs, 0.5),
            "min_duration_min": w_durs[0],
            "max_duration_min": w_durs[-1],
        }

    # 2. Primary 1-hour clock (K=12, T >= 14)
    k1 = 12
    excluded_1h = 0
    recs_1h = []
    for tr in tracks:
        if tr["length"] < k1 + 2:
            excluded_1h += 1
            continue
        sh = shape_features_window(tr["ch0"], tr["ch1"], k1)
        rw = raw_features_window(tr["ch0"], tr["ch1"], k1)
        k_rescaled = max(2, math.floor(0.10 * (tr["length"] - 1)))
        sh_rescaled = shape_features_window(tr["ch0"], tr["ch1"], k_rescaled)
        rf = (
            int(
                hashlib.sha256(f"{tr['well']}.{tr['track_id']}".encode()).hexdigest(),
                16,
            )
            % 9
        )
        recs_1h.append(
            {
                "well": tr["well"],
                "rand_fold": rf,
                "y": 5.0 * (tr["length"] - 1 - k1),
                "shape_1h": sh,
                "ch0_shape_1h": sh[:5],
                "ch1_shape_1h": sh[5:10],
                "raw_1h": rw,
                "rescaled_10pct": sh_rescaled,
            }
        )

    lowo_1h = {
        name: evaluate_lowo(recs_1h, name)
        for name in (
            "baseline",
            "baseline_well_equal",
            "shape_1h",
            "ch0_shape_1h",
            "ch1_shape_1h",
            "raw_1h",
            "rescaled_10pct",
        )
    }
    rand_1h = {
        name: evaluate_random_folds(recs_1h, name)
        for name in ("baseline", "shape_1h", "raw_1h")
    }

    gain_shape_wells = [
        lowo_1h["baseline"]["per_well"][w]["mae"]
        - lowo_1h["shape_1h"]["per_well"][w]["mae"]
        for w in wells
    ]
    gain_raw_wells = [
        lowo_1h["baseline"]["per_well"][w]["mae"]
        - lowo_1h["raw_1h"]["per_well"][w]["mae"]
        for w in wells
    ]
    leakage_gap_wells = [
        lowo_1h["shape_1h"]["per_well"][w]["mae"]
        - lowo_1h["raw_1h"]["per_well"][w]["mae"]
        for w in wells
    ]
    gain_rescaled_wells = [
        lowo_1h["baseline"]["per_well"][w]["mae"]
        - lowo_1h["rescaled_10pct"]["per_well"][w]["mae"]
        for w in wells
    ]
    rescaled_vs_shape_wells = [
        lowo_1h["shape_1h"]["per_well"][w]["mae"]
        - lowo_1h["rescaled_10pct"]["per_well"][w]["mae"]
        for w in wells
    ]

    # 3. Secondary 2-hour clock (K=24, T >= 26)
    k2 = 24
    excluded_2h = 0
    recs_2h = []
    for tr in tracks:
        if tr["length"] < k2 + 2:
            excluded_2h += 1
            continue
        recs_2h.append(
            {
                "well": tr["well"],
                "y": 5.0 * (tr["length"] - 1 - k2),
                "shape_2h": shape_features_window(tr["ch0"], tr["ch1"], k2),
                "raw_2h": raw_features_window(tr["ch0"], tr["ch1"], k2),
            }
        )

    lowo_2h = {
        name: evaluate_lowo(recs_2h, name)
        for name in ("baseline", "shape_2h", "raw_2h")
    }
    gain_shape_2h_wells = [
        lowo_2h["baseline"]["per_well"][w]["mae"]
        - lowo_2h["shape_2h"]["per_well"][w]["mae"]
        for w in wells
    ]
    leakage_gap_2h_wells = [
        lowo_2h["shape_2h"]["per_well"][w]["mae"]
        - lowo_2h["raw_2h"]["per_well"][w]["mae"]
        for w in wells
    ]

    return {
        "posthoc": {
            "median_1h": median_sensitivity(recs_1h, lowo_1h["shape_1h"]),
            "median_2h": median_sensitivity(recs_2h, lowo_2h["shape_2h"]),
        },
        "source": {
            "zenodo_record": ZENODO_RECORD,
            "url": ZENODO_URL,
            "excluded_archives": ["test_drugged.zip"],
            "slices": {
                s["name"]: {
                    "archive": s["archive"],
                    "archive_size": s["archive_size"],
                    "archive_md5": s["archive_md5"],
                    "range_start": s["range_start"],
                    "range_end": s["range_end"],
                    "slice_bytes": s["slice_bytes"],
                    "slice_sha256": s["slice_sha256"],
                }
                for s in SOURCES
            },
        },
        "counts": {
            "total_tracks": len(tracks),
            "train_tracks": sum(1 for tr in tracks if tr["split"] == "train"),
            "test_tracks": sum(1 for tr in tracks if tr["split"] == "test"),
            "wells": len(wells),
            "eligible_1h": len(recs_1h),
            "excluded_1h": excluded_1h,
            "eligible_2h": len(recs_2h),
            "excluded_2h": excluded_2h,
        },
        "audit": {
            "affine_invariance_max_diff": invariance_max_diff,
            "duration_rescaling": {
                "unique_frame_counts": len(set(lengths)),
                "min_frames": lengths[0],
                "max_frames": lengths[-1],
                "min_duration_min": durations_min[0],
                "q25_duration_min": quantile_sorted(durations_min, 0.25),
                "median_duration_min": quantile_sorted(durations_min, 0.50),
                "q75_duration_min": quantile_sorted(durations_min, 0.75),
                "max_duration_min": durations_min[-1],
                "mean_duration_min": sum(durations_min) / len(durations_min),
            },
            "per_track_minmax_01": {
                "ch0_exact": ch0_minmax,
                "ch1_exact": ch1_minmax,
                "both_exact": both_minmax,
                "total": len(tracks),
                "both_share": both_minmax / len(tracks),
            },
        },
        "wells": well_summary,
        "clock_1h": {
            "window_frames": k1 + 1,
            "window_minutes": 5 * k1,
            "ridge_lambda": RIDGE_LAMBDA,
            "lowo": lowo_1h,
            "random_split_9fold": rand_1h,
            "summary": {
                "base_mae": lowo_1h["baseline"]["mean_well_mae"],
                "base_well_equal_mae": lowo_1h["baseline_well_equal"]["mean_well_mae"],
                "shape_mae": lowo_1h["shape_1h"]["mean_well_mae"],
                "ch0_shape_mae": lowo_1h["ch0_shape_1h"]["mean_well_mae"],
                "ch1_shape_mae": lowo_1h["ch1_shape_1h"]["mean_well_mae"],
                "raw_mae": lowo_1h["raw_1h"]["mean_well_mae"],
                "rescaled_10pct_mae": lowo_1h["rescaled_10pct"]["mean_well_mae"],
                "gain_shape_mean": sum(gain_shape_wells) / len(wells),
                "gain_shape_ci": well_bootstrap_ci(gain_shape_wells),
                "shape_wells_improved": sum(1 for g in gain_shape_wells if g > 0.0),
                "gain_raw_mean": sum(gain_raw_wells) / len(wells),
                "gain_raw_ci": well_bootstrap_ci(gain_raw_wells),
                "raw_wells_improved": sum(1 for g in gain_raw_wells if g > 0.0),
                "leakage_gap_mean": sum(leakage_gap_wells) / len(wells),
                "leakage_gap_ci": well_bootstrap_ci(leakage_gap_wells),
                "raw_beats_shape_wells": sum(1 for g in leakage_gap_wells if g > 0.0),
                "gain_rescaled_10pct_mean": sum(gain_rescaled_wells) / len(wells),
                "gain_rescaled_10pct_ci": well_bootstrap_ci(gain_rescaled_wells),
                "rescaled_vs_shape_mean": sum(rescaled_vs_shape_wells) / len(wells),
                "rescaled_vs_shape_ci": well_bootstrap_ci(rescaled_vs_shape_wells),
                "test_0303_base_mae": lowo_1h["baseline"]["per_well"]["0303"]["mae"],
                "test_0303_shape_mae": lowo_1h["shape_1h"]["per_well"]["0303"]["mae"],
                "test_0303_raw_mae": lowo_1h["raw_1h"]["per_well"]["0303"]["mae"],
                "random_minus_lowo_base": rand_1h["baseline"]["pooled_mae"]
                - lowo_1h["baseline"]["pooled_mae"],
                "random_minus_lowo_shape": rand_1h["shape_1h"]["pooled_mae"]
                - lowo_1h["shape_1h"]["pooled_mae"],
                "random_minus_lowo_raw": rand_1h["raw_1h"]["pooled_mae"]
                - lowo_1h["raw_1h"]["pooled_mae"],
            },
        },
        "clock_2h": {
            "window_frames": k2 + 1,
            "window_minutes": 5 * k2,
            "ridge_lambda": RIDGE_LAMBDA,
            "lowo": lowo_2h,
            "summary": {
                "base_mae": lowo_2h["baseline"]["mean_well_mae"],
                "shape_mae": lowo_2h["shape_2h"]["mean_well_mae"],
                "raw_mae": lowo_2h["raw_2h"]["mean_well_mae"],
                "gain_shape_mean": sum(gain_shape_2h_wells) / len(wells),
                "gain_shape_ci": well_bootstrap_ci(gain_shape_2h_wells),
                "shape_wells_improved": sum(1 for g in gain_shape_2h_wells if g > 0.0),
                "leakage_gap_mean": sum(leakage_gap_2h_wells) / len(wells),
                "leakage_gap_ci": well_bootstrap_ci(leakage_gap_2h_wells),
                "test_0303_base_mae": lowo_2h["baseline"]["per_well"]["0303"]["mae"],
                "test_0303_shape_mae": lowo_2h["shape_2h"]["per_well"]["0303"]["mae"],
                "test_0303_raw_mae": lowo_2h["raw_2h"]["per_well"]["0303"]["mae"],
            },
        },
    }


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "fat-labs-clocks-cache",
        help="Directory outside Git for caching pinned Zenodo byte-range slices.",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="Write recomputed snapshot to studies/clocks/metrics.json.",
    )
    args = parser.parse_args()

    report = compute_report(args.cache_dir)
    raw = (
        json.dumps(report, sort_keys=True, allow_nan=False, separators=(",", ":"))
        + "\n"
    ).encode("utf-8")
    snapshot = ROOT / "metrics.json"
    if args.write:
        snapshot.write_bytes(raw)
        print("Wrote", snapshot)
        print("SHA-256", hashlib.sha256(raw).hexdigest())
    else:
        stored = snapshot.read_bytes()
        if not equivalent(json.loads(raw), json.loads(stored)):
            raise ValueError("Metric drift between replay and metrics.json")
        print("OK: replay matches", snapshot)
        print("SHA-256", hashlib.sha256(stored).hexdigest())


if __name__ == "__main__":
    main()
