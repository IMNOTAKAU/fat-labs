"""Checks for the fate study. Run from the repository root:

    python -m unittest studies/fate/test_fate.py -v

The snapshot tests need Fat only. The recomputation tests also need numpy.
"""

import csv
import hashlib
import importlib.util
import json
import math
import unittest
from pathlib import Path

from fat import evaluate

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "fate.fat"

try:
    spec = importlib.util.spec_from_file_location("fate_analyze", HERE / "analyze.py")
    analyze = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analyze)
    np = analyze.np
except ImportError:
    analyze = np = None


def table(name):
    with (HERE / name).open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


class Snapshot(unittest.TestCase):
    def test_verdicts_and_headline_numbers(self):
        report = evaluate(STUDY)
        self.assertEqual(
            {k: v["verdict"] for k, v in report["results"].items()},
            {
                "family-beats-state": "inconclusive",
                "state-beats-chance": "supported",
                "family-beats-chance": "supported",
                "state-beats-gate": "supported",
                "both-informative": "supported",
            },
        )
        data = report["studies"]["fate"]
        self.assertEqual(
            data["cohorts"],
            {
                "state": 976,
                "state_cells": 1461,
                "state_multi": 319,
                "state_ties": 21,
                "family": 520,
                "paired": 212,
            },
        )
        self.assertAlmostEqual(data["primary"]["delta"], 0.0008333228, places=9)
        self.assertAlmostEqual(data["primary"]["interval"][0], -0.0430334569, places=9)
        self.assertAlmostEqual(data["primary"]["interval"][1], 0.0468687868, places=9)
        self.assertAlmostEqual(data["state"]["auc"], 0.8631595160, places=9)
        self.assertAlmostEqual(data["family"]["auc"], 0.8788726913, places=9)
        self.assertAlmostEqual(data["gate"]["auc"], 0.5674059406, places=9)
        self.assertAlmostEqual(data["cells"]["auc"], 0.8485820015, places=9)
        self.assertAlmostEqual(data["leakage"]["gap"]["value"], 0.0079383593, places=9)
        self.assertEqual(
            (data["mixed"]["both_fates"], data["mixed"]["clones"]), (157, 718)
        )
        self.assertEqual(
            (data["family"]["agree"], data["family"]["labelled_in_both"]), (423, 498)
        )
        self.assertEqual(data["primary"]["skipped"], 0)

    def test_snapshot_pins_its_inputs(self):
        stored = json.loads((HERE / "metrics.json").read_bytes())
        for name, pin in stored["raw_sha256"].items():
            self.assertEqual(
                hashlib.sha256((HERE / name).read_bytes()).hexdigest(), pin
            )
        self.assertEqual(
            stored["sources"], json.loads((HERE / "sources.json").read_bytes())
        )

    def test_no_clone_is_split_across_folds(self):
        clones = {r["clone"]: r for r in table("clones.csv")}
        cells = table("cells.csv")
        self.assertEqual(len(cells), 1461)
        for r in cells:
            expected = (
                int(hashlib.sha256(f"clone-{r['clone']}".encode()).hexdigest(), 16) % 5
            )
            self.assertEqual(int(r["fold_clone"]), expected)
            self.assertEqual(clones[r["clone"]]["fold"], r["fold_clone"])
            per_cell = (
                int(hashlib.sha256(f"cell-{r['cell']}".encode()).hexdigest(), 16) % 5
            )
            self.assertEqual(int(r["fold_cell"]), per_cell)

    def test_family_predictor_and_target_use_different_wells(self):
        # A clone enters the paired comparison only with fate cells in both well sets.
        paired = 0
        for r in table("clones.csv"):
            w1 = sum(int(r[k]) for k in ("n_w1d4", "m_w1d4", "n_w1d6", "m_w1d6"))
            w2 = sum(int(r[k]) for k in ("n_w2d4", "m_w2d4", "n_w2d6", "m_w2d6"))
            self.assertEqual(
                bool(r["joint_w1"]), bool(w1 and w2 and int(r["d2_undiff"]))
            )
            paired += bool(r["joint_w1"])
        self.assertEqual(paired, 212)


@unittest.skipUnless(analyze, "numpy is not installed")
class Recompute(unittest.TestCase):
    def test_auc(self):
        y = np.array([0.0, 0.0, 1.0, 1.0])
        self.assertEqual(analyze.auc(np.array([0.1, 0.4, 0.35, 0.8]), y), 0.75)
        self.assertEqual(analyze.auc(np.array([0.5, 0.5, 0.5, 0.5]), y), 0.5)
        self.assertEqual(analyze.auc(np.array([0.0, 0.5, 0.5, 1.0]), y), 0.875)
        self.assertTrue(
            math.isnan(analyze.auc(np.array([0.1, 0.2]), np.array([1.0, 1.0])))
        )

    def test_labels_drop_ties(self):
        got = analyze.label(np.array([2, 0, 1, 0]), np.array([1, 3, 1, 0]))
        self.assertEqual(got[:2].tolist(), [1.0, 0.0])
        self.assertTrue(np.isnan(got[2:]).all())
        share = analyze.share(np.array([1, 0]), np.array([3, 0]))
        self.assertEqual(share[0], 0.25)
        self.assertTrue(np.isnan(share[1]))

    def test_tables_reproduce_the_snapshot(self):
        stored = json.loads((HERE / "metrics.json").read_bytes())
        stored.pop("raw_sha256")
        self.assertTrue(analyze.close(analyze.run(HERE), stored))


if __name__ == "__main__":
    unittest.main()
