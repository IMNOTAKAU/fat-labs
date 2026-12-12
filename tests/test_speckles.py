import unittest
from pathlib import Path

from fat import evaluate
from fat.engine import YES

from studies.speckles.replay import score


class TestSpeckles(unittest.TestCase):
    def test_unbalanced_plates_and_strict_ties(self):
        # Equal offsets for the second and third predictors give identical losses.
        result = score({"a": [(0, 0, 0)] * 20, "b": [(2, 2, 2)], "c": [(4, 4, 4)]})
        self.assertEqual(result["loss"]["c"]["surface"], 9)
        self.assertEqual(result["mean"]["surface"], 6)
        self.assertEqual(result["wins"]["cell_proxy"], 0)

    def test_pinned_decisions(self):
        results = evaluate(
            Path(__file__).resolve().parents[1] / "studies/speckles.fat"
        )["results"]
        self.assertEqual(len(results), 6)
        for key in ("proxy", "volume"):
            self.assertEqual(results[key + "-both"]["verdict"], YES)
            self.assertEqual(results[key + "-plates"]["metrics"]["count"], 6)
