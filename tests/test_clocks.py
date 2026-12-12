import unittest
from pathlib import Path

from fat import evaluate
from fat.engine import UNKNOWN, YES

from studies.clocks.replay import evaluate_lowo, shape_features_window


class TestClocks(unittest.TestCase):
    def test_published_decisions(self):
        path = Path(__file__).resolve().parents[1] / "studies/clocks.fat"
        claims = evaluate(path)["results"]
        self.assertEqual(len(claims), 10)
        self.assertEqual(claims["primary-confirmed"]["verdict"], YES)
        for k in ("median-1h", "median-2h"):
            self.assertEqual(claims[k]["verdict"], UNKNOWN)

    def test_shape_ignores_future_and_rescaling(self):
        x = [0, 3, 1, 4, 2]
        y = [1, 5, 3, 2, 2]
        expected = shape_features_window(x, y, 4)
        shifted = shape_features_window(
            [3 * u - 1 for u in x] + [200], [2 * u + 4 for u in y] + [-100], 4
        )
        self.assertEqual(len(shifted), 11)
        for v, w in zip(expected, shifted, strict=True):
            self.assertAlmostEqual(v, w, places=12)

    def test_holdout_excluded_from_constant_fit(self):
        rows = [{"well": "a", "y": v} for v in (0, 2, 40)]
        rows.append({"well": "b", "y": 50})
        for name, error in [("baseline", 36), ("baseline_median", 48)]:
            score = evaluate_lowo(rows, name)
            self.assertEqual(score["per_well"]["b"]["mae"], error)
