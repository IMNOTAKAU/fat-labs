import unittest
from pathlib import Path

from fat import evaluate
from fat.engine import NO, UNKNOWN, YES

from studies.sisters.compare import compare


class TestSisters(unittest.TestCase):
    def test_decisions(self):
        study = Path(__file__).resolve().parents[1] / "studies/sisters.fat"
        verdicts = {k: r["verdict"] for k, r in evaluate(study)["results"].items()}
        self.assertEqual(len(verdicts), 30)
        for k in ["order-both", "family-range", "memory-both", "size-both"]:
            self.assertEqual(verdicts[k], YES)
        for k in ["individual-both", "place-both", "combined-both", "near"]:
            self.assertEqual(verdicts[k], NO)
        for k in ["grandmother-both", "confidence-both"]:
            self.assertEqual(verdicts[k], UNKNOWN)

    def test_third_colony(self):
        study = Path(__file__).resolve().parents[1] / "studies/transfer.fat"
        results = evaluate(study)["results"]
        self.assertEqual(len(results), 5)
        self.assertTrue(all(r["verdict"] == YES for r in results.values()))
        self.assertEqual(results["transfer-order"]["metrics"]["total"], 133)
        self.assertEqual(results["transfer-error"]["metrics"], [158.320896, 135.076759])

    def test_simulator_label_invariance(self):
        def score(sign):
            return compare(
                [
                    {"gap_percent": sign * x, "delta_minutes": sign * y}
                    for x, y in [(10, -60), (5, 30), (0, 50), (10, 0)]
                ]
            )

        self.assertEqual(score(1), score(-1))
        self.assertEqual(score(1)["decisive"], 2)
        self.assertEqual(score(1)["direction"]["simulated"], 0.5)
        self.assertEqual(score(1)["mean_abs_minutes"]["simulated"], 35)
        self.assertEqual(score(1)["minutes_per_point"]["simulated"], 2)

    def test_uninformative_or_impossible_simulation(self):
        one = compare([{"gap_percent": 0, "delta_minutes": 0}])
        self.assertIsNone(one["minutes_per_point"]["inside"])
        self.assertIsNone(one["direction"]["inside"])
        for gap in [200, -201, float("nan")]:
            with self.assertRaises(ValueError):
                compare([{"gap_percent": gap, "delta_minutes": 0}])
        with self.assertRaises(ValueError):
            compare([])
