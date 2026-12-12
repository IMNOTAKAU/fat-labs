import unittest
from pathlib import Path

from fat import evaluate
from fat.engine import NO, UNKNOWN, YES

from studies.scaling.analyze import loss


class TestScaling(unittest.TestCase):
    def test_decisions(self):
        study = Path(__file__).resolve().parents[1] / "studies/scaling.fat"
        results = evaluate(study)["results"]
        self.assertEqual(len(results), 18)
        self.assertEqual(results["bulk-rule"]["metrics"]["count"], 4)
        self.assertEqual(results["bulk-rule"]["verdict"], NO)
        self.assertEqual(results["plasma-membrane"]["verdict"], UNKNOWN)
        self.assertEqual(results["nucleus"]["verdict"], YES)
        self.assertEqual(results["nuclear-envelope"]["verdict"], YES)

    def test_fast_equal_plate_loss_matches_explicit_refits(self):
        plates = [
            [1, 5, 3, 2, 0.5, 1, 0.1],
            [1, 40, 4, 4, 1, 0.7, 0.2],
            [2, 25, 6, 4, 1, 0.9, 0.3],
        ]
        for slope in (0, 2 / 3, 1):
            self.assertAlmostEqual(
                loss(plates, slope), loss(plates, slope, group=[0, 1, 2]), places=12
            )
