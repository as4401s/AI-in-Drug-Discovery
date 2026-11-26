"""test_worked_examples.py (Video 9) - checks every main example of the Cell Painting lesson.

  test_image_and_well_examples                              cell area, mean brightness, texture changes, well median
  test_separate_plate_controls_give_the_same_robust_score   plate A and plate B give the same score; a zero MAD is refused
  test_fixed_feature_rules_preserve_a_named_order           which named measurements are kept or dropped, and why
  test_zca_recovers_identity_covariance_on_its_reference_controls   whitening makes the controls' covariance the identity matrix
  test_regularization_handles_a_collapsed_axis              a direction without spread needs a small regularisation

What you need: Python 3.11 or newer and numpy.
Run it: python -m unittest -v test_worked_examples      (every test should print "ok")
"""

# unittest is the test runner that ships with Python.
import unittest

import numpy as np

# The functions under test.
from worked_examples import examples, plate_robustize, zca_fit


class CellPaintingExamplesTest(unittest.TestCase):
    """Compare the lesson's hand calculations with worked_examples.py."""
    def test_image_and_well_examples(self):
        """The picture example: 5 cell pixels, mean brightness 4, texture changes 1 and 3, correlation 1, well median 8."""
        # The picture example.
        sample = examples()["image_features"]
        # Five cell pixels and a mean brightness of 4; one texture change for the banded pattern, three for the alternating one.
        self.assertEqual(sample["area_pixels"], 5)
        self.assertEqual(sample["mean_intensity"], 4)
        self.assertEqual(sample["banded_changes"], 1)
        self.assertEqual(sample["alternating_changes"], 3)
        # Pixels that always move together have correlation 1.
        self.assertAlmostEqual(sample["paired_pixel_correlation"], 1)
        # The well median of the three cells (6, 8, 100) is 8.
        self.assertEqual(examples()["well_profile"]["median"], 8)

    def test_separate_plate_controls_give_the_same_robust_score(self):
        """Each plate is scored against its own controls, so both plates give the score 3."""
        # Two plates with different controls (8, 10, 12 and 18, 20, 22) give the same robust score (3) for a value three MADs above the median.
        sample = examples()["plate_normalization"]
        self.assertEqual(sample["plate_a"]["score"], 3)
        self.assertEqual(sample["plate_b"]["score"], 3)
        # An outlier control (50) leaves the median at 10 and the MAD at 2.
        self.assertEqual(sample["outlier_control"]["center"], 10)
        self.assertEqual(sample["outlier_control"]["mad"], 2)
        # Controls that agree exactly give a MAD of zero; the function refuses to divide by it.
        with self.assertRaisesRegex(ValueError, "zero MAD"):
            plate_robustize([10, 10, 10], 16)

    def test_fixed_feature_rules_preserve_a_named_order(self):
        """The kept and dropped measurements follow the declared order and carry their reasons."""
        # "area" and "texture" stay; the constant, the gap and the copy of "area" are dropped with reasons.
        self.assertEqual(examples()["feature_selection"]["kept"], ["area", "texture"])
        self.assertEqual(examples()["feature_selection"]["removed"],
                         {"constant": "constant", "missing": "missing reference values", "area_copy": "correlated with area"})

    def test_zca_recovers_identity_covariance_on_its_reference_controls(self):
        """After whitening, the reference controls have identity covariance and the treated example matches the lesson."""
        # The whitening example.
        sample = examples()["zca"]
        # Covariance [[2, 1], [1, 2]] with spreads 3 and 1; whitening turns it into the identity matrix.
        np.testing.assert_allclose(sample["covariance"], [[2, 1], [1, 2]], atol=1e-12)
        np.testing.assert_allclose(sample["eigenvalues"], [3, 1], atol=1e-12)
        np.testing.assert_allclose(sample["whitened_covariance"], np.eye(2), atol=1e-12)
        # The treated profile after whitening.
        np.testing.assert_allclose(sample["treated_output"], [1 + 1/np.sqrt(3), 1/np.sqrt(3) - 1], atol=1e-12)

    def test_regularization_handles_a_collapsed_axis(self):
        """Controls that all lie on one line need a positive regularisation constant before whitening."""
        # Three controls on one straight line: one direction has no spread at all.
        duplicate = [[0, 0], [1, 1], [2, 2]]
        # Without regularisation the function stops with a clear message ...
        with self.assertRaisesRegex(ValueError, "positive regularization"):
            zca_fit(duplicate, 0)
        # ... and with a small positive constant the whitening matrix is finite.
        result = zca_fit(duplicate, .1)
        self.assertTrue(np.isfinite(result[2]).all())


if __name__ == "__main__":
    unittest.main()
