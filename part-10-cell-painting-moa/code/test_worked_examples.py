"""test_worked_examples.py (Video 10) - checks every small calculation of worked_examples.py.

Each test repeats a calculation with hand-picked numbers and compares it with the code:
  test_control_scale_and_direction                          MAD score, repeat average and cosine
  test_mahalanobis_reverses_order_and_whitening_agrees      control-spread distance and its whitening twin
  test_average_linkage_and_fuzzy_union                      the tiny clustering distances and the fuzzy union

What you need: Python 3.11 or newer and numpy.
Run it: python -m unittest -v test_worked_examples      (every test should print "ok")
"""

# unittest is the test runner that ships with Python.
import unittest

import numpy as np

# The functions under test.
from worked_examples import cosine, worked_examples


class WorkedExamplesTest(unittest.TestCase):
    """Compare the lesson's hand calculations with worked_examples.py."""
    def test_control_scale_and_direction(self):
        """Both the robust control example and the pairwise projections have exact small results."""
        output = worked_examples()
        # MAD example: (16 - 10) / 2 = 3, and with the 1.4826 scaling 2.02.
        self.assertEqual(output['mad']['score'], 3)
        self.assertAlmostEqual(output['mad']['scaled_score'], 2.02347, places=4)
        # Repeat wells 1, 2 and 9 average to 4.
        self.assertEqual(output['well_aggregation']['mean'], 4)
        # A and B point the same way: dot product 50, cosine 1. A and C meet at a right angle: cosine 0.
        self.assertEqual(output['cosine']['ab_dot'], 50)
        self.assertEqual(output['cosine']['ab'], 1)
        self.assertEqual(output['cosine']['ac'], 0)
        # A profile of length zero is rejected with a ValueError.
        with self.assertRaises(ValueError):
            cosine(np.array([0, 0]), np.array([4, -3]))

    def test_mahalanobis_reverses_order_and_whitening_agrees(self):
        """The control covariance reverses the diagonal example and resolves a tilted pair."""
        result = worked_examples()['mahalanobis']
        # Ordinary lengths 4 and 2 become 1 and 2 once the control spread is used: the order reverses.
        self.assertEqual(result['diagonal_ordinary'], [4, 2])
        self.assertEqual(result['diagonal_adjusted'], [1, 2])
        # The tilted example agrees with its whitened version.
        np.testing.assert_allclose(result['tilted_adjusted'], [np.sqrt(8/3), np.sqrt(8)])
        np.testing.assert_allclose(result['tilted_whitened_lengths'], result['tilted_adjusted'])

    def test_average_linkage_and_fuzzy_union(self):
        """The tiny clustering and fuzzy membership examples preserve their stated values."""
        output = worked_examples()
        # Average-linkage distances 0.2 (A and B to D) and 1.2 (that group to C); the fuzzy union is 0.9.
        self.assertAlmostEqual(output['heatmap']['ab_to_d_average_distance'], 0.2)
        self.assertAlmostEqual(output['heatmap']['abd_to_c_average_distance'], 1.2)
        self.assertAlmostEqual(output['umap']['fuzzy_union'], 0.9)


if __name__ == '__main__':
    unittest.main()
