import unittest

import numpy as np

from experiments.tip_location import HIDDEN_LENGTH, fit_distance, forecast


class HiddenTipEstimateTest(unittest.TestCase):
    def test_equal_cell_weight_and_physical_range(self):
        self.assertEqual(fit_distance([[1, 1, 1], [9]]), 5)
        self.assertEqual(fit_distance([[-2, -1]]), 0)
        self.assertEqual(fit_distance([[HIDDEN_LENGTH + 1]]), HIDDEN_LENGTH)

    def test_advance_starts_at_cut_and_follows_visible_tangent(self):
        prefix = np.array([[1.0, 5, -4], [1.0, 2, 0]])
        np.testing.assert_allclose(forecast(prefix, 10), [1, -4, 8])
