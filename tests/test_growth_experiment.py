"""Checks that held-out tips affect growth scores only after prediction."""

import unittest

import numpy as np

from experiments.growth import observed_plane, predict, samples, score
from remod import parse_swc
from swc_parser import spatial_dimension_from_points


class GrowthExperimentTest(unittest.TestCase):
    def test_hidden_out_of_plane_tip_cannot_change_forecast(self):
        # The same visible fork and terminal prefix admit two 15 µm continuations.
        prefix = "1 1 0 0 0 2 -1\n2 3 0 8 0 1 1\n3 3 5 0 0 1 1\n4 3 10 0 0 1 3\n"
        forecasts = []
        errors = []
        ranks = []
        for hidden in ("5 3 25 0 0 1 4\n", "5 3 10 0 15 1 4\n"):
            tree = parse_swc(prefix + hidden)
            ranks.append(spatial_dimension_from_points([n.point for n in tree.nodes], tree.root.point)[0])
            branch = next(b for b in tree.branches if b.id == 3)
            path = samples(tree, branch)
            plane = observed_plane(tree, path)
            self.assertEqual(plane, (0.0, 0.0, 1.0))
            forecast = predict("fixed", path.points[:2], path.radii[1], tree.root.point,
                               plane, {}, [], "test", branch.id, 0)
            self.assertTrue(forecast["complete"])
            forecasts.append(forecast["points"])
            errors.append(score(forecast, path, tree.root.point)["tip_error_um"])
        self.assertEqual(ranks, [2, 3])
        np.testing.assert_array_equal(forecasts[0], forecasts[1])
        self.assertLess(errors[0], errors[1])
