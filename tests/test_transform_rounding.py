"""Ordinary endpoint rounding on an oblique edge from CA3 cell 960824c."""

from math import dist
from unittest import TestCase

from remod import parse_swc, trim_terminal


class EndpointRoundingTests(TestCase):
    def test_terminal_cut_preserves_the_requested_arclength(self):
        morphology = parse_swc("1 1 130 -440.65 -116.1 0.71 -1\n2 4 131.09 -442.6 -118.43 0.535 1\n")
        length = dist(morphology.root.point, morphology.node(2).point)
        fraction = 0.008980730457981645
        edited = trim_terminal(morphology, 2, fraction=fraction)
        removed = dist(edited.node(2).point, morphology.node(2).point)
        self.assertAlmostEqual(removed, length * fraction, delta=length * fraction * 1e-12)
