import numpy as np
import pytest
import tskit

import common
import diagnostics


class TestDiagnostics:
    @pytest.fixture
    def panel(self):
        tables = tskit.TableCollection(30_000_000)
        for _ in range(2):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        tables.nodes.add_row(time=1)
        for left, right in [(0, 25_600_000), (29_400_000, 30_000_000)]:
            for child in range(2):
                tables.edges.add_row(left, right, 2, child)
        for pos in [25_599_998, 25_599_999, 29_400_001, 29_400_002, 29_400_003]:
            site = tables.sites.add_row(pos, "0")
            for child in range(2):
                tables.mutations.add_row(site, child, "1")
        tables.sort()
        return common.Panel(
            "2",
            tables.tree_sequence(),
            np.tile([0, 1], (5, 1)),
            np.array([True, False, True, True, True]),
            np.zeros(5),
        )

    def test_shared_ancestor(self, panel):
        assert diagnostics.mutation_children(panel.ts) == 2

    @pytest.mark.parametrize("invert", [True, False])
    def test_gap(self, panel, invert):
        phase = np.array([[0, 0, 1, 1, 1]]).T ^ invert
        score = {"switches": 1, "phase_hets": 4, "hamming": 0.25}
        assert diagnostics.gap_counts(panel, "joint", phase, score) == (1, 1, 1, 1)
        phase[-1] ^= 1
        score = {"switches": 2, "phase_hets": 5, "hamming": 0.4}
        assert diagnostics.gap_counts(panel, "phasing", phase, score) == (1, 0, 0, 2)
