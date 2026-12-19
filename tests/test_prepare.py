import numpy as np
import pytest
import tskit

import prepare


class TestExpansion:
    def test_disjoint_pairs(self):
        order = np.arange(120, dtype=np.int32)
        targets, reference = prepare.select_nodes(order, panel_size=20)
        np.testing.assert_array_equal(reference, order[16:36])
        np.testing.assert_array_equal(targets[:16], order[:16])
        np.testing.assert_array_equal(targets[16:], order[36:])

    @pytest.fixture
    def small(self):
        tables = tskit.TableCollection(10)
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        tables.nodes.add_row(time=1)
        tables.edges.add_row(0, 10, 2, 0)
        tables.edges.add_row(0, 10, 2, 1)
        for i in [1, 2, 3]:
            site = tables.sites.add_row(i, "A")
            tables.mutations.add_row(site, 0, "C")
        return tables.tree_sequence()

    def test_preserve_compatible_recurrence(self, small):
        z = {
            "sites/position": np.arange(4),
            "sites/ancestral_state": np.frombuffer(b"AAAA", dtype="i1"),
            "sites/ancestral_state_offset": np.arange(5),
            "mutations/derived_state": np.frombuffer(b"CCGCACC", dtype="i1"),
            "mutations/derived_state_offset": np.arange(8),
            "mutations/site": np.array([0, 1, 1, 2, 2, 3, 3]),
            "mutations/node": np.array([0, 0, 1, 2, 1, 0, 1], dtype="i4"),
            "mutations/time": np.full(7, tskit.UNKNOWN_TIME),
            "mutations/parent": np.array([-1, -1, -1, -1, 3, -1, -1], dtype="i4"),
        }
        tables = small.dump_tables()
        indices = prepare.select_sites(tables, z, np.arange(4), small)
        np.testing.assert_array_equal(indices, [1, 2])
        np.testing.assert_array_equal(tables.mutations.parent, [-1, 0, -1, -1])
        np.testing.assert_array_equal(
            tables.tree_sequence().genotype_matrix(), [[1, 0], [1, 1]]
        )
