import numpy as np
import pytest
import tskit

pytest.importorskip("tsinfer_hmm")
import viterbi


class TestReplay:
    @pytest.fixture
    def reference(self):
        tables = tskit.TableCollection(10)
        for t in (3, 2, 0, 0):
            tables.nodes.add_row(time=t)
        for child in (2, 3):
            tables.edges.add_row(0, 10, 1, child)
        for pos in (1, 3, 7):
            site = tables.sites.add_row(pos, "A")
            tables.mutations.add_row(site, 2, "C")
        return tables.tree_sequence()

    @pytest.mark.parametrize("alleles", [None, viterbi.DNA])
    def test_paired(self, reference, alleles):
        queries = np.array([[1, -1, 1], [1, 0, 0]], dtype=np.int8)
        work = viterbi.Workload(reference, queries, alleles, 1e-8, 0.01)
        rows = list(viterbi.replay(work))
        assert [r["switches"] for r in rows] == [0, 0, 1, 1]
        assert all(r["same_score"] and r["errors"] == 0 for r in rows)
        assert all(r["log_score"] == 0 for r in rows[:2])
