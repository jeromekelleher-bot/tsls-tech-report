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

    @pytest.mark.parametrize("release", [False, True])
    @pytest.mark.parametrize("alleles", [None, viterbi.DNA])
    def test_map(self, reference, release, alleles):
        if release:
            pytest.importorskip("_tsinfer")
        queries = np.array([[1, 0, 0]], dtype=np.int8)
        rates = np.array([0, 0.01, 0.1])
        work = viterbi.Workload(reference, queries, alleles, 1e-8, rates)
        rows = list(viterbi.replay(work, release))
        assert rows[0]["same_score"]
        odds = rates[1] if alleles else rates[1] / (4 * (1 - rates[1]) + rates[1])
        assert rows[0]["log_score"] == pytest.approx(np.log(odds))

    def test_strata(self):
        calls = np.tri(12, 12, dtype=np.int8)
        ancestral = np.zeros(12)
        order = viterbi.stratify(calls, ancestral, 9)
        np.testing.assert_array_equal(order[:3], viterbi.stratify(calls, ancestral, 3))
        np.testing.assert_array_equal(order // 4, np.tile(np.arange(3), 3))

    def test_mosaics(self):
        calls = np.arange(24).reshape(6, 4)
        np.testing.assert_array_equal(
            viterbi.mosaics(calls), [[0, 1, 10, 11], [12, 13, 22, 23]]
        )

    def test_hdra_orientation(self, reference, monkeypatch, tmp_path):
        calls = viterbi.rice.Queries(
            pos=reference.sites_position,
            alleles=np.array([["C", "A"], ["A", "C"], ["A", "C"]]),
            truth=np.empty((3, 0), dtype=np.int8),
            typed=np.ones(3, dtype=bool),
            names=["target"],
            observed=np.array([[0], [1], [-1]], dtype=np.int8),
        )
        monkeypatch.setattr(viterbi, "hdra", lambda *args: calls)
        work = viterbi.rice_queries(tmp_path, "chr2-left-t24", reference, 1, "hdra")
        np.testing.assert_array_equal(work.queries, [[1, -1, -1]])
        np.testing.assert_array_equal(work.heterozygotes, [1])

    def test_rice_homologues(self, reference, monkeypatch, tmp_path):
        calls = viterbi.rice.Queries(
            pos=reference.sites_position,
            alleles=np.array([["A", "C"]] * 3),
            truth=np.array([[0, 1, 1, 0], [1, 1, 0, 0], [0, 0, 1, 1]]),
            typed=np.array([True, False, True]),
            names=["A", "B"],
            observed=None,
        )

        def select(arm, *, n, paired, **kwargs):
            assert n == 2 and paired
            return calls

        monkeypatch.setattr(viterbi.rice, "queries", select)
        for kind in ("wgs", "masked"):
            work = viterbi.rice_queries(tmp_path, "chr2-left-t24", reference, 3, kind)
            expected = calls.truth[:, :3].T.copy()
            if kind == "masked":
                expected[:, 1] = -1
            np.testing.assert_array_equal(work.queries, expected)
