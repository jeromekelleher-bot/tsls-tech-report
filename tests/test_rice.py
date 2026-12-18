import io

import numpy as np
import pytest

import rice


class TestRice:
    @pytest.fixture
    def matrix(self):
        return io.BytesIO(
            b"ID_REF,A,Signal,B,Signal\nx,AA,1,NoCall,2\ny,BB,2,AB,1\nz,AA,3,AB,3\n"
        )

    def test_alignment(self, matrix):
        calls = rice.read_array(matrix, ["B", "A"], {b"x": 2, b"y": 0}, 3)
        np.testing.assert_array_equal(calls, [[1, 2], [-1, -1], [-1, 0]])

    def test_disagreeing_assays(self, matrix):
        calls = rice.read_array(matrix, ["A", "B"], {b"y": 0, b"z": 0}, 1)
        np.testing.assert_array_equal(calls, [[-1, 1]])

    def test_missing_assay(self, matrix):
        with pytest.raises(ValueError, match="Incomplete"):
            rice.read_array(matrix, ["A"], {b"missing": 0}, 1)

    def test_neighbours(self):
        markers = np.array([[0, 1], [0, 1], [2, 2]])
        panel = rice.choose(["A1", "A2", "A3"], ["A1"], markers, count=1)
        assert panel["masked"] == ["A3"]
        assert panel["paired_neighbours"] == {"A1": ["A2"]}

    def test_site_filter(self):
        pos = np.array([3, 5, 5, 6, 9, 10])
        alleles = np.array([["G", "A"]] * len(pos))
        ancestral = np.array(list("GAANAG"))
        rows = rice.eligible_rows(pos, alleles, ancestral, [(3, 10)])
        np.testing.assert_array_equal(rows, [0, 4])

    def test_cached_queries(self, tmp_path, monkeypatch):
        calls = []

        def select(arm, n, stop, paired, root):
            calls.append(arm)
            return rice.Queries(
                np.array([55]),
                np.array([["T", "C"]]),
                np.array([[1, 0]]),
                np.array([True]),
                ["a"],
                np.array([[1]]),
            )

        monkeypatch.setattr(rice, "queries", select)
        for key in ("first", "first", "second"):
            q = rice.cached_queries("chr2", n=1, cache_key=key, root=tmp_path)
            assert rice.site_index(q).num_sites == 1
            np.testing.assert_array_equal(q.truth, [[1, 0]])
            assert q.names == ["a"]
        assert calls == ["chr2", "chr2"]
