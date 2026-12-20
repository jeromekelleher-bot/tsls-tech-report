import pytest

import draft_data
import matching_summary


class TestDraftMatching:
    @pytest.fixture
    def rows(self):
        rows = []
        for offset, size in [(0, 3), (3, 10)]:
            for engine, seconds in [("tsls", 2), ("tsinfer-0.5.1", 6)]:
                rows.append(
                    {
                        "engine": engine,
                        "job": f"replay/chr2-left-t24-input-wgs-map-nam-mismatch-1e-20-legacy-release-offset-{offset}-queries-{size}",
                        "queries": str(size),
                        "match_s": str(seconds * size),
                        "traceback_mib_mean": str(seconds + offset),
                        "traceback_mib_max": str(seconds + offset + 1),
                        "same_score": str(size),
                        "same_path": "0",
                    }
                )
        return rows

    def test_partial(self, rows):
        first, *others = draft_data.matching_rows(rows[::-1])
        assert first["status"] == "partial"
        assert first["speedup"] == 3
        assert first["tsls_s_per_query"] == 2
        assert first["tsls_traceback_mib_mean"] == pytest.approx((3 * 2 + 10 * 5) / 13)
        assert first["tsinfer_traceback_mib_max"] == 10
        assert first["traceback_ratio"] == pytest.approx(
            (3 * 6 + 10 * 9) / (3 * 2 + 10 * 5)
        )
        assert all(
            r["traceback_ratio"] == r["tsls_traceback_mib_max"] == "" for r in others
        )
        assert first["completed"] == first["same_score"] == 13
        assert all(r["status"] == "pending" and r["speedup"] == "" for r in others)

    def test_unpaired(self, rows):
        with pytest.raises(AssertionError):
            draft_data.matching_rows(rows[:-1])

    def test_missing_prefix(self, rows):
        with pytest.raises(AssertionError):
            draft_data.matching_rows(rows[2:])


class TestDraftCosts:
    def test_export(self):
        times = {
            "100-all-masked/imputation-beagle": {"wall_s": 12, "peak_mib": 25},
            "100-all-masked/export": {"wall_s": 8, "peak_mib": 50},
        }
        quality = {
            "arm": "100",
            "n": "100",
            "rank": "4",
            "pairs": "50",
            "method": "beagle",
            "task": "imputation",
            "sites": "123285",
            "group": "all",
            "stratum": "all",
            "real": "False",
        }
        for field in [
            "rmse",
            "rmse_low",
            "rmse_high",
            "r2",
            "r2_low",
            "r2_high",
            "ser",
            "ser_low",
            "ser_high",
            "hamming",
        ]:
            quality[field] = ""
        (row,) = draft_data.prediction_rows(times, [quality])
        assert row["seconds_per_target"] == 0.2
        assert row["peak_mib"] == 50


class TestMatchingMemory:
    def test_batch(self):
        rows = [{"matcher_bytes": str(mib * 2**20)} for mib in [1, 2, 6]]
        assert matching_summary.batch_memory(rows) == {
            "traceback_mib_mean": 3,
            "traceback_mib_max": 6,
        }

    @pytest.mark.parametrize("rows", [[], [{"matcher_bytes": "-1"}]])
    def test_invalid(self, rows):
        with pytest.raises(ValueError):
            matching_summary.batch_memory(rows)


class TestQuerySpread:
    def test_pool_individual_queries(self):
        rows = [
            {
                "dataset": "chr2-left-t24",
                "input": "masked",
                "map": "nam",
                "mismatch": "1e-08",
                "engine": "tsls",
                "query": str(j),
                "wall_s": str(value),
                "matcher_bytes": str(value * 2**20),
            }
            for j, value in enumerate([1, 2, 3, 10])
        ]
        (row,) = matching_summary.rice_spread(rows[::-1])
        assert row["mismatch"] == "1e-8"
        assert row["queries"] == 4
        for metric in ("s_per_query", "traceback_mib"):
            assert row[metric + "_mean"] == 4
            assert row[metric + "_min"] == 1
            assert row[metric + "_q25"] == 1.75
            assert row[metric + "_median"] == 2.5
            assert row[metric + "_q75"] == 4.75
            assert row[metric + "_max"] == 10
            assert row[metric + "_sd"] == pytest.approx((50 / 3) ** 0.5)
        with pytest.raises(ValueError, match="Missing or repeated"):
            list(matching_summary.rice_spread(rows[1:]))

    def test_constant(self):
        assert matching_summary.distribution([7, 7])["sd"] == 0
        assert matching_summary.distribution([7])["sd"] == ""

    @pytest.mark.parametrize("values", [[], [-1], [float("nan")], [float("inf")]])
    def test_bad_values(self, values):
        with pytest.raises(ValueError):
            matching_summary.distribution(values)
