import click
import matplotlib.pyplot as plt
import numpy as np
import pytest

import plot


class TestByMaf:
    @pytest.fixture
    def rows(self):
        return [
            {
                "arm": "a",
                "task": "imputation",
                "sites": "10",
                "rank": "4",
                "pairs": "50",
                "group": "all",
                "real": "False",
                "method": method,
                "stratum": stratum,
                "r2": "0.5",
                "r2_low": "0.4",
                "r2_high": "0.6",
            }
            for method in plot.COLOURS
            for stratum in reversed(["all", *plot.STRATA])
        ]

    def test_order(self, rows):
        groups = plot.by_maf(rows, "a", "imputation", 10)
        assert list(groups) == list(plot.COLOURS)
        for method, group in groups.items():
            assert [r["stratum"] for r in group] == list(plot.STRATA)
            assert {r["method"] for r in group} == {method}

    @pytest.mark.parametrize(
        ["key", "value"],
        [
            ("arm", "b"),
            ("task", "joint"),
            ("sites", "9"),
            ("rank", "2"),
            ("pairs", "41"),
            ("group", "unrelated"),
            ("real", "True"),
        ],
    )
    def test_incompatible_cell(self, rows, key, value):
        rows[0][key] = value
        with pytest.raises(click.ClickException, match="Missing"):
            plot.by_maf(rows, "a", "imputation", 10)

    def test_duplicate_cell(self, rows):
        with pytest.raises(click.ClickException, match="Duplicate"):
            plot.by_maf(rows + rows[:1], "a", "imputation", 10)

    def test_empty_stratum(self, rows):
        for row in rows:
            if row["stratum"] == "<0.001":
                row.update(r2="", r2_low="", r2_high="")
        groups = plot.by_maf(rows, "a", "imputation", 10)
        y = plot.values(groups["tsls"], "r2", 100)
        np.testing.assert_array_equal(y, [np.nan, 50, 50, 50])
        fig, ax = plt.subplots()
        plot.maf_panel(ax, groups, "r2")
        assert [t.get_text() for t in ax.texts] == ["NA"]
        plt.close(fig)


class TestCommittedStrata:
    @pytest.mark.parametrize("arm", plot.RICE_ARMS)
    @pytest.mark.parametrize(
        ["figure", "task", "total"],
        [("rice", "imputation", "calls"), ("rice-phasing", "phasing", "links")],
    )
    def test_strata_sum_to_pooled(self, arm, figure, task, total):
        rows = plot.load("quality", figure)
        for method, group in plot.by_maf(rows, arm, task, 100_000).items():
            (pooled,) = [
                r
                for r in rows
                if r["arm"] == arm
                and r["method"] == method
                and r["stratum"] == r["group"] == "all"
            ]
            assert sum(int(r[total]) for r in group) == int(pooled[total])

    def test_tables(self, tmp_path, monkeypatch):
        monkeypatch.setattr(plot, "OUTPUT", tmp_path)
        plot.maf_tables()
        for name, num_sections, num_columns in [("human", 2, 10), ("rice", 4, 13)]:
            lines = (tmp_path / f"maf-{name}-rows.tex").read_text().splitlines()
            rows = [line for line in lines if "&" in line]
            assert len(rows) == num_sections * len(plot.STRATA)
            assert {row.count("&") + 1 for row in rows} == {num_columns}

    def test_simulated(self):
        for groups in plot.simulated_strata():
            for group in groups.values():
                assert sum(int(r["n_sites"]) for r in group) == 123_285


class TestRiceBatches:
    def row(self, offset, queries, match_s, *, engine="tsls", job=None):
        if job is None:
            job = (
                "replay/chr2-right-t40-input-wgs-map-nam-mismatch-1e-20"
                f"-legacy-release-offset-{offset}-queries-{queries}"
            )
        return {
            "job": job,
            "engine": engine,
            "match_s": str(match_s),
            "traceback_mib_mean": "5",
            "traceback_mib_min": "4",
            "traceback_mib_max": "7",
            "s_per_query_min": "1",
            "s_per_query_max": "8",
        }

    def test_query_order_and_means(self, monkeypatch):
        rows = [
            self.row(12, 10, 50),
            self.row(3, 9, 18),
            self.row(0, 3, 3, engine="tsinfer-0.5.1"),
            self.row(0, 1, 1, job="replay/sc2ts-input-wgs-penalty-2"),
        ]
        monkeypatch.setattr(plot, "load", lambda *_: rows)
        batches = plot.rice_batches()
        condition = ("2R", "wgs", "nam", "1e-20")
        assert set(batches) == {(*condition, "tsls"), (*condition, "tsinfer-0.5.1")}
        tsls = batches[*condition, "tsls"]
        assert [b["offset"] for b in tsls] == [3, 12]
        assert [b["s_per_query"] for b in tsls] == [2, 5]
        assert tsls[0]["traceback_mib_min"] == 4
        assert tsls[1]["s_per_query_max"] == 8
