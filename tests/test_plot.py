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


class TestImprovement:
    @pytest.fixture
    def batch(self):
        return [
            {"engine": engine, "query": str(j), "value": str(scale * (j + 1))}
            for engine, scale in (("tsinfer-0.5.1", 12), ("tsls", 2))
            for j in range(3)
        ]

    def test_sum_and_max(self, batch):
        batch[2]["value"] = "60"
        assert plot.improvement(batch, "value", sum) == 8
        assert plot.improvement(batch, "value", max) == 10

    def test_missing_query(self, batch):
        with pytest.raises(AssertionError):
            plot.improvement(batch[:-1], "value", max)
