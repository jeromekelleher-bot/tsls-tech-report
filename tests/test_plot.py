import click
import matplotlib.pyplot as plt
import numpy as np
import pytest

import plot


class TestFigureLimits:
    @pytest.mark.parametrize("low,high", [(0, 0.5), (0.01, 1.1)])
    def test_switch_interval_outside_log_scale(self, low, high):
        fig, ax = plt.subplots()
        try:
            ax.set_yscale("log")
            ax.fill_between([100, 1000], [0.01, low], [0.5, high])
            with pytest.raises(ValueError, match="outside the plot limits"):
                plot.set_checked_ylim(ax, 0.0003, 1)
        finally:
            plt.close(fig)

    def test_error_bar_above_linear_scale(self):
        fig, ax = plt.subplots()
        try:
            ax.errorbar([1], [0.11], yerr=[0.02])
            with pytest.raises(ValueError, match="outside the plot limits"):
                plot.set_checked_ylim(ax, 0, 0.12)
        finally:
            plt.close(fig)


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
        for method, group in plot.by_maf(rows, arm, task, plot.RICE_SITES[arm]).items():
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
                assert {r["n"] for r in group} == {"100000"}
                assert sum(int(r["n_sites"]) for r in group) == 123_285


class TestWholeArmPredictions:
    @pytest.mark.parametrize("task", ["imputation", "phasing", "joint"])
    @pytest.mark.parametrize("change", ["missing", "duplicate", "interval"])
    def test_reject_incomplete_or_ambiguous_grid(self, task, change):
        source = "rice" if task == "imputation" else f"rice-{task}"
        rows = plot.load("quality", source)
        cells = plot.rice_prediction_cells(rows, task)
        assert len(cells) == (16 if task == "joint" else 8)
        real = "True" if task == "joint" else "False"
        row = cells[plot.RICE_ARMS[0], "beagle", real]
        if change == "missing":
            rows.remove(row)
        elif change == "duplicate":
            rows.append(row)
        else:
            row["sites"] = "100000"
        with pytest.raises(click.ClickException, match="whole-arm"):
            plot.rice_prediction_cells(rows, task)
