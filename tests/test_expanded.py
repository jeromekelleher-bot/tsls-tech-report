import json
from dataclasses import replace

import numpy as np
import pytest
import tskit
from click.testing import CliRunner

import expanded
import rice


class TestExpanded:
    @pytest.fixture
    def panel(self, tmp_path, monkeypatch):
        tables = tskit.TableCollection(1000)
        for _ in range(10):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        root = tables.nodes.add_row(time=1)
        for child in range(root):
            tables.edges.add_row(0, 1000, root, child)
        for j in range(10):
            site = tables.sites.add_row(j + 1, "C")
            tables.mutations.add_row(site, j, "T")
        ts = tables.tree_sequence()
        ts.dump(tmp_path / "10.trees")
        indices = np.array([0, 2, 3, 5, 7, 9])
        np.savez(
            tmp_path / "test100.npz",
            indices=indices,
            truth=ts.genotype_matrix()[indices, :4].astype(np.int8),
            typed=indices % 2 == 0,
            cm=indices / 100,
            pos=indices + 1,
        )
        monkeypatch.setattr(expanded, "CANADA", tmp_path)
        return expanded.canadian("10", None, 2)

    @pytest.mark.parametrize("task", expanded.TASKS)
    def test_solve(self, panel, tmp_path, task):
        args = [
            "10",
            str(tmp_path),
            "--key",
            "test",
            "--task",
            task,
            "--pairs",
            "2",
            "--sites",
            "5",
        ]
        runner = CliRunner()
        result = runner.invoke(expanded.main, ["tsls", *args], catch_exceptions=False)
        assert result.exit_code == 0
        meta = json.loads((tmp_path / f"{task}-tsls.json").read_text())
        assert meta["sites"] == 5
        assert meta["model"] == "conserving"
        if task != "viterbi":
            result = runner.invoke(
                expanded.main,
                ["score", *args, "--method", "tsls"],
                catch_exceptions=False,
            )
            assert result.exit_code == 0
            rows = json.loads((tmp_path / f"{task}-scores.json").read_text())
            assert rows[0]["n_sites"] == 5
            assert rows[0]["pairs"] == 2

    def test_subset(self, panel, monkeypatch, tmp_path):
        monkeypatch.setattr(rice, "ROOT", tmp_path)
        (tmp_path / "panel.json").write_text(
            json.dumps(
                {"paired": ["A", "B"], "paired_neighbours": {"A": ["z"], "B": []}}
            )
        )
        real = replace(panel, arm="rice", observed=panel.dosage)
        pred = {"tsls": {"dosage": panel.dosage, "gp": np.eye(3)[panel.dosage]}}
        groups = list(expanded.groups(real, pred))
        label, sub, results = groups[1]
        assert label == "unrelated"
        np.testing.assert_array_equal(sub.truth, panel.truth[:, 2:])
        np.testing.assert_array_equal(results["tsls"]["gp"], pred["tsls"]["gp"][:, 1:])

    def test_export(self, panel, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / "data/canadian").mkdir(parents=True)
        (tmp_path / "data/canadian/chr.map").write_text("20 0 0 1\n")
        target = tmp_path / "output"
        target.mkdir()
        expanded.export(panel, target)
        for name in ("ref", "imputation", "joint", "phasing"):
            assert (target / f"{name}.vcf").exists()

    def test_synthetic_and_real_use_same_order(self, panel, tmp_path, monkeypatch):
        monkeypatch.setattr(rice, "ROOT", tmp_path)
        (tmp_path / "panel.json").write_text(
            json.dumps(
                {"paired": ["A", "B"], "paired_neighbours": {"A": ["x"], "B": []}}
            )
        )
        q = rice.Queries(
            panel.ts.sites_position,
            None,
            panel.truth,
            panel.typed,
            ["A", "B"],
            np.full_like(panel.dosage, -1),
        )

        def cached(*args, **kwargs):
            assert kwargs["paired"] is True
            return q

        monkeypatch.setattr(rice, "cached_queries", cached)
        synthetic, measured = [
            expanded.rice_panel("rice", None, 2, real, "test", solve=False)
            for real in (False, True)
        ]
        np.testing.assert_array_equal(synthetic.truth, measured.truth)
        np.testing.assert_array_equal(synthetic.calls("joint"), panel.calls("joint"))
        assert (measured.calls("joint") == -1).all()
        _, sub, results = list(
            expanded.groups(synthetic, {"tsls": {"probabilities": panel.truth}})
        )[1]
        assert sub.observed is None
        np.testing.assert_array_equal(
            results["tsls"]["probabilities"], panel.truth[:, 2:]
        )
        q.names.reverse()
        with pytest.raises(ValueError, match="panel order"):
            expanded.rice_panel("rice", None, 2, False, "test", solve=False)

    def test_paired_contrast(self, panel, tmp_path, monkeypatch):
        monkeypatch.setattr(rice, "ROOT", tmp_path)
        (tmp_path / "panel.json").write_text(
            json.dumps(
                {"paired": ["A", "B"], "paired_neighbours": {"A": ["x"], "B": []}}
            )
        )
        observed = panel.calls("joint")
        observed[:, 0] = -1
        real = replace(panel, arm="rice", observed=observed)

        def read(cohort, task, folder, method):
            dosage = cohort.dosage.copy()
            if cohort.observed is not None:
                dosage[~panel.typed, 0] += 1
            return {method: {"dosage": dosage, "phase": panel.truth[:, ::2]}}

        monkeypatch.setattr(expanded, "read_predictions", read)
        folder = tmp_path / "rice-hdra"
        folder.mkdir()
        expanded.contrast(real, folder, None, {})
        rows = json.loads((folder / "contrasts.json").read_text())
        assert len(rows) == 4
        for row in rows:
            expected = 0 if row["group"] == "unrelated" else 0.5
            assert row["delta_mae"] == pytest.approx(expected)

    def test_model_cell(self, panel, tmp_path):
        runner = CliRunner()
        baseline = tmp_path / "10-all-masked"
        cell = tmp_path / "10-all-masked-tree_nodes-rate0.3"
        args = ["--key", "test", "--task", "imputation", "--pairs", "2"]
        result = runner.invoke(
            expanded.main, ["tsls", "10", str(baseline), *args], catch_exceptions=False
        )
        assert result.exit_code == 0
        (baseline / "imputation-tsls.done").touch()
        result = runner.invoke(
            expanded.main,
            [
                "study",
                "10",
                str(cell),
                *args,
                "--model",
                "tree_nodes",
                "--rate",
                "0.3",
                "--baseline",
                str(tmp_path),
            ],
            catch_exceptions=False,
        )
        assert result.exit_code == 0
        rows = json.loads((cell / "imputation-study.json").read_text())
        assert len(rows) == 5
        assert rows[0]["model"] == "tree_nodes" and rows[0]["rate"] == 0.3
        assert not rows[0]["reused"]
        assert rows[0]["rmse"] >= 0

    def test_paired_model_scores(self, panel, tmp_path, monkeypatch):
        panel = replace(panel, arm="rice")
        folder = tmp_path / "rice-all-masked"
        folder.mkdir()
        (folder / "imputation-tsls.done").touch()
        base = dict(
            arm="rice", n=10, sites=6, pairs=2, rank=4, real=False, task="imputation"
        )
        expanded.save_json(
            folder / "imputation-tsls.json", {**base, "model": "tree_nodes"}
        )
        truth = panel.truth.astype(float)
        np.savez(
            folder / "imputation-tsls.npz",
            probabilities=1 - truth,
            dosage=2 - panel.dosage,
        )
        monkeypatch.setattr(
            expanded,
            "predict",
            lambda *args, **kwargs: dict(probabilities=truth, dosage=panel.dosage),
        )
        monkeypatch.setattr(expanded, "frequencies", lambda *args: np.full(6, 0.2))
        monkeypatch.setattr(expanded, "groups", lambda p, r: [("all", p, r)])
        expanded.model_scores(
            panel,
            tmp_path,
            {**base, "model": "conserving", "rate": 1},
            "test",
            None,
            tmp_path,
        )
        row = json.loads((tmp_path / "imputation-study.json").read_text())[0]
        assert row["delta_rmse"] < 0
        assert row["delta_rmse_high"] <= 0
        assert row["comparator"] == "tree_nodes"
