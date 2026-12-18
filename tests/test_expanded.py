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
        real = replace(panel, observed=panel.dosage)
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
