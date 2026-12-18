import json
from types import SimpleNamespace

import numpy as np
import pytest

import common
import summarise
from common import Panel, contributions


class TestContributions:
    @pytest.fixture
    def panel(self):
        truth = np.array([[0, 1], [1, 0], [1, 0], [0, 0]], dtype=np.int8)
        return Panel(
            "10", None, truth, np.array([True, True, True, False]), np.arange(4)
        )

    def test_reversal(self, panel):
        pred = {"dosage": panel.dosage, "phase": panel.truth[:, 1:]}
        row = contributions(panel, "phasing", pred)[0]
        assert row["switches"] == 0
        assert row["links"] == 2
        assert row["hidden"] == 0

    def test_errors(self, panel):
        pred = {"dosage": np.ones((4, 1)), "phase": np.zeros((4, 1))}
        row = contributions(panel, "joint", pred)[0]
        assert row["switches"] == 1
        assert row["sse"] == row["hidden"] == 1

    def test_real_missing(self, panel):
        panel.observed = np.array([[1], [-1], [0], [-1]])
        pred = {"dosage": panel.dosage, "phase": panel.truth[:, 1:]}
        row = contributions(panel, "joint", pred)[0]
        assert row["links"] == 0
        assert row["hidden"] == 1


class TestSensitivity:
    def test_no_links_in_subset(self, tmp_path, monkeypatch):
        panel = Panel(
            "rice",
            SimpleNamespace(num_samples=10, num_sites=3),
            np.array([[0, 1, 0, 0], [1, 0, 1, 1], [0, 0, 0, 0]]),
            np.array([True, True, False]),
            np.arange(3),
            observed=np.array([[1, 0], [1, -1], [-1, -1]]),
        )
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(common, "load", lambda *args: panel)
        root = tmp_path / "data" / "rice"
        root.mkdir(parents=True)
        meta = {"paired": ["a", "b"], "paired_neighbours": {"a": ["x"], "b": []}}
        (root / "panel.json").write_text(json.dumps(meta))
        key = {
            "arm": "rice",
            "pairs": 2,
            "real": True,
            "sites": 3,
            "rank": 4,
            "seed": 2026,
        }
        (tmp_path / "manifest.json").write_text(
            json.dumps({"key": key, "commit": "test"})
        )
        (tmp_path / "joint.json").write_text('{"wall_s":1,"peak_mib":10}')
        folder = tmp_path / "joint"
        folder.mkdir()
        (folder / "metrics.json").write_text("{}")
        np.savez(
            folder / "predictions.npz", dosage=panel.dosage, phase=panel.truth[:, ::2]
        )
        rows, _, _ = summarise.collect(tmp_path)
        all_pairs, subset = rows
        assert all_pairs["ser_pct"] == 0
        assert subset["links"] == 0
        assert "ser_pct" not in subset
        assert subset["missing"] == 1
        assert subset["observed"] == 1
