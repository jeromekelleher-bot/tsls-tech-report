from types import SimpleNamespace

import numpy as np
import pytest

import quality


class TestQuality:
    @pytest.fixture
    def panel(self):
        return SimpleNamespace(
            truth=np.array([[0, 1, 1, 1], [0, 0, 0, 1], [0, 0, 0, 0], [1, 1, 1, 1]]),
            typed=np.zeros(4, dtype=bool),
            ts=SimpleNamespace(sites_position=np.arange(4) * 10),
            observed=None,
        )

    def test_perfect(self, panel, monkeypatch):
        monkeypatch.setattr(quality, "BLOCK", 1)
        p = panel.truth
        pred = {"dosage": p[:, ::2] + p[:, 1::2], "probabilities": p}
        frequencies = np.array([0.0001, 0.002, 0.04, 0.5])
        rows = quality.scores(panel, "imputation", pred, frequencies, pred)
        row = rows[0]
        assert row["evaluated_sites"] == 2
        for key in [
            "site_r2",
            "r2",
            "concordance",
            "minor_sensitivity",
            "het_concordance",
            "iqs",
        ]:
            assert row[key] == 1
        for key in ["rmse", "mae", "brier", "ece", "delta_rmse_low", "delta_mae_high"]:
            assert row[key] == 0
        assert [r["n_sites"] for r in rows] == [4, 1, 1, 1, 1]
        assert "site_r2" not in rows[-1]

    def test_phase(self, panel):
        panel.truth[:] = [0, 1, 1, 0]
        pred = {"phase": np.array([[1, 1], [0, 1], [1, 1], [0, 1]])}
        rows = quality.scores(panel, "phasing", pred, np.array([0.1, 0.2, 0.001, 0.02]))
        row = rows[0]
        assert row["perfect"] == 1
        assert row["phase_samples"] == 2
        assert row["ser"] == 0.5
        assert row["flips"] == 1
        assert row["isolated_switches"] == 1
        assert row["mean_switch_bp"] == 10
        assert row["hamming"] == 0.25
        assert sum(r["links"] for r in rows[1:]) == 6
        assert sum(r["switches"] for r in rows[1:]) == 3

    def test_joint(self, panel):
        panel.typed[:2] = True
        pred = {
            "dosage": np.ones((4, 2)),
            "phase": np.zeros((4, 2)),
            "gp": np.tile([0.25, 0.5, 0.25], (4, 2, 1)),
        }
        row = quality.scores(panel, "joint", pred, None)[0]
        assert row["calls"] == 4
        assert row["links"] == 0
        assert "ser" not in row
        assert row["rmse"] == 1
        assert row["brier"] == 0.875
        assert row["ece"] == 0.5
        assert row["iqs"] == 0
        assert row["phase_samples"] == 0

    def test_paired_four_target_comparison(self, panel):
        # Four diploids, one typed link each, two hidden markers. Compute
        # direct reference estimates from the unaggregated observations.
        panel.typed[:2] = True
        panel.truth = np.array(
            [
                [0, 1, 1, 0, 0, 1, 1, 0],
                [0, 1, 0, 1, 1, 0, 0, 1],
                [0, 0, 0, 1, 1, 1, 0, 0],
                [1, 1, 1, 1, 1, 0, 1, 0],
            ]
        )
        y = panel.truth[:, ::2] + panel.truth[:, 1::2]
        exact = {"phase": panel.truth[:, ::2], "dosage": y}
        x = y.astype(float)
        x[2:] = [[0.1, 0.6, 1.8, 0.3], [1.5, 1.6, 1.2, 1.1]]
        left = exact["phase"].copy()
        left[1, 2] ^= 1
        pred = {"phase": left, "dosage": x}
        row = quality.scores(panel, "joint", pred, None, exact)[0]
        xc = x[2:] - x[2:].mean(axis=1, keepdims=True)
        yc = y[2:] - y[2:].mean(axis=1, keepdims=True)
        assert row["r2"] == pytest.approx(
            np.corrcoef(xc.ravel(), yc.ravel())[0, 1] ** 2
        )
        assert row["delta_ser"] == 0.25
        draws = np.random.default_rng(2026).integers(4, size=(10000, 4))
        error = (x - y)[2:, draws]
        rmse = np.sqrt((error**2).mean(axis=(0, 2)))
        assert row["delta_rmse_low"] == pytest.approx(np.percentile(rmse, 2.5))
        assert row["delta_rmse_high"] == pytest.approx(np.percentile(rmse, 97.5))
