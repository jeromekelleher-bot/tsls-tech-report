import numpy as np
import pytest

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
