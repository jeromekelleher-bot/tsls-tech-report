import msprime
import numpy as np
import pytest
import tsls

import threading_demo as demo


class TestThreading:
    @pytest.fixture
    def ts(self):
        ancestry = msprime.sim_ancestry(
            4, sequence_length=100, recombination_rate=0.1, random_seed=122
        )
        return msprime.sim_mutations(
            ancestry, rate=0.1, model="binary", random_seed=961
        )

    @pytest.mark.parametrize("mode", ["wgs", "prephase", "joint", "stochastic"])
    def test_round_trip(self, ts, mode):
        truth = 1 - ts.genotype_matrix()[:, :2]
        typed = np.arange(ts.num_sites) % 2 == 0
        result = demo.run(ts, truth, typed, 0.1, 0.01, mode, 11)
        assert result["edges"] >= 2
        assert result["discordant"] == 0
        assert result["observed"] + result["hidden"] == ts.num_sites
        if mode in ("prephase", "joint"):
            assert result["hidden"] == (~typed).sum()
            alternative = truth.copy()
            alternative[~typed] = 1 - truth[~typed]
            repeat = demo.run(ts, alternative, typed, 0.1, 0.01, mode, 11)
            for key in ["edges", "mutations"]:
                assert result[key] == repeat[key]
        else:
            assert result["hidden"] == 0

    def test_projection(self, ts):
        index = tsls.Index(ts)
        observations = np.full((2, ts.num_sites), -1, dtype=np.int8)
        model = tsls.Viterbi(index, model="conserving")
        paths = [model.run(h, 0.1, 0.01) for h in observations]
        desired = np.arange(ts.num_sites) % 3
        placed = demo.embed(index, paths, observations, desired)
        calls = placed.ts.genotype_matrix()
        np.testing.assert_array_equal(calls[:, :-2], ts.genotype_matrix())
        np.testing.assert_array_equal(calls[:, -2:].sum(axis=1), desired)

    def test_score(self, ts):
        index = tsls.Index(ts)
        model = tsls.Viterbi(index, model="conserving")
        h = np.zeros(ts.num_sites, dtype=np.int8)
        h[1::3] = -1
        rho = np.linspace(0, 0.2, ts.num_sites)
        path, matrix = model.run_matrix(h, rho, 0.01, seed=7)
        assert demo.score(index, path, h, rho, 0.01) == pytest.approx(
            matrix.log_likelihood
        )
