import msprime
import numpy as np
import pytest
import tsls

import common
import copying
import schedule


class TestCopying:
    @pytest.fixture
    def panel(self):
        ts = msprime.sim_ancestry(
            5, sequence_length=120, recombination_rate=0.1, random_seed=37
        )
        ts = msprime.sim_mutations(ts, rate=0.02, model="binary", random_seed=84)
        return common.Panel(
            "10",
            ts,
            ts.genotype_matrix()[:, :2].astype(np.int8),
            np.arange(ts.num_sites) % 2 == 0,
            ts.sites_position / 100,
        )

    def test_matched_odds(self, panel):
        index = tsls.Index(panel.ts)
        q = tsls.switch_odds(panel.rho, panel.ts.num_nodes)
        matched = tsls.recombination_probability(q, index.num_tree_nodes)
        h = np.where(panel.typed, panel.truth[:, 0], -1)

        def run(name, rho):
            path = tsls.Viterbi(index, model=name).run(h, rho, panel.mismatch)
            p, _ = tsls.AlleleProbabilities(index, model=name).run(
                h, rho, panel.mismatch
            )
            return path, p

        a, pa = run("all_nodes", panel.rho)
        b, pb = run("tree_nodes", matched)
        np.testing.assert_array_equal(a.parent, b.parent)
        np.testing.assert_array_equal(a.left, b.left)
        np.testing.assert_allclose(pa, pb, atol=1e-10)
        np.testing.assert_allclose(
            panel.switch_probability(3), 1 - (1 - panel.rho) ** 3
        )

    @pytest.mark.parametrize("model", ["tree_nodes", "conserving"])
    def test_departures(self, panel, model):
        ts = panel.ts
        index = tsls.Index(ts)
        active = [set(ts.at(pos).nodes()) for pos in ts.sites_position]
        exits = [
            j * ts.num_nodes + u
            for j in range(1, len(active))
            for u in sorted(active[j - 1] - active[j])
        ]
        assert len(exits) > 0
        np.testing.assert_array_equal(copying.departures(ts), exits)
        total = 0
        for truth in panel.truth.T:
            h = np.where(panel.typed, truth, -1)
            f = tsls.Forward(index, model=model).run(h, panel.rho, panel.mismatch)
            b = tsls.Backward(index, model=model).run(
                h, panel.rho, panel.mismatch, f.normalisation_factor
            )
            prob = f.decode() * b.decode()
            total += sum(prob[k // ts.num_nodes - 1, k % ts.num_nodes] for k in exits)
            path = tsls.Viterbi(index, model=model).run(
                truth, panel.rho, panel.mismatch
            )
            n, forced = copying.changes(ts, path, np.array(exits))
            assert n == np.count_nonzero(np.diff(path.parent))
            assert forced == sum(
                u not in active[ts.sites_position.searchsorted(x)]
                for x, u in zip(path.left[1:], path.parent[:-1], strict=True)
            )
        result = copying.posterior(panel, model, panel.rho)
        assert result["departure_mass"] == pytest.approx(total / 2)

    def test_grid(self, tmp_path):
        jobs = list(schedule.model_jobs(tmp_path))
        assert len({j.name for j in jobs}) == len(jobs) == 102
        assert sum(j.args[1] == "study" for j in jobs) == 34
        assert sum(j.args[1] == "tsls" for j in jobs) == 30
        assert sum(j.args[1] == "posterior" for j in jobs) == 38
