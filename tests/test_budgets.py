import csv

import click.testing
import numpy as np
import pytest
import tskit
import zarr

pytest.importorskip("tsinfer_hmm")
import budgets
import viterbi


@pytest.fixture
def reference():
    """Two donor lineages below the root, with five sites each."""
    tables = tskit.TableCollection(100)
    tables.nodes.metadata_schema = tskit.MetadataSchema(
        {
            "codec": "struct",
            "type": "object",
            "properties": {"sample_id": {"type": "string", "binaryFormat": "8s"}},
            "required": ["sample_id"],
            "additionalProperties": False,
        }
    )
    for name, t in [("", 400), ("", 300), ("a", 0), ("b", 10), ("c", 200)]:
        flags = tskit.NODE_IS_SAMPLE if name else 0
        tables.nodes.add_row(flags, time=t, metadata={"sample_id": name})
    for child in (2, 3, 4):
        tables.edges.add_row(0, 100, 1, child)
    for j in range(10):
        site = tables.sites.add_row(5 + 10 * j, "A")
        tables.mutations.add_row(site, 2 if j < 5 else 3, "C")
    tables.sort()
    return tables.tree_sequence()


class TestSelection:
    def test_recent_samples(self, reference):
        assert budgets.recent_samples(reference).tolist() == [2, 3]
        assert budgets.recent_samples(reference, 5).tolist() == [2]

    def test_sample_ids(self, reference):
        ids = budgets.sample_ids(reference, np.array([4, 2]))
        assert ids.tolist() == [b"c", b"a"]

    def test_rejects_calls_unlike_the_arg(self, reference):
        stored = reference.genotype_matrix(alleles=viterbi.DNA).T.astype(np.int8)
        calls = dict(zip(reference.samples().tolist(), stored, strict=True))
        calls[2][0] = 3
        calls[3][0] = -1

        def read(nodes):
            return np.array([calls[u] for u in nodes.tolist()])

        nodes, h, rejected = budgets.select(reference, np.array([2, 3, 4]), 2, read)
        assert nodes.tolist() == [3, 4]
        assert rejected == 1
        np.testing.assert_array_equal(h, [calls[3], calls[4]])
        with pytest.raises(ValueError, match="Only 2 of 3"):
            budgets.select(reference, np.array([2, 3, 4]), 3, read)

    def test_read_alignment(self, tmp_path):
        path = tmp_path / "alignment.vcz.zip"
        genotypes = np.arange(20, dtype=np.int8).reshape(4, 5) % 7 - 1
        with zarr.storage.ZipStore(path, mode="w") as store:
            root = zarr.create_group(store)
            root.create_array("variant_position", data=np.array([1, 2, 3, 4]))
            alleles = np.tile(np.array(list("ACGT-N"), dtype="U1"), (4, 1))
            root.create_array("variant_allele", data=alleles)
            names = np.array(list("vwxyz"), dtype="U8")
            root.create_array("sample_id", data=names)
            root.create_array("call_genotype", data=genotypes[:, :, None])
        ids = np.array([b"y", b"v"], dtype="S8")
        calls = budgets.read_alignment(path, np.array([2.0, 4.0]), ids)
        expected = genotypes[[1, 3]][:, [3, 0]].T.copy()
        expected[expected >= 4] = -1
        np.testing.assert_array_equal(calls, expected)
        assert np.any(genotypes[[1, 3]][:, [3, 0]] >= 4)


class TestMutate:
    @pytest.mark.parametrize("count", budgets.LEVELS)
    def test_count(self, count):
        rng = np.random.default_rng(1)
        h = rng.integers(-1, 4, size=100).astype(np.int8)
        original = h.copy()
        mutated = budgets.mutate(h, count, rng)
        np.testing.assert_array_equal(h, original)
        assert np.sum(mutated != h) == count
        np.testing.assert_array_equal(mutated < 0, h < 0)
        assert mutated.max() < 4 and mutated.dtype == np.int8


class TestThreshold:
    def test_budgets(self):
        odds = budgets.MISMATCH / (1 - 3 * budgets.MISMATCH)
        for budget in (1, 2, 3):
            threshold = budgets.prune_threshold(budget)
            assert threshold == pytest.approx(odds**budget)
            # A path that spends the whole budget must be kept.
            assert odds ** (budget + 1) < threshold < odds**budget
            assert budgets.switch_odds() < threshold
        assert budgets.prune_threshold(None) is None

    def test_switch_budget(self):
        with pytest.raises(ValueError, match="switch"):
            budgets.prune_threshold(budgets.PENALTY)


class TestReplay:
    @pytest.fixture
    def rows(self, reference):
        pytest.importorskip("_tsinfer")
        h = reference.genotype_matrix(samples=[2], alleles=viterbi.DNA).T
        exact = h[0].astype(np.int8)
        missing = exact.copy()
        missing[3] = -1
        near = exact.copy()
        near[1] = 3
        # Five differences from either donor, so a switch is cheaper.
        recombinant = np.ones(10, dtype=np.int8)
        queries = np.array([exact, missing, near, recombinant])
        rows = []
        for engine in budgets.ENGINES:
            for row in budgets.replay(reference, queries, engine):
                rows.append({"mutations": row["query"], **row})
        return rows

    def test_rows(self, rows):
        assert len(rows) == 4 * len(budgets.BUDGETS) * len(budgets.ENGINES)
        for row in rows:
            assert 0 <= row["setup_s"] <= row["wall_s"]
            assert 0 < row["rss_before_mib"] <= row["rss_peak_mib"]
            assert row["traceback_mib"] > 0
            if row["query"] < 3:
                assert row["errors"] == (row["query"] == 2)
                assert row["switches"] == 0

    def test_over_budget(self, rows):
        """Above the budget a path can be worse than the exact one, and the
        engines can return different paths."""
        for row in rows:
            if row["query"] == 3:
                score = row["errors"] * np.log(1 / 77) + row["switches"] * np.log(
                    budgets.switch_odds()
                )
                assert row["log_score"] == pytest.approx(score)
                if row["budget"] == "none":
                    assert (row["errors"], row["switches"]) == (0, 1)
                elif row["budget"] != "3":
                    assert (row["errors"], row["switches"]) == (5, 0)

    def test_summary(self, rows):
        strata = list(budgets.summary(rows))
        assert len(strata) == len(rows)
        for s in strata:
            assert s["queries"] == s["paired"] == 1
            if s["mutations"] < 3 or s["budget"] == "none":
                assert s["optimal"] == s["same_score"] == 1
            elif s["budget"] != "3":
                assert s["optimal"] == 0

    def test_unpaired(self, rows):
        rows = [r for r in rows if r["engine"] == "tsls"]
        assert all(s["paired"] == 0 for s in budgets.summary(rows))

    def test_command(self, rows, tmp_path):
        path = tmp_path / "batch.csv"
        budgets.summarise.write(path, rows)
        runner = click.testing.CliRunner()
        args = ["summarise", str(path), "--output", str(tmp_path / "out")]
        result = runner.invoke(budgets.main, args, catch_exceptions=False)
        assert result.exit_code == 0
        with (tmp_path / "out/summary.csv").open() as f:
            assert len(list(csv.DictReader(f))) == len(rows)
        result = runner.invoke(budgets.main, [*args, str(path)])
        assert result.exit_code == 1
        assert "more than once" in result.output


class TestInterleaving:
    def test_orders(self):
        size = len(budgets.LEVELS)
        orders = [budgets.query_order(size, b) for b in range(budgets.REPLICATES)]
        assert all(sorted(order) == list(range(size)) for order in orders)
        assert len({order.index(size - 1) for order in orders[:size]}) == size

    def test_lock(self, reference, tmp_path, monkeypatch):
        queries = np.zeros((len(budgets.LEVELS), reference.num_sites), dtype=np.int8)
        queries[:, 0] = np.arange(len(queries))
        events = []

        def record(ts, index, h, engine, budget):
            events.append((int(h[0]), budget))
            return {}

        monkeypatch.setattr(budgets, "match", record)
        monkeypatch.setattr(budgets.fcntl, "flock", lambda *args: events.append("lock"))
        rows = list(
            budgets.replay(
                reference, queries, "tsls", batch=2, peak_lock=tmp_path / "peak.lock"
            )
        )
        assert len(rows) == 32
        assert [r["query"] for r in rows[::4]] == budgets.query_order(8, 2)
        assert [events[i + 1] for i, x in enumerate(events) if x == "lock"] == [
            (6, None),
            (7, 1),
            (7, 2),
            (7, 3),
            (7, None),
        ]
