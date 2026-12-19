import json
import threading

import schedule


class TestSchedule:
    def test_grid(self):
        jobs = list(dict.fromkeys(schedule.plan()))
        seen = set()
        for job in jobs:
            assert job.name not in seen
            assert set(job.requires) <= seen
            seen.add(job.name)
        assert "1000000-all-masked/viterbi-tsls" in seen
        for arm in (*schedule.ARMS, "100000"):
            for task in schedule.TASKS:
                assert f"{arm}-all-masked/{task}-score" in seen
        for arm in schedule.ARMS:
            assert f"{arm}-all-hdra/joint-score" in seen

    def test_checkpoint(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        output = tmp_path / "plot_data"
        output.mkdir()
        root = tmp_path / "work"
        cell = root / "batch"
        cell.mkdir(parents=True)
        (cell / "viterbi-tsls.done").write_text(json.dumps({"job": "batch"}))
        (cell / "viterbi-tsls.json").write_text(json.dumps({"pairs": 50}))
        (cell / "joint-beagle.failed").touch()
        schedule.collect(root)
        assert (output / "timings.csv").read_text().splitlines() == [
            "job,pairs",
            "batch,50",
        ]

    def test_fixed_design(self):
        jobs = list(dict.fromkeys(schedule.plan()))
        for job in jobs:
            assert "thread" not in job.name
            assert "--pairs" not in job.args
        for arm in schedule.ARMS:
            for sites in ("all", "100000"):
                assert any(j.name == f"{arm}-{sites}-hdra/contrast" for j in jobs)
            for kind, size in (("wgs", 100), ("masked", 100), ("hdra", 50)):
                queries = []
                for job in jobs:
                    if job.args[:8] == (
                        "viterbi",
                        arm,
                        "--input",
                        kind,
                        "--map",
                        "nam",
                        "--mismatch",
                        "1e-20",
                    ):
                        start, count = map(int, (job.args[-3], job.args[-1]))
                        queries.extend(range(start, start + count))
                assert queries == list(range(size))
        assert (
            len([j for j in jobs if "-rank" in j.name and j.name.endswith("-score")])
            == 12
        )

    def test_extensions(self):
        seen = set()
        for job in schedule.ordered_jobs():
            assert set(job.requires) <= seen
            if job.args[0] == "viterbi" and int(job.args[-3]) > 0:
                assert len(job.requires) == 1
            if job.name == "chr2-left-t24-all-masked/joint-tsls":
                assert job.requires == ("chr2-left-t24-100000-masked/joint-score",)
            seen.add(job.name)
        assert len(seen) == 456

    def test_sc2ts(self):
        queries = {}
        for job in schedule.ordered_jobs():
            if job.args[:2] == ("viterbi", "sc2ts"):
                condition = job.args[3], job.args[5]
                start, count = map(int, (job.args[-3], job.args[-1]))
                queries.setdefault(condition, []).extend(range(start, start + count))
        assert set(queries) == {
            ("wgs", "2"), ("wgs", "3"), ("wgs", "4"), ("recombinant", "4")
        }
        for indices in queries.values():
            assert indices == list(range(100))

    def test_parallel_resume(self, tmp_path, monkeypatch):

        jobs = list(schedule.prediction("10", "joint"))
        barrier = threading.Barrier(2, timeout=5)
        cores = set()
        monkeypatch.setattr(schedule, "worker_cores", lambda: [5, 7])
        calls = []

        def execute(root, job, key, memory, workers, cpu):
            calls.append(job.name)
            assert memory == (4 if job == jobs[2] else 3) and workers == 2
            if job in jobs[:2]:
                cores.add(cpu)
                barrier.wait()
                assert cores == {5, 7}
            assert all(
                (root / dep).with_suffix(".done").exists() for dep in job.requires
            )
            path = root / job.name
            path.parent.mkdir(exist_ok=True)
            if job == jobs[2] and calls.count(job.name) == 1:
                return False
            path.with_suffix(".done").touch()
            return True

        monkeypatch.setattr(schedule, "execute", execute)
        monkeypatch.setattr(schedule, "collect", lambda root: None)
        key = schedule.run.fingerprint([]) + schedule.platform.python_version()
        for retry, count in [(False, 3), (False, 3), (True, 5)]:
            schedule.dispatch(tmp_path, jobs, [], key, retry, None, 2, 32)
            assert len(calls) == count
        assert calls[-1] == jobs[-1].name
        assert not list(tmp_path.glob("*/*.failed"))

    def test_parallel_isolation(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        path = tmp_path / "cell"
        path.mkdir()
        (path / "export.done").write_text(
            json.dumps({"job": "cell/export", "mode": "parallel"})
        )
        schedule.collect(tmp_path)
        assert (tmp_path / "aggregates/timings.csv").exists()
        assert not (tmp_path / "plot_data").exists()

    def test_memory_and_hold(self, tmp_path, monkeypatch):
        jobs = list(schedule.prediction("10", "joint"))[:2]
        path = tmp_path / jobs[0].name
        path.parent.mkdir()
        path.with_suffix(".hold").touch()
        monkeypatch.setattr(schedule, "worker_cores", lambda: [5, 7])
        calls = []

        def execute(root, job, key, memory, workers, cpu):
            calls.append(job.name)
            return False

        monkeypatch.setattr(schedule, "execute", execute)
        key = schedule.run.fingerprint([]) + schedule.platform.python_version()
        schedule.dispatch(tmp_path, jobs, [], key, False, None, 2, 2)
        assert not calls
        schedule.dispatch(tmp_path, jobs, [], key, False, None, 2, 3)
        assert calls == [jobs[1].name]

    def test_prefix_memory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        arm = schedule.ARMS[1]
        job = list(schedule.prediction(arm, "phasing", 100000))[1]
        assert schedule.memory_gib(job, "key") == 16
        cache = tmp_path / "data/rice/cache/key"
        cache.mkdir(parents=True)
        (cache / f"{arm}-100000.trees").touch()
        assert schedule.memory_gib(job, "key") == 5
        assert schedule.memory_gib(job, "different") == 16

    def test_pinned_limits(self):
        for penalty, limit in [("2", 12), ("3", 28), ("4", 28)]:
            job = schedule.replay("sc2ts", setting=penalty, start=3, stop=12)
            assert schedule.memory_gib(job, "key") == limit
        for arm, haploid, diploid in zip(
            schedule.ARMS, (16, 20, 16, 16), (24, 40, 32, 32), strict=True
        ):
            for job in schedule.rice_window(arm, None):
                if job.args[1] == "tsls":
                    limit = haploid if "imputation" in job.args else diploid
                    assert schedule.memory_gib(job, "key") == limit
            assert schedule.memory_gib(schedule.replay(arm, "masked"), "key") == 48
