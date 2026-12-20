import threading

import model_pool
import retry_posterior
import schedule


class TestModelPool:
    def test_capacity(self):
        assert model_pool.capacity(260, 100, 112, 128) == 12
        assert model_pool.capacity(210, 80, 112, 128) == 2
        assert model_pool.capacity(120, 0, 112, 128) < 0

    def test_dispatch(self, tmp_path, monkeypatch):
        jobs = list(schedule.model_jobs(tmp_path))[:4]
        for j, suffix in zip(jobs[:2], [".hold", ".done"], strict=True):
            path = tmp_path / j.name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.with_suffix(suffix).touch()
        monkeypatch.setattr(schedule, "collect_models", lambda *args: None)
        monkeypatch.setattr(model_pool, "available_gib", lambda: 260)
        monkeypatch.setattr(
            model_pool.shutil,
            "disk_usage",
            lambda _: type("Disk", (), {"free": 100 * 2**30}),
        )
        monkeypatch.setattr(model_pool.platform, "python_version", lambda: "")
        monkeypatch.setattr(schedule.run, "fingerprint", lambda _: tmp_path.name)
        monkeypatch.setattr(model_pool.time, "sleep", lambda _: None)
        barrier = threading.Barrier(2, timeout=5)
        seen = {}

        def execute(root, job, key, memory, workers, cpu):
            (root / job.name).parent.mkdir(exist_ok=True)
            seen[job.name] = (cpu, memory, workers)
            barrier.wait()
            return job != jobs[3]

        monkeypatch.setattr(schedule, "execute", execute)
        model_pool.dispatch(tmp_path, jobs, [], [3, 7], 112, 128)
        assert seen == {jobs[2].name: (3, 4, 2), jobs[3].name: (7, 4, 2)}
        assert (tmp_path / jobs[3].name).with_suffix(".failed").exists()


class TestPosteriorAdmission:
    def test_growth(self):
        workers = {
            15: ("chr2-left-t24-100000-masked-conserving-rate1", 10, 54),
            23: ("chr3-left-t34-100000-masked-tree_nodes-rate1", 30, 42),
            9: ("replay", 10, 24),
        }
        assert retry_posterior.room(228, workers) == 80
        assert retry_posterior.room(227, workers) < retry_posterior.LIMIT

    def test_no_credit_for_usage_above_reserve(self):
        workers = {15: ("chr2-left-t24-100000-masked-conserving-rate1", 65, 66)}
        assert retry_posterior.room(120, workers) == 80
