import json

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
