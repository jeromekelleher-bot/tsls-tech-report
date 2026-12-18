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
