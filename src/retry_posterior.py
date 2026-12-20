"""Retry the eight failed rice posterior measurements on the frozen VM."""

import fcntl
import platform
import re
import shutil
import subprocess
import time
from pathlib import Path

import model_pool
import schedule


def archive_failure(path, destination):
    if (destination / "attempted").exists():
        return False
    destination.mkdir(exist_ok=True, parents=True)
    for ext in (".log", ".time", ".failed"):
        source = path.with_suffix(ext)
        if source.exists():
            shutil.copy2(source, destination / source.name)
    first = path.with_suffix(".log").read_text().splitlines()[0]
    scope = re.match(r"Running as unit: (run-[a-zA-Z0-9]+\.scope);", first)[1]
    journal = subprocess.check_output(
        ["journalctl", "--user", "-u", scope, "-o", "cat", "--no-pager"], text=True
    )
    (destination / "journal.log").write_text(journal)
    return f"{scope}: Failed with result 'oom-kill'." in journal.splitlines()


def main():
    work = Path.cwd().parent
    baseline = work.parent.parent / (work / "handoff/pinned").read_text().strip()
    series = work.parent.parent / (work / "handoff/models").read_text().strip()
    root = schedule.ROOT / "models" / platform.node() / series.name
    assert __debug__ and root.resolve() == series
    files = schedule.inputs() + [
        Path("src/schedule.py"),
        *schedule.baseline_inputs(baseline),
    ]
    owner = (schedule.ROOT / "models.lock").open("a")
    fcntl.flock(owner, fcntl.LOCK_EX | fcntl.LOCK_NB)
    jobs = list(schedule.model_jobs(baseline))
    schedule.validate_cohorts()
    pending = []
    for job in jobs:
        path = root / job.name
        if path.with_suffix(".done").exists():
            continue
        assert job.args[1] == "posterior" and job.args[2] in schedule.ARMS
        assert path.with_suffix(".failed").exists()
        dest = work / "ram" / "posterior-first" / job.name
        if archive_failure(path, dest):
            pending.append((job, dest))
    print(time.ctime(), len(pending), "confirmed OOM retries")
    for job, dest in pending:
        while model_pool.available_gib() < 160 or not Path(
            "/proc/pressure/memory"
        ).read_text().startswith("some avg10=0.00 "):
            time.sleep(20)
        assert schedule.run.fingerprint(files) + platform.python_version() == root.name
        assert shutil.disk_usage(root).free > 16 * 2**30
        path = root / job.name
        assert not path.with_suffix(".done").exists()
        assert not path.with_suffix(".hold").exists()
        (dest / "attempted").touch(exist_ok=False)
        print(time.ctime(), "Retry", job.name, "CPU 15, 80 GiB")
        if schedule.execute(root, job, root.name, 80, 1, 15):
            path.with_suffix(".failed").unlink()
            print(time.ctime(), "Completed", job.name)
        else:
            print(time.ctime(), "Failed", job.name)
        schedule.collect_models(root, jobs)


if __name__ == "__main__":
    main()
