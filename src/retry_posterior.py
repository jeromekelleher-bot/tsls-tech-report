"""Retry the eight failed rice posterior measurements on the frozen VM."""

import fcntl
import os
import platform
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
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


CORES = (23, 31, 15)
LIMIT = 80
TRANSFER = "Posterior pool transfer 20 December\n"


def live_workers():
    workers = {}
    for path in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            args = path.read_bytes().strip(b"\0").split(b"\0")
            if args[:2] != [b"/usr/bin/time", b"-o"]:
                continue
            (cpu,) = os.sched_getaffinity(int(path.parent.name))
            group = (path.parent / "cgroup").read_text().strip().split("::")[-1]
            scope = Path("/sys/fs/cgroup") / group.lstrip("/")
            current, peak = [
                int((scope / f"memory.{key}").read_text()) / 2**30
                for key in ("current", "peak")
            ]
            assert cpu not in workers
            workers[cpu] = (Path(os.fsdecode(args[2])).parent.name, current, peak)
        except (FileNotFoundError, ProcessLookupError):
            continue
    return workers


def room(available, workers):
    """Allow growth of running scopes and leave 40 GiB for host and scoring."""
    for cpu, (cell, current, peak) in workers.items():
        if cpu in CORES:
            reserve = 60 if cell.startswith("chr2-left-") else LIMIT
        else:
            reserve = 0.75 * peak
        available -= max(0, reserve - current)
    return available - 40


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
    owner = (schedule.ROOT / "posterior.lock").open("a")
    fcntl.flock(owner, fcntl.LOCK_EX | fcntl.LOCK_NB)
    series_lock = (schedule.ROOT / "models.lock").open("a")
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
    pending.sort(key=lambda pair: pair[0].args[2] != "chr2-left-t24")
    print(time.ctime(), len(pending), "confirmed OOM retries")
    hold = (
        root / "chr2-right-t40-100000-masked-conserving-rate1/imputation-posterior.hold"
    )
    running = {}
    acquired = False
    with ThreadPoolExecutor(max_workers=3) as pool:
        while pending or running or not acquired:
            if not acquired:
                try:
                    fcntl.flock(series_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    # The serial launcher checks this marker before its second job.
                    assert hold.read_text() == TRANSFER
                else:
                    acquired = True
                    if hold.exists() and hold.read_text() == TRANSFER:
                        hold.unlink()
                    print(time.ctime(), "Serial pool drained")
                    schedule.collect_models(root, jobs)
            for cpu, (future, job) in list(running.items()):
                if future.done():
                    if future.result():
                        (root / job.name).with_suffix(".failed").unlink()
                        print(time.ctime(), "Completed", job.name)
                    else:
                        print(time.ctime(), "Failed", job.name)
                    del running[cpu]
                    if acquired:
                        schedule.collect_models(root, jobs)
            if not pending and not running and acquired:
                break
            live = live_workers()
            free = [
                c
                for c in CORES
                if c not in live and c not in running and (acquired or c == 23)
            ]
            available = model_pool.available_gib()
            pressure = Path("/proc/pressure/memory").read_text()
            if (
                not pending
                or not free
                or not running.keys() <= live.keys()
                or not pressure.startswith("some avg10=0.00 ")
                or room(available, live) < LIMIT
            ):
                time.sleep(10)
                continue
            job, dest = pending[0]
            if not acquired and (job.args[2] != "chr2-left-t24" or 15 not in live):
                time.sleep(10)
                continue
            assert (
                schedule.run.fingerprint(files) + platform.python_version() == root.name
            )
            assert shutil.disk_usage(root).free > 16 * 2**30
            path = root / job.name
            assert not path.with_suffix(".done").exists()
            assert not path.with_suffix(".hold").exists()
            cpu = free[0]
            assert cpu not in live_workers()
            (dest / "attempted").touch(exist_ok=False)
            pending.pop(0)
            print(time.ctime(), "Retry", job.name, "CPU", cpu, "available", available)
            running[cpu] = (
                pool.submit(schedule.execute, root, job, root.name, LIMIT, 3, cpu),
                job,
            )
            time.sleep(45)


if __name__ == "__main__":
    main()
