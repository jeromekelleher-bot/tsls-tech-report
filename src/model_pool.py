"""Run independent copying-model jobs on explicitly reserved physical cores."""

import fcntl
import platform
import shutil
import time
from concurrent import futures
from pathlib import Path

import click

import schedule


def limit(job):
    _, stage, arm = job.args[:3]
    if stage == "posterior":
        return {"100": 4, "1000": 10, "10000": 20}.get(arm, 24)
    if arm.isdecimal():
        return 4 if int(arm) <= 1000 else 6
    return 8


def capacity(available, reserved, budget, headroom):
    # MemAvailable already excludes resident pages. Charging the full
    # running pool again here leaves room for growth in the other queues.
    return min(budget, available - headroom) - reserved


def available_gib():
    available = Path("/proc/meminfo").read_text().split("MemAvailable:")[1]
    return int(available.split()[0]) // 2**20


def dispatch(root, jobs, files, cores, budget, headroom):
    def marker(job, suffix):
        return (root / job.name).with_suffix(suffix)

    pending = [
        job
        for job in jobs
        if not any(marker(job, ext).exists() for ext in (".done", ".failed", ".hold"))
    ]
    free = list(cores)
    running = {}
    reserved = 0
    schedule.collect_models(root, jobs)
    with futures.ThreadPoolExecutor(max_workers=len(cores)) as pool:
        while pending or running:
            changed = False
            for future, (job, cpu, memory) in list(running.items()):
                if future.done():
                    if not future.result():
                        marker(job, ".failed").touch()
                        print(time.ctime(), "Failed", job.name, flush=True)
                    free.append(cpu)
                    reserved -= memory
                    del running[future]
                    changed = True
            if changed:
                schedule.collect_models(root, jobs)
            if not pending and not running:
                break
            room = capacity(available_gib(), reserved, budget, headroom)
            job = next((j for j in pending if limit(j) <= room), None)
            if free and job is not None:
                if shutil.disk_usage(root).free < 16 * 2**30:
                    raise click.ClickException("Less than 16 GiB remains")
                if (
                    schedule.run.fingerprint(files) + platform.python_version()
                    != root.name
                ):
                    raise click.ClickException("Changed inputs or worker code")
                memory = limit(job)
                if memory > capacity(available_gib(), reserved, budget, headroom):
                    continue
                cpu = free.pop(0)
                reserved += memory
                pending.remove(job)
                print(
                    time.ctime(),
                    job.name,
                    f"cpu={cpu} cap={memory} reserved={reserved} GiB",
                    flush=True,
                )
                future = pool.submit(
                    schedule.execute, root, job, root.name, memory, len(cores), cpu
                )
                running[future] = job, cpu, memory
                # Stagger index construction and check host memory between starts.
                time.sleep(2)
            else:
                time.sleep(5)
    print(time.ctime(), "Pool finished", flush=True)


@click.command()
@click.option("--baseline", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--series", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--cpu", type=int, multiple=True, required=True)
@click.option("--budget", type=click.IntRange(min=24), required=True)
@click.option("--headroom", type=click.IntRange(min=1), required=True)
def main(baseline, series, cpu, budget, headroom):
    if len(set(cpu)) != len(cpu) or not set(cpu) <= set(schedule.worker_cores()):
        raise click.UsageError("Reserve distinct physical CPU cores")
    lock = (schedule.ROOT / "models.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    files = schedule.inputs() + [
        Path("src/schedule.py"),
        *schedule.baseline_inputs(baseline),
    ]
    key = schedule.run.fingerprint(files) + platform.python_version()
    root = schedule.ROOT / "models" / platform.node() / key
    if series.resolve() != root.resolve():
        raise click.ClickException(
            "Series does not match the host and worker fingerprint"
        )
    schedule.validate_cohorts()
    jobs = list(schedule.model_jobs(baseline))
    dispatch(root, jobs, files, cpu, budget, headroom)


if __name__ == "__main__":
    main()
