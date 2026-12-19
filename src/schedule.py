"""Resumable, single-coordinator schedule for the expanded report."""

import csv
import dataclasses
import fcntl
import itertools
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from concurrent import futures
from pathlib import Path

import click
import numpy as np

import prepare
import run
import summarise

ROOT = Path("data/work/expanded")
ARMS = ("chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30")
PANELS = ("10", "100", "1000", "10000", "100000")
TASKS = ("imputation", "joint", "phasing")


@dataclasses.dataclass(frozen=True)
class Job:
    name: str
    args: tuple
    requires: tuple = ()


def prediction(arm, task, sites=None, real=False, rank=4):
    cell = f"{arm}-{sites or 'all'}-{'hdra' if real else 'masked'}"
    options = ()
    if rank != 4:
        cell += f"-rank{rank}"
        options += ("--rank", str(rank), "--method", "tsls")
    if sites is not None:
        options += ("--sites", str(sites))
    if real:
        options += ("--real",)

    def stage(name, requires=()):
        label = "export" if name == "export" else f"{task}-{name}"
        args = (
            "expanded",
            name,
            arm,
            cell,
            "--task",
            "joint" if name == "export" else task,
        )
        return Job(
            f"{cell}/{label}", args + options, tuple(f"{cell}/{x}" for x in requires)
        )

    if rank != 4:
        yield stage("tsls")
        yield stage("score", [task + "-tsls"])
        return
    if task != "viterbi":
        yield stage("export")
    yield stage("tsls")
    if task != "viterbi":
        yield stage("beagle", ["export"])
        yield stage("score", [task + "-tsls", task + "-beagle"])


def replay(arm, kind="wgs", setting="nam", mismatch="1e-20", start=0, stop=3):
    options = (
        ("--penalty", setting)
        if arm == "sc2ts"
        else ("--map", setting, "--mismatch", mismatch)
    )
    args = (
        "viterbi",
        arm,
        "--input",
        kind,
        *options,
        "--legacy",
        "release",
        "--offset",
        str(start),
        "--queries",
        str(stop - start),
    )
    return Job("replay/" + "-".join(args[1:]).replace("---", "-"), args)


def ranks(n):
    for rank in (2, 8):
        for task in ("joint", "phasing"):
            yield from prediction(n, task, rank=rank)


def rice_window(arm, sites):
    for task in ("imputation", "joint"):
        yield from prediction(arm, task, sites)
    yield from prediction(arm, "joint", sites, real=True)
    cell = f"{arm}-{sites or 'all'}"
    yield Job(
        f"{cell}-hdra/contrast",
        ("expanded", "contrast", arm, f"{cell}-hdra", "--real")
        + (() if sites is None else ("--sites", str(sites))),
        (f"{cell}-hdra/joint-score", f"{cell}-masked/joint-score"),
    )
    yield from prediction(arm, "phasing", sites)


def plan():
    yield replay("sc2ts", setting="3")
    for n in PANELS[:3]:
        yield from prediction(n, "viterbi")
    yield from prediction("10000", "viterbi")
    for n in PANELS[:3]:
        for task in TASKS:
            yield from prediction(n, task)
    for k in ("2", "4"):
        yield replay("sc2ts", setting=k)
    yield from prediction("100000", "viterbi")
    for arm in ARMS:
        yield from prediction(arm, "joint", 10000, True)
    yield from prediction("1000000", "viterbi")
    for task in TASKS:
        yield from prediction("10000", task)
    for n in ("10", "1000"):
        yield from ranks(n)
    for arm in ARMS:
        yield from rice_window(arm, 100000)
    for task in TASKS:
        yield from prediction("100000", task)
    yield from ranks("10000")
    for kind in ("wgs", "masked", "hdra"):
        for setting in ("constant", "nam"):
            for mu in ("1e-20", "1e-8"):
                yield replay(ARMS[0], kind, setting, mu)
    for start, stop in [(0, 3), (3, 12)]:
        for arm in ARMS:
            for kind in ("wgs", "masked", "hdra"):
                yield replay(arm, kind, start=start, stop=stop)
        for k in ("2", "3", "4"):
            yield replay("sc2ts", setting=k, start=start, stop=stop)
        yield replay("sc2ts", "recombinant", "4", start=start, stop=stop)
    for arm in ARMS:
        yield from rice_window(arm, None)
    for start in range(12, 100, 10):
        for k in ("3", "2", "4"):
            yield replay("sc2ts", setting=k, start=start, stop=min(start + 10, 100))
        yield replay(
            "sc2ts", "recombinant", "4", start=start, stop=min(start + 10, 100)
        )
        for arm in ARMS:
            for kind in ("wgs", "masked", "hdra"):
                limit = 50 if kind == "hdra" else 100
                if start < limit:
                    yield replay(arm, kind, start=start, stop=min(start + 10, limit))
    for start in range(3, 100, 10):
        for kind in ("wgs", "masked", "hdra"):
            limit = 50 if kind == "hdra" else 100
            for setting, mu in (
                ("constant", "1e-20"),
                ("constant", "1e-8"),
                ("nam", "1e-8"),
            ):
                if start < limit:
                    yield replay(
                        ARMS[0], kind, setting, mu, start, min(start + 10, limit)
                    )


MODEL_PANELS = ("100", "1000", "10000")
RATES = (1, 0.1, 0.3, 3, 10)


def model_jobs(baseline):
    """Use completed baseline predictions, then run independent diagnostics."""
    cells = [
        (arm, model, rate)
        for arm in MODEL_PANELS
        for rate in RATES
        for model in ("conserving", "tree_nodes")
    ]
    rice = [(arm, "conserving", 1) for arm in ARMS]

    def job(arm, model, rate, stage):
        task = "viterbi" if stage == "tsls" else "imputation"
        sites = "all" if arm.isdecimal() else "100000"
        cell = f"{arm}-{sites}-masked-{model}-rate{rate:g}"
        args = (
            "expanded",
            stage,
            arm,
            cell,
            "--task",
            task,
            "--model",
            model,
            "--rate",
            str(rate),
        )
        if sites != "all":
            args += ("--sites", sites)
        if stage == "study":
            args += ("--baseline", str(baseline))
        return Job(f"{cell}/{task}-{stage}", args)

    for cell in cells:
        yield job(*cell, "study")
        yield job(*cell, "tsls")
    for cell in rice:
        yield job(*cell, "study")
    for cell in cells + rice + [(arm, "tree_nodes", 1) for arm in ARMS]:
        yield job(*cell, "posterior")


def baseline_inputs(baseline):
    for arm in MODEL_PANELS + ARMS:
        sites = "all" if arm.isdecimal() else "100000"
        folder = baseline / f"{arm}-{sites}-masked"
        for ext in ("json", "npz", "done"):
            yield folder / f"imputation-tsls.{ext}"


def collect_models(root, jobs):
    output = root / "aggregates"
    output.mkdir(exist_ok=True)
    tables = {
        "accuracy": [],
        "paths": [],
        "posterior": [],
        "timings": [],
        "failures": [],
    }
    for job in jobs:
        path = root / job.name
        if not path.with_suffix(".done").exists():
            if path.with_suffix(".failed").exists():
                tables["failures"].append({"job": job.name})
            continue
        tables["timings"].append(json.loads(path.with_suffix(".done").read_text()))
        data = json.loads(path.with_suffix(".json").read_text())
        if job.args[1] == "study":
            tables["accuracy"].extend(data)
        elif job.args[1] == "posterior":
            tables["posterior"].append(data)
        else:
            tables["paths"].append(data)
    for name, rows in tables.items():
        path = output / f"{name}.csv"
        if rows:
            summarise.write(path, rows)
        elif name == "failures":
            path.unlink(missing_ok=True)


def memory_gib(job, key):
    """Reserve the full scope limit, using prior peaks plus headroom."""
    if job.args[0] == "viterbi":
        if job.args[1] == "sc2ts":
            # The first nine-query extensions at penalties 3 and 4 exceeded 12 GiB.
            return 28 if job.args[5] in ("3", "4") else 12
        if job.args[3] in ("masked", "hdra") and "nam" in job.args:
            return 48
        return 16 if job.args[1] == ARMS[0] else 24
    _, stage, arm, cell, *args = job.args
    if stage == "beagle":
        if arm.isdecimal() and int(arm) <= 10000:
            return 4
        return 10 if "-all-" in cell else 5
    if arm.isdecimal():
        if int(arm) >= 100000:
            return 16 if stage == "tsls" else 6
        return 6 if int(arm) == 10000 else 3
    if "-all-" in cell:
        if stage != "tsls":
            return 20
        # The longest arm is 2R. Phased imputation uses the haploid solver.
        if "imputation" in args:
            return 20 if arm == ARMS[1] else 16
        return dict(zip(ARMS, (24, 40, 32, 32), strict=True))[arm]
    if stage == "tsls":
        sites = args[args.index("--sites") + 1]
        cached = Path("data/rice/cache") / key / f"{arm}-{sites}.trees"
        if not cached.exists():
            return 16
        if "imputation" not in args:
            return 5
        return 14
    return 7


def worker_cores():
    """Choose one allowed CPU per physical core, spreading across L3 caches."""
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        path = Path(f"/sys/devices/system/cpu/cpu{cpu}")
        siblings = (path / "topology/thread_siblings_list").read_text()
        cores.setdefault(siblings, cpu)
    groups = {}
    for cpu in cores.values():
        cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache/index3/id")
        group = cache.read_text() if cache.exists() else "shared"
        groups.setdefault(group, []).append(cpu)
    return [
        cpu
        for row in itertools.zip_longest(*groups.values())
        for cpu in row
        if cpu is not None
    ]


def execute(root, job, key, memory, workers, cpu):
    scratch = (root / "scratch").resolve()
    scratch.mkdir(exist_ok=True)
    path = root / job.name
    path.parent.mkdir(exist_ok=True, parents=True)
    script, *args = job.args
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        TMPDIR=str(scratch),
        JAVA_TOOL_OPTIONS=f"-Djava.io.tmpdir={scratch}",
    )
    if script == "expanded":
        args[2] = str(root / args[2])
        args.extend(["--key", key])
    else:
        env["PYTHONPATH"] = "data/tsinfer051"
        args.extend(["--output", str(path.with_suffix(".csv"))])
    command = [
        "systemd-run",
        "--user",
        "--scope",
        "-p",
        f"MemoryMax={memory}G",
        "-p",
        "MemorySwapMax=0",
        *(["taskset", "--cpu-list", str(cpu)] if cpu is not None else []),
        "/usr/bin/time",
        "-o",
        str(path.with_suffix(".time")),
        "-f",
        "%e %M %U %S",
        sys.executable,
        "-u",
        f"src/{script}.py",
        *args,
    ]
    start = time.time()
    with path.with_suffix(".log").open("w") as stream:
        result = subprocess.run(
            command, check=False, env=env, stdout=stream, stderr=subprocess.STDOUT
        )
    if result.returncode:
        return False
    wall, rss, user, system = map(float, path.with_suffix(".time").read_text().split())
    record = {
        "job": job.name,
        "host": platform.node(),
        "mode": "parallel" if cpu is not None else "serial",
        "workers": workers,
        "cpu": cpu,
        "memory_gib": memory,
        "started": start,
        "finished": time.time(),
        "wall_s": wall,
        "peak_mib": rss / 1024,
        "cpu_s": user + system,
    }
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record))
    tmp.replace(path.with_suffix(".done"))
    return True


def collect(root):
    times = []
    scores = []
    matches = []
    contrasts = []
    for path in sorted(root.glob("*/*.done")):
        row = json.loads(path.read_text())
        if path.parent.name == "replay":
            with path.with_suffix(".csv").open() as stream:
                batch = list(csv.DictReader(stream))
            assert len(batch) > 0 and len(batch) % 2 == 0
            for old, new in zip(batch[::2], batch[1::2], strict=True):
                assert old["query"] == new["query"]
                assert old["engine"] == "tsinfer-0.5.1" and new["engine"] == "tsls"
            for match in batch:
                if "mode" in row:
                    match.update(
                        host=row["host"], mode=row["mode"], workers=row["workers"]
                    )
            matches.extend(batch)
        elif path.stem == "contrast":
            contrasts.extend(json.loads(path.with_name("contrasts.json").read_text()))
        elif path.stem.endswith("-score"):
            scores.extend(json.loads(path.with_name(path.stem + "s.json").read_text()))
        elif path.stem.endswith("-tsls"):
            row.update(json.loads(path.with_suffix(".json").read_text()))
        times.append(row)
    output = Path("plot_data")
    if "pinned" in root.parts or any(row.get("mode") == "parallel" for row in times):
        output = root / "aggregates"
        output.mkdir(exist_ok=True)
    for name, rows in [
        ("timings", times),
        ("quality", scores),
        ("replays", matches),
        ("contrasts", contrasts),
    ]:
        if rows:
            summarise.write(output / f"{name}.csv", rows)


def inputs():
    sources = [
        Path("src") / f"{s}.py"
        for s in (
            "expanded",
            "copying",
            "prepare",
            "rice",
            "imputation",
            "common",
            "quality",
            "beagle",
            "viterbi",
        )
    ]
    files = sources + [
        Path("uv.lock"),
        Path("inputs.sha256"),
        *sorted(Path("data/tsinfer051").glob("_tsinfer*.so")),
    ]
    return files


def validate_cohorts():
    """Verify the production sample order and exclusions before resuming."""
    root = Path("data/canadian")
    targets, _ = prepare.select_nodes(np.load(root / "order.npy"))
    with np.load(root / "test100.npz") as data:
        np.testing.assert_array_equal(data["target_nodes"], targets)
        if data["truth"].shape != (123285, 100) or data["typed"].sum() != 24805:
            raise ValueError("Unexpected Canadian grid")
    root = Path("data/rice")
    meta = json.loads((root / "panel.json").read_text())
    paired = meta["paired"]
    if len(paired) != 50 or len(set(paired)) != 50:
        raise ValueError("Expected 50 distinct WGS/HDRA pairs")
    if sum(bool(meta["paired_neighbours"][name]) for name in paired) != 9:
        raise ValueError("Unexpected rice sensitivity subset")
    excluded = set(paired + meta["masked"])
    if len(excluded) != 100:
        raise ValueError("Unexpected rice exclusion list")
    for arm in ARMS:
        with (root / arm / "samples.tsv").open() as stream:
            donors = {
                row["sample_id"] for row in csv.DictReader(stream, delimiter="\t")
            }
        if len(donors) != 18935 or donors & excluded:
            raise ValueError(f"Incorrect donors on {arm}")


def ordered_jobs():
    """Gate each replay extension and each full-arm stage on its pilot."""
    previous = {}
    for job in dict.fromkeys(plan()):
        requires = job.requires
        if job.args[0] == "viterbi":
            condition = job.args[:-4]
            if condition in previous:
                requires += (previous[condition],)
            previous[condition] = job.name
        elif job.name.startswith("chr") and "-all-" in job.name:
            prefix = job.name.replace("-all-", "-100000-")
            if job.args[1] in ("tsls", "beagle"):
                prefix = prefix.rsplit("-", 1)[0] + "-score"
            requires += (prefix,)
        yield dataclasses.replace(job, requires=requires)


def dispatch(root, jobs, files, key, retry, limit, workers, budget, *, model_cpu=None):
    done = {j.name for j in jobs if (root / j.name).with_suffix(".done").exists()}
    pending = [
        j
        for j in jobs
        if j.name not in done
        and (retry or not (root / j.name).with_suffix(".failed").exists())
    ]
    available = worker_cores()[:workers] if workers > 1 else [None]
    if model_cpu is not None:
        available = [model_cpu]
    running = {}
    attempted = 0
    with futures.ThreadPoolExecutor(max_workers=workers) as pool:
        while True:
            for job in pending.copy():
                if not available or attempted == limit:
                    break
                memory = memory_gib(job, key) if workers > 1 else 12
                if model_cpu is not None:
                    memory = 12
                if memory > budget or not done.issuperset(job.requires):
                    continue
                if (root / job.name).with_suffix(".hold").exists():
                    continue
                if shutil.disk_usage(root).free < 8 * 2**30:
                    raise click.ClickException("Less than 8 GiB remains")
                if run.fingerprint(files) + platform.python_version() != key:
                    raise click.ClickException(
                        "Worker changed, restart in a fresh directory"
                    )
                print(time.ctime(), job.name, memory, "GiB", flush=True)
                cpu = available.pop(0)
                future = pool.submit(execute, root, job, key, memory, workers, cpu)
                running[future] = (job, memory, cpu)
                budget -= memory
                pending.remove(job)
                attempted += 1
            if not running:
                print(
                    len(done), "done,", len(pending), "pending or blocked", flush=True
                )
                return
            completed, _ = futures.wait(running, return_when=futures.FIRST_COMPLETED)
            changed = False
            for future in completed:
                job, memory, cpu = running.pop(future)
                available.append(cpu)
                budget += memory
                failed = (root / job.name).with_suffix(".failed")
                if future.result():
                    failed.unlink(missing_ok=True)
                    done.add(job.name)
                    changed = True
                else:
                    failed.touch()
                    print("Failed", job.name, flush=True)
            if model_cpu is not None:
                collect_models(root, jobs)
            elif changed:
                try:
                    collect(root)
                except (
                    AssertionError,
                    KeyError,
                    ValueError,
                    OSError,
                    csv.Error,
                ) as error:
                    print("Aggregation failed", repr(error), flush=True)


@click.command()
@click.option("--dry-run", is_flag=True)
@click.option("--collect-only", is_flag=True)
@click.option("--retry", is_flag=True)
@click.option("--limit", type=click.IntRange(min=1))
@click.option("--workers", type=click.IntRange(min=1), default=1)
@click.option("--memory-gib", type=click.IntRange(min=48))
@click.option(
    "--models-from", type=click.Path(path_type=Path, file_okay=False, exists=True)
)
@click.option("--model-cpu", type=click.IntRange(min=0))
def main(
    dry_run, collect_only, retry, limit, workers, memory_gib, models_from, model_cpu
):
    study = models_from is not None
    jobs = list(model_jobs(models_from)) if study else list(ordered_jobs())
    if dry_run:
        for i, job in enumerate(jobs, 1):
            print(i, job.name)
        return
    ROOT.mkdir(exist_ok=True, parents=True)
    if study != (model_cpu is not None):
        raise click.UsageError("Supply both --models-from and --model-cpu")
    if study and (model_cpu not in worker_cores() or workers != 1):
        raise click.UsageError("Reserve one physical core for model sensitivity")
    lock = (ROOT / ("models.lock" if study else "lock")).open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    files = inputs()
    if study:
        files += [Path("src/schedule.py"), *baseline_inputs(models_from)]
    key = run.fingerprint(files) + platform.python_version()
    validate_cohorts()
    root = ROOT / key
    if study:
        root = ROOT / "models" / platform.node() / key
    if workers > 1:
        root = ROOT / "pinned" / platform.node() / key
        # Start unfinished work first, interleaving prior timing controls.
        jobs.sort(
            key=lambda job: (
                job.args[0] == "viterbi",
                (ROOT / key / job.name).with_suffix(".done").exists(),
            )
        )
    root.mkdir(exist_ok=True, parents=True)
    print(root, flush=True)
    if study:
        collect_models(root, jobs)
        if not collect_only:
            dispatch(
                root, jobs, files, key, retry, limit, workers, 12, model_cpu=model_cpu
            )
        return
    if collect_only:
        collect(root)
        return
    if workers > 1:
        if memory_gib is None or workers > len(worker_cores()):
            raise click.UsageError("Set --memory-gib and stay within available CPUs")
        available = Path("/proc/meminfo").read_text().split("MemAvailable:")[1]
        if memory_gib * 2**20 > int(available.split()[0]):
            raise click.UsageError("Budget exceeds available RAM")
    dispatch(root, jobs, files, key, retry, limit, workers, memory_gib or 12)


if __name__ == "__main__":
    main()
