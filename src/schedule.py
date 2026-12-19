"""Resumable, single-process schedule for the expanded report."""

import csv
import dataclasses
import fcntl
import json
import os
import platform
import shutil
import subprocess
import sys
import time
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
    yield replay("sc2ts", "recombinant", "3")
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
    for arm in ARMS:
        yield from rice_window(arm, None)
    for start in range(12, 100, 10):
        for k in ("3", "2", "4"):
            yield replay("sc2ts", setting=k, start=start, stop=min(start + 10, 100))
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


def execute(root, job, key):
    path = root / job.name
    path.parent.mkdir(exist_ok=True, parents=True)
    script, *args = job.args
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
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
        "MemoryMax=12G",
        "-p",
        "MemorySwapMax=0",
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
    with path.with_suffix(".log").open("w") as stream:
        result = subprocess.run(
            command, check=False, env=env, stdout=stream, stderr=subprocess.STDOUT
        )
    if result.returncode:
        return False
    wall, rss, user, system = map(float, path.with_suffix(".time").read_text().split())
    record = {
        "job": job.name,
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
            matches.extend(batch)
        elif path.stem == "contrast":
            contrasts.extend(json.loads(path.with_name("contrasts.json").read_text()))
        elif path.stem.endswith("-score"):
            scores.extend(json.loads(path.with_name(path.stem + "s.json").read_text()))
        elif path.stem.endswith("-tsls"):
            row.update(json.loads(path.with_suffix(".json").read_text()))
        times.append(row)
    for name, rows in [
        ("timings", times),
        ("quality", scores),
        ("replays", matches),
        ("contrasts", contrasts),
    ]:
        if rows:
            summarise.write(Path(f"plot_data/{name}.csv"), rows)


def inputs():
    sources = [
        Path("src") / f"{s}.py"
        for s in (
            "expanded",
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


@click.command()
@click.option("--dry-run", is_flag=True)
@click.option("--collect-only", is_flag=True)
@click.option("--retry", is_flag=True)
@click.option("--limit", type=int)
def main(dry_run, collect_only, retry, limit):
    jobs = list(dict.fromkeys(plan()))
    if dry_run:
        for i, job in enumerate(jobs, 1):
            print(i, job.name)
        return
    ROOT.mkdir(exist_ok=True, parents=True)
    lock = (ROOT / "lock").open("w")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    files = inputs()
    key = run.fingerprint(files) + platform.python_version()
    validate_cohorts()
    root = ROOT / key
    root.mkdir(exist_ok=True)
    print(root, flush=True)
    if collect_only:
        collect(root)
        return
    attempted = 0
    for job in jobs:
        path = root / job.name
        if path.with_suffix(".done").exists():
            continue
        if not retry and path.with_suffix(".failed").exists():
            continue
        if any(
            not (root / name).with_suffix(".done").exists() for name in job.requires
        ):
            continue
        if shutil.disk_usage(root).free < 8 * 2**30:
            raise click.ClickException("Less than 8 GiB remains")
        if run.fingerprint(files) + platform.python_version() != key:
            raise click.ClickException("Worker changed, restart in a fresh directory")
        print(time.ctime(), job.name, flush=True)
        if execute(root, job, key):
            path.with_suffix(".failed").unlink(missing_ok=True)
            try:
                collect(root)
            except (AssertionError, KeyError, ValueError, OSError, csv.Error) as error:
                print("Aggregation failed", repr(error), flush=True)
        else:
            path.with_suffix(".failed").touch()
            print("Failed", job.name, flush=True)
        attempted += 1
        if attempted == limit:
            break


if __name__ == "__main__":
    main()
