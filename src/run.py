"""Run independent batches, recording successful measurements atomically."""

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

import click
import beagle
import common

ROOT = Path("data/work/runs")
TASKS = ("imputation", "joint", "phasing")
THREADS = ("thread-wgs", "thread-stochastic", "thread-prephase", "thread-joint")


def fingerprint(files):
    digest = hashlib.sha256()
    for path in sorted(files):
        digest.update(str(path).encode())
        with path.open("rb") as f:
            digest.update(hashlib.file_digest(f, "sha256").digest())
    return digest.hexdigest()


def inputs(arm, real):
    if arm.isdecimal():
        root = Path("data/canadian")
        paths = [root / f"{arm}.trees", root / "test.npz", root / "chr.map"]
    else:
        root = Path("data/rice")
        paths = [
            root / arm / "result.trees",
            root / arm / "site_to_vcz.npy",
            root / f"{arm[:4]}.vcz.zip",
            root / "panel.json",
            root / "markers.tar.gz",
        ]
        if real:
            paths.extend([root / "truth-pairs.tsv", root / "GSE71553_Matrix.csv.gz"])
    return paths


def measure(folder, name, args):
    folder.mkdir(exist_ok=True, parents=True)
    record = folder / f"{name}.json"
    if record.exists():
        return
    print(time.asctime(), folder, name, flush=True)
    timing = folder / f"{name}.time"
    cmd = [sys.executable, *args]
    with (folder / f"{name}.log").open("w") as log:
        subprocess.run(
            [
                "/usr/bin/time",
                "-o",
                timing,
                "-f",
                "%e %M %U %S",
                "timeout",
                "10h",
                *cmd,
            ],
            stdout=log,
            stderr=subprocess.STDOUT,
            env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"),
            check=True,
        )
    wall, rss, user, system = map(float, timing.read_text().split())
    data = dict(
        wall_s=wall,
        peak_mib=rss / 1024,
        cpu_s=user + system,
        command=list(map(str, cmd)),
    )
    tmp = record.with_suffix(".tmp")
    tmp.write_text(json.dumps(data))
    tmp.replace(record)


def series(arm, sites, pairs, real, tasks, methods, rank, seed):
    label = f"{arm}-s{sites or 'all'}-p{pairs}-r{rank}-d{seed}"
    if real:
        label += "-hdra"
    folder = ROOT / label
    folder.mkdir(exist_ok=True, parents=True)
    sources = [
        Path("src") / f"{s}.py"
        for s in ("common", "imputation", "threading_demo", "beagle", "rice", "run")
    ]
    files = inputs(arm, real)
    key = dict(
        arm=arm,
        sites=sites,
        pairs=pairs,
        real=real,
        rank=rank,
        seed=seed,
        code=fingerprint(sources + [Path("uv.lock")]),
        inputs=fingerprint(files),
        host=platform.platform(),
        python=platform.python_version(),
    )
    manifest = folder / "manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text())["key"] != key:
            raise click.ClickException(
                f"Stale results at {folder}. Archive before rerun."
            )
    else:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip()
        manifest.write_text(json.dumps(dict(key=key, commit=commit), indent=2))
    options = ["--pairs", str(pairs)]
    if sites:
        options.extend(["--sites", str(sites)])
    if real:
        options.append("--real")
    for task in tasks:
        if "tsls" in methods:
            measure(
                folder,
                task,
                [
                    "src/imputation.py",
                    arm,
                    task,
                    folder / task,
                    *options,
                    "--rank",
                    str(rank),
                    "--seed",
                    str(seed),
                ],
            )
        if task in TASKS and "beagle" in methods:
            if not (folder / "export.json").exists():
                size = sum(p.stat().st_size for p in files)
                if shutil.disk_usage(folder).free < size + 8 * 2**30:
                    raise click.ClickException("Insufficient scratch space")
                measure(
                    folder, "export", ["src/run.py", "export", arm, folder, *options]
                )
            measure(folder, "beagle-" + task, ["src/run.py", "java", task, folder])


@click.group()
def cli():
    pass


@cli.command()
@click.argument("arm")
@click.option("--sites", type=click.IntRange(1))
@click.option("--pairs", type=click.IntRange(1), default=4)
@click.option("--real", is_flag=True)
@click.option(
    "--task", "tasks", type=click.Choice(["viterbi", *TASKS, *THREADS]), multiple=True
)
@click.option(
    "--method", "methods", type=click.Choice(["tsls", "beagle"]), multiple=True
)
@click.option("--rank", type=int, default=4)
@click.option("--seed", type=int, default=2026)
def batch(arm, sites, pairs, real, tasks, methods, rank, seed):
    if real and tasks and set(tasks) != {"joint"}:
        raise click.UsageError("Real array data support joint inference only")
    if not tasks:
        tasks = ("joint",) if real else ("viterbi", *TASKS)
    if any(t in THREADS for t in tasks) and pairs != 1:
        raise click.UsageError("Thread one pair with --pairs 1")
    series(arm, sites, pairs, real, tasks, methods or ("tsls", "beagle"), rank, seed)


@cli.command()
@click.argument("arm")
@click.argument("folder", type=click.Path(path_type=Path))
@click.option("--sites", type=int)
@click.option("--pairs", type=int)
@click.option("--real", is_flag=True)
def export(arm, folder, sites, pairs, real):
    panel = common.load(arm, sites, pairs, real)
    required = panel.ts.num_sites * (2 * panel.ts.num_samples + 200)
    if shutil.disk_usage(folder).free < required + 8 * 2**30:
        raise click.ClickException("Insufficient space for reference VCF")
    beagle.export_all(panel, folder)


@cli.command()
@click.argument("task")
@click.argument("folder", type=click.Path(path_type=Path))
def java(task, folder):
    beagle.execute(folder, task)


if __name__ == "__main__":
    cli()
