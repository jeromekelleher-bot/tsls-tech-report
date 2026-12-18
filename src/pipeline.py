"""Serial benchmark schedule. Continue independent work after a failed batch."""

import csv
import fcntl
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import click

import rice
import run
import summarise

WORK = Path("data/work")
LEGACY = WORK / "matching"


def plan():
    for n in ("10", "100"):
        yield ("batch", n)
        yield from placements(n)
    for rank in (2, 8):
        yield (
            "batch",
            "10",
            "--method",
            "tsls",
            "--task",
            "joint",
            "--task",
            "phasing",
            "--rank",
            str(rank),
        )
    arms = list(rice.ARMS)
    yield from placements(arms[0])
    yield ("batch", arms[0], "--sites", "10000")
    for n in ("1000", "10000", "100000"):
        yield from placements(n)
        yield ("batch", n, "--task", "viterbi")
    yield ("batch", "1000")
    for arm in arms[1:]:
        yield from placements(arm)
        yield ("batch", arm, "--sites", "10000")
    for mismatch in ("1e-20", "1e-10", "1e-5"):
        yield ("match", arms[0], "--mismatch", mismatch)
    yield ("batch", "10000")
    for arm in arms:
        yield ("batch", arm, "--sites", "10000", "--pairs", "50", "--real")
    for penalty in ("3", "2", "4"):
        yield ("match", "sc2ts", "--penalty", penalty)
    yield ("batch", "100000")


def placements(arm):
    prefix = ("batch", arm, "--sites", "2048", "--pairs", "1")
    args = [item for task in run.THREADS for item in ("--task", task)]
    yield (*prefix, *args)
    yield (*prefix, "--task", "thread-stochastic", "--seed", "2027")


def matching(jobs):
    rows = []
    for job in jobs:
        _, arm, _, value = job
        path = LEGACY / f"{arm}-{value}.csv"
        if not path.exists():
            continue
        with path.open() as f:
            data = list(csv.DictReader(f))
        old = [r for r in data if r["engine"] == "tsinfer-hmm"]
        new = [r for r in data if r["engine"] == "tsls"]
        assert [x["query"] for x in old] == [x["query"] for x in new]
        first = old[0]
        record = {
            "label": f"{arm}  {value}",
            "queries": len(old),
            "sites": first["sites"],
            "nodes": first["nodes"],
            "rho": first["rho"],
            "mismatch": first["mismatch"],
            "equal_score": sum(r["same_score"] == "True" for r in old),
            "equal_path": sum(r["same_path"] == "True" for r in old),
        }
        for engine, group in (("old", old), ("tsls", new)):
            for metric in ("wall_s", "cpu_s", "switches", "errors"):
                record[f"{engine}_{metric}"] = sum(float(r[metric]) for r in group)
            record[f"{engine}_peak_bytes"] = max(int(r["matcher_bytes"]) for r in group)
            record[f"{engine}_index_s"] = group[0]["index_wall_s"]
        record["speedup"] = record["old_wall_s"] / record["tsls_wall_s"]
        rows.append(record)
    if rows:
        summarise.write(Path("plot_data/matching.csv"), rows)


def execute(job):
    kind, arm, *args = job
    if kind == "batch":
        cmd = ["src/run.py", *job]
    else:
        count = "2" if arm == "sc2ts" else "4"
        output = LEGACY / f"{arm}-{args[-1]}.csv"
        cmd = [
            "src/viterbi.py",
            arm,
            *args,
            "--queries",
            count,
            "--output",
            str(output),
        ]
    subprocess.run(
        ["timeout", "18h", sys.executable, *cmd],
        check=True,
        env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"),
    )


@click.command()
@click.option("--start", type=int, default=1)
@click.option("--stop", type=int)
@click.option("--dry-run", is_flag=True)
@click.option("--summarise-matching", is_flag=True)
def main(start, stop, dry_run, summarise_matching):
    jobs = list(plan())
    if summarise_matching:
        matching([job for job in jobs if job[0] == "match"])
        return
    WORK.mkdir(exist_ok=True, parents=True)
    with (WORK / "queue.lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        failed = []
        for number, job in enumerate(jobs[start - 1 : stop], start):
            print(number, *job, flush=True)
            if dry_run:
                continue
            status = "complete"
            try:
                execute(job)
            except subprocess.CalledProcessError as exc:
                status = f"failed ({exc.returncode})"
                failed.append(number)
            with (WORK / "queue.jsonl").open("a") as f:
                print(
                    json.dumps(
                        {
                            "job": job,
                            "number": number,
                            "status": status,
                            "time": time.time(),
                        }
                    ),
                    file=f,
                )
        if failed:
            raise click.ClickException(f"Check failed jobs {failed}")


if __name__ == "__main__":
    main()
