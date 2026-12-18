"""One isolated stage of the expanded, 50-diploid benchmark."""

import json
import shutil
from dataclasses import replace
from pathlib import Path

import click
import numpy as np
import tskit

import beagle
import common
import imputation
import quality
import rice

CANADA = Path("data/canadian")
TASKS = ["joint", "imputation", "phasing", "viterbi"]


def canadian(arm, sites, pairs):
    with np.load(CANADA / "test100.npz") as data:
        ts = tskit.load(CANADA / f"{arm}.trees")
        if ts.num_samples != int(arm):
            raise ValueError("Mismatched reference panel")
        if ts.num_samples <= 100_000:
            retained = data["indices"]
            np.testing.assert_array_equal(ts.sites_position[retained], data["pos"])
            remove = np.setdiff1d(np.arange(ts.num_sites), retained)
            ts = ts.delete_sites(remove)
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        if sites is not None and sites < ts.num_sites:
            ts = ts.keep_intervals([[0, ts.sites_position[sites]]], simplify=False)
        return common.Panel(
            arm,
            ts,
            data["truth"][:sites, : 2 * pairs],
            data["typed"][:sites],
            data["cm"][:sites],
        )


def rice_panel(arm, sites, pairs, real, key, *, solve):
    q = rice.cached_queries(arm, n=pairs, stop=sites, paired=real, cache_key=key)
    ts = (
        rice.reference(arm, sites=sites, cache_key=key) if solve else rice.site_index(q)
    )
    np.testing.assert_array_equal(ts.sites_position, q.pos)
    # Convert the constant switch hazard to the distance units used by Panel.rho.
    cm = (q.pos - q.pos[0]) * (1e-5 * ts.num_samples / 400)
    return common.Panel(
        arm, ts, q.truth, q.typed, cm, q.alleles, q.observed if real else None
    )


def frequencies(panel, key, sites):
    if panel.canadian:
        return np.fromiter(
            (v.genotypes.mean() for v in panel.ts.variants()),
            dtype=float,
            count=panel.ts.num_sites,
        )
    masked = rice.cached_queries(panel.arm, stop=sites, cache_key=key)
    paired = rice.cached_queries(panel.arm, stop=sites, paired=True, cache_key=key)
    return rice.donor_frequency(panel.arm, masked, paired)


def export(panel, folder):
    required = 8 * 2**30
    if panel.canadian:
        required += panel.ts.num_sites * (2 * panel.ts.num_samples + 1000)
    if shutil.disk_usage(folder).free < required:
        raise click.ClickException("Insufficient space for reference export")
    beagle.export_all(panel, folder, tuned=not panel.canadian)


def save_json(path, data):
    tmp = path.with_suffix(".partial")
    tmp.write_text(
        json.dumps(data, default=lambda x: x.item(), allow_nan=False, indent=2)
    )
    tmp.replace(path)


def predict(panel, task, folder, rank, base):
    model = "conserving" if panel.canadian else "tree_nodes"
    metrics, pred = imputation.solve(panel, task, rank, model=model, gp=task == "joint")
    if pred:
        output = folder / f"{task}-tsls.npz"
        tmp = output.with_suffix(".partial")
        with tmp.open("wb") as stream:
            np.savez(stream, **pred)
        tmp.replace(output)
    save_json(folder / f"{task}-tsls.json", {**base, "model": model, **metrics})


def groups(panel, predictions):
    yield "all", panel, predictions
    if panel.observed is not None:
        meta = json.loads((rice.ROOT / "panel.json").read_text())
        names = meta["paired"][: panel.truth.shape[1] // 2]
        keep = np.array([not meta["paired_neighbours"][name] for name in names])
        if keep.any():
            subpanel = replace(
                panel,
                truth=panel.truth[:, keep.repeat(2)],
                observed=panel.observed[:, keep],
            )
            subset = {
                name: {key: values[:, keep] for key, values in pred.items()}
                for name, pred in predictions.items()
            }
            yield "unrelated", subpanel, subset


def score(panel, task, folder, method, freq, base):
    predictions = {}
    if method in ("tsls", "both"):
        with np.load(folder / f"{task}-tsls.npz") as data:
            predictions["tsls"] = dict(data)
    if method in ("beagle", "both"):
        predictions["beagle"] = beagle.read(panel, task, folder)
    rows = []
    for group, cohort, results in groups(panel, predictions):
        for engine, pred in results.items():
            comparator = results.get("beagle") if engine == "tsls" else None
            scores = quality.scores(cohort, task, pred, freq, comparator=comparator)
            for row in scores:
                rows.append(
                    {
                        **base,
                        "method": engine,
                        "group": group,
                        "pairs": cohort.truth.shape[1] // 2,
                        **row,
                    }
                )
    save_json(folder / f"{task}-scores.json", rows)


@click.command()
@click.argument("stage", type=click.Choice(["export", "tsls", "beagle", "score"]))
@click.argument("arm")
@click.argument("folder", type=click.Path(path_type=Path))
@click.option("--task", type=click.Choice(TASKS), default="joint")
@click.option("--key", required=True, help="Cache key derived from inputs and code")
@click.option("--sites", type=click.IntRange(1))
@click.option("--pairs", type=click.IntRange(1, 50), default=50)
@click.option("--real", is_flag=True)
@click.option("--rank", type=int, default=4)
@click.option("--method", type=click.Choice(["both", "beagle", "tsls"]), default="both")
def main(stage, arm, folder, task, key, sites, pairs, real, rank, method):
    if real and (arm.isdecimal() or task != "joint"):
        raise click.UsageError("HDRA requires a rice arm and joint inference")
    if task == "viterbi" and stage != "tsls":
        raise click.UsageError("Viterbi only uses the tsls stage")
    folder.mkdir(parents=True, exist_ok=True)
    if stage == "beagle":
        beagle.execute(folder, task, gp=task == "joint")
        return
    if arm.isdecimal():
        panel = canadian(arm, sites, pairs)
    else:
        panel = rice_panel(arm, sites, pairs, real, key, solve=stage == "tsls")
    if sites is not None and panel.ts.num_sites != sites:
        raise click.UsageError("Panel has fewer sites than requested")
    base = {
        "arm": arm,
        "n": panel.ts.num_samples,
        "task": task,
        "sites": panel.ts.num_sites,
        "pairs": pairs,
        "rank": rank,
        "real": real,
    }
    if stage == "export":
        export(panel, folder)
    elif stage == "tsls":
        predict(panel, task, folder, rank, base)
    else:
        freq = frequencies(panel, key, sites)
        score(panel, task, folder, method, freq, base)


if __name__ == "__main__":
    main()
