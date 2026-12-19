"""Single-process workers for matching, imputation, phasing and placement."""

import json
import time
from pathlib import Path

import click
import numpy as np
import tsls

import common
import threading_demo


def solve(panel, task, rank=4, *, model="conserving", gp=False):
    start = time.perf_counter()
    index = tsls.Index(panel.ts, alleles=panel.alleles)
    metrics = {"index_s": time.perf_counter() - start}
    rho = panel.rho
    start = time.perf_counter()
    if task == "viterbi":
        solver = tsls.Viterbi(index, model=model)
        switches = errors = 0
        for h in panel.truth.T:
            path = solver.run(h, rho, panel.mismatch)
            switches += len(path.parent) - 1
            errors += int(np.count_nonzero(path.matched_haplotype != h))
        metrics.update(breakpoints=switches, mismatches=errors)
        pred = {}
    elif task == "imputation":
        solver = tsls.AlleleProbabilities(index, model=model)
        p = np.empty(panel.truth.shape)
        for i, h in enumerate(panel.truth.T):
            prob, _ = solver.run(np.where(panel.typed, h, -1), rho, panel.mismatch)
            p[:, i] = prob[:, 1]
        pred = {"probabilities": p, "dosage": p[:, ::2] + p[:, 1::2]}
    else:
        solver = tsls.Diploid(index, model=model)
        calls = panel.calls(task)
        pred = {
            "dosage": np.empty(calls.shape),
            "phase": np.empty(calls.shape, dtype=np.int8),
        }
        if gp:
            pred["gp"] = np.empty((*calls.shape, 3), dtype=np.float32)
        for i, g in enumerate(calls.T):
            result = solver.run(g, rho, panel.mismatch, rank=rank)
            known = g >= 0
            np.testing.assert_array_equal(
                result.haplotypes[:, known].sum(axis=0), g[known]
            )
            pred["dosage"][:, i] = result.dosage
            pred["phase"][:, i] = result.haplotypes[0]
            if gp:
                pred["gp"][:, i] = result.genotype_probabilities
    metrics["solve_s"] = time.perf_counter() - start
    return metrics, pred


def place(panel, mode, seed):
    truth = panel.truth[:, :2]
    if panel.alleles is not None:
        ancestral = tsls.Index(panel.ts).alleles[:, 0]
        flip = panel.alleles[:, 1] == ancestral
        truth = np.where(flip[:, None], 1 - truth, truth)
    return threading_demo.run(
        panel.ts, truth, panel.typed, panel.rho, panel.mismatch, mode, seed
    )


@click.command()
@click.argument("arm")
@click.argument("task")
@click.argument("folder", type=click.Path(path_type=Path))
@click.option("--sites", type=int)
@click.option("--pairs", type=int, default=4)
@click.option("--real", is_flag=True)
@click.option("--rank", type=int, default=4)
@click.option("--seed", type=int, default=2026)
def main(arm, task, folder, sites, pairs, real, rank, seed):
    folder.mkdir(parents=True, exist_ok=True)
    panel = common.load(arm, sites, pairs, real)
    if task.startswith("thread-"):
        result = place(panel, task.removeprefix("thread-"), seed)
    else:
        result, predictions = solve(panel, task, rank)
        if predictions:
            np.savez(folder / "predictions.npz", **predictions)
    result.update(n=panel.ts.num_samples, sites=panel.ts.num_sites)
    (folder / "metrics.json").write_text(json.dumps(result, default=int))


if __name__ == "__main__":
    main()
