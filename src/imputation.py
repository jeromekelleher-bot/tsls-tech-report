"""Single-process workers for matching, imputation, and phasing."""

import time

import numpy as np
import tsls

import copying


def solve(
    panel, task, rank=4, *, model="conserving", gp=False, rate=1.0, diagnostics=False
):
    start = time.perf_counter()
    index = tsls.Index(panel.ts, alleles=panel.alleles)
    metrics = {"index_s": time.perf_counter() - start}
    rho = panel.switch_probability(rate)
    if diagnostics:
        metrics.update(copying.state_counts(index, rho))
    start = time.perf_counter()
    if task == "viterbi":
        solver = tsls.Viterbi(index, model=model)
        switches = errors = forced = 0
        if diagnostics:
            exits = copying.departures(panel.ts)
        for h in panel.truth.T:
            path = solver.run(h, rho, panel.mismatch)
            if diagnostics:
                changes, departures = copying.changes(panel.ts, path, exits)
                switches += changes
                forced += departures
            else:
                switches += len(path.parent) - 1
            errors += int(np.count_nonzero(path.matched_haplotype != h))
        metrics.update(breakpoints=switches, mismatches=errors)
        if diagnostics:
            metrics["departure_changes"] = forced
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
