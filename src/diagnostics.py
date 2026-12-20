"""Audit existing phase calls and mutation traversals without fitting or rescoring."""

import json
from pathlib import Path

import click
import numpy as np
import tskit

import beagle
import expanded


def gap_counts(panel, task, phase, score):
    positions = panel.ts.sites_position
    j = np.argmax(np.diff(positions))
    gap = panel.ts.at((positions[j] + positions[j + 1]) / 2)
    assert gap.num_edges == 0 and gap.interval == (25_600_000, 29_400_000)
    switches = errors = hets = across = sole = sole_errors = 0
    for i, calls in enumerate(phase.T):
        left, right = panel.truth[:, 2 * i : 2 * i + 2].T
        keep = left != right
        if task == "joint":
            keep &= panel.typed
        k = np.count_nonzero(keep[: j + 1])
        orientation = left[keep] != calls[keep]
        assert 0 < k < len(orientation)
        changes = np.diff(orientation)
        count = np.count_nonzero(changes)
        wrong = min(np.count_nonzero(orientation), np.count_nonzero(~orientation))
        hets += len(orientation)
        switches += count
        errors += wrong
        if changes[k - 1]:
            across += 1
            if count == 1:
                sole += 1
                sole_errors += wrong
    assert switches == score["switches"] and hets == score["phase_hets"]
    np.testing.assert_allclose(errors / hets, score["hamming"])
    return across, sole, sole_errors, errors


def mutation_children(ts):
    """Count child edges of the union of mutation-to-root paths at each site."""
    total = 0
    for tree in ts.trees():
        if tree.num_sites == 0:
            continue
        for site in tree.sites():
            opened = set()
            for mutation in site.mutations:
                u = mutation.node
                while u != tskit.NULL and u not in opened:
                    opened.add(u)
                    total += tree.num_children(u)
                    u = tree.parent(u)
    return total / ts.num_sites


@click.command()
@click.argument("series", type=click.Path(exists=True, path_type=Path))
def audit(series):
    """Read pinned production outputs in SERIES from the report root."""
    print("donors task method across sole sole_errors total_errors", flush=True)
    for n in ("10000", "100000"):
        panel = expanded.canadian(n, None, 50)
        folder = series / f"{n}-all-masked"
        for task in ("phasing", "joint"):
            scores = json.loads((folder / f"{task}-scores.json").read_text())
            for method in ("tsls", "beagle"):
                if method == "tsls":
                    with np.load(folder / f"{task}-tsls.npz") as data:
                        phase = data["phase"]
                else:
                    phase = beagle.read(panel, task, folder)["phase"]
                (score,) = [
                    row
                    for row in scores
                    if row["group"] == row["stratum"] == "all"
                    and row["method"] == method
                ]
                counts = gap_counts(panel, task, phase, score)
                print(n, task, method, *counts, flush=True)
    for arm in ("chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30"):
        panel = expanded.rice_panel(arm, 100000, 50, False, series.name, solve=True)
        print(arm, panel.typed.sum(), mutation_children(panel.ts), flush=True)


if __name__ == "__main__":
    audit()
