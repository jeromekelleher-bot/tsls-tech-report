"""Place one diploid on a frozen reference ARG, following the rice prototype."""

from dataclasses import dataclass

import numpy as np
import tskit
import tsls


def parents_at_sites(ts, path):
    # tsls returns segments in reverse coordinate order.
    segments = np.searchsorted(path.right[::-1], ts.sites_position, side="right")
    return path.parent[::-1][segments]


def score(index, path, query, recombination, mismatch):
    """Reconstruct the conserving log weight, including forced switches."""
    ts = index.ts
    parents = parents_at_sites(ts, path)
    previous = np.roll(parents, 1)
    n = np.asarray(index.num_tree_nodes)
    transition = recombination / n + (parents == previous) * (1 - recombination)
    transition[0] = 1 / n[0]
    # Check the outgoing parent in every intervening tree, even without sites.
    first_sites = np.searchsorted(ts.sites_position, ts.breakpoints(as_array=True))
    for tree, j in zip(ts.trees(), first_sites[:-1], strict=True):
        if 0 < j < ts.num_sites:
            u = previous[j]
            if tree.parent(u) == tskit.NULL and tree.num_children(u) == 0:
                transition[j] = 1 / n[j]
    error = (query >= 0) & (query != path.matched_haplotype)
    emission = np.where(error, mismatch, 1 - mismatch)
    return float(np.log(transition).sum() + np.log(emission).sum())


@dataclass
class Placement:
    ts: tskit.TreeSequence
    calls: np.ndarray


def embed(index, paths, observations, desired=None):
    """Append two leaves and use terminal mutations to realise hard calls."""
    ts = index.ts
    tables = ts.dump_tables()
    time = float(ts.nodes_time.min()) - 1
    copied = np.array([path.matched_haplotype for path in paths])
    calls = np.where(observations >= 0, observations, copied)
    if desired is not None:
        # Keep the copied phase if possible. Break ambiguous 0/1 ties by row.
        change = (observations[0] < 0) & (calls.sum(axis=0) != desired)
        calls[0, change] = desired[change] == 2
        calls[1, change] = desired[change] >= 1
    for row, path in enumerate(paths):
        child = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=time)
        for left, right, parent in zip(path.left, path.right, path.parent, strict=True):
            tables.edges.add_row(left, right, parent, child)
        for j in np.flatnonzero(calls[row] != copied[row]):
            known = not tskit.is_unknown_time(ts.site(j).mutations[0].time)
            tables.mutations.add_row(
                site=j,
                node=child,
                derived_state=index.alleles[j, calls[row, j]],
                time=time if known else tskit.UNKNOWN_TIME,
            )
    tables.sort()
    tables.build_index()
    tables.compute_mutation_parents()
    placed = tables.tree_sequence()
    decoded = placed.genotype_matrix(samples=[ts.num_nodes, ts.num_nodes + 1])
    np.testing.assert_array_equal(decoded, calls.T)
    return Placement(placed, decoded)


def run(ts, truth, typed, recombination, mismatch, mode, seed):
    """Measure one workflow on biallelic sites in tskit allele order."""
    index = tsls.Index(ts)
    model = tsls.Viterbi(index, model="conserving")
    desired = None
    if mode in ("prephase", "joint"):
        counts = np.where(typed, truth.sum(axis=1), -1)
        result = tsls.Diploid(index, model="conserving").run(
            counts, recombination, mismatch, rank=4
        )
        observations = result.haplotypes
        if mode == "joint":
            desired = result.genotype_probabilities.argmax(axis=1)
    elif mode in ("wgs", "stochastic"):
        typed = np.ones(ts.num_sites, dtype=bool)
        observations = truth.T.astype(np.int8)
    else:
        raise ValueError(f"Unknown threading mode {mode}")

    paths = []
    changed = 0
    breaks = 0
    for row, query in enumerate(observations):
        path = model.run(query, recombination, mismatch)
        if mode == "stochastic":
            draw = model.run(query, recombination, mismatch, seed=2 * seed + row)
            np.testing.assert_allclose(
                score(index, path, query, recombination, mismatch),
                score(index, draw, query, recombination, mismatch),
                rtol=1e-10,
                atol=1e-9,
            )
            changed += np.count_nonzero(
                parents_at_sites(ts, draw) != parents_at_sites(ts, path)
            )
            breaks += len(np.setxor1d(draw.left, path.left))
            path = draw
        paths.append(path)
    placement = embed(index, paths, observations, desired)
    calls = placement.calls
    error = calls.sum(axis=1) - truth.sum(axis=1)
    np.testing.assert_array_equal(error[typed], 0)
    return {
        "edges": placement.ts.num_edges - ts.num_edges,
        "mutations": placement.ts.num_mutations - ts.num_mutations,
        "observed": int(typed.sum()),
        "discordant": int(np.count_nonzero(error[typed])),
        "hidden": int((~typed).sum()),
        "squared_error": int(np.sum(error[~typed] ** 2)),
        "changed_parents": int(changed),
        "changed_breakpoints": breaks,
    }
