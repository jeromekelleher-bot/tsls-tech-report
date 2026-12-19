"""Copying-model sensitivity at the fixed study sites."""

import numpy as np
import tsls


def state_counts(index, rho):
    counts = np.asarray(index.num_tree_nodes)
    total = index.ts.num_nodes
    result = {"total_nodes": total, "sum_r": rho[1:].sum()}
    for name, values in (("active", counts), ("ratio", total / counts)):
        result.update(
            {
                name + "_min": values.min(),
                name + "_median": np.median(values),
                name + "_max": values.max(),
                name + "_cv": values.std() / values.mean(),
            }
        )
    for name, n in (("tree", counts), ("all", total)):
        result[name + "_odds"] = np.mean(tsls.switch_odds(rho, n)[1:])
    return result


def departures(ts):
    """Return sorted (destination site, departing node) keys.

    A node is active wherever it touches an edge. Project the half-open
    edge spans onto the retained sites before merging them by node. In
    sorted endpoint order a gap follows end i iff start i+1 exceeds it.
    """
    stride = ts.num_sites + 1
    left = ts.sites_position.searchsorted(ts.edges_left)
    right = ts.sites_position.searchsorted(ts.edges_right)
    keep = left < right
    nodes = np.concatenate((ts.edges_child[keep], ts.edges_parent[keep]))
    base = nodes.astype(np.int64) * stride
    starts = np.sort(base + np.tile(left[keep], 2))
    ends = np.sort(base + np.tile(right[keep], 2))
    gaps = ends[:-1] < starts[1:]
    node, site = (
        np.divmod(ends[np.r_[gaps, True]], stride) if len(ends) else (ends, ends)
    )
    mask = site < ts.num_sites
    return np.sort(site[mask] * ts.num_nodes + node[mask])


def changes(ts, path, exits):
    changed = path.parent[:-1] != path.parent[1:]
    site = ts.sites_position.searchsorted(path.left[1:][changed])
    keys = site * ts.num_nodes + path.parent[:-1][changed]
    idx = np.searchsorted(exits, keys)
    found = idx < len(exits)
    return len(keys), int(np.sum(exits[idx[found]] == keys[found]))


def departure_values(matrix, exits):
    """Decode only leaving nodes at the last site where they are active."""
    ts = matrix.ts
    site, node = np.divmod(exits, ts.num_nodes)
    values = np.empty(len(exits))
    cache = np.empty(ts.num_nodes)
    stamp = np.full(ts.num_nodes, -1, dtype=np.int32)
    tree = ts.first()
    parent = tree.parent_array
    positions = ts.sites_position
    boundaries = np.flatnonzero(np.diff(site)) + 1
    for start, stop in zip(
        np.r_[0, boundaries], np.r_[boundaries, len(site)], strict=True
    ):
        if start == stop:
            continue
        j = site[start] - 1
        while tree.interval.right <= positions[j]:
            if not tree.next():
                raise ValueError("Site outside tree sequence")
        nodes, weights = matrix.get_site(j)
        stamp[nodes] = j
        cache[nodes] = weights
        for k in range(start, stop):
            u = node[k]
            while stamp[u] != j:
                u = parent[u]
                if u == -1:
                    raise ValueError("Missing compressed ancestor")
            values[k] = cache[u]
    return values


def posterior(panel, model, rho):
    index = tsls.Index(panel.ts, alleles=panel.alleles)
    exits = departures(panel.ts)
    total = 0.0
    for truth in panel.truth.T:
        h = np.where(panel.typed, truth, -1)
        f = tsls.Forward(index, model=model).run(h, rho, panel.mismatch)
        norm = f.normalisation_factor.copy()
        prior = departure_values(f, exits)
        del f
        b = tsls.Backward(index, model=model).run(h, rho, panel.mismatch, norm)
        total += np.dot(prior, departure_values(b, exits))
        del b
    return {"departure_mass": total / panel.truth.shape[1], **state_counts(index, rho)}
