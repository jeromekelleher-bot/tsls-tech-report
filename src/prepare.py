"""Prepare the published Canadian archive or inspect already prepared inputs.

Adapted from tsls PR 49, verification/chr20/prepare.py (43acc70).
"""

import csv
import json
import tomllib
from pathlib import Path

import click
import numpy as np
import tskit
import zarr

import rice

ROOT = Path("data/canadian")
SIZES = (10, 100, 1000, 10000, 100000)


def inspect(root):
    data = np.load(root / "test.npz")
    order = np.load(root / "order.npy")
    assert len(np.unique(order)) == len(order) == 2853498
    assert data["truth"].shape == (141504, 16)
    assert data["typed"].sum() == 28402
    assert np.all(np.diff(data["cm"]) >= 0)
    previous = None
    for n in SIZES:
        ts = tskit.load(root / f"{n}.trees")
        assert ts.num_samples == n
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        # Avoid materialising the largest genotype matrix.
        sample = ts.genotype_matrix(samples=ts.samples()[:10])
        if previous is not None:
            np.testing.assert_array_equal(sample, previous)
        previous = sample
        print(n, ts.num_sites, ts.num_trees, ts.num_nodes)
        del ts


def prepare(root, archive):
    root.mkdir(exist_ok=False, parents=True)
    z = zarr.open_group(
        store=zarr.storage.ZipStore(archive, mode="r"),
        mode="r",
    )
    record = json.loads(
        z["provenances/record"][: z["provenances/record_offset"][1]].tobytes()
    )
    rm = record["parameters"]["recombination_rate"]
    x, r = (np.array(rm[k]["__ndarray__"]) for k in ("position", "rate"))
    cm = np.r_[0, np.cumsum(np.diff(x) * np.nan_to_num(r) * 100)]
    print("map", cm[-1], len(x))
    # Load only columns needed for simplification to stay within RAM.
    t = tskit.TableCollection(z.attrs["sequence_length"])

    def col(k):
        return z[k][:]

    t.nodes.set_columns(flags=col("nodes/flags").astype("u4"), time=col("nodes/time"))
    s = np.flatnonzero(t.nodes.flags & 1)
    ids = col("nodes/individual")[s].reshape(-1, 2)
    assert (
        np.all(ids[:, 0] == ids[:, 1])
        and len(np.unique(ids)) == len(ids)
        and ids.min() >= 0
    )
    rng = np.random.default_rng(7702392)
    order = rng.permutation(s.reshape(-1, 2)).flatten().astype("i4")
    np.save(root / "order", order)
    q = 16
    coords = col("coordinates")
    t.edges.set_columns(
        left=coords[col("edges/left")],
        right=coords[col("edges/right")],
        parent=col("edges/parent"),
        child=col("edges/child"),
    )
    print("edges loaded")
    t.sites.set_columns(
        position=coords[col("sites/position")],
        ancestral_state=col("sites/ancestral_state"),
        ancestral_state_offset=col("sites/ancestral_state_offset"),
    )
    del coords
    t.mutations.set_columns(
        **{
            k: col("mutations/" + k)
            for k in (
                "site",
                "node",
                "time",
                "parent",
                "derived_state",
                "derived_state_offset",
            )
        }
    )
    print("simplifying")
    t.simplify(order[: q + 100000], record_provenance=False)
    print("simplified", len(t.edges), len(t.sites))
    small = t.copy()
    small.simplify(np.arange(q + 10, dtype="i4"))
    ts = small.tree_sequence()
    g = ts.genotype_matrix()
    ref = g[:, q:]
    keep = (ref.min(1) == 0) & (ref.max(1) == 1)
    pos = ts.sites_position[keep]
    j = np.searchsorted(t.sites.position, pos)
    single = np.bincount(t.mutations.site, minlength=len(t.sites))[j] == 1
    pos = pos[single]
    truth = g[keep, :q][single]
    assert truth.min() == 0 and truth.max() == 1
    typed = rng.random(len(pos)) < 0.2
    print("sites", len(pos), typed.sum(), pos[:4])
    np.savez(root / "test", pos=pos, truth=truth, typed=typed, cm=np.interp(pos, x, cm))
    np.savetxt(
        root / "chr.map",
        np.column_stack([np.full(len(x), 20), np.arange(len(x)), cm, x + 1]),
        fmt="%d %d %.12f %d",
    )
    t.delete_sites(np.setdiff1d(np.arange(len(t.sites)), j[single]))
    t.simplify(np.arange(q, q + 100000, dtype="i4"))
    for n in [100000, 10000, 1000, 100, 10]:
        t.simplify(np.arange(n, dtype="i4"))
        assert np.array_equal(t.sites.position, pos)
        t.tree_sequence().dump(root / f"{n}.trees")
        print(n, len(t.edges))


def select_nodes(order, panel_size=1_000_000):
    """Keep the original eight pairs and take 42 pairs beyond the largest prefix."""
    end = 16 + panel_size
    targets = np.concatenate([order[:16], order[end : end + 84]])
    reference = order[16:end]
    assert len(targets) == 100
    assert len(np.unique(np.concatenate([targets, reference]))) == end + 84
    return targets, reference


def select_sites(tables, z, coords, small):
    """Keep original markers biallelic throughout the archive, including back mutations."""
    original = small.tables
    positions = coords[z["sites/position"][:]]
    old = np.searchsorted(positions, small.sites_position)
    np.testing.assert_array_equal(positions[old], small.sites_position)
    ancestral = z["sites/ancestral_state"][:]
    assert np.all(np.diff(z["sites/ancestral_state_offset"][:]) == 1)
    np.testing.assert_array_equal(ancestral[old], original.sites.ancestral_state)
    site = z["mutations/site"][:]
    derived = z["mutations/derived_state"][:]
    assert np.all(np.diff(z["mutations/derived_state_offset"][:]) == 1)
    # The ten-haplotype panel carries one original mutation at each site.
    np.testing.assert_array_equal(original.mutations.site, np.arange(len(old)))
    alt = ancestral.copy()
    alt[old] = original.mutations.derived_state
    other = (derived != ancestral[site]) & (derived != alt[site])
    eligible = np.ones(len(positions), dtype=bool)
    eligible[site[other]] = False
    indices = np.flatnonzero(eligible[old])
    selected = old[indices]
    offsets = np.arange(len(selected) + 1, dtype=np.uint32)
    tables.sites.set_columns(
        position=positions[selected],
        ancestral_state=ancestral[selected],
        ancestral_state_offset=offsets,
    )
    site_map = np.full(len(positions), -1, dtype=np.int32)
    site_map[selected] = np.arange(len(selected))
    mutations = np.flatnonzero(site_map[site] >= 0)
    parent = z["mutations/parent"][:][mutations]
    child = parent != tskit.NULL
    parent[child] = np.searchsorted(mutations, parent[child])
    tables.mutations.set_columns(
        site=site_map[site[mutations]],
        node=z["mutations/node"][:][mutations],
        time=z["mutations/time"][:][mutations],
        parent=parent,
        derived_state=derived[mutations],
        derived_state_offset=np.arange(len(mutations) + 1, dtype=np.uint32),
    )
    print(
        "sites retained",
        len(selected),
        "excluded",
        len(old) - len(selected),
        "mutations",
        len(mutations),
        flush=True,
    )
    return indices


def expand_panel(root, mode):
    """Extract additional disjoint targets or the million-haplotype reference."""
    order = np.load(root / "order.npy")
    targets, reference = select_nodes(order)
    output = root / ("test100.npz" if mode == "targets" else "1000000.trees")
    if output.exists():
        raise FileExistsError(output)
    partial = output.with_suffix(".partial")
    with zarr.storage.ZipStore(root / "simulated_chrom_20.ts.tsz", mode="r") as store:
        z = zarr.open_group(store=store, mode="r")
        small = tskit.load(root / "10.trees")
        coords = z["coordinates"][:]
        tables = tskit.TableCollection(z.attrs["sequence_length"])
        indices = select_sites(tables, z, coords, small)
        ids = z["nodes/individual"][:][order].reshape(-1, 2)
        np.testing.assert_array_equal(ids[:, 0], ids[:, 1])
        assert len(np.unique(ids)) == len(ids) and ids.min() >= 0
        del ids
        tables.nodes.set_columns(
            flags=z["nodes/flags"][:].astype("u4"), time=z["nodes/time"][:]
        )
        tables.edges.set_columns(
            left=coords[z["edges/left"][:]],
            right=coords[z["edges/right"][:]],
            parent=z["edges/parent"][:],
            child=z["edges/child"][:],
        )
        del coords
    samples = targets if mode == "targets" else reference
    print("simplifying to", len(samples), flush=True)
    tables.simplify(samples, filter_sites=False, record_provenance=False)
    ts = tables.tree_sequence()
    del tables
    print("edges", ts.num_edges, "nodes", ts.num_nodes, flush=True)
    if mode == "targets":
        truth = ts.genotype_matrix().astype(np.int8)
        data = np.load(root / "test.npz")
        np.testing.assert_array_equal(ts.sites_position, data["pos"][indices])
        np.testing.assert_array_equal(truth[:, :16], data["truth"][indices])
        assert truth.min() == 0 and truth.max() == 1
        with partial.open("wb") as stream:
            np.savez(
                stream,
                truth=truth,
                indices=indices,
                target_nodes=targets,
                typed=data["typed"][indices],
                cm=data["cm"][indices],
                pos=ts.sites_position,
            )
    else:
        data = np.load(root / "test100.npz")
        np.testing.assert_array_equal(data["indices"], indices)
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        np.testing.assert_array_equal(
            ts.simplify(ts.samples()[:10], filter_sites=False).genotype_matrix(),
            small.genotype_matrix()[indices],
        )
        ts.dump(partial)
    partial.replace(output)


def audit_arm(arm):
    folder = rice.ROOT / arm
    panel = json.loads((rice.ROOT / "panel.json").read_text())
    excluded = set(panel["paired"] + panel["masked"])
    assert len(excluded) == 100
    config = tomllib.loads((folder / "run.toml").read_text())
    samples = config["source"][0]["samples"]
    assert samples.startswith("^") and set(samples[1:].split(",")) == excluded
    with (folder / "samples.tsv").open() as f:
        donors = list(csv.DictReader(f, delimiter="\t"))
    assert len(donors) == 37870
    names = set()
    for a, b in zip(donors[::2], donors[1::2], strict=True):
        assert a["individual"] == b["individual"]
        assert a["column"] == b["column"]
        assert a["sample_id"] == b["sample_id"]
        assert (a["phase"], b["phase"]) == ("0", "1")
        names.add(a["sample_id"])
    assert len(names) == 18935 and names.isdisjoint(excluded)
    query = rice.queries(arm, n=50, stop=10000, paired=True)
    truth = query.truth[:, ::2] + query.truth[:, 1::2]
    known = query.observed >= 0
    return {
        "arm": arm,
        "sites": len(query.pos),
        "targets": len(query.names),
        "markers": query.typed.sum(),
        "called": known.sum(),
        "missing": query.typed.sum() * len(query.names) - known.sum(),
        "discordant": np.count_nonzero(truth[known] != query.observed[known]),
    }


@click.command()
@click.option(
    "--array-qc",
    is_flag=True,
    help="Verify donor exclusions and count observed array calls.",
)
@click.option(
    "--output",
    type=click.Path(path_type=Path),
    help="Create subsets in a new directory.",
)
@click.option("--root", type=click.Path(path_type=Path), default=ROOT)
@click.option("--expand", type=click.Choice(["targets", "million"]))
def main(output, root, array_qc, expand):
    if expand is not None:
        if output is not None or array_qc:
            raise click.UsageError("Run --expand separately")
        expand_panel(root, expand)
        return
    if array_qc:
        rows = [audit_arm(arm) for arm in rice.ARMS]
        path = Path("plot_data/array_qc.csv")
        with path.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return
    if output is not None:
        prepare(output, root / "simulated_chrom_20.ts.tsz")
        root = output
    inspect(root)


if __name__ == "__main__":
    main()
