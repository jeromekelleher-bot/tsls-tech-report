"""Prepare the published Canadian archive or inspect already prepared inputs.

Adapted from tsls PR 49, verification/chr20/prepare.py (43acc70).
"""

import json
from pathlib import Path

import click
import numpy as np
import tskit
import zarr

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


@click.command()
@click.option(
    "--output",
    type=click.Path(path_type=Path),
    help="Create subsets in a new directory.",
)
@click.option("--root", type=click.Path(path_type=Path), default=ROOT)
def main(output, root):
    if output is not None:
        prepare(output, root / "simulated_chrom_20.ts.tsz")
        root = output
    inspect(root)


if __name__ == "__main__":
    main()
