"""Replay sample matching on existing sc2ts and tsinfer ancestor references."""

import csv
import dataclasses
import itertools
import math
import time
from pathlib import Path

import click
import numpy as np
import tsinfer_hmm
import tskit
import tsls
import tszip
import zarr

import rice

DNA = ("A", "C", "G", "T")


@dataclasses.dataclass
class Workload:
    reference: tskit.TreeSequence
    queries: np.ndarray
    alleles: tuple | None
    mismatch: float
    rho: float


def sc2ts(root, count, penalty):
    ts = tszip.load(root / "sc2ts_viridian_v2.2.trees.tsz")
    bad_sites = np.flatnonzero(~np.isin(np.asarray(ts.sites_ancestral_state), DNA))
    bad_mutations = ~np.isin(np.asarray(ts.mutations_derived_state), DNA)
    drop = np.union1d(bad_sites, ts.mutations_site[bad_mutations])
    ts = ts.delete_sites(drop.astype(np.int32))
    if np.any(ts.edges_parent == 0) or np.any(ts.edges_child == 0):
        raise ValueError("Expected an isolated vestigial root")
    if any(tree.num_roots != 1 or tree.root != 1 for tree in ts.trees()):
        raise ValueError("Unexpected sc2ts root")
    # Decode just the sample_id field from the fixed-width metadata.
    nodes = ts.tables.nodes
    dtype = nodes.metadata_schema.numpy_dtype()
    records = np.frombuffer(nodes.metadata, dtype=dtype)
    ids = records["sample_id"][ts.samples()]
    path = root / "viridian_mafft_2024-10-14_v1.vcz.zip"
    with zarr.storage.ZipStore(path, mode="r") as store:
        vcz = zarr.open_group(store, mode="r")
        names = vcz["sample_id"][:10000].astype("S16")
        columns = np.flatnonzero(~np.isin(names, ids))[:count]
        if len(columns) != count:
            raise ValueError("Insufficient independent samples in the first chunk")
        rows = ts.sites_position.astype(int) - 1
        np.testing.assert_array_equal(
            vcz["variant_position"][:][rows], ts.sites_position
        )
        alleles = vcz["variant_allele"][:][rows, :4].astype("U1")
        np.testing.assert_array_equal(alleles, np.broadcast_to(DNA, alleles.shape))
        calls = vcz["call_genotype"].oindex[:, columns, 0][rows].T
        calls[(calls < 0) | (calls >= 4)] = -1
    mu = 0.0125
    rho = 1.1 * mu**penalty / (mu**penalty + (1 - 3 * mu) ** penalty)
    return Workload(ts, np.ascontiguousarray(calls), DNA, mu, rho)


def ancestors(root, arm, count, mismatch):
    directory = root / arm
    (checkpoint,) = (directory / "ancestor-checkpoint").glob("*.trees")
    ts = tskit.load(checkpoint)
    with (directory / "samples.tsv").open() as f:
        samples = csv.DictReader(f, delimiter="\t")
        columns = [int(s["column"]) for s in itertools.islice(samples, 0, count * 2, 2)]
    if len(set(columns)) != count:
        raise ValueError("Expected distinct diploid donors")
    data = rice.donors(arm, ts.sites_position, columns, root=root)
    ancestral = np.asarray(ts.sites_ancestral_state)
    match = data.alleles == ancestral[:, None]
    np.testing.assert_equal(match.sum(axis=1), 1)
    h = data.truth[:, ::2].T.copy()
    flip = match[:, 1] & (h >= 0)
    h[flip] = 1 - h[flip]
    return Workload(ts, h.astype(np.int8), None, mismatch, 0.01)


def make_index(work, legacy):
    ts = work.reference
    has_root = ts.edges_parent[-1] == 0
    if legacy != has_root:
        tables = ts.dump_tables()
        if legacy:
            tables.edges.add_row(0, ts.sequence_length, 0, 1)
        else:
            tables.edges.keep_rows(tables.edges.parent != 0)
        ts = tables.tree_sequence()
        del tables
    if legacy:
        return tsinfer_hmm.MatcherIndexes(
            ts, vestigial_root=False, alleles=work.alleles
        )
    return tsls.Index(ts, alleles=work.alleles)


@dataclasses.dataclass
class Result:
    wall: float
    cpu: float
    matcher_bytes: int
    left: np.ndarray
    parent: np.ndarray
    mismatches: int
    log_score: float


def match(work, index, h, legacy):
    ts = work.reference
    weighted = work.alleles is None
    rho = work.rho
    n = ts.num_nodes
    if not legacy and not weighted:
        rho = tsls.recombination_probability(rho, n)
    rates = np.full(ts.num_sites, rho)
    mu = np.full(ts.num_sites, work.mismatch)
    cpu = time.process_time()
    start = time.perf_counter()
    if legacy:
        matcher = tsinfer_hmm.AncestorMatcher(index, rates, mu, weight_by_n=weighted)
        matched = np.empty_like(h)
        left, _, parent = matcher.find_path(h, 0, len(h), matched)
    else:
        matcher = tsls.Viterbi(index, model="all_nodes")
        path = matcher.run(h, rates, mu)
        left = path.left
        parent = path.parent
        matched = path.matched_haplotype
    elapsed = time.perf_counter() - start
    cpu = time.process_time() - cpu
    errors = np.count_nonzero((h >= 0) & (matched != h))
    # Drop path-independent factors, including the score of a perfect match.
    odds = work.rho
    if weighted:
        odds = work.rho / (n * (1 - work.rho) + work.rho)
    match_prob = 1 - (1 if weighted else 3) * work.mismatch
    score = errors * math.log(work.mismatch / match_prob)
    score += (len(parent) - 1) * math.log(odds)
    return Result(
        elapsed, cpu, matcher.total_memory, left.copy(), parent.copy(), errors, score
    )


def replay(work):
    results = []
    for legacy in (True, False):
        start = time.perf_counter()
        index = make_index(work, legacy)
        setup = time.perf_counter() - start
        runs = [match(work, index, h, legacy) for h in work.queries]
        results.append((setup, runs))
        del index
    for j, h in enumerate(work.queries):
        old = results[0][1][j]
        new = results[1][1][j]
        same = np.array_equal(old.left, new.left) and np.array_equal(
            old.parent, new.parent
        )
        for engine, (setup, runs) in zip(("tsinfer-hmm", "tsls"), results, strict=True):
            result = runs[j]
            yield {
                "query": j,
                "engine": engine,
                "nodes": work.reference.num_nodes,
                "sites": len(h),
                "missing": np.sum(h < 0),
                "mismatch": work.mismatch,
                "rho": work.rho,
                "index_wall_s": setup,
                "wall_s": result.wall,
                "cpu_s": result.cpu,
                "matcher_bytes": result.matcher_bytes,
                "switches": len(result.left) - 1,
                "errors": result.mismatches,
                "log_score": result.log_score,
                "same_path": same,
                "same_score": math.isclose(
                    old.log_score, new.log_score, rel_tol=0, abs_tol=1e-8
                ),
            }


@click.command()
@click.argument(
    "dataset",
    type=click.Choice(
        ["sc2ts", "chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30"]
    ),
)
@click.option("--queries", type=click.IntRange(min=1), default=4)
@click.option(
    "--penalty", type=click.IntRange(2, 10), default=3, help="sc2ts mismatch penalty"
)
@click.option(
    "--mismatch",
    type=click.FloatRange(0, 0.5, min_open=True, max_open=True),
    default=1e-20,
    help="Rice mismatch probability",
)
@click.option("--output", type=click.Path(path_type=Path), required=True)
def main(dataset, queries, penalty, mismatch, output):
    if dataset == "sc2ts":
        work = sc2ts(Path("data/sc2ts"), queries, penalty)
    else:
        work = ancestors(Path("data/rice"), dataset, queries, mismatch)
    rows = [dict(dataset=dataset, **row) for row in replay(work)]
    output.parent.mkdir(exist_ok=True, parents=True)
    temp = output.with_suffix(".tmp")
    with temp.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(output)


if __name__ == "__main__":
    main()
