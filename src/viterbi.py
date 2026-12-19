"""Replay sample matching on existing sc2ts and tsinfer ancestor references."""

import csv
import dataclasses
import gzip
import importlib.metadata
import itertools
import json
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

try:
    import _tsinfer
except ImportError:
    _tsinfer = None

DNA = ("A", "C", "G", "T")


@dataclasses.dataclass
class Workload:
    reference: tskit.TreeSequence
    queries: np.ndarray
    alleles: tuple | None
    mismatch: float
    rho: float | np.ndarray
    columns: np.ndarray | None = None
    divergence: np.ndarray | None = None
    heterozygotes: np.ndarray | None = None


def stratify(calls, ancestral, count):
    """Round-robin samples from lower, middle and upper divergence thirds."""
    known = calls >= 0
    divergence = np.sum(known & (calls != ancestral), axis=1)
    keep = np.flatnonzero(known.mean(axis=1) >= 0.99)
    order = keep[np.argsort(divergence[keep], kind="stable")]
    rng = np.random.default_rng(2026)
    size = len(order) // 3
    if count > 3 * size:
        raise ValueError("Too few independent high-call-rate queries")
    groups = [rng.permutation(group)[:size] for group in np.array_split(order, 3)]
    idx = np.column_stack(groups).ravel()[:count]
    return idx


def mosaics(calls):
    """Combine the first and third member of each divergence triplet."""
    midpoint = calls.shape[1] // 2
    return np.column_stack((calls[::3, :midpoint], calls[2::3, midpoint:]))


def sc2ts(root, count, penalty, version="2.3", recombinant=False):
    ts = tszip.load(root / f"sc2ts_viridian_v{version}.trees.tsz")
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
        rows = ts.sites_position.astype(int) - 1
        np.testing.assert_array_equal(
            vcz["variant_position"][:][rows], ts.sites_position
        )
        alleles = vcz["variant_allele"][:][rows, :4].astype("U1")
        np.testing.assert_array_equal(alleles, np.broadcast_to(DNA, alleles.shape))
        # Sample across the alignment without decompressing the whole archive.
        genotype = vcz["call_genotype"]
        width = genotype.chunks[1]
        last = genotype.shape[1] // width - 1
        blocks = np.linspace(0, last, 8, dtype=int) if version == "2.3" else [0]
        columns = []
        chunks = []
        ids.sort()
        for block in blocks:
            offset = block * width
            names = vcz["sample_id"][offset : offset + width].astype("S16")
            index = np.searchsorted(ids, names)
            absent = (index == len(ids)) | (
                ids[np.minimum(index, len(ids) - 1)] != names
            )
            selected = offset + np.flatnonzero(absent)[:128]
            if len(selected):
                columns.extend(selected)
                chunks.append(genotype.oindex[:, selected, 0][rows].T)
        calls = np.concatenate(chunks)
        calls[(calls < 0) | (calls >= 4)] = -1
    ancestral = encode(ts.sites_ancestral_state)
    if recombinant:
        count *= 3
    idx = np.arange(count)
    if version == "2.3":
        idx = stratify(calls, ancestral, count)
    calls = calls[idx]
    chosen = np.array(columns)[idx]
    if recombinant:
        calls = mosaics(calls)
        chosen = np.array(
            [f"{a}+{b}" for a, b in zip(chosen[::3], chosen[2::3], strict=True)]
        )
    divergence = np.sum((calls >= 0) & (calls != ancestral), axis=1)
    mu = 0.0125
    rho = 1.1 * mu**penalty / (mu**penalty + (1 - 3 * mu) ** penalty)
    return Workload(
        ts,
        np.ascontiguousarray(calls),
        DNA,
        mu,
        rho,
        chosen,
        divergence,
    )


def hdra(root, arm, positions, count):
    """Read allele labels and actual arrays without decoding WGS genotypes."""
    names = json.loads((root / "panel.json").read_text())["paired"][:count]
    if len(names) != count:
        raise ValueError("Too many HDRA queries")
    rows = np.load(root / arm / "site_to_vcz.npy")
    with zarr.storage.ZipStore(root / f"{arm[:4]}.vcz.zip", mode="r") as archive:
        store = zarr.open_group(store=archive, mode="r")
        rows = rice.match_rows(store, rows, positions)
        alleles = store["variant_allele"].oindex[rows, :].astype(object).astype(str)
    labels = rice.Calls(positions, alleles, np.empty((len(rows), 0), dtype=np.int8))
    assays = rice.markers(root, arm[3], labels)
    ids = rice.pair_ids(root)
    with gzip.open(root / "GSE71553_Matrix.csv.gz", "rb") as matrix:
        observed = rice.read_array(
            matrix, [ids[name] for name in names], assays, len(rows)
        )
    return rice.Queries(
        labels.pos,
        alleles,
        labels.truth,
        np.isin(np.arange(len(rows)), list(assays.values())),
        names,
        observed,
    )


def rice_queries(root, arm, ts, count, kind):
    if kind == "hdra":
        data = hdra(root, arm, ts.sites_position, count)
        # A haploid matcher cannot consume a heterozygous unphased call.
        het = (data.observed == 1).sum(axis=0)
        h = data.observed.T
        h[h == 1] = -1
        h[h == 2] = 1
        columns = None
    else:
        with (root / arm / "samples.tsv").open() as f:
            samples = csv.DictReader(f, delimiter="\t")
            columns = [
                int(s["column"]) for s in itertools.islice(samples, 0, count * 2, 2)
            ]
        if len(set(columns)) != count:
            raise ValueError("Expected distinct diploid donors")
        data = rice.donors(arm, ts.sites_position, columns, root=root)
        h = data.truth[:, ::2].T.copy()
        het = None
        if kind == "masked":
            typed = np.zeros(ts.num_sites, dtype=bool)
            typed[list(rice.markers(root, arm[3], data).values())] = True
            h[:, ~typed] = -1
    ancestral = np.asarray(ts.sites_ancestral_state)
    match = data.alleles == ancestral[:, None]
    np.testing.assert_equal(match.sum(axis=1), 1)
    flip = match[:, 1] & (h >= 0)
    h[flip] = 1 - h[flip]
    return Workload(
        ts,
        np.ascontiguousarray(h, dtype=np.int8),
        None,
        1e-20,
        0.01,
        columns=columns,
        heterozygotes=het,
    )


def ancestors(root, arm, count, mismatch, kind="wgs", recombination="constant"):
    directory = root / arm
    (checkpoint,) = (directory / "ancestor-checkpoint").glob("*.trees")
    ts = tskit.load(checkpoint)
    work = rice_queries(root, arm, ts, count, kind)
    work.mismatch = mismatch
    if recombination == "nam":
        cm = rice.genetic_map(arm, ts.sites_position, root=root)
        work.rho = -0.5 * np.expm1(-0.02 * np.diff(cm, prepend=cm[0]))
    return work


def encode(states):
    values = np.asarray(states)
    np.testing.assert_equal(np.isin(values, DNA).all(), True)
    return np.searchsorted(DNA, values.astype("U1")).astype(np.int8)


def restore(ts, viral):
    """Build the 0.5.1 matcher reference in site coordinates."""
    if _tsinfer is None or importlib.metadata.version("tsinfer") != "0.5.1":
        raise click.ClickException("Set PYTHONPATH as described in VITERBI.md")
    ancestral = np.zeros(ts.num_sites, dtype=np.int8)
    derived = np.ones(ts.num_mutations, dtype=np.int8)
    if viral:
        ancestral = encode(ts.sites_ancestral_state)
        derived = encode(ts.mutations_derived_state)
    builder = _tsinfer.TreeSequenceBuilder(
        np.full(ts.num_sites, 4 if viral else 2, dtype=np.uint64),
        ancestral_state=ancestral,
        max_nodes=ts.num_nodes,
        max_edges=ts.num_edges,
    )
    builder.restore_nodes(ts.nodes_time, ts.nodes_flags)
    left = np.searchsorted(ts.sites_position, ts.edges_left).astype(np.int32)
    right = np.searchsorted(ts.sites_position, ts.edges_right).astype(np.int32)
    # Intervals with no HMM sites do not enter the builder.
    keep = np.flatnonzero(left < right)
    order = keep[np.lexsort((left[keep], ts.edges_child[keep]))]
    del keep
    builder.restore_edges(
        left[order], right[order], ts.edges_parent[order], ts.edges_child[order]
    )
    del left, right, order
    builder.restore_mutations(
        ts.mutations_site, ts.mutations_node, derived, ts.mutations_parent
    )
    return builder


def make_index(work, legacy, release=False):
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
    if legacy and release:
        return restore(ts, work.alleles is not None)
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


def match(work, index, h, legacy, release=False):
    ts = work.reference
    weighted = work.alleles is None
    rho = work.rho
    n = ts.num_nodes
    if not legacy and not weighted:
        rho = tsls.recombination_probability(rho, n)
    if legacy and release and weighted and index.num_match_nodes != n:
        # Keep odds equal when the checkpoint contains unused nodes.
        odds = tsls.switch_odds(rho, n)
        rho = tsls.recombination_probability(odds, index.num_match_nodes)
    rates = np.full(ts.num_sites, rho)
    mu = np.full(ts.num_sites, work.mismatch)
    cpu = time.process_time()
    start = time.perf_counter()
    if legacy:
        module = _tsinfer if release else tsinfer_hmm
        matcher = module.AncestorMatcher(index, rates, mu, weight_by_n=weighted)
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
    if legacy and release:
        left = ts.sites_position[left]
        left[-1] = 0
    errors = np.count_nonzero((h >= 0) & (matched != h))
    # Drop path-independent factors, including the score of a perfect match.
    odds = work.rho
    if weighted:
        odds = work.rho / (n * (1 - work.rho) + work.rho)
    match_prob = 1 - (1 if weighted else 3) * work.mismatch
    score = errors * math.log(work.mismatch / match_prob)
    if np.ndim(odds):
        site = np.searchsorted(ts.sites_position, left[:-1])
        np.testing.assert_array_equal(ts.sites_position[site], left[:-1])
        score += np.log(odds[site]).sum()
    else:
        score += (len(parent) - 1) * math.log(odds)
    return Result(
        elapsed, cpu, matcher.total_memory, left.copy(), parent.copy(), errors, score
    )


def replay(work, release=False):
    results = []
    for legacy in (True, False):
        start = time.perf_counter()
        index = make_index(work, legacy, release)
        setup = time.perf_counter() - start
        runs = [match(work, index, h, legacy, release) for h in work.queries]
        results.append((setup, runs))
        del index
    for j, h in enumerate(work.queries):
        old = results[0][1][j]
        new = results[1][1][j]
        same = np.array_equal(old.left, new.left) and np.array_equal(
            old.parent, new.parent
        )
        for engine, (setup, runs) in zip(
            ("tsinfer-0.5.1" if release else "tsinfer-hmm", "tsls"),
            results,
            strict=True,
        ):
            result = runs[j]
            yield {
                "query": j,
                "engine": engine,
                "nodes": work.reference.num_nodes,
                "sites": len(h),
                "missing": np.sum(h < 0),
                "mismatch": work.mismatch,
                "rho": np.mean(work.rho),
                "column": None if work.columns is None else work.columns[j],
                "divergence": None if work.divergence is None else work.divergence[j],
                "masked_hets": None
                if work.heterozygotes is None
                else work.heterozygotes[j],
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
@click.option("--legacy", type=click.Choice(["port", "release"]), default="port")
@click.option(
    "--input",
    "kind",
    type=click.Choice(["wgs", "masked", "hdra", "recombinant"]),
    default="wgs",
)
@click.option(
    "--map", "recombination", type=click.Choice(["constant", "nam"]), default="constant"
)
@click.option("--version", type=click.Choice(["2.2", "2.3"]), default="2.3")
@click.option("--offset", type=click.IntRange(min=0), default=0)
def main(
    dataset,
    queries,
    penalty,
    mismatch,
    output,
    legacy,
    kind,
    recombination,
    version,
    offset,
):
    count = offset + queries
    if dataset == "sc2ts":
        if kind not in ("wgs", "recombinant") or recombination != "constant":
            raise click.UsageError("Input and map settings apply to rice only")
        if kind == "recombinant" and version != "2.3":
            raise click.UsageError("Synthetic controls require v2.3")
        work = sc2ts(Path("data/sc2ts"), count, penalty, version, kind == "recombinant")
    else:
        if kind == "recombinant":
            raise click.UsageError("Recombinant controls apply to sc2ts only")
        work = ancestors(
            Path("data/rice"), dataset, count, mismatch, kind, recombination
        )
    for field in ("queries", "columns", "divergence", "heterozygotes"):
        values = getattr(work, field)
        if values is not None:
            setattr(work, field, values[offset:])
    rows = []
    for row in replay(work, legacy == "release"):
        row["query"] += offset
        rows.append(
            dict(
                dataset=dataset,
                input=kind,
                map=recombination,
                legacy=legacy,
                version=version if dataset == "sc2ts" else None,
                penalty=penalty if dataset == "sc2ts" else None,
                **row,
            )
        )
    output.parent.mkdir(exist_ok=True, parents=True)
    temp = output.with_suffix(".tmp")
    with temp.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(output)


if __name__ == "__main__":
    main()
