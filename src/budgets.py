"""Match SARS-CoV-2 haplotypes at known distances from the sc2ts ARG.

Each query is the aligned sequence of a recent ARG sample plus a fixed
number of random mutations. Both engines match every query at each prune
threshold. Run prepare once, then run for each engine and batch (in any
order, one process each), then summarise on the resulting CSV files.
Set PYTHONPATH for tsinfer 0.5.1 as described in VITERBI.md.
"""

import collections
import csv
import ctypes
import fcntl
import hashlib
import math
import time
from pathlib import Path

import click
import numpy as np
import tsls
import tszip
import zarr

import matching_summary
import summarise
import viterbi

LEVELS = (0, 1, 2, 3, 4, 5, 10, 20)
REPLICATES = 10
RECENT_DAYS = 90
SEED = 2026
PENALTY = 4
MISMATCH = 0.0125
# Budgets in mismatches. None keeps every node.
BUDGETS = (1, 2, 3, None)
ENGINES = ("tsls", "tsinfer-0.5.1")
ROOT = Path("data/work/budgets")
ARG = Path("data/sc2ts/sc2ts_viridian_v2.3.trees.tsz")
ALIGNMENT = Path("data/sc2ts/viridian_mafft_2024-10-14_v1.vcz.zip")


def load_reference(path):
    """Load the ARG at the sites where every allele is a nucleotide."""
    ts = tszip.load(path)
    bad_sites = np.flatnonzero(
        ~np.isin(np.asarray(ts.sites_ancestral_state), viterbi.DNA)
    )
    bad_mutations = ~np.isin(np.asarray(ts.mutations_derived_state), viterbi.DNA)
    drop = np.union1d(bad_sites, ts.mutations_site[bad_mutations])
    ts = ts.delete_sites(drop.astype(np.int32))
    if np.any(ts.edges_parent == 0) or np.any(ts.edges_child == 0):
        raise ValueError("Expected an isolated vestigial root")
    if any(tree.num_roots != 1 or tree.root != 1 for tree in ts.trees()):
        raise ValueError("Unexpected sc2ts root")
    return ts


def recent_samples(ts, days=RECENT_DAYS):
    """Return the samples at most this many days older than the newest."""
    samples = ts.samples()
    age = ts.nodes_time[samples]
    return samples[age <= age.min() + days]


def sample_ids(ts, nodes):
    """Decode just the sample_id field from the fixed-width metadata."""
    table = ts.tables.nodes
    dtype = table.metadata_schema.numpy_dtype()
    return np.frombuffer(table.metadata, dtype=dtype)["sample_id"][nodes]


def read_alignment(path, positions, ids):
    """Return the aligned calls for each ID, with all but ACGT missing."""
    with zarr.storage.ZipStore(path, mode="r") as store:
        vcz = zarr.open_group(store, mode="r")
        rows = np.searchsorted(vcz["variant_position"][:], positions)
        np.testing.assert_array_equal(vcz["variant_position"][:][rows], positions)
        alleles = vcz["variant_allele"][:][rows, :4].astype("U1")
        np.testing.assert_array_equal(
            alleles, np.broadcast_to(viterbi.DNA, alleles.shape)
        )
        names = vcz["sample_id"][:].astype(ids.dtype)
        found = np.flatnonzero(np.isin(names, ids))
        column = dict(zip(names[found].tolist(), found.tolist(), strict=True))
        columns = np.array([column[name] for name in ids.tolist()])
        order = np.argsort(columns)
        calls = np.empty((len(ids), len(rows)), dtype=np.int8)
        genotypes = vcz["call_genotype"].oindex[:, columns[order], 0]
        calls[order] = genotypes[rows].T
    calls[(calls < 0) | (calls >= 4)] = viterbi.tskit.MISSING_DATA
    return calls


def select(ts, candidates, count, read):
    """
    Return the first candidates whose called sites all equal their own node
    in the ARG, with their calls and the number of candidates rejected.
    """
    nodes = []
    calls = []
    rejected = 0
    for start in range(0, len(candidates), count):
        block = candidates[start : start + count]
        observed = read(block)
        stored = ts.genotype_matrix(samples=block, alleles=viterbi.DNA).T
        same = np.all((observed < 0) | (observed == stored), axis=1)
        for node, h, keep in zip(block, observed, same, strict=True):
            if keep:
                nodes.append(node)
                calls.append(h)
            else:
                rejected += 1
            if len(nodes) == count:
                return np.array(nodes), np.array(calls), rejected
    raise ValueError(f"Only {len(nodes)} of {count} samples match their ARG node")


def mutate(h, count, rng):
    """Change the base at this many distinct called sites."""
    h = h.copy()
    sites = rng.choice(np.flatnonzero(h >= 0), count, replace=False)
    h[sites] = (h[sites] + rng.integers(1, 4, size=count)) % 4
    return h


def prune_threshold(budget):
    """
    Return the threshold that sc2ts uses for a cost budget below that of a
    switch, or None to keep every node.

    Both engines compare it with a node's value relative to the best node,
    and return an optimal path if there is one within the budget. They treat
    a node below it differently: tsinfer raises its value to the threshold,
    and tsls drops it to the smallest value there is. Paths that cost more
    than the budget can therefore differ between the engines.
    """
    if budget is None:
        return None
    if budget >= PENALTY:
        raise ValueError("Budgets that allow a switch are not supported")
    return tsls.path_threshold(budget, MISMATCH, len(viterbi.DNA))


def switch_odds():
    match = (1 - 3 * MISMATCH) ** PENALTY
    return 1.1 * MISMATCH**PENALTY / (MISMATCH**PENALTY + match)


def memory_mib(field):
    status = Path("/proc/self/status").read_text()
    return int(status.split(field + ":")[1].split()[0]) / 1024


def reset_peak():
    """Return free memory to the system and restart the peak RSS counter."""
    ctypes.CDLL(None).malloc_trim(0)
    Path("/proc/self/clear_refs").write_text("5")


def match(ts, index, h, engine, budget):
    """Match one haplotype with a new matcher and return a row of results."""
    threshold = prune_threshold(budget)
    odds = switch_odds()
    rho = odds
    if engine == "tsls":
        rho = tsls.recombination_probability(odds, ts.num_nodes)
    rates = np.full(ts.num_sites, rho)
    mu = np.full(ts.num_sites, MISMATCH)
    reset_peak()
    before = memory_mib("VmRSS")
    cpu = time.process_time()
    start = time.perf_counter()
    if engine == "tsls":
        matcher = tsls.Viterbi(index, model="all_nodes")
        setup = time.perf_counter() - start
        path = matcher.run(h, rates, mu, prune_threshold=threshold)
        parent = path.parent
        matched = path.matched_haplotype
        left = path.left
    else:
        options = {} if threshold is None else {"likelihood_threshold": threshold}
        matcher = viterbi._tsinfer.AncestorMatcher(
            index, rates, mu, weight_by_n=False, **options
        )
        setup = time.perf_counter() - start
        matched = np.empty_like(h)
        left, _, parent = matcher.find_path(h, 0, len(h), matched)
    wall = time.perf_counter() - start
    cpu = time.process_time() - cpu
    peak = memory_mib("VmHWM")
    if engine != "tsls":
        # Site indices to the genomic coordinates that tsls uses.
        left = ts.sites_position[left]
        left[-1] = 0
    digest = hashlib.sha256(np.asarray(left, dtype=np.float64).tobytes())
    digest.update(np.asarray(parent, dtype=np.int64).tobytes())
    errors = np.count_nonzero((h >= 0) & (matched != h))
    switches = len(parent) - 1
    error_odds = MISMATCH / (1 - 3 * MISMATCH)
    return {
        "budget": "none" if budget is None else str(budget),
        "threshold": 0 if threshold is None else threshold,
        "wall_s": wall,
        "setup_s": setup,
        "cpu_s": cpu,
        "traceback_mib": matcher.total_memory / 2**20,
        "rss_before_mib": before,
        "rss_peak_mib": peak,
        "errors": errors,
        "switches": switches,
        "log_score": errors * math.log(error_odds) + switches * math.log(odds),
        "path": digest.hexdigest()[:16],
    }


def query_order(size, batch):
    """Cycle through all starting positions without changing query IDs."""
    return [(3 * batch + i) % size for i in range(size)]


def replay(ts, queries, engine, *, batch=0, peak_lock=None):
    """Yield a row for each query and budget, sharing one index."""
    work = viterbi.Workload(ts, queries, viterbi.DNA, MISMATCH, switch_odds())
    start = time.perf_counter()
    index = viterbi.make_index(work, legacy=engine != "tsls", release=True)
    setup = time.perf_counter() - start
    # An unrecorded match, so that the first row is not a cold start.
    match(ts, index, queries[0], engine, BUDGETS[0])
    for j in query_order(len(queries), batch):
        h = queries[j]
        for budget in BUDGETS:
            if peak_lock is not None and (
                LEVELS[j] == 20 or (LEVELS[j] == 10 and budget is None)
            ):
                # Any wait happens outside match(), before resetting peak RSS.
                with peak_lock.open("a") as lock:
                    fcntl.flock(lock, fcntl.LOCK_EX)
                    row = match(ts, index, h, engine, budget)
            else:
                row = match(ts, index, h, engine, budget)
            yield {"query": j, "engine": engine, "index_s": setup, **row}


def optimal(row, exact):
    """A pruned path is optimal if it scores as well as the unpruned one."""
    return float(row["log_score"]) >= float(exact["log_score"]) - 1e-8


def summary(rows):
    """Stratify by engine, budget and number of mutations."""
    lookup = {(r["engine"], r["budget"], r["query"]): r for r in rows}
    groups = collections.defaultdict(list)
    for row in rows:
        groups[row["engine"], row["budget"], int(row["mutations"])].append(row)
    for (engine, budget, level), group in sorted(groups.items()):
        out = {"engine": engine, "budget": budget, "mutations": level}
        out["queries"] = len(group)
        for name in ("wall_s", "setup_s", "traceback_mib", "rss_peak_mib"):
            values = [float(r[name]) for r in group]
            out.update(
                {
                    f"{name}_{k}": v
                    for k, v in matching_summary.distribution(values).items()
                }
            )
        out["optimal"] = sum(
            optimal(r, lookup[engine, "none", r["query"]]) for r in group
        )
        (other,) = set(ENGINES) - {engine}
        pairs = [
            (r, lookup[other, budget, r["query"]])
            for r in group
            if (other, budget, r["query"]) in lookup
        ]
        out["paired"] = len(pairs)
        out["same_score"] = sum(
            math.isclose(
                float(a["log_score"]), float(b["log_score"]), rel_tol=0, abs_tol=1e-8
            )
            for a, b in pairs
        )
        out["same_path"] = sum(a["path"] == b["path"] for a, b in pairs)
        yield out


@click.group()
def main():
    pass


@main.command()
@click.option("--arg", type=click.Path(path_type=Path), default=ARG)
@click.option("--alignment", type=click.Path(path_type=Path), default=ALIGNMENT)
@click.option(
    "--queries", type=click.Path(path_type=Path), default=ROOT / "queries.npz"
)
def prepare(arg, alignment, queries):
    """Choose the samples, add the mutations and save the queries."""
    if queries.exists():
        raise click.ClickException(f"{queries} exists")
    ts = load_reference(arg)
    rng = np.random.default_rng(SEED)
    recent = recent_samples(ts)
    count = len(LEVELS) * REPLICATES

    def read(nodes):
        return read_alignment(alignment, ts.sites_position, sample_ids(ts, nodes))

    nodes, calls, rejected = select(ts, rng.permutation(recent), count, read)
    # Accepted samples are in random order, so cycling through the levels
    # allocates them at random. Each batch has one query per level.
    levels = np.tile(LEVELS, REPLICATES)
    h = np.array([mutate(h, m, rng) for h, m in zip(calls, levels, strict=True)])
    np.testing.assert_array_equal(np.sum(h != calls, axis=1), levels)
    queries.parent.mkdir(exist_ok=True, parents=True)
    temp = queries.with_suffix(".tmp")
    with temp.open("wb") as f:
        np.savez_compressed(f, queries=h, mutations=levels, nodes=nodes)
    temp.replace(queries)
    missing = np.sum(h < 0, axis=1)
    age = ts.nodes_time[nodes] - ts.nodes_time[ts.samples()].min()
    print(f"{ts.num_nodes} nodes, {ts.num_sites} sites")
    print(f"{len(recent)} samples from the last {RECENT_DAYS} days")
    print(f"{rejected} rejected: called sites differ from their ARG node")
    print(f"Days before the newest sample: {age.min():.0f} to {age.max():.0f}")
    print("Missing sites per query, min, quartiles and max:")
    print(np.percentile(missing, [0, 25, 50, 75, 100]).astype(int))


@main.command("run")
@click.option("--engine", type=click.Choice(ENGINES), required=True)
@click.option("--batch", type=click.IntRange(0, REPLICATES - 1), required=True)
@click.option("--arg", type=click.Path(path_type=Path), default=ARG)
@click.option(
    "--queries", type=click.Path(path_type=Path), default=ROOT / "queries.npz"
)
@click.option("--output", type=click.Path(path_type=Path), required=True)
@click.option("--peak-lock", type=click.Path(path_type=Path, dir_okay=False))
def run_batch(engine, batch, arg, queries, output, peak_lock):
    """Match one query per level at every budget with one engine."""
    with np.load(queries) as data:
        rows = slice(batch * len(LEVELS), (batch + 1) * len(LEVELS))
        h = np.ascontiguousarray(data["queries"][rows])
        levels = data["mutations"][rows]
    ts = load_reference(arg)
    np.testing.assert_array_equal(levels, LEVELS)
    if h.shape != (len(LEVELS), ts.num_sites):
        raise click.ClickException("The queries are for a different reference")
    results = []
    for row in replay(ts, h, engine, batch=batch, peak_lock=peak_lock):
        j = row.pop("query")
        results.append(
            {
                "query": batch * len(LEVELS) + j,
                "mutations": levels[j],
                "missing": np.sum(h[j] < 0),
                **row,
            }
        )
        print(results[-1], flush=True)
    output.parent.mkdir(exist_ok=True, parents=True)
    summarise.write(output, results)


@main.command("summarise")
@click.argument(
    "results",
    nargs=-1,
    required=True,
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
)
@click.option(
    "--output", type=click.Path(path_type=Path, file_okay=False), required=True
)
def summarise_results(results, output):
    """Combine the batches, and write a summary of each stratum."""
    rows = []
    for path in results:
        with path.open() as f:
            rows.extend(csv.DictReader(f))
    keys = {(r["engine"], r["query"], r["budget"]) for r in rows}
    if len(keys) != len(rows):
        raise click.ClickException("The same match appears more than once")
    rows.sort(key=lambda r: (r["engine"], int(r["query"]), r["budget"]))
    strata = list(summary(rows))
    output.mkdir(exist_ok=True, parents=True)
    summarise.write(output / "matching.csv", rows)
    summarise.write(output / "summary.csv", strata)
    expected = len(ENGINES) * len(BUDGETS) * len(LEVELS) * REPLICATES
    print(f"{len(rows)} of {expected} matches")


if __name__ == "__main__":
    main()
