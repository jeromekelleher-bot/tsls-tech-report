"""Read rice query haplotypes and reproduce donor-only tree sequences."""

import csv
import gzip
import json
import random
import re
import subprocess
import tarfile
import tomllib
import zipfile
from dataclasses import dataclass
from pathlib import Path

import click
import numpy as np
import tskit
import zarr

ROOT = Path("data/rice")
ARMS = {
    "chr2-left-t24": 7620,
    "chr2-right-t40": 8440,
    "chr3-left-t34": 7906,
    "chr3-right-t30": 10601,
}
MAP = "HDRA-G6-4-SNP-MAP/HDRA-G6-4-final-snp-map.tsv"
DOSAGE = {b"AA": 0, b"AB": 1, b"BB": 2, b"NoCall": -1}


@dataclass
class Calls:
    pos: np.ndarray
    alleles: np.ndarray
    truth: np.ndarray


@dataclass
class Queries(Calls):
    typed: np.ndarray
    names: list[str]
    observed: np.ndarray


def read_calls(store, rows, columns):
    """Keep the original VCZ allele order even where ALT is ancestral."""
    pos = store["variant_position"].oindex[rows]
    alleles = store["variant_allele"].oindex[rows, :].astype(object).astype(str)
    gt = store["call_genotype"]
    truth = np.empty((len(rows), 2 * len(columns)), dtype=np.int8)
    for i in range(0, len(rows), 5000):
        batch = rows[i : i + 5000]
        block = gt.oindex[batch, list(columns), :]
        truth[i : i + len(batch)] = block.reshape(len(batch), -1)
    if np.any((truth < 0) | (truth > 1)):
        raise ValueError("Expected complete biallelic WGS calls")
    return Calls(pos, alleles, truth)


def match_rows(store, rows, positions):
    available = store["variant_position"][:][rows]
    indices = np.searchsorted(available, positions)
    np.testing.assert_array_equal(available[indices], positions)
    return rows[indices]


def donors(arm, positions, columns, root=ROOT):
    """Read phased VCZ columns in the requested order for ancestor matching."""
    rows = np.load(root / arm / "site_to_vcz.npy")
    with zarr.storage.ZipStore(root / f"{arm[:4]}.vcz.zip", mode="r") as archive:
        store = zarr.open_group(store=archive, mode="r")
        return read_calls(store, match_rows(store, rows, positions), columns)


def markers(root, chrom, calls):
    """Map assay IDs to rows by exact position and both nucleotides."""
    contig = f"Chr{chrom}".encode()
    matches = {}
    with tarfile.open(root / "markers.tar.gz") as archive:
        for line in archive.extractfile(MAP):
            assay, chromosome, bp, ref, alt, _ = line.split()
            if chromosome == contig and calls.pos[0] <= int(bp) <= calls.pos[-1]:
                key = (int(bp), ref.decode(), alt.decode())
                matches.setdefault(key, []).append(assay)
    return {
        assay: i
        for i, (p, pair) in enumerate(zip(calls.pos, calls.alleles, strict=True))
        for assay in matches.get((p, *pair), [])
    }


def read_array(matrix, samples, assays, num_sites):
    """Read only matching GEO calls, keeping conflicting duplicate assays missing."""
    header = next(matrix).rstrip().split(b",")
    columns = [header.index(name.encode()) for name in samples]
    observed = np.full((num_sites, len(samples)), -1, dtype=np.int8)
    seen = set()
    found = set()
    for line in matrix:
        marker = line.split(b",", 1)[0]
        if marker in assays:
            site = assays[marker]
            fields = line.rstrip().split(b",")
            dosage = np.array([DOSAGE[fields[j]] for j in columns], dtype=np.int8)
            if site in seen:
                dosage[observed[site] != dosage] = -1
            observed[site] = dosage
            seen.add(site)
            found.add(marker)
            if len(found) == len(assays):
                break
    if found != set(assays):
        raise ValueError("Incomplete GEO matrix")
    return observed


def pair_ids(root):
    with (root / "truth-pairs.tsv").open() as f:
        return {
            r["ena_sample"]: r["sample_id"] for r in csv.DictReader(f, delimiter="\t")
        }


def queries(
    arm="chr2-left-t24",
    *,
    n=4,
    start=0,
    stop=None,
    paired=False,
    root=ROOT,
    positions=None,
):
    """Select the first n diploids from the designated held-out target list."""
    panel = json.loads((root / "panel.json").read_text())
    names = panel["paired" if paired else "masked"][:n]
    if len(names) != n:
        raise ValueError("Too many targets")
    rows = np.load(root / arm / "site_to_vcz.npy")
    with zarr.storage.ZipStore(root / f"{arm[:4]}.vcz.zip", mode="r") as archive:
        store = zarr.open_group(store=archive, mode="r")
        if positions is not None:
            rows = match_rows(store, rows, positions)
        else:
            rows = rows[start:stop]
        ids = list(store["sample_id"][:])
        calls = read_calls(store, rows, [ids.index(name) for name in names])
    assays = markers(root, arm[3], calls)
    typed = np.zeros(len(rows), dtype=bool)
    typed[list(assays.values())] = True
    if paired:
        ids = pair_ids(root)
        with gzip.open(root / "GSE71553_Matrix.csv.gz", "rb") as matrix:
            observed = read_array(
                matrix, [ids[name] for name in names], assays, len(rows)
            )
    else:
        observed = calls.truth.reshape(len(rows), n, 2).sum(axis=2, dtype=np.int8)
        observed[~typed] = -1
    return Queries(calls.pos, calls.alleles, calls.truth, typed, names, observed)


def fingerprints(store):
    # Sample common markers from distributed chunks, avoiding a whole-genome read.
    gt = store["call_genotype"]
    width = gt.chunks[0]
    blocks = []
    for chunk in np.linspace(0, gt.shape[0] // width - 1, 32, dtype=int):
        calls = gt[chunk * width : (chunk + 1) * width]
        dosage = calls.sum(axis=2, dtype=np.int8)
        freq = dosage.mean(axis=1) / 2
        common = (freq > 0.1) & (freq < 0.9) & (calls.min(axis=(1, 2)) >= 0)
        markers = dosage[common]
        if len(markers):
            indices = np.linspace(0, len(markers) - 1, min(32, len(markers)), dtype=int)
            blocks.append(markers[indices])
    return np.ascontiguousarray(np.vstack(blocks).T)


def choose(ids, paired, markers, count=50):
    rng = random.Random(42)
    columns = {name: j for j, name in enumerate(ids)}
    groups = {}
    for name in sorted(set(ids) - set(paired)):
        prefix = re.match("[A-Za-z]+", name).group()
        groups.setdefault(prefix, []).append(name)
    total = sum(map(len, groups.values()))
    quotas = {k: len(v) * count / total for k, v in groups.items()}
    sizes = {k: int(q) for k, q in quotas.items()}
    order = sorted(groups, key=lambda k: sizes[k] - quotas[k])
    for key in order[: count - sum(sizes.values())]:
        sizes[key] += 1

    def neighbours(name):
        diff = np.count_nonzero(markers != markers[columns[name]], axis=1)
        return [
            ids[i]
            for i in np.flatnonzero(diff <= 0.01 * markers.shape[1])
            if ids[i] != name
        ]

    matches = {name: neighbours(name) for name in paired}
    extra = []
    for key, names in groups.items():
        rng.shuffle(names)
        for _ in range(sizes[key]):
            name = names.pop()
            while neighbours(name):
                name = names.pop()
            extra.append(name)
    return {
        "paired": paired,
        "masked": extra,
        "marker_count": markers.shape[1],
        "strata": sizes,
        "paired_neighbours": matches,
    }


CENTROMERES = {"2": 13_600_000, "3": 19_400_000}


def arm_bounds(chrom, length, arm):
    split = CENTROMERES[chrom]
    if arm == "left":
        return slice(1, split + 1)
    return slice(split + 1, length + 1)


def configure(store_path, panel_path, out, arm):
    store = zarr.open_group(store_path, mode="r")
    panel = json.loads(panel_path.read_text())
    excluded = panel["paired"] + panel["masked"]
    ids = list(store["sample_id"][:])
    assert len(set(ids)) == len(ids) == 19035
    assert len(set(excluded)) == len(excluded) == 100
    assert set(excluded) <= set(ids)
    pos = store["variant_position"]
    chrom = str(store["contig_id"][0])
    bounds = arm_bounds(chrom, int(store["contig_length"][0]), arm)
    first = bounds.start
    last = bounds.stop - 1
    offset, stop = np.searchsorted(pos[:], [first, bounds.stop])
    count = stop - offset
    region = f"{chrom}:{first}-{last}"
    selection = f"""path = "{store_path.resolve()}"
regions = "{region}"
include = 'TYPE="snp" & N_ALT=1'
"""
    config = f"""[[source]]
name = "rice"
samples = "^{",".join(excluded)}"
{selection}
[ancestral_state]
field = "variant_AA"
{selection}
[[ancestors]]
name = "ancestors"
path = "{out}/ancestors.vcz"
sources = ["rice"]

[match]
output = "{out}/matched.trees"
workdir = "{out}/checkpoints"

[match.sources.ancestors]
node_flags = 0
create_individuals = false

[match.sources.rice]

[post_process]

[augment_sites]
sources = ["rice"]
"""
    print(region, count, "records", flush=True)
    (out / "run.toml").write_text(config)
    complete = np.all(store["variant_AN"][offset : offset + count] == 2 * len(ids))
    for start in range(offset, offset + count, 1000):
        sl = slice(start, min(start + 1000, offset + count))
        flags = store["call_genotype_phased"][sl]
        if not flags.all():
            calls = store["call_genotype"][sl][~flags]
            if np.any(calls[:, 0] != calls[:, 1]):
                raise ValueError(f"Unphased calls in block starting at {start}")
    encoding = "one-bit" if complete else "eight-bit"
    (out / "encoding").write_text(encoding + "\n")


def donor_columns(ts, ids, excluded, output):
    index = {name: j for j, name in enumerate(ids)}
    expected = set(ids) - excluded
    observed = [i.metadata["sample_id"] for i in ts.individuals()]
    assert len(observed) == len(expected) and set(observed) == expected
    columns = []
    with output.open("w") as f:
        print("sample_id", "column", "individual", "node", "phase", sep="\t", file=f)
        for u in ts.samples():
            node = ts.node(u)
            md = node.metadata
            name = md["sample_id"]
            phase = md["ploidy_index"]
            assert md["source"] == "rice" and name in expected
            assert node.individual >= 0 and observed[node.individual] == name
            assert phase in (0, 1)
            columns.append(2 * index[name] + phase)
            print(name, index[name], node.individual, u, phase, sep="\t", file=f)
    assert len(columns) == len(set(columns)) == 2 * len(expected)
    return np.array(columns)


def eligible_rows(pos, alleles, aa, intervals):
    snps = np.isin(alleles[:, :2], list("ACGT")).all(axis=1)
    snps &= (alleles[:, 2:] == "").all(axis=1)
    rows = np.flatnonzero(snps)
    _, inverse, counts = np.unique(pos[rows], return_inverse=True, return_counts=True)
    rows = rows[counts[inverse] == 1]
    known = (aa[rows, None] == alleles[rows, :2]).any(axis=1)
    covered = np.zeros(len(rows), dtype=bool)
    for left, right in intervals:
        covered |= (pos[rows] >= left) & (pos[rows] < right)
    return rows[known & covered]


def validate(out, panel):
    cfg = tomllib.loads((out / "run.toml").read_text())
    source = cfg["source"][0]
    store = zarr.open_group(source["path"], mode="r")
    ts = tskit.load(out / "result.trees")
    assert ts.sequence_length == store["contig_length"][0]
    excluded = set(panel["paired"] + panel["masked"])
    assert set(source["samples"].removeprefix("^").split(",")) == excluded
    columns = donor_columns(ts, store["sample_id"][:], excluded, out / "samples.tsv")
    intervals = ts.metadata["sequence_intervals"]
    start, end = map(int, source["regions"].split(":")[1].split("-"))
    for left, right in intervals:
        assert start <= left < right <= end + 1
    pos = store["variant_position"][:]
    n = np.searchsorted(pos, end, side="right")
    alleles = store["variant_allele"][:n].astype(object)
    aa = store["variant_AA"][:n].astype(object)
    rows = eligible_rows(pos[:n], alleles, aa, intervals)
    np.testing.assert_array_equal(ts.sites_position, pos[rows])
    np.save(out / "site_to_vcz.npy", rows)
    gt = store["call_genotype"]
    width = gt.chunks[0]
    block = -1
    checked = 0
    for row, variant in zip(rows, ts.variants(), strict=True):
        if row // width != block:
            block = row // width
            calls = gt[block * width : (block + 1) * width]
        assert variant.site.ancestral_state == aa[row]
        expected = calls[row % width].ravel()[columns]
        codes = np.array(
            [
                0 if a == alleles[row, 0] else 1 if a == alleles[row, 1] else -1
                for a in variant.alleles
            ]
        )
        actual = codes[variant.genotypes]
        errors = (expected >= 0) & (actual != expected)
        if errors.any():
            raise ValueError(f"{errors.sum()} discrepancies at {pos[row]}")
        checked += int((expected >= 0).sum())
    report = {
        "sites": ts.num_sites,
        "trees": ts.num_trees,
        "donors": ts.num_individuals,
        "samples": ts.num_samples,
        "intervals": intervals,
        "checked": checked,
        "nodes": ts.num_nodes,
        "edges": ts.num_edges,
        "mutations": ts.num_mutations,
    }
    (out / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)


@click.group()
def cli():
    """Reconstruct inputs from BCFs in a fresh data/rice directory."""


@cli.command()
@click.argument("chrom", type=click.Choice(["2", "3"]))
def convert(chrom):
    """Convert a phased chromosome BCF with the historical chunk layout."""
    workers, memory = ("16", "90GiB") if chrom == "2" else ("7", "42G")
    icf = ROOT / f"chr{chrom}.icf"
    vcz = ROOT / f"chr{chrom}.vcz"
    bcf = ROOT / f"chr_{chrom}.conca.bcf"
    subprocess.run(["vcf2zarr", "explode", "-p", "7", bcf, icf], check=True)
    subprocess.run(
        [
            "vcf2zarr",
            "encode",
            "-p",
            workers,
            "-M",
            memory,
            "-l",
            "1000",
            "-w",
            "1000",
            "--zarr-format",
            "2",
            icf,
            vcz,
        ],
        check=True,
    )
    with zipfile.ZipFile(vcz.with_name(vcz.name + ".zip"), "x") as archive:
        for path in sorted(vcz.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(vcz))


@cli.command()
def panel():
    """Select the 100 held-out accessions for both chromosomes."""
    store = zarr.open_group(ROOT / "chr2.vcz", mode="r")
    paired = list(pair_ids(ROOT))
    if len(paired) != 50:
        raise ValueError("Expected 50 HDRA–WGS pairs")
    selection = choose(list(store["sample_id"][:]), paired, fingerprints(store))
    with (ROOT / "panel.json").open("x") as f:
        json.dump(selection, f, indent=2)


@cli.command()
@click.argument("arm", type=click.Choice(list(ARMS)))
def infer(arm):
    """Infer one arm with pinned tsinfer and retain the ancestor checkpoint."""
    chrom, side, threads = arm.split("-")
    out = (ROOT / arm).resolve()
    out.mkdir()
    panel_path = ROOT / "panel.json"
    configure(ROOT / f"{chrom}.vcz", panel_path, out, side)
    cfg = out / "run.toml"
    encoding = (out / "encoding").read_text().strip()
    subprocess.run(
        [
            "tsinfer",
            "infer-ancestors",
            cfg,
            "-t",
            threads[1:],
            "--genotype-encoding",
            encoding,
        ],
        check=True,
    )
    match = ["tsinfer", "match", cfg, "-t", threads[1:], "--cache-size", "16384"]
    group = ARMS[arm]
    subprocess.run([*match, "--group-stop", str(group + 1)], check=True)
    checkpoint = out / "ancestor-checkpoint"
    checkpoint.mkdir()
    for name in ("match-jobs.json", f"group_{group}.trees"):
        (checkpoint / name).hardlink_to(out / "checkpoints" / name)
    matched = out / "matched.trees"
    matched.rename(out / "ancestor-match.trees")
    subprocess.run(match, check=True)
    post = out / "post.trees"
    subprocess.run(
        ["tsinfer", "post-process", cfg, "--input", matched, "--output", post],
        check=True,
    )
    subprocess.run(
        [
            "tsinfer",
            "augment-sites",
            cfg,
            "--input",
            post,
            "--output",
            out / "result.trees",
        ],
        check=True,
    )
    validate(out, json.loads(panel_path.read_text()))


if __name__ == "__main__":
    cli()
