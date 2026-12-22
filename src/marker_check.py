"""Compare HDRA and WGS allele frequencies at the rice array markers.

Reads the HDRA calls (GSE71553.vcz), the HDRA/WGS pairs, the WGS BCFs and the
donor ARGs from the rice data folder. Needs bcftools. Writes one summary row
per arm and marker group, with no individual genotypes.
"""

import csv
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import click
import numpy as np
import tskit
import zarr

ARMS = {"2L": "chr2-left", "2R": "chr2-right", "3L": "chr3-left", "3R": "chr3-right"}
FORMAT = "%POS\t%REF\t%ALT\t%AC\t%AN[\t%GT]\n"


def arm_sites(data, work, arm):
    """Return the retained site positions of an arm, cached in the work folder."""
    cache = work / f"{arm}-sites.npy"
    if not cache.exists():
        ts = tskit.load(data / f"{ARMS[arm]}-tsinfer1-defaults.trees")
        np.save(cache, ts.sites_position.astype(int))
    return np.load(cache)


def extract(data, work, arm, sites, positions, samples):
    """Extract paired WGS genotypes and panel allele counts at array positions."""
    out = work / f"{arm}-wgs.tsv"
    if not out.exists():
        chrom = arm[0]
        targets = work / f"{arm}-targets.tsv"
        shared = np.intersect1d(positions, sites)
        targets.write_text("".join(f"{chrom}\t{p}\n" for p in shared))
        names = work / f"{arm}-samples.txt"
        names.write_text("\n".join(samples) + "\n")
        command = ["bcftools", "query", "-r", f"{chrom}:{sites[0]}-{sites[-1]}"]
        command += ["-T", targets, "-S", names, "-f", FORMAT]
        partial = out.with_suffix(".partial")
        subprocess.run(
            [*command, "-o", partial, data / f"chr_{chrom}.conca.bcf"], check=True
        )
        partial.rename(out)
    return out


def dosage(gt):
    alleles = gt.replace("|", "/").split("/")
    return -1 if "." in alleles else sum(map(int, alleles))


def compare(path, assays, calls, columns):
    """Return per-marker frequencies, called pairs and discordant pairs."""
    rows = []
    with path.open() as f:
        for line in f:
            pos, ref, alt, ac, an, *gt = line.rstrip("\n").split("\t")
            i = assays.get((int(pos), ref, alt))
            if i is None:
                continue
            wgs = np.array([dosage(g) for g in gt])
            array = calls[i, columns]
            called = (array >= 0) & (wgs >= 0)
            cohort = calls[i][calls[i] >= 0]
            freq = cohort.mean() / 2 if len(cohort) > 0 else np.nan
            wrong = np.sum((array != wgs) & called)
            swapped = np.sum((2 - array != wgs) & called)
            rows.append([int(ac) / int(an), freq, called.sum(), wrong, swapped])
    return np.array(rows, dtype=float)


def summarise(arm, markers, threshold):
    panel, array, called, wrong, swapped = markers.T
    flagged = np.abs(panel - array) > threshold
    fits = flagged & (np.abs(1 - array - panel) < 0.1)
    groups = {
        "all": np.ones(len(markers), dtype=bool),
        "not flagged": ~flagged,
        "flagged": flagged,
        "flagged, fits exchange": fits,
    }
    for group, keep in groups.items():
        yield {
            "arm": arm,
            "group": group,
            "markers": keep.sum(),
            "called": int(called[keep].sum()),
            "discordant": int(wrong[keep].sum()),
            "discordant_exchanged": int(swapped[keep].sum()),
        }


@click.command()
@click.argument("data", type=click.Path(exists=True, path_type=Path))
@click.argument("work", type=click.Path(path_type=Path))
@click.argument("output", type=click.Path(path_type=Path))
@click.option("--threshold", default=0.5, show_default=True)
def main(data, work, output, threshold):
    work.mkdir(parents=True, exist_ok=True)
    with (data / "hdra/truth-pairs.tsv").open() as f:
        pairs = list(csv.DictReader(f, delimiter="\t"))
    store = zarr.open_group(data / "hdra/GSE71553.vcz", mode="r")
    ids = [str(s) for s in store["sample_id"][:]]
    columns = [ids.index(p["sample_id"]) for p in pairs]
    contigs = [str(c) for c in store["contig_id"][:]]
    contig = store["variant_contig"][:]
    positions = store["variant_position"][:]

    sites = {arm: arm_sites(data, work, arm) for arm in ARMS}
    samples = [p["ena_sample"] for p in pairs]
    with ThreadPoolExecutor(4) as pool:
        jobs = {}
        for arm in ARMS:
            here = positions[contig == contigs.index(arm[0])]
            jobs[arm] = pool.submit(extract, data, work, arm, sites[arm], here, samples)
        paths = {arm: job.result() for arm, job in jobs.items()}

    results = {}
    for chrom in "23":
        rows = np.flatnonzero(contig == contigs.index(chrom))
        block = slice(rows[0], rows[-1] + 1)
        gt = store["call_genotype"][block]
        calls = np.where((gt < 0).any(axis=2), -1, gt.sum(axis=2))
        assays = {}
        alleles = store["variant_allele"][block]
        for i, (p, pair) in enumerate(zip(positions[block], alleles, strict=True)):
            # Keep the first of any duplicate assays
            assays.setdefault((int(p), str(pair[0]), str(pair[1])), i)
        for arm in ARMS:
            if arm[0] == chrom:
                results[arm] = compare(paths[arm], assays, calls, columns)
    results["all"] = np.vstack([results[arm] for arm in ARMS])

    summary = [r for arm, m in results.items() for r in summarise(arm, m, threshold)]
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main()
