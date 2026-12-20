"""Build convenience tables from the committed snapshot. Run from the repository root."""

import csv
import re
from collections import defaultdict
from pathlib import Path

import click

import matching_summary

src = Path("plot_data/pinned")
out = src / "derived"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (out / (name + ".csv")).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


arms = {
    "chr2-left-t24": "2L",
    "chr2-right-t40": "2R",
    "chr3-left-t34": "3L",
    "chr3-right-t30": "3R",
}


def prediction_rows(times, quality):
    predictions = []
    for r in quality:
        if r["group"] != "all" or r["stratum"] != "all" or r["rank"] != "4":
            continue
        arm, task, method = r["arm"], r["task"], r["method"]
        assert r["pairs"] == "50"
        rice = arm in arms
        sites = int(r["sites"])
        if rice and sites == 10000:
            continue
        window = rice and sites == 100000
        assay = "hdra" if r["real"] == "True" else "masked"
        prefix = f"{arm}-{'100000' if window else 'all'}-{assay}/"
        job = prefix + task + "-" + method
        stages = [times[job]]
        if method == "beagle":
            stages.append(times[prefix + "export"])
        row = {
            "species": "rice" if rice else "Canada",
            "panel": arms.get(arm, arm),
            "interval": ("100k" if window else "whole_arm") if rice else "chr20",
            "input": assay,
            "task": task,
            "method": method,
            "sites": sites,
            "donors": r["n"],
            "unit": "haplotype" if task == "imputation" else "diploid",
            "seconds_per_target": sum(float(t["wall_s"]) for t in stages)
            / (100 if task == "imputation" else 50),
            "peak_mib": max(float(t["peak_mib"]) for t in stages),
            "job": job,
        }
        for field in [
            "rmse",
            "rmse_low",
            "rmse_high",
            "r2",
            "r2_low",
            "r2_high",
            "ser",
            "ser_low",
            "ser_high",
            "hamming",
        ]:
            row[field] = r[field]
        predictions.append(row)

    return predictions


def viterbi_rows(times):
    vit = [
        dict(
            donors=r["n"],
            timed_batches=1,
            haplotypes=2 * int(r["pairs"]),
            solve_s_per_haplotype=float(r["solve_s"]) / (2 * int(r["pairs"])),
            seconds_per_haplotype=float(r["wall_s"]) / 100,
            **{
                k: r[k]
                for k in (
                    "index_s",
                    "solve_s",
                    "peak_mib",
                    "breakpoints",
                    "mismatches",
                    "job",
                )
            },
        )
        for r in times.values()
        if r["task"] == "viterbi" and r["arm"].isdecimal()
    ]
    assert len(vit) == 6
    return sorted(vit, key=lambda x: int(x["donors"]))


def matching_rows(rows, spread=None):
    stats = {}
    if spread is not None:
        for record in spread:
            key = tuple(
                record[k] for k in ("arm", "input", "map", "mismatch", "engine")
            )
            if key in stats:
                raise ValueError("Duplicate rice condition")
            stats[key] = record
    cells = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["job"].startswith("replay/sc2ts"):
            continue
        arm, kind, map_name, mismatch, offset, count = re.fullmatch(
            r"replay/(chr.*?)-input-(\w+)-map-(\w+)-mismatch-(.*?)-legacy-release-offset-(\d+)-queries-(\d+)",
            r["job"],
        ).groups()
        assert count == r["queries"]
        cells[arm, kind, map_name, mismatch][r["engine"]].append(
            (int(offset), int(count), r)
        )
    summary = []
    for arm, label in arms.items():
        for kind in ["wgs", "masked", "hdra"]:
            for map_name, mismatch in [("nam", "1e-20")] + (
                [("nam", "1e-8"), ("constant", "1e-20"), ("constant", "1e-8")]
                if label == "2L"
                else []
            ):
                primary = map_name == "nam" and mismatch == "1e-20"
                group = cells[arm, kind, map_name, mismatch]
                expected = 50 if kind == "hdra" else 100
                a, b = [
                    sorted(group[e], key=lambda t: t[0])
                    for e in ("tsinfer-0.5.1", "tsls")
                ]
                n = 0
                assert len(a) == len(b)
                for x, y in zip(a, b):
                    assert x[:2] == y[:2] and x[0] == n
                    for field in ["same_score", "same_path"]:
                        assert x[2][field] == y[2][field]
                    n += x[1]
                assert n <= expected
                old, new = [
                    sum(float(t[2]["match_s"]) for t in batch) for batch in (a, b)
                ]
                fields = {}
                if spread is not None:
                    for engine, prefix in [
                        ("tsinfer-0.5.1", "tsinfer"),
                        ("tsls", "tsls"),
                    ]:
                        record = stats.pop(
                            (label, kind, map_name, mismatch, engine), {}
                        )
                        if int(record.get("queries", 0)) != n:
                            raise ValueError("Rice spread and timing counts differ")
                        for metric in ("s_per_query", "traceback_mib"):
                            for suffix in ("min", "q25", "median", "q75", "max", "sd"):
                                field = f"{metric}_{suffix}"
                                fields[f"{prefix}_{field}"] = record[field] if n else ""
                summary.append(
                    {
                        "arm": label,
                        "input": kind,
                        "map": map_name,
                        "mismatch": mismatch,
                        "analysis": "primary" if primary else "sensitivity",
                        "completed": n,
                        "planned": expected,
                        "status": "complete"
                        if n == expected
                        else ("partial" if n else "pending"),
                        "tsinfer_s_per_query": old / n if n else "",
                        "tsls_s_per_query": new / n if n else "",
                        "speedup": old / new if n else "",
                        **matching_summary.comparison_memory(
                            [row for _, _, row in a + b]
                        ),
                        **fields,
                        "same_score": sum(int(t[2]["same_score"]) for t in a)
                        if n
                        else "",
                        "same_path": sum(int(t[2]["same_path"]) for t in a)
                        if n
                        else "",
                    }
                )
    if stats:
        raise ValueError("Unexpected rice condition")
    assert len(cells) == len(summary) == 21
    return summary


@click.command()
def main():
    """Summarise the latest pinned benchmark CSVs for draft figures."""
    times = {r["job"]: r for r in read(src / "timings.csv")}
    predictions = prediction_rows(times, read(src / "quality.csv"))
    viterbi = viterbi_rows(times)
    matching = matching_rows(
        read(src / "matching.csv"), read(src / "matching_spread.csv")
    )
    out.mkdir(exist_ok=True)
    write("predictions", predictions)
    write("canada_viterbi", viterbi)
    write("rice_matching", matching)


if __name__ == "__main__":
    main()
