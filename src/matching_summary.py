"""Per-query traceback allocation for the paired tsinfer and tsls replays."""

import math
import statistics
from collections import defaultdict


def batch_memory(rows):
    """Summarise the matcher counters for a single engine and batch."""
    sizes = [int(row["matcher_bytes"]) for row in rows]
    if not sizes or min(sizes) < 0:
        raise ValueError("Expected nonnegative matcher sizes for a nonempty batch")
    return {
        "traceback_mib_mean": sum(sizes) / len(sizes) / 2**20,
        "traceback_mib_max": max(sizes) / 2**20,
    }


def comparison_memory(rows):
    """Combine batches for one condition, counting each paired query once."""
    result = {}
    counts = []
    for engine, label in [("tsinfer-0.5.1", "tsinfer"), ("tsls", "tsls")]:
        group = [row for row in rows if row["engine"] == engine]
        queries = sum(int(row["queries"]) for row in group)
        counts.append(queries)
        total = math.fsum(
            int(row["queries"]) * float(row["traceback_mib_mean"]) for row in group
        )
        result[f"{label}_traceback_mib_mean"] = total / queries if queries else ""
        result[f"{label}_traceback_mib_max"] = max(
            (float(row["traceback_mib_max"]) for row in group), default=""
        )
    if counts[0] != counts[1]:
        raise ValueError("Unequal query counts in memory comparison")
    denominator = result["tsls_traceback_mib_mean"]
    result["traceback_ratio"] = (
        result["tsinfer_traceback_mib_mean"] / denominator if denominator else ""
    )
    return result


def distribution(values):
    """Describe individual observations, using linear sample quantiles."""
    values = sorted(float(x) for x in values)
    if not values or any(not math.isfinite(x) or x < 0 for x in values):
        raise ValueError("Expected finite nonnegative measurements")
    if len(values) > 1:
        lower, median, upper = statistics.quantiles(values, n=4, method="inclusive")
        sd = statistics.stdev(values)
    else:
        lower = median = upper = values[0]
        sd = ""
    return {
        "mean": statistics.fmean(values),
        "min": values[0],
        "q25": lower,
        "median": median,
        "q75": upper,
        "max": values[-1],
        "sd": sd,
    }


def query_spread(rows):
    """Summarise the raw match costs for one engine on one condition."""
    out = {}
    for key, values in [
        ("s_per_query", [r["wall_s"] for r in rows]),
        ("traceback_mib", [int(r["matcher_bytes"]) / 2**20 for r in rows]),
    ]:
        out.update({f"{key}_{k}": v for k, v in distribution(values).items()})
    return out


def rice_spread(rows):
    """Pool queries across batches before computing quantiles."""
    groups = defaultdict(list)
    for row in rows:
        arm = row["dataset"]
        if arm == "sc2ts":
            continue
        key = (arm, row["input"], row["map"], row["mismatch"], row["engine"])
        groups[key].append(row)
    for (arm, kind, map_name, mismatch, engine), group in sorted(groups.items()):
        if sorted(int(r["query"]) for r in group) != list(range(len(group))):
            raise ValueError("Missing or repeated rice query")
        yield {
            "arm": arm[3] + arm[5].upper(),
            "input": kind,
            "map": map_name,
            "mismatch": mismatch.replace("e-0", "e-"),
            "engine": engine,
            "queries": len(group),
            **query_spread(group),
        }
