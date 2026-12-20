"""Per-query traceback allocation for the paired tsinfer and tsls replays."""

import math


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
