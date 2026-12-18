"""Aggregate point estimates and paired target bootstrap intervals."""

from collections import defaultdict

import numpy as np

BINS = ("all", "<0.001", "0.001-0.01", "0.01-0.05", ">=0.05")
BLOCK = 8192


def ratio(a, b):
    return np.divide(a, b, where=b > 0, out=np.full(np.shape(a), np.nan))


def genotype_probabilities(pred, rows):
    if "gp" in pred:
        gp = pred["gp"][rows]
        # Beagle prints rounded GP entries.
        return gp / gp.sum(axis=2, keepdims=True)
    if "probabilities" in pred:
        prob = pred["probabilities"][rows]
        a = prob[:, ::2]
        b = prob[:, 1::2]
        return np.stack(((1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b), axis=2)
    return None


def imputation_stats(panel, pred, frequencies, rows, stats, calibration):
    """Accumulate one bounded block of hidden sites in one stratum."""
    truth = panel.truth[rows]
    y = truth[:, ::2] + truth[:, 1::2]
    x = pred["dosage"][rows].astype(float)
    err = x - y
    stats["sse"] += (err**2).sum(axis=0)
    stats["sae"] += np.abs(err).sum(axis=0)
    stats["calls"] += len(rows)
    xc = x - x.mean(axis=1, keepdims=True)
    yc = y - y.mean(axis=1, keepdims=True)
    xc[np.ptp(x, axis=1) == 0] = 0
    xx = xc**2
    yy = yc**2
    xy = xc * yc
    stats["xx"] += xx.sum(axis=0)
    stats["yy"] += yy.sum(axis=0)
    stats["xy"] += xy.sum(axis=0)
    r2 = ratio(xy.sum(axis=1) ** 2, xx.sum(axis=1) * yy.sum(axis=1))
    stats["site_sum"][0] += np.nansum(r2)
    stats["evaluated_sites"][0] += np.isfinite(r2).sum()

    gp = genotype_probabilities(pred, rows)
    call = np.rint(x) if gp is None else gp.argmax(axis=2)
    correct = call == y
    stats["correct"] += correct.sum(axis=0)
    nonref = (call != 0) | (y != 0)
    stats["nonref"] += nonref.sum(axis=0)
    stats["nonref_ok"] += (correct & nonref).sum(axis=0)
    stats["het"] += (y == 1).sum(axis=0)
    stats["het_ok"] += (correct & (y == 1)).sum(axis=0)
    if frequencies is not None:
        major = np.where(frequencies[rows, None] > 0.5, 2, 0)
        carrier = y != major
        stats["carriers"] += carrier.sum(axis=0)
        stats["detected"] += (carrier & (call != major)).sum(axis=0)
    if gp is not None:
        for j in range(3):
            weight = gp[:, :, j]
            match = y == j
            stats["brier_sum"] += ((weight - match) ** 2).sum(axis=0)
            stats["agreement"] += (weight * match).sum(axis=0)
            stats["chance"] += (weight * match.mean(axis=1, keepdims=True)).sum(axis=0)
        confidence = gp.max(axis=2)
        bins = np.minimum((10 * confidence).astype(int), 9)
        calibration += np.bincount(
            bins.ravel(), weights=(confidence - correct).ravel(), minlength=10
        )


def phase_stats(panel, task, pred, groups, stats):
    """Assign links by the later heterozygote, keeping cross-bin links intact."""
    pos = panel.ts.sites_position
    for i, left in enumerate(pred["phase"].T):
        truth = panel.truth[:, 2 * i : 2 * i + 2]
        het = truth[:, 0] != truth[:, 1]
        if task == "joint":
            het &= panel.typed
            if panel.observed is not None:
                het &= panel.observed[:, i] == 1
        sites = np.flatnonzero(het)
        orientation = left[sites] != truth[sites, 0]
        if np.count_nonzero(orientation) > len(sites) / 2:
            orientation = ~orientation
        # A run of adjacent switches contributes one flip per pair.
        switches = np.flatnonzero(np.diff(orientation)) + 1
        starts = np.r_[True, np.diff(switches) != 1][: len(switches)]
        offsets = np.arange(len(switches))
        run_start = np.maximum.accumulate(np.where(starts, offsets, 0))
        flips = switches[(offsets - run_start) % 2 == 1]
        singleton = np.ones(len(switches), dtype=bool)
        paired = np.flatnonzero((offsets - run_start) % 2 == 1)
        singleton[paired] = False
        singleton[paired - 1] = False
        labels = groups[sites]
        distances = np.diff(pos[sites[switches]])
        for k, s in enumerate(stats):
            selected = np.ones(len(sites), dtype=bool) if k == 0 else labels == k
            links = selected[1:].sum()
            errors = selected[switches].sum()
            s["links"][i] = links
            s["switches"][i] = errors
            s["flips"][i] = selected[flips].sum()
            s["isolated_switches"][i] = selected[switches[singleton]].sum()
            s["phase_hets"][i] = selected.sum()
            s["hamming_errors"][i] = (selected & orientation).sum()
            s["phase_samples"][i] = links > 0
            s["perfect"][i] = links > 0 and errors == 0
            gaps = selected[switches[1:]]
            s["switch_distance"][i] = distances[gaps].sum()
            s["switch_gaps"][i] = gaps.sum()


def accumulate(panel, task, pred, frequencies, groups, n):
    pairs = panel.truth.shape[1] // 2
    stats = [defaultdict(lambda: np.zeros(pairs)) for _ in range(n)]
    if task != "imputation":
        phase_stats(panel, task, pred, groups, stats)
    if task != "phasing":
        for k, s in enumerate(stats):
            mask = ~panel.typed
            if k:
                mask &= groups == k
            rows = np.flatnonzero(mask)
            calibration = np.zeros(10)
            for start in range(0, len(rows), BLOCK):
                imputation_stats(
                    panel,
                    pred,
                    frequencies,
                    rows[start : start + BLOCK],
                    s,
                    calibration,
                )
            if "brier_sum" in s:
                s["calibration_error"][0] = np.abs(calibration).sum()
    return stats


def bootstrap(s, weights):
    keys = ("sse", "sae", "calls", "xx", "yy", "xy", "correct", "switches", "links")
    values = weights @ np.column_stack([s[key] for key in keys])
    a, b, c, xx, yy, xy, d, e, f = values.T
    return {
        "rmse": np.sqrt(ratio(a, c)),
        "mae": ratio(b, c),
        "r2": ratio(xy**2, xx * yy),
        "concordance": ratio(d, c),
        "ser": ratio(e, f),
    }


def intervals(row, values, prefix=""):
    for name, v in values.items():
        key = prefix + name
        if np.isfinite(v[0]):
            row[key] = v[0]
            valid = v[1:][np.isfinite(v[1:])]
            row[key + "_replicates"] = len(valid)
            if len(valid):
                row[key + "_low"], row[key + "_high"] = np.percentile(
                    valid, [2.5, 97.5]
                )


def summary(s):
    totals = defaultdict(float, {k: v.sum() for k, v in s.items()})
    row = {}
    for key in (
        "calls",
        "evaluated_sites",
        "het",
        "nonref",
        "carriers",
        "phase_hets",
        "links",
        "switches",
        "flips",
        "isolated_switches",
        "phase_samples",
        "perfect",
        "switch_gaps",
    ):
        if key in totals:
            row[key] = int(totals[key])
    for key, a, b in (
        ("site_r2", "site_sum", "evaluated_sites"),
        ("nonref_concordance", "nonref_ok", "nonref"),
        ("het_concordance", "het_ok", "het"),
        ("minor_sensitivity", "detected", "carriers"),
        ("brier", "brier_sum", "calls"),
        ("ece", "calibration_error", "calls"),
        ("hamming", "hamming_errors", "phase_hets"),
        ("mean_switch_bp", "switch_distance", "switch_gaps"),
    ):
        if a in totals and totals[b]:
            row[key] = totals[a] / totals[b]
    if "chance" in totals:
        denom = totals["calls"] - totals["chance"]
        if denom > 0:
            row["iqs"] = (totals["agreement"] - totals["chance"]) / denom
    return row


def scores(panel, task, pred, frequencies, comparator=None):
    """Return all-site and donor MAF estimates, with optional paired contrasts."""
    groups = np.zeros(len(panel.typed), dtype=int)
    n = 1
    if frequencies is not None:
        maf = np.minimum(frequencies, 1 - frequencies)
        groups = np.digitize(maf, [0.001, 0.01, 0.05]) + 1
        n = len(BINS)
    stats = accumulate(panel, task, pred, frequencies, groups, n)
    if comparator is not None:
        control = accumulate(panel, task, comparator, frequencies, groups, n)
    pairs = panel.truth.shape[1] // 2
    rng = np.random.default_rng(2026)
    weights = np.ones((10001, pairs))
    draws = rng.integers(pairs, size=(10000, pairs))
    weights[1:] = 0
    np.add.at(weights[1:], (np.arange(10000)[:, None], draws), 1)
    results = []
    for k, s in enumerate(stats):
        row = summary(s)
        row["stratum"] = BINS[k]
        row["n_sites"] = len(groups) if k == 0 else np.count_nonzero(groups == k)
        estimates = bootstrap(s, weights)
        intervals(row, estimates)
        if comparator is not None:
            other = bootstrap(control[k], weights)
            intervals(
                row, {key: v - other[key] for key, v in estimates.items()}, "delta_"
            )
        results.append(row)
    return results
