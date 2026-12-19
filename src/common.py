"""Shared benchmark inputs and scoring, with sites on the first axis."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tskit

import rice


@dataclass
class Panel:
    arm: str
    ts: tskit.TreeSequence
    truth: np.ndarray
    typed: np.ndarray
    cm: np.ndarray
    alleles: np.ndarray | None = None
    observed: np.ndarray | None = None

    @property
    def canadian(self):
        return self.arm.isdecimal()

    @property
    def mismatch(self):
        return 0.0005 if self.canadian else 0.001

    @property
    def rho(self):
        return self.switch_probability(1.0)

    def switch_probability(self, rate):
        distances = np.diff(self.cm, prepend=self.cm[0])
        return -np.expm1(-400 * distances * rate / self.ts.num_samples)

    @property
    def dosage(self):
        return self.truth[:, ::2] + self.truth[:, 1::2]

    def calls(self, task):
        if self.observed is not None:
            assert task == "joint"
            return self.observed
        if task == "phasing":
            return self.dosage
        return np.where(self.typed[:, None], self.dosage, -1)


def load(arm, sites=None, pairs=4, real=False):
    if arm.isdecimal():
        assert not real and pairs <= 8
        folder = Path("data/canadian")
        ts = tskit.load(folder / f"{arm}.trees")
        data = np.load(folder / "test.npz")
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        truth = data["truth"][:sites, : 2 * pairs].astype(np.int8)
        panel = Panel(arm, ts, truth, data["typed"][:sites], data["cm"][:sites])
    else:
        ts = tskit.load(rice.ROOT / arm / "result.trees")
        query = rice.queries(arm, n=pairs, stop=sites, paired=real)
        np.testing.assert_array_equal(ts.sites_position[:sites], query.pos)
        # Uniform map with 1e-5 switch hazard per bp at this panel size.
        cm = (query.pos - query.pos[0]) * (1e-5 * ts.num_samples / 400)
        panel = Panel(
            arm,
            ts,
            query.truth,
            query.typed,
            cm,
            query.alleles,
            query.observed if real else None,
        )
    if sites is not None:
        panel.ts = ts.keep_intervals([[0, ts.sites_position[sites]]], simplify=False)
    return panel


def contributions(panel, task, pred):
    """Sufficient per-pair statistics for paired resampling."""
    dosage = pred["dosage"]
    truth = panel.dosage
    observed = panel.calls(task)
    mask = ~panel.typed if task != "phasing" else np.zeros(len(truth), dtype=bool)
    phased = task == "imputation"
    x = pred["probabilities"][mask] if phased else dosage[mask]
    y = panel.truth[mask] if phased else truth[mask]
    assert np.isfinite(dosage).all()
    assert dosage.min() >= -1e-8 and dosage.max() <= 2 + 1e-8
    width = 2 if phased else 1
    error = x - y
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)
    rows = []
    for i in range(truth.shape[1]):
        s = slice(width * i, width * (i + 1))
        switches = links = 0
        if not phased:
            het = (observed[:, i] == 1) & (truth[:, i] == 1)
            orientation = pred["phase"][het, i] != panel.truth[het, 2 * i]
            switches = np.count_nonzero(np.diff(orientation))
            links = max(0, len(orientation) - 1)
        rows.append(
            dict(
                sse=np.sum(error[:, s] ** 2),
                hidden=error[:, s].size,
                dosage_sse=np.sum((dosage[mask, i] - truth[mask, i]) ** 2),
                genotypes=int(mask.sum()),
                xy=np.sum(x[:, s] * y[:, s]),
                xx=np.sum(x[:, s] ** 2),
                yy=np.sum(y[:, s] ** 2),
                switches=switches,
                links=links,
            )
        )
    return rows
