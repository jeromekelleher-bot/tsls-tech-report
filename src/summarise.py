"""Convert completed benchmark batches to publication CSVs."""

import csv
import json
from pathlib import Path

import click
import numpy as np

import beagle
import common
import run


def estimates(rows, weights):
    def total(field):
        return weights @ np.array([r[field] for r in rows], dtype=float)

    def ratio(a, b):
        return np.divide(a, b, out=np.full_like(a, np.nan), where=b > 0)

    return {
        "rmse": np.sqrt(ratio(total("sse"), total("hidden"))),
        "dosage_rmse": np.sqrt(ratio(total("dosage_sse"), total("genotypes"))),
        "centered_r2": ratio(total("xy") ** 2, total("xx") * total("yy")),
        "ser_pct": 100 * ratio(total("switches"), total("links")),
    }


def intervals(values):
    result = {}
    for key, data in values.items():
        if np.isfinite(data[0]):
            result[key] = data[0]
            valid = data[1:][np.isfinite(data[1:])]
            if len(valid):
                result[key + "_low"], result[key + "_high"] = np.percentile(
                    valid, [2.5, 97.5]
                )
    return result


def write(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    temp = path.with_suffix(".tmp")
    with temp.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def calibration(panel, dosage, base):
    mask = ~panel.typed
    x = dosage[mask].ravel()
    y = panel.dosage[mask].ravel()
    bins = np.clip((x * 5).astype(int), 0, 9)
    for j in np.unique(bins):
        selected = bins == j
        yield dict(
            **base,
            lower=j / 5,
            calls=selected.sum(),
            predicted=x[selected].mean(),
            observed=y[selected].mean(),
        )


def collect(folder):
    manifest = json.loads((folder / "manifest.json").read_text())
    key = manifest["key"]
    arm = key["arm"]
    pairs = key["pairs"]
    base = {
        "run": folder.name,
        "commit": manifest["commit"],
        "arm": arm,
        "real": key["real"],
        "pairs": pairs,
        "rank": key["rank"],
        "seed": key["seed"],
    }
    records = []
    paired = []
    bins = []
    panel = None
    for task in ("viterbi", *run.THREADS, *run.TASKS):
        scores = {}
        for method in ("tsls", "beagle"):
            path = folder / (
                task + ".json" if method == "tsls" else f"beagle-{task}.json"
            )
            if not path.exists():
                continue
            timing = json.loads(path.read_text())
            row = dict(**base, task=task, method=method)
            row.update({k: v for k, v in timing.items() if k != "command"})
            row["export_s"] = 0
            row["total_mib"] = row["peak_mib"]
            if method == "tsls":
                row.update(json.loads((folder / task / "metrics.json").read_text()))
            else:
                export = json.loads((folder / "export.json").read_text())
                row["export_s"] = export["wall_s"]
                row["total_mib"] = max(row["peak_mib"], export["peak_mib"])
            targets = pairs * (2 if task in ("viterbi", "imputation") else 1)
            row["per_target_s"] = (row["wall_s"] + row["export_s"]) / targets
            records.append(row)
            if task not in run.TASKS:
                continue
            if panel is None:
                panel = common.load(arm, key["sites"], pairs, key["real"])
            row.update(n=panel.ts.num_samples, sites=panel.ts.num_sites)
            if method == "tsls":
                with np.load(folder / task / "predictions.npz") as data:
                    pred = dict(data)
            else:
                pred = beagle.read(panel, task, folder)
            if task == "joint":
                bins.extend(
                    calibration(
                        panel, pred["dosage"], dict(**base, task=task, method=method)
                    )
                )
            groups = {"all": np.arange(pairs)}
            if key["real"]:
                meta = json.loads(Path("data/rice/panel.json").read_text())
                groups["unrelated"] = np.array(
                    [
                        i
                        for i, name in enumerate(meta["paired"][:pairs])
                        if not meta["paired_neighbours"][name]
                    ]
                )
                known = panel.observed >= 0
                row.update(
                    observed=int(known.sum()),
                    discordant=np.count_nonzero(
                        known & (panel.observed != panel.dosage)
                    ),
                )
            for group, idx in groups.items():
                current = panel
                predictions = pred
                if group != "all":
                    current = common.Panel(
                        arm,
                        panel.ts,
                        panel.truth.reshape(len(panel.typed), pairs, 2)[:, idx].reshape(
                            len(panel.typed), -1
                        ),
                        panel.typed,
                        panel.cm,
                        panel.alleles,
                        panel.observed[:, idx],
                    )
                    predictions = {k: v[:, idx] for k, v in pred.items()}
                contributions = common.contributions(current, task, predictions)
                size = len(idx)
                rng = np.random.default_rng(2026)
                weights = np.vstack(
                    [np.ones(size), rng.multinomial(size, [1 / size] * size, 10000)]
                )
                values = estimates(contributions, weights)
                scores[method, group] = values
                summary = row if group == "all" else dict(row)
                if group != "all":
                    records.append(summary)
                    known = current.observed >= 0
                    summary.update(
                        observed=int(known.sum()),
                        discordant=np.count_nonzero(
                            known & (current.observed != current.dosage)
                        ),
                    )
                summary.update(group=group, scored=size, **intervals(values))
                for field in ("links", "switches", "hidden"):
                    summary[field] = sum(r[field] for r in contributions)
        for (method, group), estimates_by_method in scores.items():
            if method == "tsls" and ("beagle", group) in scores:
                delta = {
                    k: v - scores["beagle", group][k]
                    for k, v in estimates_by_method.items()
                }
                paired.append(dict(**base, task=task, group=group, **intervals(delta)))
    return records, paired, bins


@click.command()
@click.argument("folders", type=click.Path(path_type=Path), nargs=-1)
@click.option("--output", type=click.Path(path_type=Path), default=Path("plot_data"))
def main(folders, output):
    output.mkdir(exist_ok=True, parents=True)
    results = [collect(folder) for folder in sorted(folders)]
    for name, blocks in zip(
        ["benchmarks", "paired", "calibration"], zip(*results), strict=True
    ):
        write(output / f"{name}.csv", [r for rows in blocks for r in rows])


if __name__ == "__main__":
    main()
