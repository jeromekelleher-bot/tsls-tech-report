"""One isolated stage of the expanded, 50-diploid benchmark."""

import json
import shutil
from dataclasses import replace
from pathlib import Path

import click
import numpy as np
import tskit

import beagle
import common
import copying
import imputation
import prepare
import quality
import rice

CANADA = Path("data/canadian")
TASKS = ["joint", "imputation", "phasing", "viterbi"]


def canadian(arm, sites, pairs):
    with np.load(CANADA / "test100.npz") as data:
        if pairs == 50:
            targets, _ = prepare.select_nodes(np.load(CANADA / "order.npy"))
            np.testing.assert_array_equal(data["target_nodes"], targets)
            if data["truth"].shape != (123285, 100) or data["typed"].sum() != 24805:
                raise ValueError("Unexpected chromosome 20 evaluation grid")
        ts = tskit.load(CANADA / f"{arm}.trees")
        if ts.num_samples != int(arm):
            raise ValueError("Mismatched reference panel")
        if ts.num_samples <= 100_000:
            retained = data["indices"]
            np.testing.assert_array_equal(ts.sites_position[retained], data["pos"])
            remove = np.setdiff1d(np.arange(ts.num_sites), retained)
            ts = ts.delete_sites(remove)
        np.testing.assert_array_equal(ts.sites_position, data["pos"])
        if sites is not None and sites < ts.num_sites:
            ts = ts.keep_intervals([[0, ts.sites_position[sites]]], simplify=False)
        return common.Panel(
            arm,
            ts,
            data["truth"][:sites, : 2 * pairs],
            data["typed"][:sites],
            data["cm"][:sites],
        )


def rice_panel(arm, sites, pairs, real, key, *, solve):
    q = rice.cached_queries(arm, n=pairs, stop=sites, paired=True, cache_key=key)
    names = json.loads((rice.ROOT / "panel.json").read_text())["paired"]
    if q.names != names[:pairs] or len(set(q.names)) != pairs:
        raise ValueError("Expected paired accessions in panel order")
    ts = (
        rice.reference(arm, sites=sites, cache_key=key) if solve else rice.site_index(q)
    )
    np.testing.assert_array_equal(ts.sites_position, q.pos)
    # Convert the constant switch hazard to the distance units used by Panel.rho.
    cm = (q.pos - q.pos[0]) * (1e-5 * ts.num_samples / 400)
    return common.Panel(
        arm, ts, q.truth, q.typed, cm, q.alleles, q.observed if real else None
    )


def frequencies(panel, key, sites):
    if panel.canadian:
        return np.fromiter(
            (v.genotypes.mean() for v in panel.ts.variants()),
            dtype=float,
            count=panel.ts.num_sites,
        )
    masked = rice.cached_queries(panel.arm, stop=sites, cache_key=key)
    paired = rice.cached_queries(panel.arm, stop=sites, paired=True, cache_key=key)
    return rice.donor_frequency(panel.arm, masked, paired)


def export(panel, folder):
    required = 8 * 2**30
    if panel.canadian:
        required += panel.ts.num_sites * (2 * panel.ts.num_samples + 1000)
    if shutil.disk_usage(folder).free < required:
        raise click.ClickException("Insufficient space for reference export")
    beagle.export_all(panel, folder, tuned=not panel.canadian)


def save_json(path, data):
    tmp = path.with_suffix(".partial")
    tmp.write_text(
        json.dumps(data, default=lambda x: x.item(), allow_nan=False, indent=2)
    )
    tmp.replace(path)


def predict(
    panel, task, folder, rank, base, *, model=None, rate=1.0, diagnostics=False
):
    if model is None:
        model = "conserving" if panel.canadian else "tree_nodes"
    metrics, pred = imputation.solve(
        panel,
        task,
        rank,
        model=model,
        gp=task == "joint",
        rate=rate,
        diagnostics=diagnostics,
    )
    if pred:
        output = folder / f"{task}-tsls.npz"
        tmp = output.with_suffix(".partial")
        with tmp.open("wb") as stream:
            np.savez(stream, **pred)
        tmp.replace(output)
    save_json(
        folder / f"{task}-tsls.json", {**base, "model": model, "rate": rate, **metrics}
    )
    return pred


def groups(panel, predictions):
    yield "all", panel, predictions
    if not panel.canadian:
        meta = json.loads((rice.ROOT / "panel.json").read_text())
        names = meta["paired"][: panel.truth.shape[1] // 2]
        keep = np.array([not meta["paired_neighbours"][name] for name in names])
        if keep.any():
            subpanel = replace(
                panel,
                truth=panel.truth[:, keep.repeat(2)],
                observed=None if panel.observed is None else panel.observed[:, keep],
            )
            subset = {
                name: {
                    key: values[:, keep.repeat(2) if key == "probabilities" else keep]
                    for key, values in pred.items()
                }
                for name, pred in predictions.items()
            }
            yield "unrelated", subpanel, subset


def read_predictions(panel, task, folder, method):
    predictions = {}
    if method in ("tsls", "both"):
        with np.load(folder / f"{task}-tsls.npz") as data:
            predictions["tsls"] = dict(data)
    if method in ("beagle", "both"):
        predictions["beagle"] = beagle.read(panel, task, folder)
    return predictions


def score(panel, task, folder, method, freq, base):
    predictions = read_predictions(panel, task, folder, method)
    rows = []
    for group, cohort, results in groups(panel, predictions):
        for engine, pred in results.items():
            comparator = results.get("beagle") if engine == "tsls" else None
            scores = quality.scores(cohort, task, pred, freq, comparator=comparator)
            for row in scores:
                rows.append(
                    {
                        **base,
                        "method": engine,
                        "group": group,
                        "pairs": cohort.truth.shape[1] // 2,
                        **row,
                    }
                )
    save_json(folder / f"{task}-scores.json", rows)


def contrast(panel, folder, freq, base):
    """Compare measured minus synthetic joint predictions at the same sites."""
    synthetic = folder.with_name(folder.name.removesuffix("-hdra") + "-masked")
    rows = []
    for engine in ("tsls", "beagle"):
        measured = read_predictions(panel, "joint", folder, engine)[engine]
        masked = read_predictions(
            replace(panel, observed=None), "joint", synthetic, engine
        )[engine]
        for group, cohort, results in groups(
            panel, {"measured": measured, "masked": masked}
        ):
            # Use the measured eligibility mask for both sets of phase links.
            scores = quality.scores(
                cohort, "joint", results["measured"], freq, comparator=results["masked"]
            )
            for score_row in scores:
                delta = {
                    k: v
                    for k, v in score_row.items()
                    if k.startswith("delta_") or k in ("stratum", "calls", "links")
                }
                rows.append(
                    {
                        **base,
                        "group": group,
                        "method": engine,
                        "pairs": cohort.truth.shape[1] // 2,
                        **delta,
                    }
                )
        del measured, masked, results
    save_json(folder / "contrasts.json", rows)


def model_scores(panel, folder, base, key, sites, baseline):
    """Reuse the nominal imputation and pair rice predictions by diploid."""
    nominal = "conserving" if panel.canadian else "tree_nodes"
    source = baseline / f"{panel.arm}-{sites or 'all'}-masked"
    meta = json.loads((source / "imputation-tsls.json").read_text())
    for name in ("arm", "n", "sites", "pairs", "rank", "real", "task"):
        if meta[name] != base[name]:
            raise ValueError(f"Different baseline {name}")
    if meta["model"] != nominal or meta.get("rate", 1) != 1:
        raise ValueError("Wrong baseline model or rate")
    if not (source / "imputation-tsls.done").is_file():
        raise ValueError("Incomplete baseline")
    control = read_predictions(panel, "imputation", source, "tsls")["tsls"]
    reuse = base["model"] == nominal and base["rate"] == 1
    if reuse:
        pred = control
    else:
        pred = predict(
            panel,
            "imputation",
            folder,
            base["rank"],
            base,
            model=base["model"],
            rate=base["rate"],
            diagnostics=True,
        )
    freq = frequencies(panel, key, sites)
    rows = []
    for group, cohort, results in groups(panel, {"pred": pred, "control": control}):
        comparator = None if panel.canadian else results["control"]
        for row in quality.scores(
            cohort, "imputation", results["pred"], freq, comparator=comparator
        ):
            rows.append(
                {
                    **base,
                    "method": "tsls",
                    "group": group,
                    "pairs": cohort.truth.shape[1] // 2,
                    "reused": reuse,
                    "comparator": None if panel.canadian else nominal,
                    **row,
                }
            )
    save_json(folder / "imputation-study.json", rows)


@click.command()
@click.argument(
    "stage",
    type=click.Choice(
        ["export", "tsls", "beagle", "score", "contrast", "study", "posterior"]
    ),
)
@click.argument("arm")
@click.argument("folder", type=click.Path(path_type=Path))
@click.option("--task", type=click.Choice(TASKS), default="joint")
@click.option("--key", required=True, help="Cache key derived from inputs and code")
@click.option("--sites", type=click.IntRange(1))
@click.option("--pairs", type=click.IntRange(1, 50), default=50)
@click.option("--real", is_flag=True)
@click.option("--rank", type=int, default=4)
@click.option("--method", type=click.Choice(["both", "beagle", "tsls"]), default="both")
@click.option("--model", type=click.Choice(["tree_nodes", "conserving", "all_nodes"]))
@click.option("--rate", type=click.FloatRange(min=0, min_open=True), default=1.0)
@click.option("--baseline", type=click.Path(path_type=Path, exists=True))
def main(
    stage,
    arm,
    folder,
    task,
    key,
    sites,
    pairs,
    real,
    rank,
    method,
    model,
    rate,
    baseline,
):
    sensitivity = model is not None or rate != 1
    if not np.isfinite(rate):
        raise click.UsageError("Expected a finite hazard multiplier")
    if stage in ("study", "posterior") and (model is None or task != "imputation"):
        raise click.UsageError("Specify a model and phased imputation")
    if stage == "study" and baseline is None:
        raise click.UsageError("Specify the baseline series")
    if sensitivity:
        if model is None:
            model = "conserving" if arm.isdecimal() else "tree_nodes"
        if stage not in ("tsls", "study", "posterior", "score") or real:
            raise click.UsageError("Expected a synthetic tsls cell")
        rate_label = str(rate).removesuffix(".0")
        if not folder.name.endswith(f"-{model}-rate{rate_label}"):
            raise click.UsageError("Include the model and rate in the output cell")
    if stage == "contrast" and not real:
        raise click.UsageError("Contrasts require the observed HDRA folder")
    if real and (arm.isdecimal() or task != "joint"):
        raise click.UsageError("HDRA requires a rice arm and joint inference")
    if task == "viterbi" and stage != "tsls":
        raise click.UsageError("Viterbi only uses the tsls stage")
    folder.mkdir(parents=True, exist_ok=True)
    if stage == "beagle":
        beagle.execute(folder, task, gp=task == "joint")
        return
    if arm.isdecimal():
        panel = canadian(arm, sites, pairs)
    else:
        panel = rice_panel(
            arm, sites, pairs, real, key, solve=stage in ("tsls", "study", "posterior")
        )
    if sites is not None and panel.ts.num_sites != sites:
        raise click.UsageError("Panel has fewer sites than requested")
    base = {
        "arm": arm,
        "n": panel.ts.num_samples,
        "task": task,
        "sites": panel.ts.num_sites,
        "pairs": pairs,
        "rank": rank,
        "real": real,
    }
    if sensitivity:
        base.update(model=model, rate=rate)
    if stage == "study":
        model_scores(panel, folder, base, key, sites, baseline)
    elif stage == "posterior":
        metrics = copying.posterior(panel, model, panel.switch_probability(rate))
        save_json(folder / "imputation-posterior.json", {**base, **metrics})
    elif stage == "export":
        export(panel, folder)
    elif stage == "tsls":
        predict(
            panel,
            task,
            folder,
            rank,
            base,
            model=model,
            rate=rate,
            diagnostics=sensitivity,
        )
    else:
        freq = frequencies(panel, key, sites)
        if stage == "contrast":
            contrast(panel, folder, freq, base)
        else:
            score(panel, task, folder, method, freq, base)


if __name__ == "__main__":
    main()
