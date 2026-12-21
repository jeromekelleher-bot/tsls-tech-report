"""Render publication figures exclusively from the committed tables."""

import csv
from pathlib import Path

import click
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.ticker import FuncFormatter, NullFormatter

SOURCE = Path("plot_data")
OUTPUT = Path("figures")
COLOURS = {"tsls": "tab:blue", "beagle": "tab:orange"}
STRATA = {
    "<0.001": "<0.1",
    "0.001-0.01": "0.1–1",
    "0.01-0.05": "1–5",
    ">=0.05": "≥5",
}
RICE_ARMS = ("chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30")
RICE_SITES = dict(
    zip(RICE_ARMS, (964_303, 1_641_123, 1_310_855, 1_222_077), strict=True)
)
TASKS = [
    "models",
    "rice-joint",
    "viterbi",
    "imputation",
    "phasing",
    "human-inference",
    "phasing-rank",
    "joint",
    "matching-scale",
    "matching",
    "rice-matching-draft",
    "rice-parameters",
    "rice-inference",
    "rice",
    "rice-phasing",
    "assays",
    "maf",
    "rice-maf",
    "tables",
]


def load(name, figure=None):
    folder = SOURCE if figure is None else SOURCE / figure
    with (folder / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def style(ax, ylabel):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e1e6ea", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_ylabel(ylabel)


def set_checked_ylim(ax, lower, upper):
    """Keep the publication scale only if it includes all plotted data and intervals."""
    data_low, data_high = ax.dataLim.intervaly
    if not lower <= data_low <= data_high <= upper:
        raise ValueError(
            f"{ax.get_ylabel()} data range [{data_low:g}, {data_high:g}] "
            f"falls outside the plot limits [{lower:g}, {upper:g}]"
        )
    ax.set_ylim(lower, upper)


def line(ax, rows, key, label, colour, marker="o"):
    rows = sorted(rows, key=lambda r: int(r["n"]))
    x = [int(r["n"]) for r in rows]
    y = [float(r[key]) for r in rows]
    ax.plot(x, y, label=label, color=colour, marker=marker, lw=1.5, ms=6)
    if rows and rows[0].get(key + "_low"):
        ax.fill_between(
            x,
            [float(r[key + "_low"]) for r in rows],
            [float(r[key + "_high"]) for r in rows],
            color=colour,
            alpha=0.15,
        )
    ax.set_xscale("log")
    ax.set_xticks(
        x,
        labels=[
            "1M" if v == 1000000 else f"{v // 1000}k" if v >= 1000 else str(v)
            for v in x
        ],
    )
    ax.set_xlabel("Reference haplotypes")


def rice_prediction_cells(rows, task):
    """Require one whole-arm estimate per method and observation type."""
    observations = ("False", "True") if task == "joint" else ("False",)
    expected = {
        (arm, method, real)
        for arm in RICE_ARMS
        for method in COLOURS
        for real in observations
    }
    cells = {}
    for row in rows:
        if (
            row["task"] != task
            or row["stratum"] != "all"
            or row["group"] != "all"
            or row["rank"] != "4"
            or row["pairs"] != "50"
            or row["n"] != "37870"
            or row["real"] not in observations
        ):
            continue
        key = row["arm"], row["method"], row["real"]
        if key not in expected or int(row["sites"]) != RICE_SITES[row["arm"]]:
            raise click.ClickException(
                f"Unexpected whole-arm {task} result: {key}, {row['sites']} sites"
            )
        if key in cells:
            raise click.ClickException(f"Duplicate whole-arm {task} result: {key}")
        cells[key] = row
    if missing := expected - cells.keys():
        raise click.ClickException(
            f"Missing whole-arm {task} results: {sorted(missing)}"
        )
    return cells


def predictions(task, *, rice=False):
    if rice:
        source = "rice" if task == "imputation" else f"rice-{task}"
        cells = rice_prediction_cells(load("quality", source), task)
        rows = [row for row in cells.values() if row["real"] == "False"]
    else:
        source = task if (SOURCE / task / "quality.csv").exists() else None
        rows = [
            row
            for row in load("quality", source)
            if row["task"] == task
            and row["rank"] == "4"
            and row["pairs"] == "50"
            and row["group"] == row["stratum"] == "all"
            and row["real"] == "False"
            and row["arm"].isdecimal()
        ]
    timings = {r["job"]: r for r in load("timings", source)}
    for row in rows:
        prefix = f"{row['arm']}-all-masked/"
        stages = [timings[prefix + task + "-" + row["method"]]]
        if row["method"] == "beagle":
            stages.append(timings[prefix + "export"])
        targets = int(row["pairs"]) * (2 if task == "imputation" else 1)
        row["per_target_s"] = sum(float(r["wall_s"]) for r in stages) / targets
        row["total_mib"] = max(float(r["peak_mib"]) for r in stages)
        yield row


def scaling(task):
    if task == "viterbi":
        data = [
            r
            for r in load("timings", "viterbi")
            if r["task"] == task and r["arm"].isdecimal() and r["pairs"] == "50"
        ]
        for row in data:
            row["method"] = "tsls"
            row["per_target_s"] = float(row["wall_s"]) / (2 * int(row["pairs"]))
        fields = [
            ("per_target_s", "Seconds / haplotype"),
            ("peak_mib", "Peak memory (MiB)"),
        ]
    else:
        data = list(predictions(task))
        unit = "haplotype" if task == "imputation" else "diploid"
        fields = [
            ("per_target_s", f"Seconds / {unit}"),
            ("total_mib", "Peak memory (MiB)"),
        ]
        if task == "phasing":
            fields.extend(
                [("ser", "Switch error (%)"), ("hamming", "Hamming error (%)")]
            )
            for row in data:
                for key in ("ser", "ser_low", "ser_high", "hamming"):
                    row[key] = 100 * float(row[key])
        else:
            fields.extend([("rmse", "Dosage RMSE"), ("r2", "Centred dosage $r^2$")])
    # Plot reference panels from 100 haplotypes upwards.
    data = [r for r in data if r["n"] != "10"]
    nrows = len(fields) // 2
    fig, axes = plt.subplots(
        nrows, 2, figsize=(7, 0.5 + 2.375 * nrows), layout="constrained", squeeze=False
    )
    for ax, (key, label) in zip(axes.flat, fields, strict=True):
        style(ax, label)
        for method, colour in COLOURS.items():
            rows = [r for r in data if r["method"] == method]
            if not rows:
                continue
            line(
                ax,
                rows,
                key,
                "Beagle" if method == "beagle" else "tsls",
                colour,
                "s" if method == "beagle" else "o",
            )
        if key.endswith("_s"):
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
        elif key not in ("r2", "hamming"):
            ax.set_ylim(bottom=0)
    if task != "viterbi":
        axes[0, 0].legend(frameon=False, fontsize=9)
    return fig


def human_inference():
    fig, axes = plt.subplots(
        2, 2, figsize=(7.3, 4.8), sharex=True, layout="constrained"
    )
    panels = (
        ("imputation", "rmse", "A   Phase supplied", "Dosage RMSE"),
        ("joint", "rmse", "B   Phase inferred", "Dosage RMSE"),
        ("phasing", "ser", "C   Adjacent heterozygotes", "Switch error (%)"),
        ("phasing", "hamming", "D   Whole chromosome", "Hamming error (%)"),
    )
    axes[0, 1].sharey(axes[0, 0])
    for ax, (task, key, title, label) in zip(axes.flat, panels, strict=True):
        data = [r for r in predictions(task) if int(r["n"]) >= 100]
        style(ax, label)
        ax.set_title(title, loc="left", fontsize=11)
        if task == "phasing":
            for row in data:
                for field in (key, key + "_low", key + "_high"):
                    if row.get(field):
                        row[field] = 100 * float(row[field])
        for method, colour in COLOURS.items():
            rows = [r for r in data if r["method"] == method]
            line(
                ax,
                rows,
                key,
                "Beagle" if method == "beagle" else "tsls",
                colour,
                "s" if method == "beagle" else "o",
            )
            if method == "beagle":
                ax.lines[-1].set(linestyle="--", markerfacecolor="none")
    axes[0, 0].set_ylim(bottom=0)
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_yticks([0.001, 0.01, 0.1, 1], labels=["0.001", "0.01", "0.1", "1"])
    set_checked_ylim(axes[1, 0], 0.0003, 1)
    set_checked_ylim(axes[1, 1], 0, 50)
    for ax in axes[0]:
        ax.set_xlabel("")
        ax.tick_params(labelbottom=True)
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        ncols=2,
        frameon=False,
        loc="outside upper center",
    )
    return fig


def phasing_rank():
    donors = (10, 1000, 10000)
    ranks = (2, 4, 8)
    quality = {}
    for row in load("quality", "pinned"):
        if (
            row["task"] == "phasing"
            and row["arm"] in {str(n) for n in donors}
            and row["method"] == "tsls"
            and row["group"] == row["stratum"] == "all"
            and row["real"] == "False"
        ):
            key = int(row["arm"]), int(row["rank"])
            if key in quality:
                raise ValueError(f"Duplicate dense-phasing result for {key}")
            quality[key] = row
    timings = {r["job"]: r for r in load("timings", "pinned")}
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.0), layout="constrained")
    for n, marker in zip(donors, ("o", "s", "^"), strict=True):
        switch, low, high, hamming, seconds = [], [], [], [], []
        for rank in ranks:
            row = quality[n, rank]
            suffix = "" if rank == 4 else f"-rank{rank}"
            batch = timings[f"{n}-all-masked{suffix}/phasing-tsls"]
            for field, value in (
                ("n", str(n)),
                ("rank", str(rank)),
                ("sites", "123285"),
                ("pairs", "50"),
                ("real", "False"),
                ("task", "phasing"),
            ):
                if batch[field] != value or row[field] != value:
                    raise ValueError(f"Incompatible {field} at {n} donors, rank {rank}")
            if batch["model"] != "conserving":
                raise ValueError(f"Unexpected copying model at {n} donors, rank {rank}")
            switch.append(100 * float(row["ser"]))
            low.append(100 * float(row["ser_low"]))
            high.append(100 * float(row["ser_high"]))
            hamming.append(100 * float(row["hamming"]))
            seconds.append(float(batch["wall_s"]) / int(batch["pairs"]))
        for ax, y in zip(axes, (switch, hamming, seconds), strict=True):
            (series,) = ax.plot(ranks, y, marker=marker, label=f"{n:,} donors")
            if ax is axes[0]:
                ax.fill_between(ranks, low, high, color=series.get_color(), alpha=0.22)
    for ax, label in zip(
        axes,
        ("Switch error (%)", "Global Hamming error (%)", "Seconds / diploid"),
        strict=True,
    ):
        style(ax, label)
        ax.set_xscale("log", base=2)
        ax.set_xticks(ranks, labels=ranks)
        ax.set_xlabel("Rank")
    for ax in (axes[0], axes[2]):
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside upper center",
        ncols=3,
        frameon=False,
    )
    return fig


RICE_INPUTS = [
    ("wgs", "Whole-genome sequence"),
    ("masked", "Sequence-derived array"),
    ("hdra", "Measured array"),
]


def rice_costs(groups, positions, height, ratio_digits=1, left=0.125, **margins):
    """Plot matching time and traceback for both engines, one column per input.

    Points are means over all completed queries, with bars from the cheapest
    to the most expensive query. Axis labels give the number of queries.
    """
    engines = [
        ("tsinfer", "tsinfer 0.5.1", "#a8326e", "s"),
        ("tsls", "tsls", COLOURS["tsls"], "o"),
    ]
    metrics = [
        ("s_per_query", "speedup", "Matching time\n(s / query)", (3, 3000)),
        (
            "traceback_mib_mean",
            "traceback_ratio",
            "Traceback memory\n(MiB / query)",
            (10, 30000),
        ),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(9, height), sharex="col", sharey="row")
    fig.subplots_adjust(left=left, right=0.985, wspace=0.1, hspace=0.1, **margins)
    for col, group in enumerate(groups):
        for ax, (key, ratio, label, limits) in zip(axes[:, col], metrics, strict=True):
            style(ax, label if col == 0 else "")
            ax.set_yscale("log")
            ax.set_ylim(limits)
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.set_xlim(-0.4, positions[-1] + 0.7)
            for x, r in zip(positions, group, strict=True):
                if r["status"] == "pending":
                    ax.text(
                        x,
                        0.05,
                        "Pending",
                        transform=ax.get_xaxis_transform(),
                        ha="center",
                        fontsize=8,
                        color="#65778a",
                    )
                    continue
                ends = [float(r[f"{engine}_{key}"]) for engine, *_ in engines]
                ax.plot([x, x], ends, color="#b8c3cc", lw=1.5, zorder=1)
                ax.text(
                    x + 0.09,
                    np.sqrt(np.prod(ends)),
                    f"{float(r[ratio]):.{ratio_digits}f}×",
                    va="center",
                    fontsize=8.5,
                    color="#526879",
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1},
                )
                for y, (engine, _, colour, marker) in zip(ends, engines, strict=True):
                    ax.plot(
                        x,
                        y,
                        marker,
                        ms=6,
                        mfc=colour,
                        mec=colour,
                        mew=1.5,
                    )
                    metric = f"{engine}_{key.removesuffix('_mean')}"
                    low, high = [float(r[f"{metric}_{s}"]) for s in ("min", "max")]
                    ax.errorbar(
                        x,
                        y,
                        yerr=[[y - low], [high - y]],
                        fmt="none",
                        ecolor=colour,
                        elinewidth=1.5,
                        capsize=3.5,
                        capthick=1.5,
                        zorder=1.5,
                    )
    fig.align_ylabels(axes[:, 0])
    handles = [
        plt.Line2D([], [], color=colour, marker=marker, ls="", ms=7, label=label)
        for _, label, colour, marker in engines
    ]
    fig.legend(
        handles=handles,
        ncols=2,
        frameon=False,
        loc="upper right",
        bbox_to_anchor=(0.99, 1),
    )
    return fig, axes


def rice_matching():
    with (SOURCE / "pinned/derived/rice_matching.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["analysis"] == "primary"]
    groups = [[r for r in rows if r["input"] == kind] for kind, _ in RICE_INPUTS]
    # The caption states a single setting, so every row must share it.
    if {(r["map"], r["mismatch"]) for r in rows} != {("nam", "1e-20")}:
        raise click.ClickException("Primary rice rows mix HMM parameters")
    fig, axes = rice_costs(
        groups, range(4), 4.4, ratio_digits=0, left=0.15, bottom=0.13, top=0.84
    )
    fig.set_figwidth(8)
    for col, (group, (_, title)) in enumerate(zip(groups, RICE_INPUTS, strict=True)):
        axes[0, col].set_title(title, fontsize=11, loc="left")
        ax = axes[1, col]
        ax.set_xlim(-0.48, 3.48)
        ax.set_xticks(range(4), [r["arm"] for r in group])
        for x, row in enumerate(group):
            ax.annotate(
                f"{row['completed']}/{row['planned']}",
                (x, 0),
                xycoords=ax.get_xaxis_transform(),
                xytext=(0, -20),
                textcoords="offset points",
                ha="center",
                va="top",
                fontsize=8.5,
                fontstretch="condensed",
                color="#526879",
            )
    return fig


def rice_parameters():
    with (SOURCE / "pinned/derived/rice_matching.csv").open() as stream:
        table = {
            (r["input"], r["map"], r["mismatch"]): r
            for r in csv.DictReader(stream)
            if r["arm"] == "2L"
        }
    settings = [(m, mu) for m in ("nam", "constant") for mu in ("1e-20", "1e-8")]
    positions = (0, 1, 2.5, 3.5)
    groups = [
        [table[kind, *setting] for setting in settings] for kind, _ in RICE_INPUTS
    ]
    fig, axes = rice_costs(groups, positions, 4.9, bottom=0.165, top=0.86)
    for ax in axes.flat:
        ax.axvline(2, color="#b8c3cc", lw=0.8)
    for col, (group, (_, title)) in enumerate(zip(groups, RICE_INPUTS, strict=True)):
        axes[0, col].set_title(title, fontsize=11, loc="left")
        ax = axes[1, col]
        ax.set_xticks(
            positions,
            [
                f"$10^{{{r['mismatch'].removeprefix('1e')}}}$\nn = {r['completed']}"
                for r in group
            ],
            fontsize=8.5,
        )
        for x, label in [(0.5, "$r$: NAM map"), (3, "$r$ = 0.01")]:
            ax.text(
                x,
                -0.33,
                label,
                transform=ax.get_xaxis_transform(),
                ha="center",
                weight="bold",
                fontsize=10,
            )
    axes[1, 0].annotate(
        r"$\mu$",
        (0, 0),
        xycoords="axes fraction",
        xytext=(-8, -14),
        textcoords="offset points",
        ha="right",
        va="center",
        fontsize=10,
    )
    return fig


def matching_scale():
    fig, axes = plt.subplots(1, 3, figsize=(8.2, 3.15), layout="constrained")
    cells = viral_cells()
    budgets = ("1", "2", "3", "none")
    ax = axes[0]
    style(ax, "Seconds / query")
    for engine, name, colour, marker in (
        ("tsinfer-0.5.1", "tsinfer 0.5.1", "#a8326e", "s"),
        ("tsls", "tsls", COLOURS["tsls"], "o"),
    ):
        times = []
        for budget in budgets:
            medians = [
                float(row["wall_s_median"])
                for (e, b, _), row in cells.items()
                if (e, b) == (engine, budget)
            ]
            times.append(np.median(medians))
        ax.plot(range(4), times, color=colour, marker=marker, label=name)
    ax.set_title("A   Viral matching", loc="left", fontsize=11)
    ax.set_xlabel("Pruning budget (mismatch units)")
    ax.set_xticks(range(4), ["1", "2", "3", "No pruning"])
    ax.set_yscale("log")
    ax.set_ylim(1, 200)
    ax.set_yticks([1, 3, 10, 30, 100], labels=["1", "3", "10", "30", "100"])
    fig.legend(
        *ax.get_legend_handles_labels(),
        frameon=False,
        ncols=2,
        loc="outside upper center",
    )

    rows = [
        dict(row, n=row["donors"], peak_gib=float(row["peak_mib"]) / 1024)
        for row in load("canada_viterbi", "pinned/derived")
        if int(row["donors"]) >= 100
    ]
    endpoint = max(rows, key=lambda r: int(r["n"]))
    for ax, key, label, title, value_label in (
        (
            axes[1],
            "seconds_per_haplotype",
            "Seconds / haplotype",
            "B   Human time (tsls)",
            f"{float(endpoint['seconds_per_haplotype']):.0f} s",
        ),
        (
            axes[2],
            "peak_gib",
            "Peak batch memory (GiB)",
            "C   Human memory (tsls)",
            f"{endpoint['peak_gib']:.1f} GiB",
        ),
    ):
        style(ax, label)
        line(ax, rows, key, "tsls", COLOURS["tsls"])
        ax.set_title(title, loc="left", fontsize=11)
        ax.annotate(
            value_label,
            (int(endpoint["n"]), float(endpoint[key])),
            xytext=(-6, -1),
            textcoords="offset points",
            ha="right",
            va="center",
            fontsize=10,
            color=COLOURS["tsls"],
        )
    for ax in axes:
        ax.tick_params(axis="x", labelsize=10)
    axes[1].set_yscale("log")
    axes[1].yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    axes[2].set_ylim(bottom=0)
    return fig


def viral_cells():
    records = load("summary", "budgets")
    table = {(r["engine"], r["budget"], int(r["mutations"])): r for r in records}
    if (
        len(table) != 64
        or len(records) != 64
        or any(int(r["paired"]) != 10 or int(r["queries"]) != 10 for r in records)
    ):
        raise click.ClickException("Incomplete sc2ts grid")
    return table


def matching():
    table = viral_cells()
    levels = (0, 1, 2, 3, 4, 5, 10, 20)
    thresholds = ("1", "2", "3", "none")
    engines = [
        ("tsinfer-0.5.1", "tsinfer 0.5.1", "#a8326e", "s"),
        ("tsls", "tsls", COLOURS["tsls"], "o"),
    ]
    metrics = [
        ("wall_s", "Matching time (s)", (1, 400)),
        ("traceback_mib", "Traceback memory (MiB)", (50, 8000)),
    ]
    shades = ListedColormap(plt.get_cmap("YlGn")(np.linspace(0.25, 1, len(levels))))
    norm = BoundaryNorm(np.arange(len(levels) + 1) - 0.5, len(levels))
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 4.3), layout="constrained")
    for ax, (key, label, limits) in zip(axes, metrics, strict=True):
        style(ax, label)
        ax.set_yscale("log")
        ax.set_ylim(limits)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
        for i, budget in enumerate(thresholds):
            centre = i - 0.3
            medians = []
            for engine, _, colour, marker in engines:
                y, low, high = [
                    [float(table[engine, budget, m][f"{key}_{s}"]) for m in levels]
                    for s in ("median", "min", "max")
                ]
                x = i + np.linspace(-0.13, 0.4, len(levels))
                ax.vlines(x, low, high, color=colour, alpha=0.45, lw=1, zorder=1)
                medians.append(np.median(y))
                ax.plot(centre, medians[-1], marker, ms=8, color=colour)
                dots = ax.scatter(
                    x,
                    y,
                    c=range(len(levels)),
                    cmap=shades,
                    norm=norm,
                    marker=marker,
                    s=26,
                    edgecolors="#526879",
                    linewidths=0.4,
                )
            ax.plot([centre, centre], medians, color="#b8c3cc", lw=1.5, zorder=1)
            top = max(
                float(table["tsinfer-0.5.1", budget, m][f"{key}_max"]) for m in levels
            )
            ax.text(
                i + 0.135,
                top * 1.12,
                f"{medians[0] / medians[1]:.1f}×",
                ha="center",
                va="bottom",
                fontsize=9.5,
                color="#526879",
            )
        ax.set_xticks(range(len(thresholds)), ["1", "2", "3", "No pruning"])
        ax.set_xlim(-0.55, 3.55)
        ax.set_xlabel("Mismatch budget")
    bar = fig.colorbar(dots, ax=axes, ticks=range(len(levels)), aspect=28, pad=0.02)
    bar.ax.set_yticklabels(levels)
    bar.minorticks_off()
    bar.ax.tick_params(length=0)
    bar.outline.set_visible(False)
    bar.set_label("Added mutations")
    handles = [
        plt.Line2D([], [], color=colour, marker=marker, ls="", ms=8, label=label)
        for _, label, colour, marker in engines
    ]
    fig.legend(handles=handles, ncols=2, frameon=False, loc="outside upper center")
    return fig


def rice_inference():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3), layout="constrained")
    for ax, source, task, key, scale, title, label in (
        (
            axes[0],
            "rice",
            "imputation",
            "rmse",
            1,
            "A   Phased imputation",
            "Hidden-dosage RMSE",
        ),
        (
            axes[1],
            "rice-phasing",
            "phasing",
            "ser",
            100,
            "B   Dense phasing",
            "Switch disagreement (%)",
        ),
    ):
        cells = rice_prediction_cells(load("quality", source), task)
        style(ax, label)
        ax.set_title(title, loc="left", fontsize=11)
        for i, (method, colour) in enumerate(COLOURS.items()):
            group = [cells[arm, method, "False"] for arm in RICE_ARMS]
            x = np.arange(len(group)) + (i - 0.5) * 0.23
            y = values(group, key, scale)
            low = values(group, key + "_low", scale)
            high = values(group, key + "_high", scale)
            ax.errorbar(
                x,
                y,
                yerr=[y - low, high - y],
                capsize=3,
                color=colour,
                fmt="s" if i else "o",
                markerfacecolor="white" if i else colour,
                label="Beagle" if i else "tsls",
            )
        set_checked_ylim(ax, 0, 0.10 if key == "rmse" else 35)
        ax.set_xticks(range(4), [a[3] + a[5].upper() for a in RICE_ARMS])
        ax.set_xlim(-0.5, 3.5)
        ax.set_xlabel("Chromosome arm")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        ncols=2,
        frameon=False,
        loc="outside upper center",
    )
    return fig


def rice_imputation():
    rows = list(predictions("imputation", rice=True))
    labels = RICE_ARMS
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.2), layout="constrained")
    fields = [
        ("per_target_s", "Seconds / haplotype"),
        ("total_mib", "Peak RSS (GiB)"),
        ("rmse", "Dosage RMSE"),
        ("r2", "Centred dosage $r^2$"),
    ]
    for ax, (key, label) in zip(axes.flat, fields, strict=True):
        style(ax, label)
        for i, (method, colour) in enumerate(COLOURS.items()):
            group = sorted(
                [r for r in rows if r["method"] == method], key=lambda r: r["arm"]
            )
            x = np.array([labels.index(r["arm"]) for r in group]) + (i - 0.5) * 0.24
            y = np.array([float(r[key]) for r in group])
            if key == "total_mib":
                y /= 1024
            if key in ("per_target_s", "total_mib"):
                ax.bar(
                    x,
                    y,
                    width=0.23,
                    label="Beagle" if i else "tsls",
                    color=colour,
                )
            else:
                for pos, r in zip(x, group, strict=True):
                    ax.vlines(
                        pos,
                        float(r[key + "_low"]),
                        float(r[key + "_high"]),
                        color=colour,
                        lw=2,
                    )
                ax.scatter(x, y, marker="s" if i else "o", color=colour)
        ax.set_xticks(range(len(labels)), [a[3] + a[5].upper() for a in labels])
        ax.set_xlim(-0.5, len(labels) - 0.5)
    axes[0, 0].set_yscale("log")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def rice_phase():
    rows = rice_prediction_cells(load("quality", "rice-phasing"), "phasing").values()
    arms = RICE_ARMS
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.2), layout="constrained")
    for ax, (key, label) in zip(
        axes,
        [("ser", "Switch disagreement (%)"), ("hamming", "Global disagreement (%)")],
    ):
        style(ax, label)
        for j, (method, colour) in enumerate(COLOURS.items()):
            group = sorted(
                (r for r in rows if r["method"] == method), key=lambda r: r["arm"]
            )
            x = np.arange(4) + (j - 0.5) * 0.38
            y = [100 * float(r[key]) for r in group]
            ax.bar(x, y, 0.35, color=colour, label="Beagle" if j else "tsls")
            for pos, row in zip(x, group, strict=True):
                if row.get(key + "_low"):
                    ax.vlines(
                        pos,
                        100 * float(row[key + "_low"]),
                        100 * float(row[key + "_high"]),
                        color="0.2",
                        lw=1,
                    )
        ax.set_xticks(range(4), [a[3] + a[5].upper() for a in arms])
        ax.set_xlim(-0.5, 3.5)
        ax.set_ylim(bottom=0)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def by_maf(rows, arm, task, sites):
    """Return each method's rows in MAF order, requiring every cell once."""
    cells = {}
    for row in rows:
        if (
            row["arm"] != arm
            or row["task"] != task
            or row["sites"] != str(sites)
            or row["rank"] != "4"
            or row["pairs"] != "50"
            or row["group"] != "all"
            or row["real"] != "False"
            or row["stratum"] not in STRATA
        ):
            continue
        key = row["method"], row["stratum"]
        if key in cells:
            raise click.ClickException(f"Duplicate {task} result on {arm}: {key}")
        cells[key] = row
    missing = [(m, s) for m in COLOURS for s in STRATA if (m, s) not in cells]
    if missing:
        raise click.ClickException(f"Missing {task} results on {arm}: {missing}")
    return {m: [cells[m, s] for s in STRATA] for m in COLOURS}


def values(rows, key, scale=1):
    """Return scaled values, with NaN for an undefined statistic."""
    return np.array([scale * float(r[key]) if r[key] else np.nan for r in rows])


def maf_panel(ax, groups, key, scale=1):
    x = np.arange(len(STRATA))
    defined = np.zeros(len(STRATA), dtype=bool)
    for j, (method, colour) in enumerate(COLOURS.items()):
        rows = groups[method]
        y = values(rows, key, scale)
        defined |= np.isfinite(y)
        pos = x + (j - 0.5) * 0.4
        ax.bar(pos, y, width=0.36, color=colour, label="Beagle" if j else "tsls")
        ax.vlines(
            pos,
            values(rows, key + "_low", scale),
            values(rows, key + "_high", scale),
            color="0.2",
            lw=1.2,
        )
    for i in np.flatnonzero(~defined):
        ax.text(i, 0.02, "NA", ha="center", transform=ax.get_xaxis_transform())
    ax.set_xticks(x, STRATA.values(), fontsize=9)
    ax.set_xlim(-0.5, len(STRATA) - 0.5)


def rice_maf():
    fields = [
        ("rice", "imputation", "r2", "Centred dosage $r^2$", 1),
        ("rice-phasing", "phasing", "ser", "Switch disagreement (%)", 100),
    ]
    fig, axes = plt.subplots(
        2, 4, figsize=(7, 4.6), sharex=True, sharey="row", layout="constrained"
    )
    for row, (figure, task, key, label, scale) in zip(axes, fields, strict=True):
        data = load("quality", figure)
        for ax, arm in zip(row, RICE_ARMS, strict=True):
            style(ax, label if ax is row[0] else "")
            maf_panel(ax, by_maf(data, arm, task, RICE_SITES[arm]), key, scale)
        row[0].set_ylim(bottom=0)
    axes[0, 0].set_ylim(top=1)
    for ax, arm in zip(axes[0], RICE_ARMS, strict=True):
        ax.set_title(arm[3] + arm[5].upper(), fontsize=11)
    fig.supxlabel("Donor minor allele frequency (%)", fontsize=11)
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def simulated_strata():
    """Compare phased and unphased input on the same Canadian donor panel."""
    return (
        by_maf(load("quality", "imputation"), "100000", "imputation", 123_285),
        by_maf(load("quality", "joint"), "100000", "joint", 123_285),
    )


def maf():
    titles = ("Phased arrays, 100k donors", "Unphased arrays, 100k donors")
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.1), sharey=True, layout="constrained")
    for ax, title, groups in zip(axes, titles, simulated_strata(), strict=True):
        style(ax, "Centred dosage $r^2$" if ax is axes[0] else "")
        maf_panel(ax, groups, "r2")
        ax.set_title(title, fontsize=11)
    axes[0].set_ylim(0, 1)
    fig.supxlabel("Donor minor allele frequency (%)", fontsize=11)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def assays():
    rows = load("array_qc")
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.6), layout="constrained")
    regions = [r["arm"][3] + r["arm"][5].upper() for r in rows]
    metrics = [
        ("Matched markers", [int(r["markers"]) for r in rows]),
        (
            "Missing calls (%)",
            [
                100 * int(r["missing"]) / (int(r["markers"]) * int(r["targets"]))
                for r in rows
            ],
        ),
        (
            "Discordant calls (%)",
            [100 * int(r["discordant"]) / int(r["called"]) for r in rows],
        ),
    ]
    for ax, (label, values) in zip(axes, metrics, strict=True):
        style(ax, label)
        ax.bar(regions, values, width=0.66, color="tab:blue")
        ax.set_ylim(0, max(values) * 1.25)
        for i, v in enumerate(values):
            ax.annotate(
                f"{v:.1f}" if isinstance(v, float) else str(v),
                (i, v),
                textcoords="offset points",
                xytext=(0, 3),
                ha="center",
            )
    return fig


def rice_joint():
    table = rice_prediction_cells(load("quality", "rice-joint"), "joint")
    fig, axes = plt.subplots(
        1, 4, figsize=(7.2, 2.85), sharex=True, sharey=True, layout="constrained"
    )
    for ax, arm in zip(axes, RICE_ARMS, strict=True):
        style(ax, "Dosage RMSE" if ax is axes[0] else "")
        ax.set_title(arm[3] + arm[5].upper(), fontsize=11)
        for i, (method, colour) in enumerate(COLOURS.items()):
            pair = [table[arm, method, real] for real in ("False", "True")]
            y = values(pair, "rmse")
            low, high = values(pair, "rmse_low"), values(pair, "rmse_high")
            ax.errorbar(
                [0, 1],
                y,
                yerr=[y - low, high - y],
                fmt="s--" if i else "o-",
                color=colour,
                capsize=3,
                markerfacecolor="white" if i else colour,
                label="Beagle" if i else "tsls",
            )
        ax.set_xticks(
            range(2), ["Sequence-\nderived array", "Measured\narray"], fontsize=10
        )
        ax.set_xlim(-0.3, 1.3)
        set_checked_ylim(ax, 0, 0.12)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def rice_table():
    rows = [
        r
        for r in load("quality", "rice-joint")
        if r["task"] == "joint"
        and r["stratum"] == "all"
        and int(r["sites"]) == RICE_SITES[r["arm"]]
        and r["rank"] == "4"
        and r["real"] == "True"
    ]
    lines = []
    for group, count, label in [
        ("all", "50", "HDRA"),
        ("unrelated", "41", "HDRA subset"),
    ]:
        if lines:
            lines.append(r"\midrule")
        for arm in RICE_ARMS:
            subset = [
                r
                for r in rows
                if r["arm"] == arm and r["group"] == group and r["pairs"] == count
            ]
            pair = {r["method"]: r for r in subset}
            if len(subset) != 2 or set(pair) != set(COLOURS):
                raise ValueError(
                    f"Incomplete measured-array comparison on {arm} for {group}"
                )
            first = pair["tsls"]
            values = [label, arm[3] + arm[5].upper(), first["pairs"]]
            for key in ("rmse", "r2"):
                values.extend(f"{float(pair[m][key]):.4f}" for m in COLOURS)
            low, high = (
                float(first["delta_rmse_" + bound]) for bound in ("low", "high")
            )
            values.append(f"${low:.4f}, {high:.4f}$")
            lines.append(" & ".join(values) + r" \\")
    lines.append(r"\bottomrule")
    (OUTPUT / "rice-rows.tex").write_text("\n".join(lines) + "\n")


def rice_cost_table():
    rows = load("predictions", "pinned/derived")
    cells = {
        (r["panel"], r["method"], r["task"], r["input"]): r
        for r in rows
        if r["species"] == "rice" and r["interval"] == "whole_arm"
    }
    lines = []
    for arm in RICE_ARMS:
        label = arm[3] + arm[5].upper()
        for method in COLOURS:
            fields = [label, "Beagle" if method == "beagle" else "tsls"]
            for task, observation in (
                ("imputation", "masked"),
                ("phasing", "masked"),
                ("joint", "masked"),
                ("joint", "hdra"),
            ):
                row = cells[label, method, task, observation]
                fields.extend(
                    (
                        f"{float(row['seconds_per_target']):,.1f}",
                        f"{float(row['peak_mib']) / 1024:.1f}",
                    )
                )
            lines.append(" & ".join(fields) + r" \\")
    lines.append(r"\bottomrule")
    (OUTPUT / "rice-cost-rows.tex").write_text("\n".join(lines) + "\n")


def maf_rows(name, groups, metrics, phase=None):
    """Return one LaTeX row per allele frequency class."""
    labels = ["$<0.1$", "0.1--1", "1--5", r"$\ge 5$"]
    lines = []
    for i, label in enumerate(labels):
        pair = [groups[m][i] for m in COLOURS]
        cells = [name if i == 0 else "", label]
        for key, scale in (("calls", int(pair[0]["pairs"])), ("carriers", 1)):
            # Both methods score the same calls.
            (count,) = {int(r[key]) for r in pair}
            cells.append(f"{count // scale:,}")
        for key in metrics:
            if key in ("r2", "iqs"):
                cells.extend(f"{float(r[key]):.3f}" for r in pair)
            else:
                cells.extend(f"{100 * float(r[key]):.1f}" for r in pair)
        if phase is not None:
            (links,) = {int(phase[m][i]["links"]) for m in COLOURS}
            cells.append(f"{links:,}")
        lines.append(" & ".join(cells) + r" \\")
    return lines


def maf_tables():
    phased, joint = simulated_strata()
    metrics = ("r2", "iqs", "minor_sensitivity")
    human = [
        maf_rows("Phased", phased, metrics),
        maf_rows("Unphased", joint, metrics),
    ]
    imputed = load("quality", "rice")
    dense = load("quality", "rice-phasing")
    metrics = ("r2", "iqs", "nonref_concordance", "minor_sensitivity")
    rice = [
        maf_rows(
            arm[3] + arm[5].upper(),
            by_maf(imputed, arm, "imputation", RICE_SITES[arm]),
            metrics,
            by_maf(dense, arm, "phasing", RICE_SITES[arm]),
        )
        for arm in RICE_ARMS
    ]
    for name, sections in (("human", human), ("rice", rice)):
        lines = sections[0]
        for section in sections[1:]:
            lines = [*lines, r"\addlinespace", *section]
        lines = [*lines, r"\bottomrule"]
        (OUTPUT / f"maf-{name}-rows.tex").write_text("\n".join(lines) + "\n")


def model_sensitivity():
    rows = [r for r in load("accuracy", "models") if r["stratum"] == "all"]
    paths = {
        (r["arm"], r["model"], float(r["rate"])): r for r in load("paths", "models")
    }
    fig, axes = plt.subplots(
        2, 2, figsize=(7.2, 5.4), sharex="col", layout="constrained"
    )
    for col, arm in enumerate(("1000", "10000")):
        axes[0, col].set_title(f"{int(arm):,} donors")
        nominal = paths[arm, "conserving", 1]
        for row, (metric, label) in enumerate(
            (("rmse", "Dosage RMSE"), ("r2", r"Centred $r^2$"))
        ):
            ax = axes[row, col]
            style(ax, label if col == 0 else "")
            ax.set_xscale("log")
            ax.ticklabel_format(axis="y", useOffset=False)
            ax.axvline(
                float(nominal["all_odds"]),
                color="0.45",
                ls=":",
                label="All nodes at nominal rate",
            )
            ax.axvline(
                float(nominal["tree_odds"]), color="0.45", ls="--", label="Nominal rate"
            )
            for model, colour, marker in (
                ("conserving", "#006a99", "o"),
                ("tree_nodes", "#bd4b13", "s"),
            ):
                batch = sorted(
                    (r for r in rows if r["arm"] == arm and r["model"] == model),
                    key=lambda r: float(r["rate"]),
                )
                if [float(r["rate"]) for r in batch] != [0.1, 0.3, 1, 3, 10]:
                    raise ValueError("Incomplete model sweep")
                x = [
                    float(paths[arm, model, float(r["rate"])]["tree_odds"])
                    for r in batch
                ]
                y = [float(r[metric]) for r in batch]
                ax.plot(
                    x,
                    y,
                    marker=marker,
                    ms=5,
                    color=colour,
                    label=model.replace("_", " ").capitalize(),
                    lw=1.6,
                )
                ax.fill_between(
                    x,
                    [float(r[metric + "_low"]) for r in batch],
                    [float(r[metric + "_high"]) for r in batch],
                    color=colour,
                    alpha=0.12,
                )
    fig.supxlabel("Mean switch-to-stay odds per alternative parent", fontsize=11)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles[::-1],
        labels[::-1],
        loc="outside upper center",
        ncols=4,
        frameon=False,
        fontsize=10,
    )
    return fig


@click.command()
@click.argument("names", nargs=-1, type=click.Choice(TASKS + ["all"]))
def main(names):
    plt.rcParams.update(
        {"font.size": 11, "pdf.fonttype": 42, "axes.labelcolor": "#23343d"}
    )
    OUTPUT.mkdir(exist_ok=True)
    defaults = TASKS
    for task in defaults if "all" in names or not names else names:
        if task == "models":
            model_sensitivity().savefig(
                OUTPUT / "models.pdf", metadata={"CreationDate": None}
            )
            plt.close()
            continue
        if task == "tables":
            rice_table()
            rice_cost_table()
            maf_tables()
            continue
        if task == "rice-phasing":
            fig = rice_phase()
        elif task == "human-inference":
            fig = human_inference()
        elif task == "phasing-rank":
            fig = phasing_rank()
        elif task == "assays":
            fig = assays()
        elif task == "rice-matching-draft":
            fig = rice_matching()
        elif task == "rice-parameters":
            fig = rice_parameters()
        elif task == "matching-scale":
            fig = matching_scale()
        elif task == "matching":
            fig = matching()
        elif task == "rice-inference":
            fig = rice_inference()
        elif task == "rice":
            fig = rice_imputation()
        elif task == "rice-joint":
            fig = rice_joint()
        elif task == "maf":
            fig = maf()
        elif task == "rice-maf":
            fig = rice_maf()
        else:
            fig = scaling(task)
        fig.savefig(OUTPUT / f"{task}.pdf", metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    main()
