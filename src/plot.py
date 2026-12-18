"""Render publication figures exclusively from the committed tables."""

import csv
from pathlib import Path

import click
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter

SOURCE = Path("plot_data")
OUTPUT = Path("figures")
COLOURS = {"tsls": "#06636b", "beagle": "#c15a24"}
TASKS = [
    "viterbi",
    "imputation",
    "phasing",
    "joint",
    "threading",
    "matching",
    "rice",
    "assays",
    "tables",
]


def load(name):
    with (SOURCE / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


def style(ax, ylabel):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e1e6ea", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_ylabel(ylabel)


def line(ax, rows, key, label, colour, marker="o"):
    rows = sorted(rows, key=lambda r: int(r["n"]))
    x = [int(r["n"]) for r in rows]
    y = [float(r[key]) for r in rows]
    ax.plot(x, y, label=label, color=colour, marker=marker, lw=1.5, ms=4)
    if rows and rows[0].get(key + "_low"):
        ax.fill_between(
            x,
            [float(r[key + "_low"]) for r in rows],
            [float(r[key + "_high"]) for r in rows],
            color=colour,
            alpha=0.15,
        )
    ax.set_xscale("log")
    ax.set_xticks(x, labels=[f"{v // 1000}k" if v >= 1000 else str(v) for v in x])
    ax.set_xlabel("Reference haplotypes")


def scaling(task):
    data = [
        r
        for r in load("benchmarks")
        if r["arm"].isdecimal() and r["task"] == task and r["rank"] == "4"
    ]
    fields = [
        ("per_target_s", "Batch seconds per target"),
        ("total_mib", "Peak memory (MiB)"),
    ]
    if task == "phasing":
        fields.append(("ser_pct", "Switch error (%)"))
    elif task != "viterbi":
        fields.append(
            ("rmse", "Allele RMSE" if task == "imputation" else "Dosage RMSE")
        )
    else:
        fields.append(("solve_s", "Matching seconds per batch"))
    fig, axes = plt.subplots(1, len(fields), figsize=(7, 2.4), layout="constrained")
    for ax, (key, label) in zip(axes, fields, strict=True):
        style(ax, label)
        for method, colour in COLOURS.items():
            rows = [r for r in data if r["method"] == method]
            if rows:
                line(
                    ax,
                    rows,
                    key,
                    "Beagle" if method == "beagle" else "tsls",
                    colour,
                    "s" if method == "beagle" else "o",
                )
        if key.endswith("_s") and ax.get_ylim()[1] > 8 * min(
            float(r[key]) for r in data
        ):
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
        else:
            ax.set_ylim(bottom=0)
    if task != "viterbi":
        axes[0].legend(frameon=False)
    return fig


def threading():
    data = [
        r for r in load("benchmarks") if r["arm"].isdecimal() and r["seed"] == "2026"
    ]
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.4), layout="constrained")
    for ax, (key, label) in zip(
        axes,
        [
            ("wall_s", "Batch seconds"),
            ("edges", "Added edges"),
            ("mutations", "Terminal mutations"),
        ],
        strict=True,
    ):
        style(ax, label)
        for task, name, colour, mark in [
            ("wgs", "WGS", "#06636b", "o"),
            ("prephase", "Pre-phase", "#c15a24", "s"),
            ("joint", "Joint", "#64539b", "^"),
        ]:
            line(
                ax,
                [r for r in data if r["task"] == "thread-" + task],
                key,
                name,
                colour,
                mark,
            )
        ax.set_ylim(bottom=0)
    axes[0].legend(frameon=False)
    return fig


def bars(rows, metric, label):
    fig, ax = plt.subplots(figsize=(6, 2.6), layout="constrained")
    y = range(len(rows))
    ax.barh(y, [float(r[metric]) for r in rows], color="#06636b")
    ax.set_yticks(y, labels=[r["label"] for r in rows])
    ax.set_xlabel(label)
    ax.spines[["top", "right"]].set_visible(False)
    return fig


def assays():
    rows = load("array_qc")
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.1), layout="constrained")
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
        ax.bar(regions, values, width=0.66, color="#06636b")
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


def rice_table():
    rows = [
        r
        for r in load("benchmarks")
        if r["arm"].startswith("chr")
        and r["task"] in ("imputation", "joint", "phasing")
    ]
    lines = []
    for task in ("imputation", "phasing", "joint"):
        subset = [r for r in rows if r["task"] == task]
        keys = sorted({(r["real"], r["group"], r["arm"]) for r in subset})
        for real, group, arm in keys:
            paired = {
                r["method"]: r
                for r in subset
                if (r["real"], r["group"], r["arm"]) == (real, group, arm)
            }
            if len(paired) != 2:
                continue
            label = {
                "imputation": "Phased array",
                "phasing": "Dense WGS",
                "joint": "Unphased array",
            }[task]
            if real == "True":
                label = "HDRA" if group == "all" else "HDRA subset"
            tsls = paired["tsls"]
            beagle = paired["beagle"]
            key = "ser_pct" if task == "phasing" else "dosage_rmse"
            region = arm[3] + arm[5].upper()
            values = [label, region, tsls["scored"]]
            for row in (tsls, beagle):
                if not row[key]:
                    values.append("--")
                else:
                    values.append(f"{float(row[key]):.4f}")
            for row in (tsls, beagle):
                elapsed = float(row["wall_s"]) + float(row["export_s"])
                values.append(f"{elapsed:.1f}" if group == "all" else "--")
            lines.append(" & ".join(values) + r" \\")
    lines.append(r"\bottomrule")
    (OUTPUT / "rice-rows.tex").write_text("\n".join(lines) + "\n")


@click.command()
@click.argument("names", nargs=-1, type=click.Choice(TASKS + ["all"]))
def main(names):
    plt.rcParams.update(
        {"font.size": 8, "pdf.fonttype": 42, "axes.labelcolor": "#23343d"}
    )
    OUTPUT.mkdir(exist_ok=True)
    defaults = [*TASKS[:5], "assays", "tables"]
    if (SOURCE / "matching.csv").exists():
        defaults.append("matching")
    for task in defaults if "all" in names or not names else names:
        if task == "tables":
            rice_table()
            continue
        if task == "assays":
            fig = assays()
        elif task == "threading":
            fig = threading()
        elif task == "matching":
            fig = bars(
                load("matching"),
                "speedup",
                "Historical matching time / tsls matching time",
            )
        elif task == "rice":
            rows = [
                r
                for r in load("benchmarks")
                if not r["arm"].isdecimal()
                and r["task"] == "joint"
                and r["group"] == "all"
            ]
            for row in rows:
                source = "HDRA" if row["real"] == "True" else "Masked"
                row["label"] = f"{row['arm']}   {source}   {row['method']}"
            fig = bars(rows, "dosage_rmse", "Dosage RMSE at hidden WGS sites")
        else:
            fig = scaling(task)
        fig.savefig(OUTPUT / f"{task}.pdf", metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    main()
