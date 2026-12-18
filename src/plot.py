"""Render publication figures exclusively from the committed tables."""

import csv
from pathlib import Path

import click
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, NullFormatter

SOURCE = Path("plot_data")
OUTPUT = Path("figures")
COLOURS = {"tsls": "tab:blue", "beagle": "tab:orange"}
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


def scaling(task):
    data = [
        r
        for r in load("benchmarks")
        if r["arm"].isdecimal() and r["task"] == task and r["rank"] == "4"
    ]
    if task == "viterbi":
        fields = [
            ("per_target_s", "Seconds / haplotype"),
            ("peak_mib", "Peak memory (MiB)"),
            ("solve_s", "Match eight (s)"),
            ("breakpoints", "Parent changes"),
        ]
    else:
        fields = [
            ("per_target_s", "Seconds / target"),
            ("total_mib", "Peak memory (MiB)"),
        ]
        if task == "phasing":
            fields.extend(
                [("ser_pct", "Switch error (%)"), ("switches", "Switch count")]
            )
        else:
            fields.extend(
                [("dosage_rmse", "Dosage RMSE"), ("centered_r2", "Centred $r^2$")]
            )
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.25), layout="constrained")
    for ax, (key, label) in zip(axes.flat, fields, strict=True):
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
        if key.endswith("_s") or key == "breakpoints":
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
        else:
            ax.set_ylim(bottom=0)
            if key == "centered_r2":
                ax.set_ylim(0, 1.04)
    if task != "viterbi":
        axes[0, 0].legend(frameon=False, fontsize=9)
    return fig


def threading():
    data = [
        r for r in load("benchmarks") if r["arm"].isdecimal() and r["seed"] == "2026"
    ]
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.9), layout="constrained")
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
            ("wgs", "WGS", "tab:blue", "o"),
            ("prephase", "Pre-phase", "tab:orange", "s"),
            ("joint", "Joint", "tab:purple", "^"),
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


def matching():
    rows = load("matching-pilot")
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.0), layout="constrained")
    for ax, virus in zip(axes, (False, True), strict=True):
        data = [r for r in rows if r["label"].startswith("sc2ts") == virus]
        data.sort(key=lambda r: float(r["label"].split()[-1]))
        x = np.arange(len(data))
        heights = [float(r["speedup"]) for r in data]
        ax.bar(x, heights, color="tab:purple" if virus else "tab:blue", width=0.64)
        ax.axhline(1, lw=0.8, ls="--", color="0.35")
        ax.set_xticks(x, [r["label"].split()[-1] for r in data])
        ax.set_title("sc2ts · Viridian v2.2" if virus else "Rice · chromosome 2 left")
        ax.set_xlabel("Mismatch penalty" if virus else "Mismatch probability")
        style(ax, "Speedup (fold)")
        ax.set_ylim(top=1.22 * max(heights))
        for i, v in enumerate(heights):
            ax.annotate(
                f"{v:.1f}×",
                (i, v),
                textcoords="offset points",
                xytext=(0, 4),
                ha="center",
            )
    return fig


def rice_imputation():
    rows = [
        r
        for r in load("benchmarks")
        if r["task"] == "imputation" and not r["arm"].isdecimal()
    ]
    labels = sorted({r["arm"] for r in rows})
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.2), layout="constrained")
    fields = [
        ("per_target_s", "Seconds / haplotype"),
        ("total_mib", "Peak RSS (GiB)"),
        ("dosage_rmse", "Dosage RMSE"),
        ("centered_r2", "Centred allele $r^2$"),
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
                ax.bar(x, y, width=0.23, label="Beagle" if i else "tsls", color=colour)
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
    axes[0, 0].legend(frameon=False, fontsize=9)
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
                if not row.get(key):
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
        {"font.size": 11, "pdf.fonttype": 42, "axes.labelcolor": "#23343d"}
    )
    OUTPUT.mkdir(exist_ok=True)
    defaults = [*TASKS[:5], "assays", "tables"]
    defaults.extend(["matching", "rice"])
    for task in defaults if "all" in names or not names else names:
        if task == "tables":
            rice_table()
            continue
        if task == "assays":
            fig = assays()
        elif task == "threading":
            fig = threading()
        elif task == "matching":
            fig = matching()
        elif task == "rice":
            fig = rice_imputation()
        else:
            fig = scaling(task)
        fig.savefig(OUTPUT / f"{task}.pdf", metadata={"CreationDate": None})
        plt.close(fig)


if __name__ == "__main__":
    main()
