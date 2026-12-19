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
STRATA = {
    "<0.001": "<0.1",
    "0.001-0.01": "0.1–1",
    "0.01-0.05": "1–5",
    ">=0.05": "≥5",
}
RICE_ARMS = ("chr2-left-t24", "chr2-right-t40", "chr3-left-t34", "chr3-right-t30")
TASKS = [
    "rice-joint",
    "viterbi",
    "imputation",
    "phasing",
    "joint",
    "matching",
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


def predictions(task, *, rice=False):
    figure = "rice" if rice else task
    source = figure if (SOURCE / figure / "quality.csv").exists() else None
    timings = {r["job"]: r for r in load("timings", source)}
    for row in load("quality", source):
        if (
            row["task"] != task
            or row["rank"] != "4"
            or row["pairs"] != "50"
            or row["group"] != "all"
            or row["stratum"] != "all"
            or row["real"] != "False"
            or row["arm"].isdecimal() == rice
        ):
            continue
        if rice and row["sites"] != "100000":
            continue
        region = row["sites"] if rice else "all"
        prefix = f"{row['arm']}-{region}-masked/"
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
            ("solve_s", "Matching time (s)"),
            ("breakpoints", "Parent changes"),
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
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.25), layout="constrained")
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
        if key.endswith("_s") or key == "breakpoints":
            ax.set_yscale("log")
            ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
        elif key not in ("r2", "hamming"):
            ax.set_ylim(bottom=0)
    if task != "viterbi":
        axes[0, 0].legend(frameon=False, fontsize=9)
    return fig


def matching():
    rows = [
        r for r in load("replays") if int(r["query"]) < 3 and r["legacy"] == "release"
    ]

    def speedup(batch):
        times = {}
        for engine in ("tsinfer-0.5.1", "tsls"):
            group = [r for r in batch if r["engine"] == engine]
            assert sorted(r["query"] for r in group) == ["0", "1", "2"]
            times[engine] = sum(float(r["wall_s"]) for r in group)
        return times["tsinfer-0.5.1"] / times["tsls"]

    fig, virus = plt.subplots(figsize=(6.8, 2.7), layout="constrained")
    style(virus, "Matching speedup (fold)")
    virus.axhline(1, lw=0.9, ls="--", color="0.35")
    x = np.arange(4)
    virus.set_title("sc2ts · Viridian v2.3")
    values = [
        speedup(
            [
                r
                for r in rows
                if r["version"] == "2.3" and r["input"] == kind and r["penalty"] == k
            ]
        )
        for kind, k in (("wgs", "2"), ("wgs", "3"), ("wgs", "4"), ("recombinant", "3"))
    ]
    bars = virus.bar(x, values, width=0.68, color=["tab:blue"] * 3 + ["tab:purple"])
    virus.set_ylim(0, 1.18 * max(values))
    virus.bar_label(bars, fmt="%.1f", fontsize=9, padding=2)
    virus.set_xticks(x, ["k = 2", "k = 3", "k = 4", "Mosaic\nk = 3"], fontsize=9)
    return fig


def rice_imputation():
    rows = list(predictions("imputation", rice=True))
    labels = sorted({r["arm"] for r in rows})
    if len(labels) != 4 or len(rows) != 8:
        raise click.ClickException(
            "Paired rice imputation requires both methods on all four arms"
        )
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
    axes[0, 0].set_ylim(bottom=0.03)
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def rice_phase():
    rows = [
        r
        for r in load("quality", "rice-phasing")
        if r["stratum"] == r["group"] == "all"
    ]
    arms = sorted({r["arm"] for r in rows})
    assert len(arms) == 4 and len(rows) == 8
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.2), layout="constrained")
    for ax, (key, label) in zip(
        axes, [("ser", "Switch error (%)"), ("hamming", "Global disagreement (%)")]
    ):
        style(ax, label)
        for j, (method, colour) in enumerate(COLOURS.items()):
            group = sorted(
                (r for r in rows if r["method"] == method), key=lambda r: r["arm"]
            )
            x = np.arange(4) + (j - 0.5) * 0.24
            for pos, row in zip(x, group, strict=True):
                if row.get(key + "_low"):
                    ax.vlines(
                        pos,
                        100 * float(row[key + "_low"]),
                        100 * float(row[key + "_high"]),
                        color=colour,
                    )
            ax.scatter(
                x,
                [100 * float(r[key]) for r in group],
                color=colour,
                marker="s" if j else "o",
                label="Beagle" if j else "tsls",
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
        pos = x + (j - 0.5) * 0.24
        ax.vlines(
            pos,
            values(rows, key + "_low", scale),
            values(rows, key + "_high", scale),
            color=colour,
            lw=1.5,
        )
        ax.plot(
            pos,
            y,
            color=colour,
            marker="s" if j else "o",
            lw=0.8,
            ms=5,
            label="Beagle" if j else "tsls",
        )
    for i in np.flatnonzero(~defined):
        ax.text(i, 0.02, "NA", ha="center", transform=ax.get_xaxis_transform())
    ax.set_xticks(x, STRATA.values(), fontsize=9)
    ax.set_xlim(-0.5, len(STRATA) - 0.5)


def rice_maf():
    fields = [
        ("rice", "imputation", "r2", "Centred dosage $r^2$", 1),
        ("rice-phasing", "phasing", "ser", "Switch error (%)", 100),
    ]
    fig, axes = plt.subplots(
        2, 4, figsize=(7, 4.6), sharex=True, sharey="row", layout="constrained"
    )
    for row, (figure, task, key, label, scale) in zip(axes, fields, strict=True):
        data = load("quality", figure)
        for ax, arm in zip(row, RICE_ARMS, strict=True):
            style(ax, label if ax is row[0] else "")
            maf_panel(ax, by_maf(data, arm, task, 100_000), key, scale)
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
    """Return the largest committed simulated panel for each prediction task."""
    return (
        by_maf(load("quality", "imputation"), "100000", "imputation", 123_285),
        by_maf(load("quality"), "10000", "joint", 123_285),
    )


def maf():
    titles = ("Phased arrays, 100k donors", "Unphased arrays, 10k donors")
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.1), sharey=True, layout="constrained")
    for ax, title, groups in zip(axes, titles, simulated_strata(), strict=True):
        style(ax, "Centred dosage $r^2$" if ax is axes[0] else "")
        maf_panel(ax, groups, "r2")
        ax.set_title(title, fontsize=11)
    axes[0].set_ylim(0.5, 1.01)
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
    rows = [
        r
        for r in load("contrasts", "rice-joint")
        if r["stratum"] == r["group"] == "all"
    ]
    arms = sorted({r["arm"] for r in rows})
    assert len(arms) == 4 and len(rows) == 8
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), layout="constrained")
    for ax, key, label, factor in zip(
        axes,
        ("delta_rmse", "delta_ser"),
        ("Dosage RMSE difference", "Switch difference (pp)"),
        (1, 100),
    ):
        style(ax, label)
        ax.axhline(0, lw=0.8, color="0.35", ls="--")
        for j, (method, colour) in enumerate(COLOURS.items()):
            for i, arm in enumerate(arms):
                (row,) = [r for r in rows if r["arm"] == arm and r["method"] == method]
                x = i + (j - 0.5) * 0.24
                if row[key]:
                    if row.get(key + "_low"):
                        ax.vlines(
                            x,
                            factor * float(row[key + "_low"]),
                            factor * float(row[key + "_high"]),
                            color=colour,
                        )
                    ax.scatter(
                        x,
                        factor * float(row[key]),
                        color=colour,
                        marker="s" if j else "o",
                        label=("Beagle" if j else "tsls") if i == 0 else None,
                    )
                elif j == 0 and not any(r[key] for r in rows if r["arm"] == arm):
                    ax.text(i, 0, "NA", ha="center", va="bottom", color="0.35", fontsize=9)
        ax.set_xticks(range(4), [a[3] + a[5].upper() for a in arms])
        ax.set_xlim(-0.5, 3.5)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside upper center",
        frameon=False,
        ncol=2,
    )
    return fig


def quality_table():
    rows = {
        (r["task"], r["method"]): r
        for r in load("quality")
        if r["rank"] == "4"
        and r["pairs"] == "50"
        and r["arm"] == "10000"
        and r["stratum"] == "all"
        and r["group"] == "all"
    }
    lines = []
    for key, label in [
        ("rmse", "Dosage RMSE"),
        ("mae", "Mean absolute dosage error"),
        ("r2", "Centred dosage $r^2$"),
        ("iqs", "Imputation quality score"),
        ("brier", "Brier score"),
        ("ece", "Mean calibration gap"),
        ("concordance", "Overall concordance"),
        ("nonref_concordance", "Non-reference concordance"),
        ("het_concordance", "Heterozygote concordance"),
        ("minor_sensitivity", "Carrier sensitivity"),
    ]:
        values = [label]
        for task in ("imputation", "joint"):
            for engine in COLOURS:
                value = float(rows[task, engine][key])
                percent = key.endswith(("concordance", "sensitivity"))
                values.append(f"{100 * value:.2f}" if percent else f"{value:.5f}")
        lines.append(" & ".join(values) + r" \\")
    lines.append(r"\bottomrule")
    (OUTPUT / "quality-rows.tex").write_text("\n".join(lines) + "\n")


def rice_table():
    rows = [
        r
        for r in load("quality")
        if r["task"] == "joint"
        and r["arm"].startswith("chr")
        and r["stratum"] == "all"
        and r["sites"] == "10000"
        and r["real"] == "True"
    ]
    lines = []
    for real, group, label in [
        ("True", "all", "HDRA"),
        ("True", "unrelated", "HDRA subset"),
    ]:
        subset = [r for r in rows if r["real"] == real and r["group"] == group]
        if lines:
            lines.append(r"\midrule")
        for arm in sorted({r["arm"] for r in subset}):
            pair = {r["method"]: r for r in subset if r["arm"] == arm}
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


def maf_table():
    phased, joint = simulated_strata()
    sections = [("Human, phased", phased, None), ("Human, unphased", joint, None)]
    imputed = load("quality", "rice")
    dense = load("quality", "rice-phasing")
    for arm in RICE_ARMS:
        sections.append(
            (
                "Rice " + arm[3] + arm[5].upper(),
                by_maf(imputed, arm, "imputation", 100_000),
                by_maf(dense, arm, "phasing", 100_000),
            )
        )
    labels = ["$<0.1$", "0.1--1", "1--5", r"$\ge 5$"]
    lines = []
    for name, groups, phase in sections:
        if lines:
            lines.append(r"\addlinespace")
        for i, label in enumerate(labels):
            pair = [groups[m][i] for m in COLOURS]
            cells = [name if i == 0 else "", label]
            for key, scale in (("calls", 50), ("carriers", 1)):
                # Both methods score the same calls.
                (count,) = {int(r[key]) for r in pair}
                cells.append(f"{count // scale:,}")
            cells.extend(f"{float(r['r2']):.3f}" for r in pair)
            cells.extend(f"{100 * float(r['minor_sensitivity']):.1f}" for r in pair)
            cells.append(
                "--" if phase is None else f"{int(phase['tsls'][i]['links']):,}"
            )
            lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\bottomrule")
    (OUTPUT / "maf-rows.tex").write_text("\n".join(lines) + "\n")


@click.command()
@click.argument("names", nargs=-1, type=click.Choice(TASKS + ["all"]))
def main(names):
    plt.rcParams.update(
        {"font.size": 11, "pdf.fonttype": 42, "axes.labelcolor": "#23343d"}
    )
    OUTPUT.mkdir(exist_ok=True)
    defaults = TASKS
    for task in defaults if "all" in names or not names else names:
        if task == "tables":
            quality_table()
            rice_table()
            maf_table()
            continue
        if task == "rice-phasing":
            fig = rice_phase()
        elif task == "assays":
            fig = assays()
        elif task == "matching":
            fig = matching()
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
