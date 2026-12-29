#!/usr/bin/env python3
"""Draw the results of run.py: time of an inversion against the size of the domain.

    bench/inversion/plot.py [-i results.json] [-o DIR] [--format png]

Writes one figure per panel, all.pdf with every panel, and the plotted values in
data/*.csv (default: bench/inversion/export/). Lines are means over the processes,
bands go from the first to the third quartile. Needs matplotlib.
"""

import argparse
import csv
import json
import statistics

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
# pylint: disable=wrong-import-position
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
FULL_WIDTH, COLUMN_WIDTH = 7.0, 3.33  # inches
INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
RANKS = 20000  # per size, see bench.c

# colour, line style and label of each curve: the colour is the form, dashes are the
# instantiated parameters
BLUE, ORANGE, TEAL = "#2450b5", "#e0662a", "#1fae8c"
CURVES = (
    ("dichotomy", (BLUE, "-", "Dichotomy")),
    ("dichotomy-fixed", (BLUE, "--", "Dichotomy, instantiated")),
    ("closed", (ORANGE, "-", "Closed form")),
    ("closed-fixed", (ORANGE, "--", "Closed form, instantiated")),
)
WAVEFRONT = [
    ("seidel-wavefront/dichotomy", (TEAL, "-", "Dichotomy, wavefront")),
    ("seidel-wavefront/dichotomy-fixed", (TEAL, "--", "Dichotomy, wavefront, inst.")),
]
# file -> (title, curves (program of run.py, style))
PANELS = {
    "rect2": ("2D rectangle", [(f"rect2/{f}", s) for f, s in CURVES]),
    "tri2": ("2D triangle", [(f"tri2/{f}", s) for f, s in CURVES]),
    "tetra3": ("3D tetrahedron", [(f"tetra3/{f}", s) for f, s in CURVES]),
    "seidel": ("seidel-2d", [(f"seidel/{f}", s) for f, s in CURVES]),
    "seidel-skewed": ("Skewed seidel-2d", [(f"seidel-skewed/{f}", s) for f, s in CURVES]
                      + WAVEFRONT),
}
HEADER = ["domain", "form", "N", "T", "points", "mean_ns", "median_ns", "q1_ns", "q3_ns", "min_ns", "max_ns",
          "processes", "fallbacks_per_inversion"]

plt.rcParams.update({
    "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.edgecolor": MUTED, "axes.linewidth": 0.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.axisbelow": True, "grid.color": GRID,
    "grid.linewidth": 0.5, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "ytick.minor.width": 0.3,
})


def rows_of(results: dict, program: str) -> list:
    """One CSV row per size of a program."""
    domain, form = program.split("/")
    rows = []
    for size, ns in results["samples_ns"][program].items():
        check = results["checks"][f"{program}/{size}"]
        q1, med, q3 = statistics.quantiles(ns, n=4, method="inclusive") if len(ns) > 1 else ns * 3
        rows.append([domain, form, int(size), "" if domain in ("rect2", "tri2", "tetra3")
                     else int(size) // 4, check["points"],
                     *(round(v, 2) for v in (statistics.mean(ns), med, q1, q3, min(ns), max(ns))), len(ns),
                     check["fallbacks"] / RANKS])
    return rows


def draw(ax, results: dict, panel: str) -> list:
    """Draw a panel; returns the plotted rows."""
    title, curves = PANELS[panel]
    out = []
    for program, (color, ls, _) in curves:
        rows = rows_of(results, program)
        out += rows
        x = [r[2] for r in rows]
        ax.fill_between(x, [r[7] for r in rows], [r[8] for r in rows], color=color, alpha=0.18, lw=0)
        ax.plot(x, [r[5] for r in rows], color=color, ls=ls, lw=1.4)
    ax.set_xscale("log", base=2)
    ax.set_xticks([2**k for k in range(4, 21, 4)])
    ax.minorticks_off()
    ax.set_xlim(2**4, 2**20)
    ax.grid()
    ax.set_title(title, loc="left", fontweight="bold")
    return out


def handles_of(panels: list) -> list:
    """Legend entries of some panels."""
    styles = dict.fromkeys(style for p in panels for _, style in PANELS[p][1])
    return [plt.Line2D([], [], color=c, ls=ls, lw=1.4, label=text) for c, ls, text in styles]


def save(fig, args: argparse.Namespace, name: str, rows: list) -> None:
    """Write the figure and its values."""
    (args.output_dir / "data").mkdir(parents=True, exist_ok=True)
    path = args.output_dir / f"{name}.{args.format}"
    # no date in the file: the same data gives the same PDF
    fig.savefig(path, dpi=300, metadata={"CreationDate": None} if args.format == "pdf" else None)
    plt.close(fig)
    with (args.output_dir / "data" / f"{name}.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    print(f"wrote {path}")


def main() -> None:
    """Entry point."""
    ap = argparse.ArgumentParser(description="Draw the results of run.py.")
    ap.add_argument("-i", "--input", type=Path,
                    default=HERE.parents[1] / "build" / "bench-inversion" / "results.json")
    ap.add_argument("-o", "--output-dir", type=Path, default=HERE / "export")
    ap.add_argument("--format", choices=("pdf", "png"), default="pdf")
    args = ap.parse_args()
    results = json.loads(args.input.read_text(encoding="utf-8"))
    legend = {"frameon": False, "handlelength": 2.2, "borderaxespad": 0.2}

    fig, axes = plt.subplots(2, 3, figsize=(FULL_WIDTH, 3.3), sharey=True, layout="constrained")
    rows = []
    for ax, panel in zip(axes.flat, PANELS):
        rows += draw(ax, results, panel)
    axes[0, 0].set_ylim(bottom=0)  # shared: once every curve is drawn
    for ax in (axes[0, 2], *axes[1, :2]):
        ax.set_xlabel("N")
    for ax in axes[:, 0]:
        ax.set_ylabel("Time per inversion (ns)")
    axes[1, 2].axis("off")
    axes[1, 2].legend(handles=handles_of(list(PANELS)), loc="center", **legend)
    save(fig, args, "all", rows)

    for panel in PANELS:
        fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 2.1), layout="constrained")
        rows = draw(ax, results, panel)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("N")
        ax.set_ylabel("Time per inversion (ns)")
        fig.legend(handles=handles_of([panel]), loc="outside upper center", ncol=2,
                   columnspacing=1.2, **legend)
        save(fig, args, panel, rows)


if __name__ == "__main__":
    main()
