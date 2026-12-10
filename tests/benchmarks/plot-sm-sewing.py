#!/usr/bin/env python3
"""Plot construction speed and peak memory from a paired SM benchmark case table."""
import argparse
import csv
import math
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator


def compare(rows, field):
    values = [float(r[field]) for r in rows]
    if not values or any(not math.isfinite(x) or x <= 0 for x in values):
        raise ValueError(f"Missing or invalid paired measurements for {field}")
    return values


def edges(values, bins, logarithmic):
    transform = math.log2 if logarithmic else float
    inverse = (lambda x: 2 ** x) if logarithmic else float
    transformed = [transform(x) for x in values] + [transform(1)]
    lower, upper = min(transformed), max(transformed)
    margin = (upper - lower) * 0.025 or 0.01
    lower -= margin
    upper += margin
    return [inverse(lower + (upper - lower) * i / bins) for i in range(bins + 1)]


def histogram(ax, values, title, xlabel, color, logarithmic):
    bins = edges(values, 32 if logarithmic else 64, logarithmic)
    if logarithmic:
        ax.set_xscale("log", base=2)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
    ax.hist(values, bins=bins, color=color, edgecolor="white", linewidth=0.55)
    same = ax.axvline(1, color="#29303b", linewidth=1.1, label="Equal at 1")
    mid = median(values)
    digits = 2 if logarithmic else 3
    mark = ax.axvline(mid, color="#a53724", linestyle=(0, (4, 2)), linewidth=1.7,
                      label=f"Median {mid:.{digits}f}×")
    ax.legend(handles=[mark, same], loc="upper right" if logarithmic else "upper left",
              fontsize=9, frameon=True, facecolor="white", edgecolor="none")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_axisbelow(True)
    ax.yaxis.grid(linewidth=0.6, color="#dbe0e4")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.set_title(title, loc="left", fontsize=12, weight="semibold", pad=9)
    ax.set_xlabel(xlabel)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.cases.open(newline="") as stream:
        raw = list(csv.DictReader(stream, delimiter="\t"))
    rows = [r for r in raw if r["ordinary_status"] == r["sewing_status"] == "PASS"]
    speed = compare(rows, "construction_speedup")
    memory = compare(rows, "peak_memory_ratio")

    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                                "axes.spines.right": False, "axes.spines.top": False})
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.25))
    fig.subplots_adjust(left=.07, right=.984, top=.73, bottom=.22, wspace=.23)
    counts = {len(r["legs"].split(",")) for r in rows}
    titles = {4: "Four-point", 5: "Five-point", 6: "Six-point"}
    prefix = titles.get(next(iter(counts)), "") if len(counts) == 1 else ""
    title = (prefix + " Standard Model amplitudes").strip()
    fig.text(.07, .94, title, weight="bold", size=17, color="#151d26")
    points = {int(r["points"]) for r in rows}
    scope = f"{len(rows)} of {len(raw)} matched pairs passed"
    if len(points) == 1:
        scope += f" {next(iter(points)):,} signed checks per method"
    fig.text(.07, .855, scope + ".", size=10.7, color="#45505a")
    histogram(axes[0], speed, "Construction speedup", "Ordinary time / sewing time", "#50839c", True)
    axes[0].set_ylabel("Number of cases")
    histogram(axes[1], memory, "Peak resident memory", "Sewing peak RSS / ordinary peak RSS", "#568977", False)
    revisions = sorted({r["snapshot"] for r in rows})
    caption = "Speedup above 1 favors sewing. Memory ratio below 1 favors sewing. Measurements use " + ", ".join(revisions) + "."
    fig.text(.07, .055, caption, fontsize=8.3, color="#45505a")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
