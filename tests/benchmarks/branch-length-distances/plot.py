"""Plot observed quartet disagreement and the cost of preparing and comparing two 500-tip trees."""
import argparse
import csv
import gzip
import sys
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def rows(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))


def plot(directory, output):
    exact = rows(directory / "tqdist.tsv")
    times = rows(directory / "measurements.tsv")
    fig, (agreement, timing) = plt.subplots(1, 2, figsize=(10, 4.1), layout="constrained")
    pairs = ["sites1-sites2", "sites1-sites3", "sites1-sites4", "16S-23S", "label-permutation"]
    colours = ["#00695c", "#99541d", "#464888"]
    for i, (n, colour) in enumerate(zip([24, 96, 500], colours)):
        lookup = {r["pair"]: float(r["exact_fraction"]) for r in exact if int(r["tips"]) == n}
        agreement.scatter([j+(i-1)*0.19 for j in range(len(pairs))], [100*lookup[p] for p in pairs],
                          color=colour, marker=["o", "^", "s"][i], label=f"{n} tips", s=35)
    agreement.set(xticks=range(5), xticklabels=["1 vs 2", "1 vs 3", "1 vs 4", "16S vs\n23S", "Shuffled\ntips"],
                  ylabel="Quartets with conflicting resolutions (%)", ylim=(-2, 75),
                  title="Topology differences on the 70S alignment")
    agreement.legend(frameon=False)
    series = [("h_topology", "0", "H, topology"), ("h_edge", "0", "H, edge length"),
              ("h_mean_tip", "0", "H, edge and side lengths"), ("cophenetic_length", "1", "Cophenetic, rooted"),
              ("cophenetic_length", "0", "Cophenetic, unrooted")]
    for i, (method, rooted, _) in enumerate(series):
        group = [r for r in times if (r["tips"], r["method"], r["rooted"]) == ("500", method, rooted)]
        for col, offset, marker, colour in [("prep_s", -0.13, "o", colours[0]), ("score_s", 0.13, "s", colours[1])]:
            values = sorted(1000*float(r[col]) for r in group)
            timing.plot([values[0], values[-1]], [i+offset]*2, color=colour, lw=1)
            timing.scatter([median(values)], [i+offset], color=colour, marker=marker, s=28)
    timing.set(xscale="log", xlabel="Wall time (ms, logarithmic scale)", yticks=range(len(series)),
               yticklabels=[x[2] for x in series], title="500 tips, median and observed range")
    timing.invert_yaxis()
    timing.legend(handles=[Line2D([], [], color=colours[0], marker="o", label="Prepare both"),
                           Line2D([], [], color=colours[1], marker="s", label="Score once")],
                  loc="lower right", frameon=False)
    for ax in (agreement, timing):
        ax.spines[["top", "right"]].set_visible(False)
    matplotlib.rcParams["svg.hashsalt"] = "branch-length-distances"
    fig.savefig(output, metadata={"Date": None})
    plt.close(fig)
    if output.suffix == ".svg":
        output.write_text("\n".join(line.rstrip() for line in output.read_text().splitlines()) + "\n")


def plot_stress(directory, output):
    csv.field_size_limit(sys.maxsize)
    with gzip.open(directory/"stress-measurements.tsv.gz", "rt") as source:
        data = list(csv.DictReader(source, delimiter="\t"))
    data = [r for r in data if r["tips"] == "24" and r["scale"] == "original" and r["status"] == "ok"]
    estimators = ["nj", "bionj", "full", "grid4", "grid8"]
    definitions = [("quartet_internal_", "o", "Ratio"), ("quartet_fraction_", "^", "Fraction")]
    summaries = [("shortest", "#aa6633", "Shortest terminal path"), ("mean", "#00796b", "Mean terminal path"), ("longest", "#424e9c", "Longest terminal path")]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.8), sharey=True, layout="constrained")
    for ax, (source, snps) in zip(axes.flat, [(s, k) for s in ("consensus", "operon") for k in (1, 8)]):
        for group, (prefix, marker, definition) in enumerate(definitions):
            for summary, (suffix, colour, label) in enumerate(summaries):
                points = [next(r for r in data if r["source"] == source and r["estimator"] == estimator and
                               r["case"] == f"identical_versus_snp{snps}" and r["method"] == prefix+suffix) for estimator in estimators]
                values = [float(r["score"])/float(r["bound"]) if float(r["bound"]) else 0 for r in points]
                ax.scatter([i+(group*3+summary-2.5)*.08 for i in range(5)], values, color=colour, marker=marker,
                           s=28, label=f"{definition}, {label.lower()}")
        ax.set(title=f"{source.capitalize()}, {snps} introduced SNP{'s' if snps != 1 else ''}", ylim=(-.025, 1.025))
        ax.set_xticks(range(5), ["NJ", "BioNJ", "Continuous", "4 lengths", "8 lengths"])
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.2)
    for ax in axes[:, 0]: ax.set_ylabel("Squared distance / sum of squared weights")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    matplotlib.rcParams["svg.hashsalt"] = "branch-length-stress"
    fig.savefig(output, metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    (plot_stress if args.stress else plot)(args.directory, args.output)
