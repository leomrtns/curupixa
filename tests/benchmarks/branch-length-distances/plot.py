"""Plot observed quartet disagreement and the cost of preparing and comparing two 500-tip trees."""
import argparse
import csv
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
