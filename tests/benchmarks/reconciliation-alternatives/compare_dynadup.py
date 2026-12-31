"""Compare fixed-species scores with DynaDup 2.3.2 and time native, prepared C calls."""
import argparse
import csv
from pathlib import Path
import random
import re
from statistics import median
import subprocess
import tempfile
import time


def newick(tree):
    if isinstance(tree, str):
        return tree
    return "(" + ",".join(map(newick, tree)) + ")"


def family_tree(leaves, shape, rng):
    nodes = list(leaves)
    rng.shuffle(nodes)
    if shape == "comb":
        tree = nodes.pop()
        for tip in nodes:
            tree = (tree, tip)
        return tree
    while len(nodes) > 1:
        left = nodes.pop(rng.randrange(len(nodes)))
        right = nodes.pop(rng.randrange(len(nodes)))
        nodes.append((left, right))
    return nodes[0]


def rootings(tree):
    """Suppress the supplied degree-two root, then orient each actual gene edge independently."""
    graph = {}
    labels = {}

    def component(t):
        node = len(graph)
        graph[node] = []
        if isinstance(t, str):
            labels[node] = t
        else:
            for child in t:
                other = component(child)
                graph[node].append(other)
                graph[other].append(node)
        return node

    def orient(node, parent):
        if node in labels:
            return labels[node]
        return tuple(orient(x, node) for x in graph[node] if x != parent)

    a, b = map(component, tree)
    graph[a].append(b)
    graph[b].append(a)
    for a, neighbours in graph.items():
        for b in neighbours:
            if a < b:
                yield orient(a, b), orient(b, a)


def native(executable, tree, species, rooted, mode, repeats=1, scores=False):
    command = [executable, ("[&R] " if rooted else "[&U] ") + newick(tree) + ";",
               "[&R] " + newick(species) + ";", mode, str(repeats), "scores" if scores else "-"]
    lines = subprocess.check_output(command, text=True).splitlines()
    _, micros, cpu, workspace = lines[0].split()
    return (float(micros), float(cpu)), int(workspace), [tuple(map(int, line.split()[1:])) for line in lines[1:]]


def dynadup(jar, tree, species, directory, copies=1):
    gene_file, species_file = directory / "genes", directory / "species"
    gene_file.write_text((newick(tree) + ";\n") * copies)
    species_file.write_text(newick(species) + ";\n")
    start = time.perf_counter()
    output = subprocess.run(["java", "-Xss8m", "-jar", jar, "-i", gene_file, "-st", species_file,
                             "-a", "_.*", "/delete/"], check=True, capture_output=True, text=True).stdout
    micros = (time.perf_counter() - start) * 1e6 / copies
    fields = ("duplications", "losses (bd)", "losses (std)")
    totals = [int(re.search(re.escape("Total number of " + field + " is: ") + r"(\d+)", output)[1]) for field in fields]
    assert all(x % copies == 0 for x in totals)
    return micros, tuple(x // copies for x in totals)


def verify(executable, jar, directory):
    species = ("X", (("A", "Y"), ("B", ("C", "D"))))
    families = [("A", "B"), (("A", "B"), "A_2"), (("A", "C"), ("A_2", "B")),
                ((("A", "C"), "D"), (("B", "A_2"), "C_2"))]
    tested = 0
    for tree in families:
        expected = []
        for oriented in rootings(tree):
            _, events = dynadup(jar, oriented, species, directory)
            _, _, fixed = native(executable, oriented, species, True, "full-vector", scores=True)
            assert fixed == [events], (oriented, fixed, events)
            expected.append(events)
            tested += 1
        _, _, vector = native(executable, tree, species, False, "full-vector", scores=True)
        assert sorted(vector) == sorted(expected)
    print(f"DynaDup matched {tested} individual rootings and {len(families)} complete unrooted score multisets.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--parent", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp, args.output.open("w", newline="") as f:
        directory = Path(temp)
        verify(args.executable, args.jar, directory)
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["gene_tips", "shape", "gene_root", "implementation", "measurement", "families_per_run",
                         "workspace_bytes", "clock", "run1_us", "run2_us", "run3_us", "run4_us", "run5_us", "median_us"])
        for tips in (50, 500):
            for shape in ("random", "comb"):
                rng = random.Random(41731 + tips)
                species_names = [f"S{x}" for x in range(tips // 2)]
                species = ("X", ("Y", family_tree(species_names, shape, rng)))
                # One copy retains each represented species name for DynaDup's restricted-tree reporter.
                represented = species_names[::2]
                gene_names = represented + [f"{rng.choice(represented)}_{i}" for i in range(tips-len(represented))]
                gene = family_tree(gene_names, shape, rng)
                for rooted in (True, False):
                    scope = "supplied" if rooted else "all_edges"
                    for label, exe in (("parent", args.parent), ("current", args.executable)):
                        if exe is None:
                            continue
                        modes = ["legacy-best"] + (["fixed-details"] if rooted else [])
                        if label == "current":
                            modes += ["selected-counts", "full-best", "full-vector", "selected-details"]
                        # Rotate between measurements so each mode sees similar run conditions.
                        runs = {mode: [] for mode in modes}
                        memory = {}
                        repeats = 100000 // tips
                        for _ in range(5):
                            for mode in modes:
                                elapsed, memory[mode], _ = native(exe, gene, species, rooted, mode, repeats)
                                runs[mode].append(elapsed)
                        for mode, samples in runs.items():
                            for clock, readings in zip(("wall", "cpu"), zip(*samples)):
                                writer.writerow([tips, shape, scope, label, mode, repeats, memory[mode], clock,
                                                 *readings, median(readings)])
                # Java -st is a rooted command. Report whole-process times separately from native warm calls.
                _, _, fixed = native(args.executable, gene, species, True, "full-vector", scores=True)
                samples = []
                copies = 32
                for _ in range(5):
                    elapsed, events = dynadup(args.jar, gene, species, directory, copies)
                    assert fixed == [events], (tips, shape, fixed, events)
                    samples.append(round(elapsed, 3))
                writer.writerow([tips, shape, "supplied", "DynaDup-2.3.2", "CLI-wall", copies, "", "wall", *samples, median(samples)])


if __name__ == "__main__":
    main()
