"""Independent small-tree oracle. Enumerate edge sets, explicit paths and all possible split assignments."""
import argparse
from collections import defaultdict
from itertools import combinations, permutations, product
import csv
import math
import os
import re
import tempfile
from time import perf_counter
from pathlib import Path

from run import METHODS, SAMPLE, SEED, measure, sample_quartets, test_pairs


def edge(a, b):
    return tuple(sorted((a, b)))


def binary_shapes(n):
    # Deleting the highest numbered leaf and suppressing its neighbour gives a unique predecessor.
    shapes = [{(0, 10), (1, 10), (2, 10)}]
    for leaf in range(3, n):
        shapes = [shape - {old} | {edge(old[0], leaf+10), edge(old[1], leaf+10), edge(leaf, leaf+10)}
                  for shape in shapes for old in sorted(shape)]
    return shapes


def adjacency(edges):
    graph = defaultdict(list)
    for a, b in edges:
        graph[a].append(b)
        graph[b].append(a)
    return graph


def paths(graph, start):
    result = {start: set()}
    stack = [start]
    while stack:
        u = stack.pop()
        for v in graph[u]:
            if v not in result:
                result[v] = result[u] | {edge(u, v)}
                stack.append(v)
    return result


class Tree:
    def __init__(self, n, shape, root_edge, profile="usual"):
        self.n = n
        self.tips = set(range(n))
        g = adjacency(shape)
        paths_from = {u: paths(g, u) for u in g}
        lengths = {e: 1 + (e[0]*3 + e[1]*5) % 7 for e in shape}
        if profile == "double":
            lengths = {e: 2*x for e, x in lengths.items()}
        if profile == "all_zero":
            lengths = dict.fromkeys(shape, 0)
        if profile == "zero_pendants":
            lengths = {e: (x if min(e) >= n else 0) for e, x in lengths.items()}

        def length(edges):
            return sum(lengths[e] for e in edges)

        # Cutting an edge identifies its tips without reference to Newick orientation.
        self.splits = []
        self.cuts = []
        for u, v in sorted(shape):
            e = edge(u, v)
            side = {i for i in self.tips if e not in paths_from[u][i]}
            other = self.tips - side
            self.cuts.append((side, lengths[e]))
            if min(len(side), len(other)) >= 2:
                means = [sum(length(paths_from[w][i]) for i in s)/len(s) for w, s in [(u, side), (v, other)]]
                self.splits.append((side, lengths[e], means))

        self.vectors = {}
        pairs = list(combinations(range(n), 2))
        for weighted, units in [(False, "topology"), (True, "length")]:
            size = length if weighted else len
            self.vectors[("path_"+units, False)] = [size(paths_from[i][j]) for i, j in pairs]
            # Direct evaluation of each reference tip's shared paths (the library uses a quadratic identity).
            self.vectors[("cophenetic_"+units, False)] = [
                size(paths_from[k][i] & paths_from[k][j])/math.sqrt(n)
                for k in range(n) for i, j in pairs if k not in (i, j)]

        root = 50
        a, b = root_edge
        rooted_lengths = lengths.copy()
        half = rooted_lengths.pop(root_edge)/2
        rooted_lengths[edge(a, root)] = rooted_lengths[edge(b, root)] = half
        rooted = adjacency(rooted_lengths)
        root_paths = paths(rooted, root)
        shared = [root_paths[i] & root_paths[j] for i, j in pairs]
        self.vectors[("cophenetic_topology", True)] = list(map(len, shared)) + [1]*n
        self.vectors[("cophenetic_length", True)] = [
            sum(rooted_lengths[e] for e in common) for common in shared
        ] + [rooted_lengths[edge(i, rooted[i][0])] for i in range(n)]

        def newick(u, parent):
            if u < n:
                label = f"T{u}"
            else:
                label = "(" + ",".join(newick(v, u) for v in sorted(rooted[u]) if v != parent) + ")"
            return label if parent is None else label + ":" + str(rooted_lengths[edge(u, parent)])
        self.text = "[&R] " + newick(root, None) + ";"


def quartet(tree, tips, method):
    chosen = set(tips)
    pendant = dict.fromkeys(tips, 0)
    internal = 0
    split = None
    for side, size in tree.cuts:
        a, b = side & chosen, chosen - side
        if len(a) == len(b) == 2:
            split = min(tuple(sorted(a)), tuple(sorted(b)))
            internal += size
        elif a and b:
            name, = min((a, b), key=len)
            pendant[name] += size
    total = internal + sum(pendant.values())
    if method == "quartet_unit":
        weight = 1
    elif method == "quartet_internal":
        weight = internal
    elif method == "quartet_total":
        weight = total
    else:
        denominator = total if method == "quartet_internal_total" else max(pendant.values())
        if method == "quartet_internal_longest":
            # Lower-bound the denominator in units of this quartet's internal length.
            denominator = max(denominator, internal * 1e-12)
        weight = internal/denominator if denominator else 0
    return split, weight


def expected(a, b, method, rooted):
    if (method, rooted) in a.vectors:
        return math.dist(a.vectors[method, rooted], b.vectors[method, rooted])
    if method.startswith("quartet"):
        score = 0
        for tips in combinations(range(a.n), 4):
            i, x = quartet(a, tips, method)
            j, y = quartet(b, tips, method)
            score += (x-y)**2 if i == j else x*x+y*y
        return score
    count = max(len(a.splits), len(b.splits))
    empty = (set(), 0, [0, 0])
    left = a.splits + [empty]*(count-len(a.splits))
    right = b.splits + [empty]*(count-len(b.splits))

    def cost(x, y):
        s, length, means = x
        t, other, opposite = y
        scores = []
        for match, profile in [(t, opposite), (a.tips-t, opposite[::-1])]:
            value = len(s ^ match)
            if method != "h_topology":
                value += (length-other)**2
            if method == "h_mean_tip":
                value += sum((p-q)**2 for p, q in zip(means, profile))
            scores.append(value)
        return min(scores)
    return min(sum(cost(x, y) for x, y in zip(left, perm)) for perm in permutations(right))


def fixtures(n):
    shapes = binary_shapes(n)
    cases = [Tree(n, s, r) for s in shapes for r in (sorted(s) if n == 4 else [min(s)])]
    star = {(i, 20) for i in range(n)}
    cases.append(Tree(n, star, min(star)))
    if n == 5:
        partial = {(0, 20), (1, 20), (20, 21), (2, 21), (3, 21), (4, 21)}
        cases.append(Tree(n, partial, min(partial)))
    cases += [Tree(n, shapes[0], min(shapes[0]), p) for p in ("zero_pendants", "all_zero", "double")]
    return cases


def verify(binary):
    print("tips\tfixtures\tordered_pairs\tnumeric_agreements")
    for n in (4, 5):
        trees = fixtures(n)
        numeric = 0
        for a, b in product(trees, repeat=2):
            for method in METHODS:
                roots = (False, True) if method.startswith("cophenetic") else (False,)
                for rooted in roots:
                    want = expected(a, b, method, rooted)
                    status, score, bound, *_ = measure(binary, n, rooted, method, a.text, b.text)
                    assert status == "ok" and math.isclose(float(score), want, abs_tol=1e-10, rel_tol=1e-10), (
                        method, rooted, a.text, b.text, score, want)
                    upper = float(bound)
                    assert math.isnan(upper) or want <= upper or math.isclose(want, upper, rel_tol=1e-12, abs_tol=1e-12)
                    numeric += 1
        print(n, len(trees), len(trees)**2, numeric, sep="\t", flush=True)


def empirical(binary, directory, output):
    """Validate the unit-weight endpoint with exact quartet counts, then vary the sampled quartets."""
    import tqdist

    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    output.mkdir(parents=True, exist_ok=True)
    with (directory / "trees.tsv").open() as source:
        trees = defaultdict(dict)
        for row in csv.DictReader(source, delimiter="\t"):
            trees[int(row["tips"])][row["partition"]] = row["newick"]
    with (directory / "measurements.tsv").open() as source:
        unit = {(int(row["tips"]), row["pair"]): float(row["score"])/(2*int(row["quartets"]))
                for row in csv.DictReader(source, delimiter="\t") if row["method"] == "quartet_unit"}
    with (output / "tqdist.tsv").open("w") as dest:
        table = csv.writer(dest, delimiter="\t", lineterminator="\n")
        table.writerow("tips pair repetition total_quartets exact_disagreements curupixa_fraction exact_fraction tqdist_s".split())
        for n, collection in trees.items():
            total = math.comb(n, 4)
            for pair, a, b in test_pairs(n, collection):
                # tqDist accepts plain Newick. Pass topology alone, retaining zero-length resolved branches.
                first, second = [re.sub(r":[\d.eE+-]+", "", s[s.index("("):]) for s in (a, b)]
                for r in range(1, 4):
                    start = perf_counter()
                    fraction = tqdist.quartet_distance(first, second)
                    elapsed = perf_counter()-start
                    disagreements = round(total*fraction)
                    assert abs(disagreements - total*fraction) < 1e-5 and 0 <= disagreements <= total
                    observed = unit[n, pair]
                    if n < 500:
                        assert round(total*observed) == disagreements
                    table.writerow([n, pair, r, total, disagreements, observed, fraction, elapsed])
    with tempfile.TemporaryDirectory() as tmp, (output / "quartet-panels.tsv").open("w") as dest:
        table = csv.writer(dest, delimiter="\t", lineterminator="\n")
        table.writerow("panel pair method quartets status mean_squared_difference".split())
        path = Path(tmp) / "quartets.txt"
        for panel in range(1, 9):
            sample_quartets(500, path, SEED + 1000*panel)
            for pair, a, b in test_pairs(500, trees[500]):
                for method in METHODS:
                    if not method.startswith("quartet"):
                        continue
                    status, score, *_ = measure(binary, 500, False, method, a, b, path, SAMPLE)
                    table.writerow([panel, pair, method, SAMPLE, status, float(score)/SAMPLE])


def floor_sensitivity(binary, original, floored, output):
    """Check the same biological trees with raw estimates and with the application's positive floor."""
    def rows(directory):
        with (directory / "trees.tsv").open() as source:
            return {(int(r["tips"]), r["partition"]): r["newick"] for r in csv.DictReader(source, delimiter="\t")}
    raw, positive = rows(original), rows(floored)
    assert raw.keys() == positive.keys()
    lengths = r":([\d.eE+-]+)"
    for key, tree in raw.items():
        assert re.sub(lengths, "", tree) == re.sub(lengths, "", positive[key])
        expected_edges = [max(float(x), 1e-12) for x in re.findall(lengths, tree)]
        assert expected_edges == list(map(float, re.findall(lengths, positive[key])))
    with tempfile.TemporaryDirectory() as tmp, output.open("w") as dest:
        table = csv.writer(dest, delimiter="\t", lineterminator="\n")
        table.writerow("inferred_floor tips pair quartets capped_quartets capped_squared_distance other_squared_distance".split())
        panel = Path(tmp) / "panel"
        sample_quartets(500, panel)
        for label, trees in [("0", raw), ("1e-12", positive)]:
            for n in (24, 96, 500):
                selected = {part: tree for (size, part), tree in trees.items() if size == n}
                for pair, a, b in test_pairs(n, selected):
                    count = math.comb(n,4) if n < 500 else SAMPLE
                    result = measure(binary, n, False, "quartet_internal_longest", a, b, panel if n == 500 else "-", count, "audit")
                    assert int(result[0]) == count
                    table.writerow([label, n, pair, *result])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--empirical", type=Path, help="Directory containing trees.tsv and measurements.tsv")
    parser.add_argument("--output", type=Path, help="Directory for empirical validation tables")
    parser.add_argument("--floor-sensitivity", nargs=2, type=Path, metavar=("RAW", "POSITIVE"),
                        help="Compare saved raw and positive-floor trees, writing a TSV to --output")
    args = parser.parse_args()
    if args.floor_sensitivity:
        if not args.output:
            parser.error("--floor-sensitivity needs an output TSV")
        floor_sensitivity(args.binary.resolve(), *args.floor_sensitivity, args.output)
        parser.exit()
    if args.empirical:
        if not args.output:
            parser.error("--empirical needs --output")
        empirical(args.binary.resolve(), args.empirical, args.output)
    else:
        verify(args.binary.resolve())
