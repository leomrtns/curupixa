"""Compare saved empirical trees. Writes one TSV row per fresh process and records the execution environment."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import subprocess
import shutil
import tempfile

HERE = Path(__file__).resolve().parent
METHODS = ("h_topology", "h_edge", "h_mean_tip", "quartet_unit", "quartet_internal",
           "quartet_internal_total", "quartet_internal_longest", "quartet_total",
           "quartet_internal_shortest", "quartet_internal_mean", "quartet_fraction_longest",
           "quartet_fraction_shortest", "quartet_fraction_mean", "h_subtree_total", "h_subtree_per_tip",
           "h_shortest_tip", "h_longest_tip", "h_shortest_adjacent", "h_longest_adjacent",
           "weighted_split_l1", "branch_score_l2", "path_topology", "path_length", "cophenetic_topology", "cophenetic_length")
SEED = 17031
SAMPLE = 8192


def test_pairs(n, trees):
    # One control displaces labels but preserves the shape, all edge lengths and the root taxon.
    order = list(range(1, n))
    random.Random(SEED + n).shuffle(order)
    renamed = [0, *order]
    reference = trees["sites1"]
    shuffled = re.sub(r"T(\d+)", lambda m: f"T{renamed[int(m[1])]}", reference)
    scaled = re.sub(r":([\d.eE+-]+)", lambda m: ":" + format(2 * float(m[1]), ".17g"), reference)
    for other in ("sites2", "sites3", "sites4"):
        yield "sites1-" + other, reference, trees[other]
    yield "16S-23S", trees["rrs"], trees["rrl"]
    yield "label-permutation", reference, shuffled
    yield "lengths-times-two", reference, scaled


def sample_quartets(n, path, seed=SEED):
    rng = random.Random(seed + n)
    quartets = set()
    while len(quartets) < SAMPLE:
        quartets.add(tuple(sorted(rng.sample(range(n), 4))))
    path.write_text("".join(" ".join(map(str, q)) + "\n" for q in sorted(quartets)))


def measure(binary, n, rooted, method, a, b, sample="-", count=0, mode="check"):
    cmd = [str(binary), str(n), str(int(rooted)), method, str(sample), str(count), mode]
    result = subprocess.run(cmd, text=True, input=a + "\n" + b + "\n", capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{cmd}: {result.returncode} {result.stderr}")
    return result.stdout.strip().split("\t")


def benchmark(binary, input_dir, out, repeats, library_revision, build_flags):
    with (input_dir / "trees.tsv").open() as source:
        trees = {}
        for row in csv.DictReader(source, delimiter="\t"):
            trees.setdefault(int(row["tips"]), {})[row["partition"]] = row["newick"]
    jobs = []
    for n, collection in trees.items():
        for label, a, b in test_pairs(n, collection):
            for m in METHODS:
                roots = (False, True) if m.startswith("cophenetic") else (False,)
                jobs.extend((n, label, a, b, m, root, r) for root, r in itertools.product(roots, range(1, repeats+1)))
    random.Random(SEED).shuffle(jobs)
    out.mkdir(parents=True, exist_ok=True)
    if (input_dir / "trees.tsv").resolve() != (out / "trees.tsv").resolve():
        shutil.copyfile(input_dir / "trees.tsv", out / "trees.tsv")
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    with tempfile.TemporaryDirectory() as tmp, (out / "measurements.tsv").open("w") as dest:
        table = csv.writer(dest, delimiter="\t", lineterminator="\n")
        table.writerow("tips pair method rooted repetition quartets status score bound prep_s score_s calls peak_kib".split())
        sample = Path(tmp) / "quartets.txt"
        sample_quartets(500, sample)
        for n, label, a, b, method, rooted, r in jobs:
            quartet = method.startswith("quartet")
            subset = quartet and n == 500
            count = (SAMPLE if subset else math.comb(n, 4)) if quartet else 0
            result = measure(binary, n, rooted, method, a, b, sample if subset else "-", count, "time")
            table.writerow([n, label, method, int(rooted), r, count, *result])
    metadata = dict(library_source=library_revision,
                    published_dna_tree_source="5c6901482b70eed4164f478a930897c5b6ca49da",
                    system=platform.platform(), python=platform.python_version(), cpu_affinity=cpu,
                    cpu_model=next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                                   if line.startswith("model name")), seed=SEED, repetitions=repeats,
                    compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
                    flags=build_flags,
                    executable_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                    trees_sha256=hashlib.sha256((input_dir / "trees.tsv").read_bytes()).hexdigest())
    (out / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--inputs", type=Path, default=HERE)
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--library-revision", default="unreported", help="Revision of the linked library")
    parser.add_argument("--build-flags", default="unreported", help="Actual library and driver compiler flags")
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("repetitions must be positive")
    benchmark(args.binary.resolve(), args.inputs, args.output, args.repetitions, args.library_revision, args.build_flags)
