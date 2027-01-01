"""Reproduce inference and branch-length stress cases using public installed applications.

Changes to the empirical data are deterministic. Save every inferred Newick, command,
warning and score so an unsuccessful calculation remains visible in the study.
"""
import argparse
import csv
import sys
from collections import Counter
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess
import shutil
import tempfile
import time

from run import METHODS, measure, SEED

SCALES = ("original", "nodal", "average", "resized", "total", "bounded")
LENGTH = re.compile(r":([+\-\d.eE]+)")



def compact_diagnostics(text):
    counts = Counter(text.strip().splitlines())
    return "\n".join(line + (f" [repeated {count} times]" if count > 1 else "") for line, count in counts.items())

def fasta(path):
    rows = []
    with gzip.open(path, "rt") as source:
        for line in source:
            if line.startswith(">"):
                rows.append([line[1:].strip(), ""])
            else:
                rows[-1][1] += line.strip().upper()
    return sorted(rows, key=lambda x: hashlib.sha256(x[0].encode()).digest())


def inputs(rows, n, variant, screen=False, two_pairs=False):
    # Evenly spaced columns keep at most 2,048 characters from the full alignment.
    stride = math.ceil(len(rows[0][1])/2048)
    if screen:
        # Retain a separate overlap-complete subset for distance inference; record every selected name.
        selected = []
        for candidate in rows:
            sequence = candidate[1][::stride]
            if all(any(a in "ACGT" and b in "ACGT" for a, b in zip(sequence, old[1][::stride])) for old in selected):
                selected.append(candidate)
            if len(selected) == n: break
        if len(selected) < n: raise ValueError("Insufficient observations with pairwise sequence overlap")
        rows = selected
    names = [name for name, _ in rows[:n]]
    sequences = [sequence[::stride] for _, sequence in rows[:n]]
    changed = []
    if two_pairs:
        sequences[1], sequences[3] = sequences[0], sequences[2]
    if variant != "original":
        sequences[1] = sequences[0]
        count = {"identical": 0, "snp1": 1, "snp8": 8}[variant]
        eligible = [i for i, x in enumerate(sequences[1]) if x in "ACGT"]
        random.Random(SEED).shuffle(eligible)
        characters = list(sequences[1])
        for i in eligible[:count]:
            old = characters[i]
            characters[i] = "ACGT"[("ACGT".index(old)+1) % 4]
            changed.append([i, old, characters[i]])
        sequences[1] = "".join(characters)
    text = "".join(f">T{i}\n{sequence}\n" for i, sequence in enumerate(sequences))
    return text, dict(original_names=names, overlap_screen=screen, two_identical_pairs=two_pairs, column_stride=stride, changed_columns=changed,
                      copied_from_taxon=(0 if variant != "original" or two_pairs else None), sites=len(sequences[0]))


def infer(args, out, designs=None):
    sources = [("consensus", args.apps/"data/70s-resolution/16S23S5S_consensus.fasta.gz"),
               ("operon", args.apps/"data/70s-resolution/operon.fasta.gz")]
    records = []
    with tempfile.TemporaryDirectory() as temp:
        alignment = Path(temp)/"input.fa"
        for source, path in sources:
            rows = fasta(path)
            for n, screen, two_pairs in (designs or ((4, False, True), (8, False, False), (24, False, False), (96, False, False), (96, True, False))):
                for variant in ("original", "identical", "snp1", "snp8"):
                    text, recipe = inputs(rows, n, variant, screen, two_pairs)
                    alignment.write_text(text)
                    estimators = ["nj", "bionj"] + (["full", "grid4", "grid8"] if n <= 24 else [])
                    for estimator in estimators:
                        if estimator in ("nj", "bionj"):
                            command = [str(args.dna), "--method", estimator, "--distance", "p", str(alignment)]
                        else:
                            command = [str(args.discrete), "--mode", "full" if estimator == "full" else "grid",
                                       "--rounds", "4"]
                            if estimator != "full": command += ["--points", estimator[-1]]
                            command += [str(alignment)]
                        start = time.perf_counter()
                        try:
                            run = subprocess.run(command, capture_output=True, text=True, timeout=300)
                        except subprocess.TimeoutExpired:
                            run = subprocess.CompletedProcess(command, 124, "", "Inference exceeded the recorded 300-second limit")
                        record = dict(source=source+ ("-two-pairs" if two_pairs else "-overlap" if screen else ""), source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                      tips=n, variant=variant, estimator=estimator,
                                      command=json.dumps([x.replace(str(alignment), "INPUT.fa") for x in command]),
                                      recipe=json.dumps(recipe, separators=(",", ":")),
                                      alignment_sha256=hashlib.sha256(text.encode()).hexdigest(),
                                      seconds=time.perf_counter()-start, status=run.returncode,
                                      newick=run.stdout.strip(), diagnostics=compact_diagnostics(run.stderr))
                        records.append(record)
                        print(source, n, variant, estimator, run.returncode, flush=True)
    write(out/"stress-inputs.tsv", records)
    check_inference_records(records)
    return records



def check_inference_records(records):
    for row in records:
        if not int(row["status"]): continue
        expected = (row["source"] == "operon" and int(row["tips"]) == 96 and
                    row["estimator"] in ("nj", "bionj") and "0 usable sites" in row["diagnostics"])
        if not expected:
            raise RuntimeError(f"Unexpected inference failure for {row['source']}, {row['tips']} tips, "
                               f"{row['variant']}, {row['estimator']}: {row['diagnostics']}")

def write(path, records):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt") as target:
        writer = csv.DictWriter(target, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def replace_lengths(tree, transform):
    index = 0
    def change(match):
        nonlocal index
        value = transform(index, float(match[1]))
        index += 1
        return "" if value is None else ":"+format(value, ".17g")
    return LENGTH.sub(change, tree)


def alterations(tree):
    yield "self", tree
    yield "missing_one", replace_lengths(tree, lambda i, x: None if i == 0 else x)
    yield "missing_all", LENGTH.sub("", tree)
    yield "zero_one", replace_lengths(tree, lambda i, x: 0 if i == 0 else x)
    yield "all_zero", replace_lengths(tree, lambda i, x: 0)
    yield "all_unit", replace_lengths(tree, lambda i, x: 1)
    yield "tiny_one", replace_lengths(tree, lambda i, x: math.ldexp(1, -900) if i == 0 else x)
    yield "huge_one", replace_lengths(tree, lambda i, x: math.ldexp(1, 900) if i == 0 else x)
    yield "tiny_units", replace_lengths(tree, lambda i, x: math.ldexp(x, -400))
    yield "huge_units", replace_lengths(tree, lambda i, x: math.ldexp(x, 400))
    yield "negative_one", replace_lengths(tree, lambda i, x: -1 if i == 0 else x)
    # A distant control changes labels only and retains every inferred edge length.
    labels = sorted(set(re.findall(r"T\d+", tree)), key=lambda x: int(x[1:]))
    order = labels.copy()
    random.Random(SEED).shuffle(order)
    mapping = dict(zip(labels, order))
    yield "permuted_labels", re.sub(r"T\d+", lambda m: mapping[m[0]], tree)


def compare(args, out, records, estimators=None, cases=None):
    successful = [r for r in records if int(r["status"]) == 0]
    rows = []
    groups = {}
    for r in successful:
        groups.setdefault((r["source"], int(r["tips"]), r["estimator"]), {})[r["variant"]] = r
    with tempfile.TemporaryDirectory() as temp:
        samples = {}
        for n in (4, 8, 24, 96, 500):
            path = Path(temp)/f"quartets{n}"
            choices = list(itertools.combinations(range(n), 4)) if n <= 8 else set()
            rng = random.Random(SEED+n)
            if n > 8:
                while len(choices) < 2048: choices.add(tuple(sorted(rng.sample(range(n), 4))))
            path.write_text("".join(" ".join(map(str, q))+"\n" for q in sorted(choices)))
            samples[n] = path, len(choices)
        for (source, n, estimator), variants in groups.items():
            if estimators and estimator not in estimators: continue
            if "original" not in variants: continue
            reference = variants["original"]["newick"]
            pairs = [(variant, reference, r["newick"]) for variant, r in variants.items() if variant != "original"]
            pairs += [(label, reference, tree) for label, tree in alterations(reference)]
            for variant in ("snp1", "snp8"):
                if "identical" in variants and variant in variants:
                    pairs.append(("identical_versus_"+variant, variants["identical"]["newick"], variants[variant]["newick"]))
            if estimator != "bionj" and (source, n, "bionj") in groups:
                pairs.append(("versus_bionj", reference, groups[source, n, "bionj"]["original"]["newick"]))
            if n == 8 and estimator == "bionj":
                pairs += [("self_"+label, tree, tree) for label, tree in alterations(reference) if label != "self"]
            for label, first, other in pairs:
                if cases and label not in cases: continue
                for scale in SCALES:
                    # All size-96 cases use original and total scaling. All six scalings are checked at 8/24 tips.
                    if n >= 96 and scale not in ("original", "total"): continue
                    for method in METHODS:
                        for rooted in ((False, True) if method.startswith(("cophenetic", "path", "weighted", "branch_")) else (False,)):
                            sample, count = samples[n]
                            command = [str(args.measure), str(n), str(int(rooted)), method, str(sample), str(count), "time", scale]
                            run = subprocess.run(command, input=first+"\n"+other+"\n", capture_output=True, text=True)
                            fields = run.stdout.strip().split("\t")
                            status = "ok" if run.returncode == 0 else "error"
                            rows.append(dict(source=source, tips=n, estimator=estimator, case=label, scale=scale,
                                             method=method, rooted=int(rooted), quartets=count if method.startswith("quartet") else 0, status=status,
                                             score=fields[1] if status == "ok" else "",
                                             bound=fields[2] if status == "ok" else "",
                                             prep_s=fields[3] if status == "ok" else "",
                                             score_s=fields[4] if status == "ok" else "",
                                             peak_kib=fields[6] if status == "ok" else "", diagnostics=compact_diagnostics(run.stderr)))
            print("compared", source, n, estimator, len(rows), flush=True)
    write(out/"stress-measurements.tsv.gz", rows)


def record_environment(args):
    libraries = {}
    linked = subprocess.check_output(["ldd", str(args.measure)], text=True)
    for line in linked.splitlines():
        if "libcurupixa" in line and "=>" in line:
            path = Path(line.split("=>", 1)[1].split()[0])
            libraries[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    applications = {}
    application_libraries = {}
    for name, executable in (("dna-tree", args.dna), ("discrete-branches", args.discrete)):
        path = Path(shutil.which(str(executable)) or executable)
        applications[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        linked = subprocess.check_output(["ldd", str(path)], text=True)
        for line in linked.splitlines():
            if "libcurupixa" in line and "=>" in line:
                library = Path(line.split("=>", 1)[1].split()[0])
                application_libraries[library.name] = hashlib.sha256(library.read_bytes()).hexdigest()
    metadata = dict(application_sha256=applications, application_library_sha256=application_libraries,
                    experiment_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), library_source=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                    apps_source=subprocess.check_output(["git", "-C", str(args.apps), "rev-parse", "HEAD"], text=True).strip(),
                    driver_sha256=hashlib.sha256(args.measure.read_bytes()).hexdigest(), library_sha256=libraries,
                    seed=SEED, sampled_quartets=2048, exhaustive_through_tips=8, search_round_limit=4,
                    cpu_affinity=sorted(os.sched_getaffinity(0)),
                    compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0])
    (args.output/"stress-environment.json").write_text(json.dumps(metadata, indent=2)+"\n")


def check_results(out):
    csv.field_size_limit(sys.maxsize)
    with gzip.open(out/"stress-measurements.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    checks = dict(finite_scores=0, nonnegative_scores=0, self_comparisons=0,
                  bounded_fractions=0, scale_invariance=0, explicit_failure_messages=0)
    unexpected = []
    topology = {"quartet_unit", "h_topology", "path_topology", "cophenetic_topology"}
    ratios = {"quartet_internal_longest", "quartet_internal_shortest", "quartet_internal_mean", "quartet_internal_total",
              "quartet_fraction_longest", "quartet_fraction_shortest", "quartet_fraction_mean"}
    for row in rows:
        case, method, scale = row["case"], row["method"], row["scale"]
        if row["status"] != "ok":
            checks["explicit_failure_messages"] += 1
            allowed = case in ("negative_one", "tiny_one", "huge_one", "self_negative_one")
            if not row["diagnostics"] or not allowed: unexpected.append(row)
            if "fraction" in method and case not in ("negative_one", "self_negative_one"): unexpected.append(row)
            continue
        value = float(row["score"])
        checks["finite_scores"] += 1
        checks["nonnegative_scores"] += 1
        if not math.isfinite(value) or value < 0: unexpected.append(row)
        if case.startswith("self"):
            checks["self_comparisons"] += 1
            if value != 0: unexpected.append(row)
        if "fraction" in method:
            checks["bounded_fractions"] += 1
            if value > 2 * math.comb(int(row["tips"]), 4): unexpected.append(row)
        if case in ("tiny_units", "huge_units") and (scale in ("average", "total", "bounded") or method in ratios or method in topology):
            checks["scale_invariance"] += 1
            if value != 0: unexpected.append(row)
    result = dict(records=len(rows), assertions=checks, unexpected=unexpected[:20], unexpected_count=len(unexpected))
    (out/"stress-checks.json").write_text(json.dumps(result, indent=2)+"\n")
    if unexpected: raise RuntimeError(f"{len(unexpected)} unexpected outcomes; see stress-checks.json")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measure", type=Path)
    parser.add_argument("apps", type=Path)
    parser.add_argument("dna", type=Path)
    parser.add_argument("discrete", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    if args.replay:
        with (args.output/"stress-inputs.tsv").open() as f: records = list(csv.DictReader(f, delimiter="\t"))
    else:
        records = infer(args, args.output)
    record_environment(args)
    compare(args, args.output, records)
    check_results(args.output)
