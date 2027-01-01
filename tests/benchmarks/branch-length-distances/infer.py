"""Infer the empirical trees and retain enough information to recover their original tips."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile

ALIGNMENT_SHA256 = "63bb2b4aaa1d4563a5a27ef99c14834af16cf78e160cd055f547d5554dd2dc43"


def read_alignment(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != ALIGNMENT_SHA256:
        raise ValueError("Expected the published 70S consensus alignment")
    records = {}
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith(">"):
                name = line[1:].strip()
                if name in records:
                    raise ValueError(f"Duplicate FASTA header {name}")
                records[name] = ""
            else:
                records[name] += line.strip()
    if len(records) != 691 or {len(seq) for seq in records.values()} != {9460}:
        raise ValueError("Unexpected alignment dimensions")
    return records


def infer(path, executable, output, minimum_length):
    records = read_alignment(path)
    # Hash order gives nested taxon samples and a stable label for every genome.
    names = sorted(records, key=lambda name: hashlib.sha256(name.encode()).digest())[:500]
    output.mkdir(parents=True, exist_ok=True)
    with (output / "taxa.tsv").open("w") as ids:
        ids.write("tip\tgenome\n")
        for i, name in enumerate(names):
            ids.write(f"T{i}\t{name}\n")
    partitions = {f"sites{i+1}": slice(i, None, 4) for i in range(4)}
    partitions.update(rrs=slice(0, 2942), rrl=slice(2942, 8497))
    with tempfile.TemporaryDirectory() as tmp, (output / "trees.tsv").open("w") as trees:
        table = csv.writer(trees, delimiter="\t", lineterminator="\n")
        table.writerow(["tips", "partition", "newick"])
        fasta = Path(tmp) / "partition.fa"
        for n in (24, 96, 500):
            for partition, columns in partitions.items():
                with fasta.open("w") as data:
                    for i, name in enumerate(names[:n]):
                        data.write(f">T{i}\n{records[name][columns]}\n")
                result = subprocess.run([executable, "--method", "bionj", "--distance", "p", "--min-length", str(minimum_length), str(fasta)],
                                        capture_output=True, text=True, check=True)
                print(n, partition, result.stderr.strip(), flush=True)
                table.writerow([n, partition, result.stdout.strip()])
                trees.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("dna_tree")
    parser.add_argument("output", type=Path)
    parser.add_argument("--min-length", type=float, default=0., help="Floor on exported edge lengths (zero retains the estimator's reported zeros)")
    args = parser.parse_args()
    infer(args.alignment, args.dna_tree, args.output, args.min_length)
