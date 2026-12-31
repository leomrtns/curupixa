# Does using branch length change which tree is closest?

On 500 bacterial genomes, we compared a tree inferred from one quarter of the 70S alignment with three trees inferred from the other columns. Counting quartet disagreements picked partition 4 as closest. Weighting the quartets by internal length picked partition 3. Weighting by total length picked partition 2. The four partitions contain different characters from the same genomes. Their agreement measures sensitivity to the data and the definition of distance. The evolutionary history of these genomes is unknown.

![Exact quartet disagreements for 24, 96 and 500 tips, and the observed preparation and scoring times for H-distance and the length-based cophenetic distances at 500 tips](results.svg)

## Empirical comparisons

The source alignment contains 691 genomes and 9,460 columns. We ordered the original FASTA headers by their SHA-256 digests and retained the first 24, 96 or 500 genomes. Each smaller sample is contained in the larger ones. Partition 1 contains alignment columns 1, 5, 9 and so on. Partitions 2–4 contain the other three offsets. Two additional trees use the complete 16S and 23S genes. For each partition, `dna-tree` ran BioNJ on the observed fraction of different bases per pair of sequences, omitting gaps and ambiguous bases for that pair and constraining negative edge estimates to zero. [Source alignment and terms](https://github.com/leomrtns/curupixa-apps/tree/cf69c03c62a2fa72455aba8f1add126dfeba8bf4/data/70s-resolution) · [Original genome names](taxa.tsv) · [All 18 inferred trees](trees.tsv)

We used two controls. Permuting the tip labels of the partition-1 tree preserves its shape and lengths and gives a distant tree on precisely the same genomes. Doubling all its lengths preserves every split and every relative quartet length. The permutation keeps the reference taxon T0 fixed and uses Python’s shuffle with seed 17,031 plus the tip count. For rooted Kendall–Colijn (KC) comparisons we placed the root halfway along the T0 terminal edge of each empirical tree. This common rooting convention makes the comparison repeatable. It has no biological interpretation here. H-distance, quartet distance and tip-to-tip path distance measure unrooted relationships.

| Trees compared | Exact quartet disagreements, 24 tips | 96 tips | 500 tips |
| --- | ---: | ---: | ---: |
| Partition 1 vs 2 | 11.24% | 6.85% | 7.52% |
| Partition 1 vs 3 | 14.62% | 8.41% | 8.59% |
| Partition 1 vs 4 | 15.84% | 9.33% | 7.17% |
| 16S vs 23S | 6.83% | 5.83% | 8.48% |
| Permuted tip labels | 68.23% | 65.81% | 66.67% |
| Doubled lengths | 0% | 0% | 0% |

Each percentage is the fraction of all four-tip subsets with a different resolution, calculated independently with tqDist. Curupixá enumerated every quartet at 24 and 96 tips and agreed on all 12 counts. At 500 tips there are 2,573,031,125 quartets. Curupixá used the same 8,192 uniformly sampled distinct quartets for each comparison at that size. The largest difference from the exact unweighted fraction was 0.41 percentage points. Exact unweighted tqDist took a median of 7.51 ms at 500 tips, including parsing the two topology strings. Its counting algorithm is a practical alternative when only the resolutions matter. [Exact counts and timings](tqdist.tsv)

### What changed the rankings?

For a weighted quartet, we gave its observed resolution a single coordinate of weight $w$. Comparing weights $u$ and $v$ costs $(u-v)^2$ for the same resolution and $u^2+v^2$ for different resolutions. With unit weights, half the summed score is the count of quartet disagreements. Internal length measures the path separating the two tip pairs. Total length includes that path and the four pendant paths. A long pendant path can therefore affect a score even when the central split is short. [Definitions and API](../../../docs/distances.md#comparing-quartet-resolutions-and-weights)

| Quartet weight | Closest to partition 1 at 24 tips | At 96 tips | At 500 tips | Closest in eight additional 500-tip samples |
| --- | ---: | ---: | ---: | --- |
| Unit | 2 | 2 | 4 | 4 in seven samples, 2 in one |
| Internal length | 3 | 3 | 3 | 3 in all eight |
| Internal length / total length | 3 | 3 | 3 | 3 in all eight |
| Internal length / longest pendant | 3 | 4 | 4 | 4 in six samples, 2 in two |
| Total length | 2 | 2 | 2 | 2 in all eight |

Each additional sample contains 8,192 quartets drawn using a different recorded seed. These repetitions assess uncertainty from quartet selection conditional on the same trees. [Additional sampled scores](quartet-panels.tsv)

The unit-topology and length endpoints of rooted KC also ranked the 96-tip trees differently. The topological scores against partitions 2, 3 and 4 were 77.92, 84.13 and 79.98 respectively. Their length scores were 1.100, 0.774 and 0.899. In the unrooted calculation both endpoints chose partition 3 at that size. In the doubled-length control, the topological scores and internal/total quartet distance stayed at zero, while the 500-tip unrooted cophenetic length distance reached 43.50. Absolute length units and relative length within a quartet answer different questions.

For H-distance we minimised the total matching cost between the nontrivial splits. The three choices were the count of tip disagreements alone, that count plus the squared difference of matched edge lengths, and a third cost that also included squared differences in mean endpoint-to-tip length on the two sides. Both length coefficients were one. At 96 tips the topological scores against partitions 2–4 were 257, 265 and 273. Adding the edge penalty changed each by less than 0.002. In the units of these BioNJ trees a typical squared edge-length difference is small beside one tip disagreement. Increasing the length coefficient or rescaling the tree defines a different matching objective. [Matching cost](../../../docs/distances.md#matching-splits-with-branch-lengths)

### What the zero pendant paths revealed

In partition 1 at 24 tips, T2 and T16 match at all 1,135 sites with unambiguous bases in both sequences. T7 and T23 match at all 1,136 such sites. Within each pair, two columns have different but compatible IUPAC symbols. T2 and T7 differ at 294 of 1,115 comparable sites. BioNJ assigned four zero terminal lengths. The induced quartet groups T2 with T16 and T7 with T23, with an internal path of length 0.2660043377582462. Thus its internal/total weight is one. Its internal/longest-pendant weight reaches the finite limit $10^{12}$.

The earlier library rejected the whole comparison on encountering a positive internal path and zero longest pendant. The previous tests explicitly expected that error. Internal/total was an available workaround with a different weighting rule. The current library includes every quartet, using $b/\max(p,10^{-12}b)$ when the internal length $b$ is positive and $p$ is the longest pendant path. A zero internal path gives weight zero. The relative floor preserves the ratio when a tree’s length unit changes. [Original results and methodology](https://github.com/leomrtns/curupixa/tree/cbbaad6d5702b795338cb1fe64ff35592d31e355/tests/benchmarks/branch-length-distances)

Between partitions 1 and 2 at 24 tips, 13 of 10,626 quartets reach the limit in at least one tree. Together they contribute approximately $10^{25}$ to the squared distance. The other 10,613 contribute $2.80\times10^6$. Bounding the ratio makes the calculation finite but still gives these few quartets almost all the weight.

We repeated inference on all 18 alignments with a minimum exported branch length of $10^{-12}$. The labelled topologies matched exactly and every output length equalled the larger of the original estimate and the specified minimum. At 24 tips the longest-pendant weighting now ranked partition 2 closest to partition 1, compared with partition 3 for the original estimates. The inference floor is an absolute length in distance units. The quartet ratio limit is dimensionless. The scores in the table above use the original BioNJ estimates. [Counts and contributions before and after applying the inference floor](pendant-ratios.tsv)

## Timing and memory

Each row below gives the median across six pairs and three fresh processes per pair. Preparation covers both trees. Scoring reuses their prepared indices. The rooted and unrooted cophenetic endpoints have distinct definitions. Rooted KC compares root-to-ancestor depths and terminal coordinates. The unrooted extension compares the path shared by two tips as seen from each possible reference tip. Both implementations take quadratic scoring time. The measurements exclude file I/O, parsing, label lookup and choosing the root. [Timing and score records](measurements.tsv) · [Build and hardware](environment.json)

| Prepared distance | Score at 24 tips (ms) | Score at 96 tips (ms) | Score at 500 tips (ms) | Prepare both, 500 tips (ms) | Peak process memory, 500 tips (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rooted KC, topology | 0.000263 | 0.00404 | 0.0983 | 5.13 | 3.48 |
| Unrooted cophenetic, topology | 0.000407 | 0.00349 | 0.101 | 4.71 | 2.54 |
| Rooted KC, length | 0.000756 | 0.0142 | 0.477 | 11.57 | 7.30 |
| Unrooted cophenetic, length | 0.00117 | 0.025 | 0.909 | 8.29 | 4.45 |
| H, topology | 0.0329 | 1.01 | 117 | 4.51 | 4.50 |
| H, matched edge lengths | 0.04 | 1.1 | 139 | 9.48 | 6.41 |
| H, edge and mean tip-path lengths | 0.0434 | 1.54 | 166 | 7.77 | 6.57 |
| Unrooted tip-to-tip length distance | 0.00105 | 0.0201 | 0.497 | 8.36 | 4.45 |
| Quartets, internal length | 0.945 | 252 | 1.56 sampled | 11.29 | 10.11 |
| Quartets, internal / longest pendant | 1.63 | 449 | 2.99 sampled | 11.98 | 10.11 |

At 500 tips H-distance with matched edge lengths took a median of 165 ms for partitions 1 and 2 and 345 ms after label permutation. The latter pair preserves every branch length and requires a different assignment between splits.

We pinned the serial driver to one available CPU on a shared Linux host and shuffled the order of jobs with a fixed seed. After one untimed score each process repeated scoring for at least 3 ms or 4,096 calls, whichever came first. The scoring column records elapsed time divided by completed calls. Peak memory is the maximum Linux process resident high-water mark per method, including the executable, both prepared indices and temporary allocations. The 96-tip quartet timings cover all 3,321,960 quartets. The 500-tip weighted timings cover 8,192. An exact weighted run on 500 tips was outside this experiment.

## Correctness and scope

An independent Python calculation enumerated the three unrooted binary topologies on four labelled tips, all five edge rootings of each, and all 15 unrooted binary topologies on five tips. Additional fixtures included stars, a partially resolved five-tip tree, zero pendant paths, all-zero trees and doubled lengths. Every ordered pair was checked within each size. The calculation walks paths explicitly, tries every assignment of internal edges and their two orientations, and constructs the quartet coordinate from the induced edge partition. Across 761 ordered pairs, all 10,654 numerical results agreed with the C API. The driver exits with an error if any valid fixture produces an undefined score. These cases cover multiple optimal assignments, symmetry and invariance to the storage root for unrooted comparisons. [Oracle](verify.py) · [Check totals](correctness.tsv)

The empirical trees have one tip per genome. The study tests regular tree pairs and one alignment, with related genomes at three nested sample sizes. It measures the consequences of length weighting and preparation for these inputs. Further tests across independent gene families, paralog mappings, branch-length units and coefficients would address generalisation.

## Reproduce

The saved Newick trees suffice for all distance calculations. Set the shell variable `apps` to the curupixa-apps checkout if repeating inference. The checked release build used GCC 14.2, the public phylogenetics API from Curupixá revision `a2357ee` and the originally published BioNJ trees from curupixa-apps revision `5c69014`. The sensitivity analysis used `dna-tree` revision `1e4926c` to reproduce those trees and repeat inference with its positive floor. From the Curupixá checkout, with an installed shared library on the pkg-config and loader paths, run the following commands on Linux.

```sh
study="$PWD/tests/benchmarks/branch-length-distances"
out="$PWD/build/branch-length-distances"
mkdir -p "$out"
# Use the installed public API and exercise the independent small-tree oracle.
cc -std=c17 -O3 "$study/measure.c" $(pkg-config --cflags --libs curupixa-phylogenetics) -o "$out/measure"
python3 "$study/verify.py" "$out/measure" > "$out/correctness.tsv"
# Each timed run writes new observations under build/.
python3 "$study/run.py" "$out/measure" "$out" --library-revision a2357ee \
  --build-flags 'CMake Release (-O3 -DNDEBUG), serial; study driver -std=c17 -O3'
```

To repeat tree inference, pass the original compressed alignment, the `dna-tree` executable and an output directory to [infer.py](infer.py). The script verifies the input digest. The principal timings use the original estimates. The sensitivity analysis varies only the inference floor and uses the same quartets and seeds. The labelled permutation and the scale control are constructed from a saved empirical tree by [run.py](run.py). The four- and five-tip trees are exhaustive mathematical fixtures.

```sh
python3 "$study/infer.py" "$apps/data/70s-resolution/16S23S5S_consensus.fasta.gz" dna-tree "$out"
cmp "$out/trees.tsv" "$study/trees.tsv"
# Check every topology and edge against a fresh inference with the positive floor.
python3 "$study/infer.py" "$apps/data/70s-resolution/16S23S5S_consensus.fasta.gz" dna-tree "$out/positive" --min-length 1e-12
python3 "$study/verify.py" "$out/measure" --floor-sensitivity "$study" "$out/positive" --output "$out/pendant-ratios.tsv"
# To replay the principal comparisons from archived trees, copy the saved inputs.
# cp "$study/trees.tsv" "$out/trees.tsv"
# Use a study environment with Python tqdist==1.0 and matplotlib for these two checks.
python3 "$study/verify.py" "$out/measure" --empirical "$out" --output "$out"
python3 "$study/plot.py" "$out" "$out/results.svg"
```

- [Gascuel (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a040454) describes the BioNJ estimator.
- [Kendall and Colijn (2016)](https://doi.org/10.1093/molbev/msw124) define the rooted topology and length coordinates.
- [Sand et al. (2014)](https://doi.org/10.1093/bioinformatics/btu157) describe the tqDist counting algorithms. We used the [Python bindings, version 1.0](https://pypi.org/project/tqdist/1.0/), source archive SHA-256 `4911cb55aa99c475fed4fb7d25a70ff9c691f00cc1abaa1c602d8a8de66bdc1b`.
