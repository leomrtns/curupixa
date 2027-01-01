# Branch weights, estimated zeros and tree distances

This experiment checks how tree distances respond to branch-length choices, small changes to an alignment and unusual length annotations. It compares every current quartet weight and H-distance subtree summary. The saved results describe their behaviour on these inputs. The report compares sensitivity across the specified scenarios.

The API chapter defines the scores, units and assumptions. The broader review records numerical and model restrictions. [API definitions](../../../docs/distances.md) · [Length review](../../../docs/developer.md#branch-length-validity-and-numerical-scale)

The [preceding experiment](https://github.com/leomrtns/curupixa/tree/f67c5539bd690f5a216390485e6587420ac37436/tests/benchmarks/branch-length-distances) retains the original results with a fixed quartet cap and a fixed inference floor. Those conventions have been superseded.

## Inputs and interventions

Two bacterial DNA alignments from the 70S study provide different sequence matrices. The consensus alignment contains 691 rows and 9,460 columns. The operon alignment contains 1,198 rows and 8,329 columns. The source hashes and selected original names appear in each inference record. Rows follow SHA-256 order of their original FASTA headers. Uniform column spacing retains at most 2,048 columns for this stress experiment. The first 8, 24 or 96 selected rows form a case. [Source data](https://github.com/leomrtns/curupixa-apps/tree/fe69a306c5b96fedfa901dccafd93b73c3b2003b/data/70s-resolution) · [Inference commands, recipes, trees and diagnostics](stress-inputs.tsv)

Each subset has four versions. One retains the sampled data. In the other three, T1 receives an exact copy of T0. It then retains that copy, or receives one or eight substitutions at distinct unambiguous positions. Python's deterministic random generator selects positions with seed 17,031. A substitution advances the base through A, C, G and T cyclically. Each recipe lists the positions and old/new symbols. These are disclosed perturbations of empirical alignments. The recipes identify the copied rows and modified columns.

NJ and BioNJ use observed proportions of differences. At 8 and 24 tips, continuous-length, four-length and eight-length JC69 searches also run from NJ. Each search permits four topology-search rounds and records its stopping reason. These bounded runs supply different inferred trees and edge estimates. The final topology remains a finite-search estimate. Automatic search bounds depend on the starting scale and model, and are recorded in the inference diagnostics.

The 96-tip cases include both the original selection and a greedy selection that retains a sequence only if it has unambiguous overlap with every previously selected row. The unscreened operon cases produce 8 explicit inference failures because a sequence pair shares no usable columns. Those records remain in the table. This is a limit of the pairwise estimator on valid data. The separately labelled `operon-overlap` cases provide an overlap-complete comparison.

The separate four-tip cases copy T0 into T1 and T2 into T3, then introduce one or eight single-nucleotide polymorphisms (SNPs) into T1. They reproduce the two-identical-pair configuration directly and permit exact quartet enumeration for every estimator.

Every inferred tree is compared with its altered-sequence versions and with controlled changes to its length annotations. These include one missing length, all lengths missing, one zero edge, all-zero and unit lengths, one extremely small or large edge, and common changes of length unit by powers of two. One negative edge tests the non-negative metric precondition. A label permutation supplies a distant topological control while retaining the original lengths. Each record identifies one of the six length conventions. The 8-tip BioNJ cases also compare each altered tree with itself.

## Weight definitions and coverage

For an induced quartet, $b$ is the path separating its two tip pairs. The four pendant paths run from each tip to its nearest junction. Let $p$ be their minimum, mean or maximum. Let $m$ be the smallest positive biological edge in the entire prepared tree. Complete paths through degree-two vertices count as one edge, including the two records of an unrooted binary storage root. A unary root prefix is excluded.

The measured-minimum ratio is $b/\max(p,m-\epsilon)$. The denominator $m-\epsilon$ is the representable predecessor of $m$, with $m$ retained when its predecessor is zero or the gap exceeds machine precision times $m$. The ordinary ratio applies for $p\geq m$. The bounded internal fraction is $b/(b+p)$. Both give zero for $b=0$. The internal/total fraction uses the sum of the four pendant paths. An all-zero tree has zero length weights. These are explicit definitions, independent of a biological interpretation of lengths.

| Family | Choices evaluated |
| --- | --- |
| Quartet weights | Unit, internal length, total length, internal/total, measured-minimum ratios to minimum/mean/maximum pendant paths, and bounded fractions using those three summaries |
| H-distance | Topology alone, matched-edge lengths, and every subtree summary with edge and subtree coefficients equal to one |
| H subtree summaries | Subtree total, total per tip, mean/minimum/maximum tip path and minimum/maximum adjacent branch |
| Other length distances | Weighted split L1, branch-score L2, path difference and both cophenetic endpoints |
| Length conventions | Original, nodal, average edge, node-count resized, total length and smallest-positive-edge scaling |
| Rooting | Rooted and unrooted cophenetic, path and weighted split comparisons. H-distance and quartets use unrooted relationships. The rooted controls place the root halfway along T0's edge. |

Quartet distance assigns the observed resolution a coordinate of weight $w$. Equal resolutions contribute $(u-v)^2$. Different resolutions contribute $u^2+v^2$. The optional normalisation divides the sum by the sum of squared weights in both trees. It lies in [0,1] for finite non-negative weights. A zero denominator with a zero score is reported as zero in this summary. Weight choices produce different coordinates, so equal normalised values under different rules need not describe equal biological differences.

The stress panel enumerates the single quartet at four tips and all 70 quartets at eight tips. At 24 and 96 tips it reuses 2,048 distinct uniformly sampled quartets with a recorded seed. The older frozen-tree panel enumerates all quartets at 24 and 96 tips and samples 8,192 at 500 tips. Its 18 original BioNJ trees remain archived byte for byte. [Frozen inputs](trees.tsv) · [Original taxon names](taxa.tsv)

## What one SNP changed

The table compares each tree inferred with identical T0/T1 sequences against its one-SNP counterpart at 24 tips. Values are squared scores divided by the sum of squared weights. A value of zero in the topology column describes the sampled quartets. For the consensus NJ example, the independent topological H-distance is also zero, confirming equality of its unrooted splits.

| Alignment | Inference | Unit quartet disagreement fraction | Measured-minimum longest-pendant ratio | Bounded longest-pendant fraction |
| --- | --- | ---: | ---: | ---: |
| consensus | nj | 0 | 0.168 | 1.479e-07 |
| consensus | bionj | 0 | 0.1672 | 1.498e-07 |
| consensus | full | 0 | 0.5716 | 1.366e-07 |
| consensus | grid4 | 0 | 0.5245 | 1.077e-06 |
| consensus | grid8 | 0 | 0.6272 | 3.75e-07 |
| operon | nj | 0 | 0.0005953 | 1.328e-05 |
| operon | bionj | 0 | 0.0007164 | 1.138e-05 |
| operon | full | 0 | 0.0004759 | 3.735e-06 |
| operon | grid4 | 0 | 0.00376 | 6.718e-05 |
| operon | grid8 | 0 | 0.001042 | 3.729e-06 |

The four-tip two-identical-pair control enumerates its only quartet exactly. NJ keeps the same split after introducing one SNP, while its longest-terminal weights respond as follows.

| Alignment | Unit disagreement | Measured-minimum ratio | Bounded fraction |
| --- | ---: | ---: | ---: |
| consensus | 0 | 0.9835 | 3.384e-05 |
| operon | 0 | 0.9632 | 0.0001667 |

The consensus NJ example has the same topology in the identical-copy and one-SNP cases, yet its measured-minimum longest-pendant ratio changes substantially. The smallest positive edge can change when a short edge appears or disappears elsewhere in the tree. The raw ratio also becomes steep near zero terminal paths. The bounded definition responds differently because its denominator includes the internal path. These observations characterise the definitions on the sampled data.

![Normalised squared quartet scores for one and eight introduced SNPs, using minimum, mean and maximum terminal-path summaries under both definitions](stress-results.svg)

## Validity checks and remaining numerical limits

The stress panel contains 109,926 comparison records. Its automated checks cover finite non-negative scores, self-comparisons, bounds for internal fractions, invariance under common changes of length units and explicit messages on failure. The `score` column contains the raw distance and `bound` its optional normalisation bound. A `nan` bound marks an API without that output. An `inf` bound reports a value beyond double precision, accompanied by a warning. Repeated messages retain their occurrence counts. The failure records include deliberately negative lengths and unrepresentable raw calculations on extreme positive inputs. Every non-negative bounded-fraction case completed. [All measurements, gzip TSV](stress-measurements.tsv.gz) · [Check totals](stress-checks.json) · [Build and executable identities](stress-environment.json)

The independent small-tree oracle checks 925 ordered pairs and 24,975 numerical results. It enumerates every unrooted binary topology on four and five labelled tips, all four-tip edge rootings, stars and partially resolved fixtures. Length profiles include zero pendant paths, all-zero trees and small/large common scales. It walks paths directly and tries every assignment of internal edges. The separate gene–species tests check all ten quartet weights and six copy-aggregation policies against explicitly calculated induced paths. [Oracle and fixtures](verify.py) · [Numeric agreement totals](correctness.tsv)

The tests exposed additional failures beyond the original zero-denominator case. Optional upper-bound overflow could reject a finite zero self-distance. Independent rounding of two split segments could erase a subnormal edge during rerooting or SPR. An absolute time-tree tolerance could accept unequal root-to-tip paths after changing time units. Regression cases reproduce these failures. The library now preserves finite scores with an infinite auxiliary bound and a warning, calculates the second segment as the remainder, and checks ages at their measured scale.

Raw squared distances can still exceed the range of a double. H-distance uses a feasible complete matching to bound irrelevant matrix entries. Its subtree summaries and retained assignment arithmetic must remain representable. In that case the API returns an overflow status. Total-length scaling makes the absolute H penalties representable for the stress cases, while changing the relative weighting of lengths and topological mismatches. The raw quartet ratios retain their relative magnitude under changes of length units and can still overflow after that scaling. Bounded fractions provide a distinct finite definition. The records preserve these differences and the diagnostics.

Missing metric lengths receive one unit per biological edge with a warning. Observed zeros are retained. The branch-length review also tested unit completion in likelihood, rate-category, indel and comparative calculations. Brownian/PIC routines retain their positive-variance requirement. Clocks and time-tree densities retain their chronological constraints. [Review details](../../../docs/developer.md#branch-length-validity-and-numerical-scale)

## Timing and memory

The frozen-tree panel measures preparation of both trees and repeated scoring in separate processes, pinned to one CPU on a shared host. It uses three processes per tree pair, shuffles job order and repeats scoring for at least 3 ms or 4,096 calls. Preparation includes enabled diagnostic delivery. Linux peak resident memory includes the executable, inputs and temporary allocations. Stress-panel timings use the same driver and one process per case. They support inspection of costs on these inputs. [Primary measurements](measurements.tsv) · [Build and machine](environment.json)

![Exact unweighted quartet disagreements and observed preparation and scoring times on the frozen 500-tip inputs](results.svg)

On the 500-tip doubled-length control, topology-only H-distance was zero in both versions. The observed median scoring time changed from 43.03 ms to 0.048 ms after recognising a zero-cost feasible matching. This case bypasses the assignment matrix and solver. [Earlier records](https://github.com/leomrtns/curupixa/blob/f67c5539bd690f5a216390485e6587420ac37436/tests/benchmarks/branch-length-distances/measurements.tsv)

Specialised tqDist independently counts unweighted quartet disagreements at all three sizes. This comparison is useful for validating topology counts and measuring the cost of the exact topological calculation. Weighted sampling estimates a different quantity. [Exact counts and timings](tqdist.tsv) · [Additional sampled quartets](quartet-panels.tsv)

## Reproduce

The driver uses only installed public headers and libraries. The timed source library used here is `b9482a3` and the applications are `631e580`. Matplotlib produces the figures. The optional empirical oracle uses Python `tqdist==1.0`. From a checkout, with `prefix` naming an installed shared-library build and `apps` naming curupixa-apps, the following commands reproduce the two panels.

```sh
study="$PWD/tests/benchmarks/branch-length-distances"
out="$PWD/build/branch-length-review"
mkdir -p "$out"
# Use the installed public API. Enable Zlib when building Curupixa for compressed inputs.
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig"
export LD_LIBRARY_PATH="$prefix/lib"
cc -std=c17 -O3 "$study/measure.c" $(pkg-config --cflags --libs curupixa-phylogenetics) -o "$out/measure"
# Check independent small-tree calculations.
python3 "$study/verify.py" "$out/measure" > "$out/correctness.tsv"
# Replay the archived large-tree comparisons.
python3 "$study/run.py" "$out/measure" "$out" --library-revision b9482a3
python3 "$study/verify.py" "$out/measure" --empirical "$out" --output "$out"
python3 "$study/plot.py" "$out" "$out/results.svg"
# Regenerate the alignments, infer trees and exercise each length convention.
python3 "$study/stress.py" "$out/measure" "$apps" dna-tree discrete-branches "$out"
python3 "$study/plot.py" "$out" "$out/stress-results.svg" --stress
# After an API change, --replay reuses the saved inferred trees.
python3 "$study/stress.py" "$out/measure" "$apps" dna-tree discrete-branches "$out" --replay
```

`infer.py` can generate fresh estimates from the original alignment. Its output follows the current estimator's rounding convention. The subsequent subnormal-epsilon and unary-subdivision guards are covered by separate C regression cases. The panel’s conservative positive-edge lower bound is recorded in `stress-checks.json`. Reproducing the historical estimates byte for byte requires the archived library and application versions. The frozen Newick files suffice to repeat every primary distance calculation.

- Saitou and Nei (1987) define neighbour joining. [Paper](https://doi.org/10.1093/oxfordjournals.molbev.a040454)
- Gascuel (1997) gives the BioNJ estimator and variance-based reduction. [Paper](https://doi.org/10.1093/oxfordjournals.molbev.a025808)
- Kendall and Colijn (2016) define the rooted topology and length coordinates. The unrooted extension is described in the API chapter. [Paper](https://doi.org/10.1093/molbev/msw124)
- Sand et al. (2014) describe the exact unweighted quartet counting used by tqDist. Python binding version 1.0 has source archive SHA-256 `4911cb55aa99c475fed4fb7d25a70ff9c691f00cc1abaa1c602d8a8de66bdc1b`. [Paper](https://doi.org/10.1093/bioinformatics/btu157)
