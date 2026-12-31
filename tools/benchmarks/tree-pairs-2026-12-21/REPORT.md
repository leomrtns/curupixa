# Native binary-tree benchmark: results and next changes
Curupixa is not uniformly slower. In these runs it used substantially less heap memory and swept through 1,000 trees faster, while 50-tip cached traversal, dSPR and reconciliation exposed performance costs. The source/profile evidence identifies repeated split processing as a better first target for dSPR than replacing the tree structure.
## Method and scope
One executable links both native libraries through separate adapters. No library algorithm or tree struct was rewritten. Both libraries used verified GCC `-O3 -DNDEBUG`, with optional compression/OpenMP/ISA-specific features disabled. Five subprocess repetitions were pinned to CPU 24 on the recorded shared Linux host; a second build enabled LTO for both libraries. Construction and SPR used 1,000 trees/moves. Traversal used ten sweeps through the 1,000-tree collection. Pair calculations used 32 queries per class, reduced to four independent pairs at 500 tips. See the [complete protocol](native-library-comparison/README.md) for responsibilities, validation and exclusions.
Curupixa library revision: `7fe76b1cb728205d40f9e8af7ec09babf4f6febd`. Biomcmc revision: `d3cfbfe997b352e5c1a195d113131ce9ea81dbd9`. Histories, descriptors, scores, compiler flags and harness snapshots are preserved. Initial unoptimised development pilots were excluded; every reported performance observation passed the Release-flag check. Profiling and allocation instrumentation run separately and their elapsed times are excluded.
## Construction, traversal and SPR
The table gives median microseconds per native operation for random-shaped trees. A traversal visits all nodes; an SPR+traversal operation also refreshes native analysis state. Ratios are curupixa/biomcmc: values below one favour curupixa. The CSVs include median absolute deviations, ranges, balanced/caterpillar controls and every raw repetition.
| Tips | Operation | Curupixa µs | Biomcmc µs | Ratio |
| --- | --- | ---: | ---: | ---: |
| 50 | Construct | 7.274 | 19.142 | 0.38 |
| 50 | Link postorder | 0.960 | 1.391 | 0.69 |
| 50 | Cached postorder | 1.126 | 0.498 | 2.26 |
| 50 | SPR only | 0.045 | 0.034 | 1.29 |
| 50 | SPR + refresh + postorder | 2.488 | 1.002 | 2.48 |
| 500 | Construct | 93.019 | 271.227 | 0.34 |
| 500 | Link postorder | 10.498 | 37.098 | 0.28 |
| 500 | Cached postorder | 9.490 | 18.963 | 0.50 |
| 500 | SPR only | 0.051 | 0.048 | 1.06 |
| 500 | SPR + refresh + postorder | 11.132 | 14.212 | 0.78 |
![Tree operation ratios](tree-operations.svg)
These are many-tree sweeps, not isolated cache-hot traversal timings. Biomcmc allocates each relatively large node and its split separately, while curupixa keeps connectivity in a compact contiguous array. Better cache density is a plausible explanation for the large-tree result; this experiment has no hardware cache-miss counters to establish it directly. Construction includes the public APIs’ validation/label ownership and their adapter bookkeeping. It excludes RNG, parsing and input I/O. It therefore measures usable native construction rather than a pure memory-layout microbenchmark.
Curupixa’s LTO control reduces random-tree link traversal by about 32% at both sizes and cached traversal by about 37–38%. Its 50-tip SPR+refresh+traversal falls from 2.488 µs to about 0.993 µs, close to biomcmc’s LTO result of about 0.858 µs. Cross-module access/validation costs therefore matter. This supports investigating inlining or an optional validated binary view before changing every tree’s representation. The small difference in bare SPR timings is too close to noise to support a sweeping structural claim. The controlled moves are leaf-prune/leaf-regraft moves, not a benchmark of complete random proposal generation or rollback.
## Pair calculations
Both dSPR APIs calculate historical approximate unrooted dSPR, including an initial h-distance assignment. Neither is an exact SPR solver. The table gives median milliseconds per comparison against a fixed reference/species tree, using varied query trees and reused workspaces.
| Tips | Pair class | Method | Curupixa ms | Biomcmc ms | Ratio |
| --- | --- | --- | ---: | ---: | ---: |
| 50 | spr1 | rf | 0.013 | 0.008 | 1.50 |
| 50 | spr1 | dspr | 0.111 | 0.041 | 2.73 |
| 50 | spr1 | reconcile | 0.012 | 0.003 | 4.16 |
| 50 | spr5 | rf | 0.015 | 0.013 | 1.15 |
| 50 | spr5 | dspr | 0.336 | 0.118 | 2.84 |
| 50 | spr5 | reconcile | 0.014 | 0.003 | 4.54 |
| 50 | spr20 | rf | 0.019 | 0.009 | 2.17 |
| 50 | spr20 | dspr | 1.096 | 0.402 | 2.72 |
| 50 | spr20 | reconcile | 0.015 | 0.003 | 4.46 |
| 50 | independent | rf | 0.017 | 0.008 | 2.25 |
| 50 | independent | dspr | 3.171 | 0.832 | 3.81 |
| 50 | independent | reconcile | 0.015 | 0.004 | 3.34 |
| 500 | spr1 | rf | 0.248 | 0.326 | 0.76 |
| 500 | spr1 | dspr | 8.475 | 3.539 | 2.39 |
| 500 | spr1 | reconcile | 0.288 | 0.107 | 2.70 |
| 500 | spr5 | rf | 0.303 | 0.576 | 0.53 |
| 500 | spr5 | dspr | 10.173 | 3.576 | 2.85 |
| 500 | spr5 | reconcile | 0.244 | 0.093 | 2.62 |
| 500 | spr20 | rf | 0.287 | 0.750 | 0.38 |
| 500 | spr20 | dspr | 25.142 | 14.185 | 1.77 |
| 500 | spr20 | reconcile | 0.299 | 0.107 | 2.79 |
| 500 | independent | rf | 0.428 | 0.712 | 0.60 |
| 500 | independent | dspr | Censored | 2217.303 | — |
| 500 | independent | reconcile | 0.329 | 0.139 | 2.37 |
![Pair calculation ratios](tree-pairs.svg)
For independent 500-tip trees, the curupixa tree dSPR and species-prepared split control exceeded the 20-second process budget in both normal and allocation-instrumented runs. The saved partial output shows that they had not completed the first comparison. No distance or numerical speed ratio is invented for those censored cases. Subsequent identical configurations were skipped and recorded in `O3/timeouts.json`. Biomcmc completed the same independent-pair workload at roughly 2.2 seconds per comparison. That is itself expensive for MCMC; these distant-tree inputs should not stand in for nearby proposals.
Reconciliation evaluates every gene-edge root with two directional passes in both libraries. Curupixa is slower here despite retaining this approach. Biomcmc memoises MRCA queries in a mutable quadratic table; curupixa uses an immutable binary-lifting ancestry index with logarithmic LCA queries and performs additional structural/degree validation. This is a preparation/cache/algorithm comparison, not proof that first-child/next-sibling connectivity makes reconciliation intrinsically slower. All genes in this initial workload have one copy of every species; multi-copy and missing-species families remain a follow-up.
## Memory and allocations
Heap measurements use a separate allocator-wrapped executable and glibc usable bytes, including allocation rounding but excluding allocator metadata and RSS. Tree bundles include labels and adapter bookkeeping; curupixa additionally needs a tip-ID lookup. Traversal arrays and descendant-count scratch are measured separately. Workspace figures below include retained bytes after preparation plus the first 500-tip, five-SPR comparison.
| Object/workload | Curupixa bytes | Biomcmc bytes | Biomcmc / curupixa |
| --- | ---: | ---: | ---: |
| 50-tip tree bundle | 4,072 | 21,232 | 5.2× |
| 500-tip tree bundle | 34,632 | 259,984 | 7.5× |
| 500-tip dSPR workspace/preparation | 220,320 | 31,241,408 | 141.8× |
| 500-tip reconciliation workspace/preparation | 234,096 | 4,027,760 | 17.2× |
At 500 tips, constructing 1,000 trees required about 519,000 allocation calls in curupixa and 5,006,000 in biomcmc. These include label ownership and adapter allocations. Biomcmc’s dSPR preparation allocated about 503,530 blocks, predominantly its quadratic disagreement-bitset array. Curupixa avoids that retained array but still makes thousands of transient allocations per distance evaluation. Improving speed should preserve this memory advantage rather than reinstating the entire quadratic bitset matrix.
## What the profile makes actionable
A separate `-pg` Release build profiled 500-tip five-SPR pairs. In curupixa, approximately 39.5% of sampled executable self time was in the split comparator, 27.2% in row reduction and 4.9% in duplicate sorting. The generic assignment solver accounted for about 3.7% in this particular nearby-tree profile. These are coarse gprof samples, not precise whole-process percentages or evidence about the censored independent-tree case. The complete profiles and commands are saved under `profiles/`.
The call counts explain the finding: 166 dSPR evaluations invoked row reduction 248,170 times and sorting 248,995 times. `compress_agreement()` currently calls `resize_sets()` after every collapsed common cherry, which normalises and sorts the gene, species and agreement rows repeatedly. The reference implementation updates the agreement rows during collapse and restricts the unmatched gene/species rows afterwards. Thus the expensive dSPR work has already moved beyond the tree struct into split arrays. Replacing node links would miss this measured bottleneck.
1. First experiment: defer or batch split normalisation and duplicate sorting across common-cherry collapse. Retain the compact disagreement buffers. Replay every saved input and compare scores and pruning traces; tie changes must be explicit.
2. Second experiment: remove recurring split/correspondence/validation allocations through a prepared pair/family context and existing workspaces. Use fixed taxon bit order when isolating preprocessing cost. The current species-prepared control changes bit order relative to the tree adapter, so its timing difference cannot be attributed to caching alone.
3. For traversal/MCMC, test an optional binary view and inlining against the saved O3/LTO baselines. Separate connectivity-order refresh from split/likelihood preparation. Keep the general compact tree and thread-local/reusable workspaces until a measured workload justifies another representation.
4. For reconciliation, measure validation and repeated species preparation separately, then investigate immutable constant-time LCA/RMQ or a prepared family context. Compare the memory increase against the existing 234 KB footprint; do not automatically copy biomcmc’s quadratic mutable cache.
5. Profile independent-tree dSPR separately with a bounded diagnostic workload, then investigate assignment reuse and algorithmic progress. The nearby-tree profile does not establish its bottleneck.
## Scientific agreement and remaining limits
All 292 paired exact-RF results and all 292 paired reconciliation minima agree. For the 288 completed paired dSPR inputs, RF and initial h-distance agree throughout, but the dSPR round count differs in 43 cases and `spr_extra` differs in 52. Differences cluster in more distant trees. This is consistent with documented assignment ties, bit-order and reduction-policy differences; it does not prove that every discrepancy is harmless. The reference’s skipped one-pair assignment is another documented semantic difference, but these data do not isolate that defect. The per-pair fields are preserved for a dedicated regression investigation. No equality with exact SPR distance is asserted.
The benchmark covers one serial worker, two tree sizes, one seed/corpus per size/shape and a shared cloud CPU. Five process repetitions measure runtime variation, not uncertainty across random tree distributions. There are no cache-miss counters, multi-rank MCMC measurements, accepted/rejected likelihood updates, undo costs or multi-copy reconciliation tests. Both libraries receive the same construction histories and accepted SPR descriptors; proposal RNG/selection overhead is deliberately excluded.
## Files for reuse
[Raw Release measurements](O3/raw.csv), [raw LTO measurements](LTO/raw.csv), [timing summaries](summary.csv), [ratios](ratios.csv), [heap measurements](memory.csv), [paired scientific outputs](paired-scores.csv) and [LTO effects](lto-effects.csv) are ordinary CSV files. The input/score archives preserve every tree, move and repetition. Metadata and command manifests identify compilers, native library revisions, CPU affinity, flags and timeouts. `analyse.py` regenerates figures from these saved files without rerunning the benchmark.

## Directory relocation
The experiment now lives directly under `tools/benchmarks/`, with its harness in `native-library-comparison/`. Historical metadata, command manifests and source archives retain their original paths as provenance. Use the current reproduction instructions for the new paths.

## Retained optimisation trials
These trials compare the frozen `ede4b67` library against changes to dSPR, patristic matrices and ancestry queries. Both use static GCC `-O3 -DNDEBUG` builds, the same saved inputs, CPU affinity and five process repetitions. Allocation measurements use separate executables. The original baseline files above are unchanged.
Tree-derived dSPR now restricts/sorts unmatched rows after a common-cherry collapse sequence. Each step still chooses the smallest canonical cherry, and a no-collapse iteration retains unmatched row order to preserve assignment ties. Arbitrary packed rows keep eager reduction; the historical BIOMC2 policy is unchanged. No extra scratch is allocated.
Patristic matrices merge descendant leaf lists in postorder, calculate each pair once and retain the original ascending-node-ID leaf order. Positive path additions avoid root-distance subtraction. The driver checks every entry against direct path summation before timing. Its source is `native-library-comparison/patristic.c`.
LCA queries now return directly for equal nodes or the storage root, without changing the immutable index or its memory. A depth-bounded lifting-loop trial was rejected because its gains were inconsistent. Reconciliation timing for the retained root shortcut is in `reconciliation-trials.csv` under `root_only`; the broader `raw.csv` includes the initial combined candidate and is retained as a trial record, not silently rewritten.
| Tips | Workload | Baseline µs/op | Retained µs/op | Speedup |
| --- | --- | ---: | ---: | ---: |
| 50 | dspr, spr1 | 105.007 | 87.555 | 1.20× |
| 500 | dspr, spr1 | 8209.168 | 2794.107 | 2.94× |
| 50 | dspr, spr5 | 207.761 | 163.149 | 1.27× |
| 500 | dspr, spr5 | 9698.575 | 3196.668 | 3.03× |
| 50 | dspr, spr20 | 1234.349 | 1054.037 | 1.17× |
| 500 | dspr, spr20 | 21510.317 | 13885.834 | 1.55× |
| 50 | patristic, random | 33.982 | 5.498 | 6.18× |
| 500 | patristic, random | 3504.322 | 438.920 | 7.98× |
| 50 | patristic, balanced | 38.566 | 5.395 | 7.15× |
| 500 | patristic, balanced | 3401.731 | 383.012 | 8.88× |
| 50 | patristic, caterpillar | 33.932 | 8.640 | 3.93× |
| 500 | patristic, caterpillar | 3420.011 | 794.342 | 4.31× |
| 50 | reconcile, spr5 | 11.683 | 10.718 | 1.09× |
| 500 | reconcile, spr5 | 267.432 | 232.439 | 1.15× |
| 50 | reconcile, independent | 12.668 | 9.645 | 1.31× |
| 500 | reconcile, independent | 274.452 | 245.609 | 1.12× |
![Speedups of the retained changes](improvements/speedups.svg)

All completed paired score fields match the frozen baseline. Differential checks additionally matched 900 binary/polytomous tree pairs and 4,800 arbitrary packed-input comparisons, including recorded pruning traces and cutoff policies. The final root-only reconciliation shortcut separately matched all 292 corpus comparisons. Patristic values match independent path sums within floating-point tolerance; summation order can change rounding.
dSPR/reconciliation retained heap size and allocation counts are unchanged. For a 500-tip random-tree matrix, peak usable heap fell from 1,028,032 to 1,022,176 bytes; its output matrix dominates both measurements. Matrix construction makes 12 allocation calls instead of 8 per evaluation, while running substantially faster. Nothing is added to ordinary tree objects. The independent 500-tip dSPR cases still exceed the 20-second process budget in both versions: this change does not solve that remaining problem.
[Selected results](improvements/summary.csv) · [All initial trials](improvements/raw.csv) · [LCA ablation trials](improvements/reconciliation-trials.csv) · [Verification](improvements/verification.json) · [Commands](improvements/commands.jsonl). The score archive preserves repeated scientific outputs. The [patch](improvements/changes.diff.gz) and [source archive](improvements/comparison-source.tar.gz) preserve the comparison drivers and retained implementation; tests, installed-header checks and sanitizer results are recorded in the repository history.

## Calculation review
This follow-up compares revision `d3ea880` with the retained path/comparison review. It targets prepared tree comparisons, stationary OU numerical robustness and recoverable errors; it does not claim that every library algorithm was audited or accelerated. Public function signatures, rootedness policies and score definitions remain unchanged. Tests additionally cover huge shared ancestral lengths, explicit unit defaults, unary prefixes, alpha/length scale changes, observations-to-node prediction and dated-prior age overflow.

The [calculation-review archive](improvements/calculation-review.tar.gz) contains the exact driver and implementation sources, input Newicks, build/run commands, five-repeat raw timings, medians/MADs, allocation measurements, score checks and regression examples. Compile the same `native-library-comparison/comparison-preparation.c` against the baseline and candidate static libraries; the archived `run.py` records the commands and CPU affinity. All 66 completed benchmark groups agree within the stated floating-point tolerance; 18 weighted cases also compare directly summed paths. The C suite independently exercises 360 shuffled/subset coordinate cases, existing polytomy fixtures and extreme scales.

The figures below are medians in microseconds for 500 tips and weighted unrooted preparations. They are native API timings on one shared host and one generated corpus per shape (seed 983), with five process repetitions pinned to one CPU. Preparation constructs/frees one comparison snapshot; comparison reuses two snapshots. Allocation-wrapped runs are separate and their timings are excluded. Small time differences and any apparent general speedup in standalone matrix/OU controls should not be generalised.

| Operation | Shape | Baseline µs | Retained µs | Speedup |
| --- | --- | ---: | ---: | ---: |
| Prepare comparison | balanced | 6763.31 | 2409.94 | 2.81× |
| Prepare comparison | random | 11009.23 | 2643.17 | 4.17× |
| Prepare comparison | caterpillar | 9054.22 | 3743.23 | 2.42× |
| Compare prepared splits | balanced | 36.67 | 14.70 | 2.49× |
| Compare prepared splits | random | 47.60 | 15.84 | 3.00× |
| Compare prepared splits | caterpillar | 175.19 | 19.17 | 9.14× |
| Compare prepared paths | balanced | 401.34 | 358.93 | 1.12× |
| Compare prepared paths | random | 374.06 | 434.26 | 0.86× |
| Compare prepared paths | caterpillar | 416.63 | 393.91 | 1.06× |
| Patristic matrix control | balanced | 614.54 | 443.66 | 1.39× |
| Patristic matrix control | random | 579.31 | 587.62 | 0.99× |
| Patristic matrix control | caterpillar | 1077.22 | 1083.55 | 0.99× |
| OU covariance/factor control | balanced | 67018.14 | 58614.29 | 1.14× |
| OU covariance/factor control | random | 74545.80 | 53359.39 | 1.40× |
| OU covariance/factor control | caterpillar | 66006.33 | 58528.43 | 1.13× |

For the 500-tip random case, the two retained weighted unrooted indices occupy about 16.18 MB → 4.14 MB after subtracting the common input footprint. Additional peak heap during one preparation is 8.23 MB → 2.20 MB. Packed off-diagonal coordinates and omission of unused KC/length arrays account for this reduction; ordinary tree structs are unchanged. Cached trivial-split classification removes repeated bit counting from comparisons. These are GNU allocation-wrapper usable-byte observations, excluding allocator metadata and RSS.

The rejected consolidation trials are retained as exploratory timing records in the archive. Routing ordinary patristic matrices through the general selected-node collector caused regressions; their dedicated direct-write loop was kept, with the common collector used for unary-prefix handling. The final driver excludes unrelated comparison preparations from matrix/OU controls, because freeing their differently sized arrays changes glibc's mmap threshold and confounds allocation timings. The standalone controls are mixed, and packed path-norm scoring is not claimed uniformly faster.

Numerically, the baseline returned a path difference of zero instead of one below a `1e20` shared edge, and an OU covariance of 0.5 instead of `0.5*exp(-3)`. Explicit unit-length fallback also emitted error callbacks despite returning success. These regressions are corrected and reproduced by the archived small C consumer. Allocation-failure injection checks that constructors return NULL and free partial state. GCC's analyser reported no findings in the changed comparison/covariance units; full regression, installed-header and sanitizer checks complement this targeted analysis. Remaining performance priorities include reusable patristic scratch, proposal-local preparations and the separately documented distant-tree dSPR cases.
