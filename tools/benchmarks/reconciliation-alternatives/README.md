# Reconciliation experiment recorded before the 0.4 API cleanup
The tables and raw records below measure revision `8bae908` and its preceding implementations. Their historical function names are retained so the experiment remains interpretable. Current callers should start with `crpx_dli_reconcile()` and `crpx_dtl_reconcile()`; the [current guide](../../../docs/reconciliation.md#dlils-reconciliation) and [migration table](../../../docs/developer.md#public-api-naming-and-migration) describe them. The replay command now creates an isolated pinned checkout under `build/`, rather than compiling removed APIs against the current library.

This experiment compares the preserved Curupixa reconciliation APIs with the new DL/ILS and minimum-cost DTL alternatives on identical generated inputs. It includes rooted and unrooted genes, paralogs, absent species, 50/500 gene tips, and random, balanced and caterpillar topologies. Species have half as many tips as genes. Gene copies map to at most three quarters of species tips. Two random corpora use seeds 123 and 124; deterministic shapes use seed 123 for their copy map. Inputs and mappings are saved, so timing does not depend on reconstructing a random history from a verbal description.

The original APIs and source files remain available. `crpx_dli_evaluate()` uses the original directional LCA recurrence with a prepared Euler-tour/RMQ species snapshot. `crpx_dtl_optimise()` uses recipient minima and directed gene components. Neither new evaluator has a likelihood interpretation. The [DL/ILS guide](../../../docs/reconciliation.md#dlils-reconciliation) derives the lineage-count identity and explains loss scopes. The [DTL guide](../../../docs/dtl.md#dtl-reconciliation) specifies the allowed histories, species origin, chronological restrictions and optional mapping outputs.

## What is compared
For rooted DL/ILS, the reference is `crpx_reconcile_lca()` on an independently pruned species tree. It counts extra lineages by explicitly walking mapped gene edges. The new evaluator uses represented-species loss depth and the lineage identity. Species pruning and correspondence preparation occur outside the timed batch and are recorded as preparation; the older API still allocates/frees its owned result on every call. This measures the actual caller-facing alternative, rather than an isolated arithmetic kernel.

For unrooted DL/ILS, the reference is `crpx_reconcile_all_roots_into()` with a retained ancestry index and worker, followed by extraction of the three independent minima. Both implementations use two directional passes and the represented-species convention. This compares like-for-like root enumeration, not repeated rerooting.

For rooted DTL, the reference is `crpx_dtl_evaluate(MINIMUM_COST)` plus traceback for event counts, using a retained workspace. For unrooted DTL, the reference clones and explicitly reroots at every distinct edge before that calculation; there was no existing shared all-root DTL evaluator. Large speedups in that comparison include eliminating repeated root-specific work. Rooted comparisons isolate the improvement from recipient minima and compact score storage more directly.

DTL costs are duplication=2, transfer=3, loss=1. Both implementations use the same prepared species states and fixed species-root-stem origin. Hidden duplication subtrees and transfer-loss chains are excluded. Undated recipients are incomparable branches, without a global chronology guarantee. Dated recipients are contemporaneous segments. Species ages are subtree heights, with tips at zero and origin one unit above the root. Dated tests cover all 50-tip shapes and the balanced 500-tip case; a highly sliced 500-tip caterpillar is deliberately outside this experiment. Changing the history space requires another benchmark rather than interpreting these numbers as a general comparison with ALE or GeneRax.

## Measurement and saved files
Static GCC `-O3 -DNDEBUG` builds use one pinned CPU, five process repetitions and one warm-up per process. Configuration/implementation order is reproducibly shuffled. `raw.csv` contains timings, independent scientific scores, preparation time, allocation counters and whole-process peak RSS. For DL/ILS only, its generic `cost` column is a checksum sum of the independently minimised D, L and I columns; it is not the cost of one reconciliation or a joint DLI objective. For DTL, `cost` is the actual optimum event cost. `summary.csv` contains medians, median absolute deviations, speed ratios and memory fields. The host is shared; frequency, scheduling and cache isolation are not controlled, so small gains deserve caution.

Memory instrumentation is a separate executable using the existing native benchmark's GNU allocation wrappers. Its timings must not be interpreted as performance. `preparation_live_bytes` is retained heap added by model preparation; `warmup_live_bytes` is retained heap added by the first evaluation; `peak_additional_bytes` is peak scratch above the warmed baseline. Their sum estimates the working heap above common input objects. Preparation peak is recorded separately. Usable heap includes allocator rounding but excludes allocator metadata and libc-internal allocations. `peak_rss_kb` is Linux `ru_maxrss`, including inputs, code, loader and all phases. It is not the size of a tree or reconciliation object.

The `*_storage_size()` fields are separate library-owned storage queries. The stateless rooted reference has no retained workspace query, so its zero `workspace_bytes` does not mean that it uses no temporary memory. The new LCA index uses more prepared-species memory than binary lifting, while reducing all-root worker storage. The new rooted DL/ILS API retains scratch between calls, trading persistent memory for fewer allocations; its total working memory must be considered, rather than reporting only its lower allocation count. The DTL alternative retains score rows and recomputes traceback choices instead of storing a choice at every cell. No fields were added to ordinary trees.

`commands.jsonl` records executions and timeouts. A 12-second process budget includes warm-up and the timed batch; timed-out configurations are censored and are not assigned operation times or distances. Later repetitions of the same censored configuration are skipped. In particular no numerical speed ratio is claimed for the 500-tip unrooted DTL reference when it times out.

`verification.json` records 300 paired small random cases. Completed benchmark comparisons also check D/L/I minima or DTL optimum cost and root count; every DTL evaluation checks that its selected event counts reproduce its cost. Different equal-cost DTL histories may have different counts. C regression tests independently check selected mappings, degree-two/degree-three storage roots, missing species, paralogs, failure contracts and the lineage identity. A concrete ILS tie regression preserves an ILS-selected root with D=6,L=19,I=11 separately from the DL-selected root with D=5,L=17,I=11. Censored large all-root references do not independently certify their corresponding large candidate outputs; small exhaustive comparisons and the recurrence support those cases.

`inputs.tar.gz` contains the exact Newick inputs and node-indexed maps; hashes are in `metadata.json`. `implementation.diff.gz` records the implementation against the preceding commit, including new source files. Metadata records compiler/platform details and source hashes. These files are separate from, and do not overwrite, the earlier native-library benchmark.

## Results
<!-- measured-results -->
These illustrative medians use random corpus seed 123; all 42 shape/size/root/model groups and both random corpora are in `summary.csv`. Timings below exclude preparation and include complete evaluation with count outputs.

| Method | Gene root | Gene tips | Preserved µs/call | Alternative µs/call | Speedup |
| --- | --- | ---: | ---: | ---: | ---: |
| DL/ILS | all edges | 50 | 6.44 | 4.45 | 1.45× |
| DL/ILS | all edges | 500 | 79.53 | 58.45 | 1.36× |
| DL/ILS | supplied | 50 | 3.65 | 2.25 | 1.62× |
| DL/ILS | supplied | 500 | 46.06 | 27.39 | 1.68× |
| Undated DTL | all edges | 50 | 22024.44 | 213.37 | 103.22× |
| Dated DTL | all edges | 50 | 11533.14 | 194.33 | 59.35× |
| Undated DTL | all edges | 500 | timeout | 24984.35 | — |
| Undated DTL | supplied | 50 | 237.67 | 66.98 | 3.55× |
| Dated DTL | supplied | 50 | 113.05 | 76.74 | 1.47× |
| Undated DTL | supplied | 500 | 236611.83 | 6868.90 | 34.45× |

![Median complete-API times for DL/ILS and undated DTL, with censored large rerooting references labelled as timeouts](timings.svg)

For the 500-tip random corpus, measured working heap above common inputs (retained preparation + retained warm-up storage + peak scratch) is about 198 kB → 168 kB for all-root DL/ILS, and 16.0 MB → 4.12 MB for rooted undated DTL. Rooted DL/ILS instead trades about 36 kB of reference working heap for 136 kB in the prepared alternative; choose the preserved stateless API when that memory trade-off matters. The all-root DTL alternative uses about 8.14 MB in this case; its timed-out reference has no completed comparable memory measurement. Whole-process RSS is recorded separately and is dominated by additional process/input overhead in these small examples.
<!-- end-measured-results -->

## Reproduction
From the library root, the following commands regenerate the summary and figures from the published tables. New files go to `build/reconciliation-results/`. Summary generation uses Python’s standard library, and plotting also requires Matplotlib.

```sh
python3 tools/benchmarks/reconciliation-alternatives/run.py --summary
python3 tools/benchmarks/reconciliation-alternatives/run.py --plot --input build/reconciliation-results
```

Running the same script without either flag replays Curupixá revision `8bae908` in an isolated Git worktree, where the original driver builds the executables, validates small paired cases and runs the measurements. This requires CMake, a C17 compiler, Python, Linux `taskset` and GNU linker allocation wrapping. Use `--output DIR` to keep the resulting records for a particular machine. To analyse those records, pass `--input DIR` to `--summary` or `--plot`.

To replay individual saved commands, build the executables first; input generation is deterministic and the archived inputs provide an independent record. The reference directional source is Martins's `topology_mrca.c` in genefam-dist revision `1502602863eb4180f4114724506180d12632390c`, including the original recurrence below its newer Curupixa bridge.

## Current 0.4 API checks
[api-0.4-validation.tar.gz](api-0.4-validation.tar.gz) contains the current C consumer, its commands/results and a five-repeat 500-tip timing check. All 42 saved corpus groups matched, with 58 checks including complete vectors and shared-index preparations. In that repeated random-corpus check, the preserved all-root API took 78.55 µs/call; current optimum-only RMQ took 58.50 µs, complete-vector RMQ 69.86 µs, and complete-vector shared-index preparation 63.14 µs. The last case's owned preparation+workspace+borrowed-index storage query totals about 173 kB, versus the original all-root/index queries' 193 kB. These are one-corpus checks; the older full experiment remains the broader comparison. The shared-index option preserves the former index-reuse use case without retaining another traversal implementation.

## Fixed-species comparison with DynaDup

We compared three event counts with the released DynaDup 2.3.2 fixed-species scorer (`-st`). We checked duplications, losses on the restricted species tree (`std` in this release), and losses from the species root (`bd`). Four small families gave 18 separately rooted trees. Curupixá matched the three counts at every supplied root and reproduced the complete multiset for each unrooted family. The large cases below have several gene copies per represented species, missing species within the family subtree and two successive speciations above it. Both programs returned the following counts.

| Gene copies | Shape | Duplications | Restricted losses | Species-root losses |
| ---: | --- | ---: | ---: | ---: |
| 50 | Random | 27 | 126 | 164 |
| 50 | Caterpillar | 46 | 343 | 603 |
| 500 | Random | 285 | 3,535 | 4,159 |
| 500 | Caterpillar | 495 | 31,577 | 57,611 |

DynaDup accepts rooted gene inputs. For the small unrooted comparisons the Python driver suppresses the storage root, inserts a root on each gene edge and scores each orientation separately. The DynaDup release uses gene-tip names when restricting the species tree in its fixed-tree reporter. We gave one copy per represented species its species name, appended unique suffixes to additional copies, and supplied the suffix-removal mapping. For the illustrative species tree `(X,((A,Y),B))` and gene `(A,B)`, the release reports zero restricted losses and two species-root losses. The public source on GitHub has the restriction call commented out. The [release archive](https://github.com/smirarab/DynaDup/blob/60312b1dd1648e34081ff285283ff618b1b50627/DynaDup.2.3.2.zip) fixes which executable to compare. The SHA-256 of `mgd.2.3.2.jar` is `1f5e70bbc4ce1f7c4d6024d500cb083a1cf3b23433def55d4e5164a89ca88431`. The C regression additionally compares individual root mappings and lineage counts with independently rerooted trees and explicit species-edge walks.

### Cost of selecting and reconstructing a root

Median single-process CPU times in microseconds for 500-copy families follow. Each “selected counts” measurement includes the search under species-root losses and one query for all event counts at the loss-minimising root. “All scores” retains one record per evaluated root under full-species extra lineages. “Selected details” includes search, reconstruction, allocation and release of all per-node and per-branch arrays.

| Shape | Gene root | Selected counts | Full-lineage optimum | All scores | Selected details |
| --- | --- | ---: | ---: | ---: | ---: |
| Random | Supplied | 45.5 | 50.6 | 52.4 | 59.0 |
| Random | All 997 edges | 84.8 | 85.7 | 83.8 | 83.7 |
| Caterpillar | Supplied | 35.5 | 40.7 | 36.4 | 40.9 |
| Caterpillar | All 997 edges | 69.6 | 71.7 | 82.4 | 93.4 |

At 500 copies, retaining only optima used 104,236 workspace bytes for unrooted inputs. The full vector used 136,140 bytes. The difference is exactly 997 score records of 32 bytes each. Both calls compare every edge. Runtime varied between repetitions and neither order held across all shapes. The one-off detailed API on a rooted 500-copy caterpillar fell from 403 to 227 µs relative to commit `cd362dd` after replacing repeated species path walks. On the random rooted family it took 84 µs versus 81 µs previously. For the existing optimum-only API on 500-copy unrooted families, the random case took 82 µs versus 87 µs previously and the caterpillar took 75 µs versus 67 µs. These are measurements of one family per shape and size.

[Raw CPU and wall times](dynadup-results.csv) include five runs per case on a single pinned logical CPU (AMD EPYC 9V74, Linux x86-64, GCC 14.2, Release shared libraries). The driver uses 2,000 repeated native calls per run at 50 copies and 200 at 500, after one warm-up. Input parsing and immutable species preparation take place before timing. The workspace column counts retained workspace bytes only. The Java measurements use OpenJDK 21 and 32 copies of the same rooted input per process. They include JVM startup, parsing, mapping and console output. Those rows measure end-to-end wall time per input family.

### Replay

Build and install the shared library, then compile the [C consumer](dynadup_comparison.c) against the installed package. Set `PKG_CONFIG_PATH` and the dynamic library search path to that installation. Extract the DynaDup archive with its sibling JARs. The [driver](compare_dynadup.py) generates the same trees and copy maps from a fixed seed.

```sh
cc -O3 -std=c17 tools/benchmarks/reconciliation-alternatives/dynadup_comparison.c \
  $(pkg-config --cflags --libs curupixa-gene-species) -o /tmp/dli-current
python3 tools/benchmarks/reconciliation-alternatives/compare_dynadup.py \
  /tmp/dli-current /path/to/DynaDup/mgd.2.3.2.jar /tmp/dynadup-results.csv
```

To include the published baseline, compile the same C file with `-DDLI_PARENT` against a separate installation of commit `cd362dd`. Give each executable its own installation's shared-library search path (for example through a linker RPATH), then pass `--parent /path/to/baseline-executable` to the driver.
