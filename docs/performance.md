# Parallelism and vectorisation

[Development and migration](developer.md) · [Using batches](parallelism.md) · [Random stream timings](generators.md#measuring-streams) · [Compression measurements](files.md#codec-workers-and-memory)

This appendix compares three ways to reduce the cost of repeated calculations. First, prepare the parts shared by all comparisons once. Next, divide independent comparisons among processor cores. Within each comparison, the compiler can sometimes apply one instruction to several values at once (vectorisation). The timings separate these effects where possible.

## Scheduling small jobs

For example, to estimate subtree prune and regraft distance (dSPR) from one tree to many others, index the reference tree once. This saves work even with a single worker. Splitting the comparisons among workers helps when the savings exceed the costs of dispatch, synchronisation and additional memory traffic. Each worker computes one distance at a time, including the assignment and reduction of shared pairs of sibling tips (cherries).

A block is a group of consecutive jobs assigned to one worker. With `block_size = 0`, most batches use a target amount of work $B$ and a cheap estimate $u$ of the size of one job. The block length is $g=\max(1,\lfloor B/\max(1,u)\rfloor)$. The estimates distinguish short jobs from long ones without scanning or timing the inputs during setup.

| Batch | Target $B$ | Units $u$ per job |
| --- | ---: | --- |
| DNA | 16,384 | Sites per row |
| Robinson–Foulds (RF) distance and branch score with a prepared reference | 1,024 | Taxa in the reference |
| Gene duplication, loss and incomplete lineage sorting | 512 | Nodes in the first gene tree |
| k-means++ starts and determinantal draws | 256 | Rows in the input |
| dSPR, likelihood, parsimony and generic callbacks | 1 | One item |

For $m>0$ jobs and a positive thread budget $t$, the scheduler allows up to $\min(t,\max(1,\lfloor m/g\rfloor))$ workers. It runs one block on the caller when only one worker is needed. Otherwise, OpenMP distributes contiguous blocks dynamically, including a possible final partial block. The parallel region uses at most the available processor count reported by the runtime. Dynamic adjustment, thread limits, nesting and serial builds can lower that further. The upper bound on the number of workspaces from `crpx_batch_workers()` uses one item per block for a zero block size, so it also covers methods that group many items.

A first gene family with unusually few tips, early stopping in DNA comparisons, uneven tree distances and different processor speeds can all change the best block size. The defaults are conservative estimates. Set `block_size = 1` to distribute expensive items independently, or raise the size to group many cheap jobs. When an application already distributes these jobs across threads, set `threads = 1` inside each job.

### Timings

The [batch measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/batches.tsv) give elapsed microseconds per whole batch. Each row below shows the median of seven timing blocks. The scalar column gives the time for a loop of individual calls. The remaining columns give times at three requested thread limits with the default block size. The full file also contains an eight-thread request and explicit single-item blocks. The host exposed five logical CPUs with a four-CPU time quota. An eight-thread request could therefore use at most five workers.

| Work per batch | Scalar loop (µs) | Budget 1 (µs) | Budget 2 (µs) | Budget 4 (µs) |
| --- | ---: | ---: | ---: | ---: |
| 32 dSPR pairs, 50 tips | 1,706 | 1,049 | 635 | 430 |
| 32 dSPR pairs, 100 tips | 5,391 | 3,690 | 2,007 | 1,228 |
| 8 dSPR pairs, 500 tips | 23,013 | 19,998 | 15,292 | 9,162 |
| 128 RF pairs, 500 tips | 1,419 | 1,389 | 757 | 716 |
| 128 rooted families, 500 tips | 3,456 | 3,577 | 1,885 | 1,374 |
| 128 unrooted families, 500 tips | 10,328 | 9,360 | 4,339 | 2,702 |
| 16 log likelihoods, 500 tips | 18,085 | 18,312 | 9,864 | 6,048 |
| 16 parsimony scores, 500 tips | 2,897 | 2,836 | 1,616 | 1,031 |
| 256 DNA rows, 4,096 sites | 1,928 | 1,776 | 894 | 818 |
| 16 k-means++ starts, 512 rows | 7,866 | 7,800 | 5,688 | 4,679 |
| 128 determinantal draws, 512 rows | 3,644 | 3,872 | 2,094 | 1,212 |

For eight 50-tip RF comparisons a four-thread budget took 8.8 µs with automatic grouping and 40.3 µs with forced single-item blocks. Four rooted 50-tip families took 9.9 and 49.1 µs respectively. With four 500-tip families, the default already distributes individual jobs. The serial batch took 111.5 µs and the four-thread budget took 91.5 µs. Variation between repeated timings of the same settings in the full file shows why small differences need a local check.

In `host_dna` the host distributed 256 rows among four OpenMP iterations. Requesting one or four threads inside each iteration took 835 or 830 µs respectively. Inner calls used the calling thread in both cases. The [execution tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_execution.c) check nested worker slots with two active levels allowed.

### Memory and reuse

When estimating 32 dSPR distances between trees with 100 tips each, indexing the reference labels and extracting the reference splits once reduced library allocation calls from 36,608 to 17,473 and cumulative requests from 2.94 to 1.28 MB. Curupixá still allocates temporary storage to extract the splits of each query tree and to compute the distance. The [tree appendix](tree-algorithms.md) covers the cost of more distant pairs.

For 128 draws of eight rows from a set of 512 using [determinantal sampling](diversity.md#determinants-and-sampling), the serial loop made 128 allocations totalling 4,726,784 bytes. A four-thread batch made one allocation of 147,712 bytes, four times the scratch required to perform a single draw. Reserving temporary storage per worker can raise peak memory even when the total number of bytes requested falls. When computing a batch of likelihoods, Curupixá returns only totals. It can therefore reuse storage for intermediate likelihoods after each site pattern. Retained capacity in reused workspaces can reflect an earlier, larger calculation.

### Reproducing the batch measurements

The [driver](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/batches.c) uses deterministic inputs. Each tree size has one random binary reference and six queries with exchanged tip labels. For reconciliation, the driver assigns two gene copies to each represented species. It first scores rooted gene trees, then searches over root placements on unrooted gene trees. Character models use eight patterns, four states and branch lengths of 0.125. The numerical experiments use 12 features, eight centres or eight selected rows. The DNA experiment uses eight symbols including ambiguities and gaps.

Preparation precedes timing. One warm-up call determines the repetitions per block. `CLOCK_MONOTONIC` measures each block, including batch setup, dispatch, completion and disposal of cluster results. The driver checks an output statistic for every item against its scalar value. Separate tests compare complete sampled indices, partitions and individual fields. In an extra untimed call, GNU linker wrappers count requests to `malloc`, `calloc` and `realloc` from linked objects. They exclude internal allocations by shared runtimes. The counts describe warmed workspaces. Interpret the timings in light of the shared host, the small set of repeated queries and the use of related trees for dSPR.

Run from a checkout with GCC and GNU ld. The recorded Linux run used GCC 14.2, an AMD EPYC 9V74 and a passive wait policy. The environment settings apply to the benchmark process only.

```bash
b=build/batches
CC=gcc cmake -S . -B "$b" -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_ENABLE_OPENMP=ON
cmake --build "$b" --target curupixa_gene_species
gcc -O3 -std=c17 -fopenmp -Iinclude -I"$b/include/curupixa/global" \
  tests/benchmarks/batches.c -L"$b" -lcurupixa_gene_species -lcurupixa_phylogenetics \
  -lcurupixa_runtime -lcurupixa_core -lm \
  -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc -o "$b/batches"
OMP_WAIT_POLICY=PASSIVE OMP_MAX_ACTIVE_LEVELS=2 "$b/batches" > "$b/batches.tsv"
```

### Concurrency checks

[Thread ownership](developer.md#repeated-evaluations-and-ownership) summarises the sharing rules and stress cases. The serial and OpenMP test suites also ran with ThreadSanitizer. The OpenMP run used Clang 19, LLVM libomp and [Archer](https://github.com/llvm/llvm-project/tree/main/openmp/tools/archer) to describe OpenMP synchronisation to ThreadSanitizer. The option `ignore_noninstrumented_modules=1` limits reports from dependencies built without ThreadSanitizer instrumentation. These checks cover the executed paths. Applications must also check their callbacks, dependencies and shared object lifetimes.

```sh
# Set ARCHER to the installed libarcher.so matching the LLVM runtime.
CC=clang cmake -S . -B build/races -DCURUPIXA_ENABLE_OPENMP=ON \
  -DCMAKE_C_FLAGS="-O1 -g -fsanitize=thread -fno-omit-frame-pointer"
cmake --build build/races
(cd build/races && OMP_TOOL_LIBRARIES="$ARCHER" TSAN_OPTIONS=ignore_noninstrumented_modules=1 \
  ctest --output-on-failure)
```

## Compiler experiments

For DNA comparison the largest consistent gain in portable builds came from looking up ambiguity codes in a table and accumulating integer counts. Each code represents a set of possible bases under the convention of the International Union of Pure and Applied Chemistry (IUPAC). On 4,096 mixed sites, the time per `crpx_dna_compare()` call fell from 23.8 to 10.5 µs with GCC and from 32.4 to 12.5 µs with Clang. When a cutoff applies, the function must still report counts for the exact prefix ending at the first difference beyond the threshold.

The [driver](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/vectorisation.c) compares the same public calls at `cda8ab8` and after the change (`table` in the [measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/vectorisation.tsv)). Each cell gives median CPU time per call before → after. The bit set columns use nanoseconds and the others use microseconds.

The AVX2/FMA builds enable 256-bit vector instructions and fused multiply-add operations. LTO denotes link-time optimisation. ACGT and Mixed compare complete DNA rows. Cutoff 8 stops after the ninth difference. The two exclusive OR (XOR) columns count differences between bit sets of the indicated lengths. Facility measures the [facility location calculation](diversity.md#coverage-and-representation).

| Library build | ACGT | Mixed | Cutoff 8 | XOR 500 (ns) | XOR 32,768 (ns) | k-means | Facility |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GCC 14.2 | 22.7 → 10.6 | 23.8 → 10.5 | 0.63 → 0.46 | 15.2 → 15.8 | 667 → 596 | 224 → 223 | 1555 → 1443 |
| GCC + AVX2/FMA | 34.5 → 10.6 | 35.3 → 10.4 | 0.95 → 0.49 | 9.7 → 9.7 | 370 → 369 | 171 → 174 | 1627 → 1638 |
| GCC + LTO | 18.2 → 7.9 | 19.2 → 9.6 | 0.49 → 0.45 | 14.1 → 16.0 | 654 → 601 | 218 → 193 | 1616 → 1715 |
| Clang 19.1.7 | 31.1 → 12.4 | 32.4 → 12.5 | 0.79 → 0.40 | 11.9 → 11.9 | 406 → 419 | 231 → 233 | 1737 → 1629 |
| Clang + AVX2/FMA | 35.6 → 3.6 | 36.1 → 3.6 | 0.72 → 0.38 | 7.5 → 10.3 | 150 → 152 | 231 → 239 | 1730 → 1631 |

Clang vectorised the full integer comparison four sites at a time with AVX2. GCC showed little further gain from those flags on DNA. Both compilers accelerated long `crpx_bipartition_xor_count()` calls with the same flags. GCC used scalar `POPCNT` instructions to count set bits and Clang used vector byte shuffles. The compiler flags change several instructions at once. Clustering and facility selection showed no consistent advantage across compilers. Only enable AVX2/FMA when every deployment CPU supports both.

### Workloads and checks

- DNA cycled through 64 rows against a repeating ACGT reference, with substitution probability 1/16. Mixed rows replace every nineteenth site with one of `RYN-?Ua`. Independent masks check compatibility counts with gaps skipped, including the prefix through difference nine for cutoff eight.
- XOR cycled through 64 random pairs at each bit length and checked every result against individual bit comparisons.
- The `crpx_kmeans_fit()` test used 512 points in 32 dimensions, eight separated groups and eight fixed initial rows. The driver checked all labels and the within-group sum of squares to relative tolerance 10⁻¹².
- The `crpx_facility_select()` test used full greedy selection of eight rows from a 256 × 256 similarity matrix. The driver checked each choice and cumulative score by scoring the subset again.

All ten builds produced identical checksums on these cases. Input generation preceded timing. Calls included assertions, allocation and disposal. The linked objects requested 10,384 bytes in five allocations per k-means call, 4,096 in two per facility call and zero for DNA and XOR. Linker wrappers count `malloc` and `calloc` requests. Peak resident memory depends on the allocator and input storage.

The ordinary Linux static tests also use GNU linker wrappers to measure allocations and count calls to validation and mapping functions. Link-time optimisation can inline these calls before the linker sees them. The CMake test build therefore applies those wrappers only when interprocedural optimisation is disabled. Run both configurations to check the call counts and the optimised numerical results.

### Reproduction

On a shared Linux AMD EPYC 9V74, each process ran on one pinned CPU. The driver measured five blocks with `clock()` and recorded minimum, median and maximum time per call. The table takes the median of three process medians, varying build order between runs. The unchanged workloads illustrate timing variability, especially on short inputs. These data describe serial calls on one host.

Run from the current checkout with Bash and GNU ld. Set `src` to a separate checkout of `cda8ab8` for the baseline. Use a fresh build directory per combination. Compile the driver separately with GCC so that even a build with LTO measures calls through the public interface.

```bash
src=.  # or a checkout of cda8ab8
b=build/compiler-gcc
CC=gcc cmake -S "$src" -B "$b" -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_ENABLE_OPENMP=OFF
cmake --build "$b" --target curupixa_phylogenetics
gcc -O3 -std=c17 -I"$src/include" -I"$b/include/curupixa/global" \
  -c tests/benchmarks/vectorisation.c -o "$b/driver.o"
gcc -O3 "$b/driver.o" "$b"/libcurupixa_{phylogenetics,runtime,core}.a \
  -lm -Wl,--wrap=malloc,--wrap=calloc -o "$b/driver"
# Pick a CPU available to the process. Supply the four leading TSV fields.
taskset -c 3 "$b/driver" $'1\ttable\tgcc14\tportable'
```

For Clang, configure with `CC=clang`. The AVX2/FMA runs added `-DCMAKE_C_FLAGS="-mavx2 -mfma"` to configuration. The separate GCC LTO runs added `-DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON` and `-flto` to the final link. To inspect vectorised loops, add `-fopt-info-vec-optimized` (GCC) or `-Rpass=loop-vectorize` (Clang) to the compiler flags.
