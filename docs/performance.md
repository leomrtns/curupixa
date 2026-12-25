# Parallelism and vectorisation

[Development and migration](developer.md) · [Using batches](parallelism.md) · [Random stream timings](generators.md#measuring-streams) · [Compression measurements](files.md#codec-workers-and-memory)

## Scheduling small jobs

For a repeated comparison there are two separate decisions. Preparing the common input once reduces the work per item, even in a serial batch. Dividing the items among workers helps when each worker saves enough time to cover dispatch, synchronisation and additional memory traffic. The dSPR results below illustrate both effects. All individual dSPR evaluations run serially, including the assignment and cherry reduction steps.

With `block_size = 0`, most batches use a target amount of work $B$ and a cheap estimate $u$ of the size of one job. The block length is $g=\max(1,\lfloor B/\max(1,u)\rfloor)$. The estimates distinguish short jobs from long ones without scanning or timing the inputs during setup.

| Batch | Target $B$ | Units $u$ per job |
| --- | ---: | --- |
| DNA | 16,384 | Sites per row |
| Prepared RF and branch score | 1,024 | Taxa in the reference |
| DL and ILS | 512 | Nodes in the first gene tree |
| k-means++ starts and determinantal draws | 256 | Rows in the input |
| dSPR, likelihood, parsimony and generic callbacks | 1 | One item |

For $m>0$ jobs and a positive thread budget $t$, the scheduler allows up to $\min(t,\max(1,\lfloor m/g\rfloor))$ workers. It runs one block on the caller when only one worker is needed. Otherwise, OpenMP distributes contiguous blocks dynamically, including a possible final partial block. The parallel region uses at most the available processor count reported by the runtime. Dynamic adjustment, thread limits, nesting and serial builds can lower that further. The scratch bound from `crpx_batch_workers()` uses one item per block for a zero block size, so it also covers methods that group many items.

A short first family, early DNA cutoffs, skewed tree distances and different CPU speeds can all change the best block size. The defaults are conservative estimates. Set `block_size = 1` to distribute expensive items independently, or raise the size to group many cheap jobs. Keep a single outer layer of parallelism.

### Timings

The [batch measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/batches.tsv) give elapsed microseconds per whole batch. Each row below shows the median of seven timing blocks. The scalar column repeats the ordinary API in a loop. The remaining columns request a thread budget with the default block size. The full file also contains an eight-thread request and explicit single-item blocks. The host exposed five logical CPUs with a four-CPU time quota. An eight-thread request could therefore use at most five workers.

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

For 32 dSPR comparisons at 100 tips, indexing the reference labels and extracting the reference splits once reduced library allocation calls from 36,608 to 17,473 and cumulative requests from 2.94 to 1.28 MB. Query split extraction and the distance algorithm still allocate temporary storage. The [tree appendix](tree-algorithms.md) covers the cost of more distant pairs.

For 128 draws of eight rows from 512, the serial loop made 128 allocations totalling 4,726,784 bytes. A four-thread batch made one allocation of 147,712 bytes, four times the scratch required to perform a single draw. Per-worker scratch can raise peak memory even when total allocation traffic falls. The likelihood batch reuses the partials of one pattern at a time because the output contains only totals. Retained capacity in reused workspaces can reflect an earlier, larger calculation.

### Reproducing the batch measurements

The [driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/batches.c) uses deterministic inputs. Each tree size has one random binary reference and six queries with exchanged tip labels. The reconciliation maps assign two gene copies to each represented species, first scoring rooted trees and then searching the unrooted trees. Character models use eight patterns, four states and branch lengths of 0.125. The numerical experiments use 12 features, eight centres or eight selected rows. The DNA experiment uses eight symbols including ambiguities and gaps.

Preparation precedes timing. One warm-up call determines the repetitions per block. `CLOCK_MONOTONIC` measures each block, including batch setup, dispatch, completion and disposal of cluster results. The driver checks an output statistic for every item against its scalar value. Separate tests compare complete sampled indices, partitions and individual fields. In an extra untimed call, GNU linker wrappers count requests to `malloc`, `calloc` and `realloc` from linked objects. They exclude internal allocations by shared runtimes. The counts describe warmed workspaces. Shared-host contention, cache reuse across the small query pool and the absence of unrelated dSPR pairs limit extrapolation.

Run from a checkout with GCC and GNU ld. The recorded Linux run used GCC 14.2, an AMD EPYC 9V74 and a passive wait policy. The environment settings apply to the benchmark process only.

```bash
b=build/batches
CC=gcc cmake -S . -B "$b" -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_ENABLE_OPENMP=ON
cmake --build "$b" --target curupixa_gene_species
gcc -O3 -std=c17 -fopenmp -Iinclude -I"$b/include/curupixa/global" \
  benchmarks/batches.c -L"$b" -lcurupixa_gene_species -lcurupixa_phylogenetics \
  -lcurupixa_runtime -lcurupixa_core -lm \
  -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc -o "$b/batches"
OMP_WAIT_POLICY=PASSIVE OMP_MAX_ACTIVE_LEVELS=2 "$b/batches" > "$b/batches.tsv"
```

### Concurrency checks

[Thread ownership](developer.md#repeated-evaluations-and-ownership) summarises the sharing rules and stress cases. The serial and OpenMP test suites also ran with ThreadSanitizer. The OpenMP run used Clang 19, LLVM libomp and [Archer](https://github.com/llvm/llvm-project/tree/main/openmp/tools/archer) to describe OpenMP synchronisation to ThreadSanitizer. The runtime option below limits reports from uninstrumented dependencies. These checks cover the executed paths. Applications must also check their callbacks, dependencies and shared object lifetimes.

```sh
# Set ARCHER to the installed libarcher.so matching the LLVM runtime.
CC=clang cmake -S . -B build/races -DCURUPIXA_ENABLE_OPENMP=ON \
  -DCMAKE_C_FLAGS="-O1 -g -fsanitize=thread -fno-omit-frame-pointer"
cmake --build build/races
OMP_TOOL_LIBRARIES="$ARCHER" TSAN_OPTIONS=ignore_noninstrumented_modules=1 \
  ctest --test-dir build/races --output-on-failure
```

## Compiler experiments

For a portable build, the change with the largest consistent benefit was decoding IUPAC symbols by table lookup and accumulating integer counts for full DNA comparisons. On 4,096 mixed sites, `crpx_dna_compare` took 23.8 → 10.5 µs with GCC and 32.4 → 12.5 µs with Clang. A finite threshold still requires the exact prefix ending at the first excess difference.

The [driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/vectorisation.c) compares the same public calls at `cda8ab8` and after the change (`table` in the [measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/vectorisation.tsv)). Each cell gives median CPU time per call before → after. All columns use microseconds except the two XOR columns, which use nanoseconds.

| Library build | ACGT | Mixed | Cutoff 8 | XOR 500 (ns) | XOR 32,768 (ns) | k-means | Facility |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GCC 14.2 | 22.7 → 10.6 | 23.8 → 10.5 | 0.63 → 0.46 | 15.2 → 15.8 | 667 → 596 | 224 → 223 | 1555 → 1443 |
| GCC + AVX2/FMA | 34.5 → 10.6 | 35.3 → 10.4 | 0.95 → 0.49 | 9.7 → 9.7 | 370 → 369 | 171 → 174 | 1627 → 1638 |
| GCC + LTO | 18.2 → 7.9 | 19.2 → 9.6 | 0.49 → 0.45 | 14.1 → 16.0 | 654 → 601 | 218 → 193 | 1616 → 1715 |
| Clang 19.1.7 | 31.1 → 12.4 | 32.4 → 12.5 | 0.79 → 0.40 | 11.9 → 11.9 | 406 → 419 | 231 → 233 | 1737 → 1629 |
| Clang + AVX2/FMA | 35.6 → 3.6 | 36.1 → 3.6 | 0.72 → 0.38 | 7.5 → 10.3 | 150 → 152 | 231 → 239 | 1730 → 1631 |

Clang vectorised the full integer comparison four sites at a time with AVX2. GCC showed little further gain from those flags on DNA. Both compilers accelerated long `crpx_bipartition_xor_count` calls with the same flags. GCC used scalar `POPCNT` instructions and Clang used vector byte shuffles. The compiler flags change several instructions at once. Clustering and facility selection showed no consistent advantage across compilers. Only enable AVX2/FMA when every deployment CPU supports both.

### Workloads and checks

- DNA cycled through 64 rows against a repeating ACGT reference, with substitution probability 1/16. Mixed rows replace every nineteenth site with one of `RYN-?Ua`. Independent masks check compatibility counts with gaps skipped, including the prefix through difference nine for cutoff eight.
- XOR cycled through 64 random pairs at each bit length and checked every result against individual bit comparisons.
- `crpx_kmeans_run` used 512 points in 32 dimensions, eight separated groups and eight fixed initial rows. It checked all labels and the within-group sum of squares to relative tolerance 10⁻¹².
- `crpx_facility_select` used full greedy selection of eight rows from a 256 × 256 similarity matrix. Direct rescoring verified every choice and cumulative objective.

All ten builds produced identical checksums on these cases. Input generation preceded timing. Calls included assertions, allocation and disposal. The linked objects requested 10,384 bytes in five allocations per k-means call, 4,096 in two per facility call and zero for DNA and XOR. Linker wrappers count `malloc` and `calloc` requests. Peak resident memory depends on the allocator and input storage.

The ordinary Linux static tests also use GNU linker wrappers to measure allocations and count calls to validation and mapping functions. Link-time optimisation can inline these calls before the linker sees them. The CMake test build therefore applies those wrappers only when interprocedural optimisation is disabled. Run both configurations to check the call counts and the optimised numerical results.

### Reproduction

On a shared Linux AMD EPYC 9V74, each process ran on one pinned CPU. The driver measured five blocks with `clock()` and recorded minimum, median and maximum time per call. The table takes the median of three process medians, varying build order between runs. The unchanged workloads illustrate timing variability, especially on short inputs. These data describe serial calls on one host.

Run from the current checkout with Bash and GNU ld. Set `src` to a separate checkout of `cda8ab8` for the baseline. Use a fresh build directory per combination. Compile the driver separately with GCC to keep the same call boundary even with link-time optimisation (LTO).

```bash
src=.  # or a checkout of cda8ab8
b=build/compiler-gcc
CC=gcc cmake -S "$src" -B "$b" -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=OFF -DCURUPIXA_ENABLE_OPENMP=OFF
cmake --build "$b" --target curupixa_phylogenetics
gcc -O3 -std=c17 -I"$src/include" -I"$b/include/curupixa/global" \
  -c benchmarks/vectorisation.c -o "$b/driver.o"
gcc -O3 "$b/driver.o" "$b"/libcurupixa_{phylogenetics,runtime,core}.a \
  -lm -Wl,--wrap=malloc,--wrap=calloc -o "$b/driver"
# Pick a CPU available to the process. Supply the four leading TSV fields.
taskset -c 3 "$b/driver" $'1\ttable\tgcc14\tportable'
```

For Clang, configure with `CC=clang`. The AVX2/FMA runs added `-DCMAKE_C_FLAGS="-mavx2 -mfma"` to configuration. The separate GCC LTO runs added `-DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON` and `-flto` to the final link. To inspect vectorised loops, add `-fopt-info-vec-optimized` (GCC) or `-Rpass=loop-vectorize` (Clang) to the compiler flags.
