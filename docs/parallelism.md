# Batches and threads

[Core](core.md) · Include [`<curupixa/core.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) and link `curupixa::core`. [execution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/execution.h) declares the shared scheduling interface.

A batch groups independent calls to the same calculation, such as comparing one reference tree with many other trees. Use a single call for one comparison. A serial batch can already save time by preparing a common reference once. Set `threads` in `crpx_execution_options` to the maximum number of threads available to this call, including the caller. Pass `NULL` for the options or set `threads` to zero or one for serial execution.

## Available batches

| Repeated calculation | Entry points and component guide | Reusable input or storage |
| --- | --- | --- |
| Repeated initialisations of k-means++ | [`crpx_kmeans_fit_batch()`](graphs.md#centroids-and-exemplars) | One feature matrix |
| Determinantal sampling | [`crpx_kdpp_sample_batch()`](diversity.md#determinants-and-sampling) | One fitted model |
| DNA comparisons with ambiguity codes | [`crpx_dna_compare_batch()`](sequences.md#iupac-comparison-and-translation) | One reference row |
| Tree distances | [`crpx_tree_comparison_compute_split_distances_batch()` and `crpx_tree_spr_distance_batch()`](distances.md#one-reference-and-many-trees) | Prepared comparisons or one workspace per worker for subtree prune and regraft distances |
| Discrete characters | [`crpx_character_analysis_evaluate_likelihood_batch()` and `crpx_character_analysis_score_parsimony_batch()`](characters.md#one-analysis-workspace-per-worker) | Shared observations and one analysis workspace per worker |
| Duplication, loss and incomplete lineage sorting | [`crpx_dli_reconcile_batch()`](reconciliation.md#several-gene-families) | One prepared species tree and one workspace per worker |

For other calculations, pass your own C function to `crpx_batch_run()`. It runs once for each input index. Keep shared inputs unchanged and write to separate output elements. Keep the arrays alive until the batch returns, when all calls have finished.

If the function needs temporary storage, allocate `crpx_batch_workers(count, &options)` separate workspaces and select one by the `worker` argument. This is an upper bound, so you can reserve once for the largest batch and reuse the slots. The legacy `CRPX_THREAD_NUM` macro can be zero for every worker when the client was compiled without OpenMP. Use `worker` for workspaces and `item` for results.

## Example with reproducible resampling

The following C17 program estimates the mean of eight observations in 4,096 bootstrap samples. Each sample draws eight row indices with replacement. A task owns its random stream and writes one result. Reordering the jobs preserves each sample because its stream ID comes from the sample index.

```c
#include <curupixa/core.h>
#include <stdio.h>

enum { observations = 8, replicates = 4096 };

typedef struct {
  double values[observations];
  double means[replicates];
} experiment;

static crpx_status
resample (void *data, size_t item, unsigned worker)
{
  experiment *samples = data;
  (void)worker;  /* Local arrays are small enough for the stack. */
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 1701, item);

  /* Draw indices in [0, observations). Propagate any failure to the batch. */
  uint64_t rows[observations];
  crpx_status s = crpx_rng_stream_fill_range (&stream, observations, observations, rows);
  if (s != CRPX_OK) return s;
  double sum = 0;
  for (size_t i = 0; i < observations; ++i) sum += samples->values[rows[i]];
  /* Each replicate writes to its own slot, even when the worker runs several jobs. */
  samples->means[item] = sum / observations;
  return CRPX_OK;
}

int main (void)
{
  experiment samples = {{3, 7, 2, 5, 6, 9, 8, 4}, {0}};
  /* Group 128 short jobs per block. Use up to four threads in an OpenMP build. */
  crpx_execution_options options = {crpx_openmp_enabled () ? 4u : 1u, 128};
  crpx_status s = crpx_batch_run (replicates, resample, &samples, &options, NULL);
  if (s != CRPX_OK) {
    fprintf (stderr, "%s\n", crpx_status_string (s));
    return 1;
  }
  /* Read the first sample after all writes have finished. */
  printf ("First bootstrap mean = %.3f\n", samples.means[0]);
  return 0;
}
```

Save as `resample.c`. For a [local installation](build-systems.md) run `cc -std=c17 resample.c $(pkg-config --cflags --libs --static curupixa-core) -o resample` and `./resample`. With this seed the first mean is `5.625` at one and four threads. The full set of means describes variation under sampling with replacement.

## Errors and diagnostics

An empty batch succeeds. A failure during setup leaves the output arrays untouched. Once execution starts, every item runs. If several fail, the batch returns the error of the one with the lowest input index. Supply an optional `crpx_status statuses[count]` to identify individual failures. Initialise it to an error value before the call if you intend to use successful outputs after a failure. For example, a k-means caller can initialise the result pointers to `NULL` and release every returned partition.

Each item starts with fresh thread-local error state. The caller's handlers receive the first failure and at most one task diagnostic after completion. The diagnostic has the highest severity, with ties resolved by input index and then emission order. The batch reports up to 255 message bytes at the batch call site. A warning about an unavailable backend is separate. Handlers obtained within a callback remain valid only during that call. Return a status to signal failure. Catch exceptions inside C++ or other language adapters before returning to C.

## Thread budgets

Enable [OpenMP at build time](build-systems.md#optional-parallel-execution). `crpx_openmp_enabled()` reports availability. A serial build accepts an explicit parallel request, warns through the diagnostic handler and runs serially. The OpenMP runtime may reuse threads between calls. Budget for one parallel region per eligible batch and keep the expensive, reusable workspaces in the caller.

A block is a group of consecutive items assigned to one worker. Set `block_size` to the number of items per block. Zero selects the default for the method, which is one item for `crpx_batch_run()`. Parallel execution requires at least two complete blocks. Each additional complete block allows another worker up to the thread limit. Workers also process the final partial block. Short rows or small families benefit from grouping. Use smaller blocks for highly variable costs. The [performance appendix](performance.md) gives the defaults and measured crossovers.

A nested batch runs on its calling thread. The same rule applies inside an active parallel region of the same OpenMP runtime. With another thread pool, Python executor or several Message Passing Interface (MPI) processes per node, divide the available cores in the application. Set `threads = 1` where the host already parallelises the work. [Codec threads](files.md#codec-workers-and-memory) have a separate budget per file. Keep MPI calls in the host application and give each rank a disjoint range of global job IDs. For k-means++ and determinantal sampling pass the first global ID of each range with a common seed. See [random streams](probability.md) for the sequence and reproducibility limits.
