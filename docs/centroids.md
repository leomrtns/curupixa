# Centroid clustering and vector quantisation

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. The declarations are in [centroids.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/centroids.h).

Clustering assigns similar rows to a group. Vector quantisation represents each row by the index of a centre, for example to replace a series of vectors with a sequence of symbols. Estimate the centres from the available data or supply a common set for several series. The indices have the same meaning across series only when the centres and their order agree.

| Question | Start here |
| --- | --- |
| How do I fit centres and assign new observations? | [Fitting and quantisation](#fitting-and-quantisation) · `crpx_centroids_fit()` and `crpx_centroids_assign()` |
| How do I update centres as data arrive? | [Batch and online updates](#batch-and-online-updates) · `crpx_centroid_stream_update()` |
| Can I improve the partition or obtain more even groups? | [Transfers and balancing](#transfers-and-balancing) · `crpx_centroids_refine()` and `balance_rate` |
| When does e-means save time? | [Measurements and references](#measurements-and-references) |

## Fitting and quantisation

Supply $n$ finite rows of $d$ doubles in row order and choose $1\leq k\leq n$ groups. For squared Euclidean loss, the objective is the sum of squared errors (SSE) between rows and their assigned centres. Scaling a column changes its contribution. Use the same preprocessing on new rows.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  /* Fit two centres on a small set of planar observations. */
  double x[] = {0,0, 0,2, 1,1, 8,8, 8,10, 9,9};
  crpx_rng_stream rng;
  crpx_rng_stream_init(&rng, 19, 0);
  crpx_centroid_options opt;
  crpx_centroid_options_init(&opt);  /* Five passes of e-means. */
  crpx_partition *fit = NULL, *refined = NULL;
  crpx_status s = crpx_centroids_fit(x, 6, 2, 2, NULL, &rng, &opt, NULL, &fit);

  /* Individual transfers also recompute the means for the final labels. */
  if (s == CRPX_OK)
    s = crpx_centroids_refine(x, 6, 2, 2, fit->labels, 20, &refined);
  if (s == CRPX_OK) {
    double query[] = {8,9}, loss;
    size_t label;
    s = crpx_centroids_assign(query, 1, 2, refined->centres, 2, opt.metric,
                               NULL, &label, &loss, NULL);
    if (s == CRPX_OK)
      printf("Centre %zu, squared error %.4f\n", label, loss);
  }
  crpx_partition_free(refined);
  crpx_partition_free(fit);
  return s == CRPX_OK ? 0 : 1;
}
```

The nearest refined centre is $(25/3,9)$. The query has squared error $1/9$. Labels are zero-based row indices in `centres`. The result also contains `sizes[k]`, `labels[n]`, `iterations` counting fitting passes and `cost` summing the chosen loss over all rows. A failed fit leaves its output pointer null. Use one initialised random stream per worker.

Pass `NULL` as `initial` for k-means++ or supply $k$ distinct starting row indices. With k-means++, draw the first row uniformly, then sample each new row in proportion to its loss to the nearest selected centre. The supplied [random stream](probability.md#random-streams-and-reproducibility) controls initialisation and batch shuffles. Compare several starts for difficult data. Different starts can lead to different local solutions.

### Directions and distances

Set `opt.metric = CRPX_CENTROID_SPHERICAL` to cluster directions, for instance when vector magnitude reflects exposure and relative composition is more useful. The loss between two nonzero vectors is
$$
L(x,c)=1-\frac{x^\top c}{\|x\|\|c\|}=\tfrac12\left\|\frac{x}{\|x\|}-\frac{c}{\|c\|}\right\|^2.
$$
The spherical calculation uses unit input rows. It retains the mean vector for updates and normalises the mean for assignment. If directions cancel exactly, every unit centre gives the same cost for that group and the previous direction is retained. Zero input vectors are invalid.

`crpx_centroids_assign()` accepts any positive number of rows, even fewer than $k$. Output labels are required. Supply optional arrays of per-row losses and a scalar total. Equal assignment costs favour the lower centre index. A full scan costs $O(nkd)$ time, with constant scratch in Euclidean mode or $O(kd)$ for spherical normalisation. Check the status before reading outputs. Invalid arguments and non-finite arithmetic return diagnostics. Keep inputs and writable arrays disjoint.

## Batch and online updates

Each method assigns a batch to the current centres before updating any centre. Choose `method` in `crpx_centroid_options` according to how long earlier assignments should affect the next estimate.

| Method | Observations used to estimate a centre |
| --- | --- |
| `CRPX_CENTROID_LLOYD` | All members assigned in the latest full pass |
| `CRPX_CENTROID_MINIBATCH` | All assignments since the start, including previous passes |
| `CRPX_CENTROID_EMEANS` | Recent batches have greater influence through exponential averaging |

For e-means let $n_j$ and $s_j$ be the number and vector sum of rows assigned to centre $j$ in this batch. With step $\alpha$, update the effective count $N_j$ and vector sum $S_j$ by
$$
N'_j=(1-\alpha)N_j+\alpha n_j,\qquad
S'_j=(1-\alpha)S_j+\alpha s_j.
$$
The updated mean is $S'_j/N'_j$. The implementation stores the mean and effective count. For an occupied cluster, the mean moves towards $s_j/n_j$ by a fraction $\alpha n_j/N'_j$ of their difference. For an absent cluster the count decays and the centre stays in place. Cumulative mini-batches add the ordinary counts and sums directly.

### Choosing the batch and step

Curupixá uses the empirical scaling laws from the [FAISS CPU implementation](https://github.com/facebookresearch/faiss/blob/e615395441379c3d014526a5c6fc4852aa68592c/contrib/e_means/base.py) as defaults. For $T$ passes, `batch_size=0` selects the nearest power of two on a log scale to
$$
B_* = C k^{-0.023788}n^{1.028066}T^{0.900220}.
$$
Use $C=0.00181075$ for $d\leq16$ or balanced fits and $C=0.014486$ otherwise. The smaller-batch rule caps $B$ at $\lfloor n/2\rfloor$ and the other rule uses the nearest power of two to $n/2$. All batches have at least one row. A positive `batch_size` overrides the rule up to $n$. Each pass through smaller batches shuffles the row indices without replacement and includes the final partial batch.

For e-means, `initial_step=0` uses $\alpha_0=1.1171\,k^{-0.5596}B^{0.9644}n^{-0.4310}T^{-0.1379}$ clipped to $[0.0001,1]$. A supplied step must lie in $(0,1]$. At batch $t$, numbered from zero over all $M=T\lceil n/B\rceil$ updates, the step is $\alpha_t=\alpha_0[0.55+0.45\cos(\pi t/M)]$. The initial effective count is $10^{-10}$ per seed. These empirical rules were fitted to large samples. On small samples check sensitivity to the batch size and random start.

The default `reassign=true` performs a final exact scan against the returned centres. With `false` the labels come from the last pass, during which the centres moved. Their cost is still evaluated against the final centres. Extra balancing passes always recompute assignments. Centroids from a batch fit can differ from the means of their final members. An unused centre retains its position. To obtain nonempty Euclidean groups use individual transfers or [ordinary k-means](graphs.md#centroids-and-exemplars), which redistributes high-residual rows when a group becomes empty.

Only ordinary full-pass Lloyd reports `converged=true` after assignments stop changing. The other methods run for a fixed budget. A pass costs $O(nkd)$ with $O(n+kd)$ storage. The spherical fit stores an additional $nd$ normalised coordinates. Use the streaming API below to avoid storing the entire sample.

### Processing a stream

A `crpx_centroid_stream` owns its starting centres, counts, means and scratch. The initial counts are zero. Each update returns optional labels for the incoming batch before the update. Pass zero for cumulative counts or a positive step for exponential averaging. The calling program chooses the order and step schedule.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double seed[] = {0,10}, first[] = {0,2,10}, next[] = {4,8};
  crpx_centroid_stream *stream = NULL;
  crpx_status s = crpx_centroid_stream_new(seed, 2, 1, CRPX_CENTROID_EUCLIDEAN,
                                           &stream);
  /* Each new batch halves the weight of all earlier batches. */
  if (s == CRPX_OK) s = crpx_centroid_stream_update(stream, first, 3, 0.5, NULL);
  if (s == CRPX_OK) s = crpx_centroid_stream_update(stream, next, 2, 0.5, NULL);
  double counts[2], sums[2];
  if (s == CRPX_OK) s = crpx_centroid_stream_statistics(stream, sums, counts);
  if (s == CRPX_OK) {
    const double *centres = crpx_centroid_stream_centres(stream);
    printf("First centre %.2f, effective count %.2f\n", centres[0], counts[0]);
  }
  crpx_centroid_stream_free(stream);
  return s == CRPX_OK ? 0 : 1;
}
```

The first group receives 0 and 2 in the first batch and 4 in the second. Its effective count is $0.5(0.5\times2)+0.5=1$ and its mean becomes 2.5. A cumulative update would give a count of 3 and mean of 2. `crpx_centroid_stream_statistics()` copies counts, vector sums or both. Divide each sum by its positive effective count to recover the corresponding weighted mean. Spherical sums use unit input vectors. The centre pointer is borrowed until the next update or release. A failed update preserves the previous state. Each worker owns its stream. Construction needs $O(kd)$ storage. Processing $B$ rows takes $O(Bkd)$ time without allocation.

## Transfers and balancing

A transfer improves the squared-error objective by moving an individual between groups. Balancing aims to reduce differences in group sizes, which may increase squared error. Choose the objective appropriate to the application.

### Individual transfers

`crpx_centroids_refine()` accepts Euclidean rows and any starting labels in $[0,k)$. It recalculates the means and fills any empty groups by moving high-residual rows from groups with at least two members. It then considers one row at a time. Moving $x$ from group $A$ to $B$ changes SSE by
$$
\Delta=\frac{n_B}{n_B+1}\|x-c_B\|^2-\frac{n_A}{n_A-1}\|x-c_A\|^2.
$$
The two factors account for the displacement of the means after transfer. Keep singletons in place. Otherwise choose the destination with the greatest decrease beyond round-off and update both means immediately. Each pass costs $O(nkd)$ with $O(n+kd)$ space including the returned partition. A pass with no accepted move sets `converged`. This is a local optimum under individual transfers. Curupixá uses a full scan of possible destinations, a simpler search than the two transfer stages of Hartigan and Wong.

For example, the groups $\{0,1,2,3\}$ and $\{4,6\}$ have means 1.5 and 5. Each point is closest to its own group mean. Moving 3 to the second group reduces SSE from 7 to $20/3$. This is why transfers can improve a converged Lloyd fit.

### Approximately equal sizes

Set `balance_rate` to a positive value, for example 0.1, to encourage groups of size $n/k$. Supply `prices[k]` to `crpx_centroids_fit()` and reuse it in `crpx_centroids_assign()` to keep the same allocation rule for queries. A row goes to the centre minimising $L(x,c_j)+p_j$. The reported loss always excludes the price $p_j$.

For fixed centres the equal-size assignment problem has the dual objective
$$
D(p)=\sum_i\min_j\left\{L(x_i,c_j)+p_j\right\}-(n/k)\sum_j p_j.
$$
Its ascent direction is the excess group size. In a batch of $b$ rows raise the price of group $j$ by $\eta V(n_j-b/k)/(n/k)$, with $\eta$ equal to `balance_rate`. Here $V$ is the mean squared distance from the overall mean, or half this quantity for unit rows on the sphere. Scaling by $V$ gives the adjustment units of loss.

This implementation uses the dual idea of balanced e-means with a simpler step rule. After fitting, keep the centres fixed for `balance_passes` additional updates, five by default. Each uses the full sample with the rate divided by the square root of the update number, starting at one. Keep the prices with minimum squared deviations from equal group sizes, breaking ties by lower unpriced cost. No strict quotas apply. Identical rows always receive the same assignment and a new sample can have different frequencies. Inspect `sizes` before using the partition for workload allocation.

## Measurements and references

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/centroids.c) uses one overlapping Gaussian mixture at each size. The first source supplies $\lfloor n/3\rfloor$ rows and the others share the rest. Source $j$ has mean 2.5 along coordinate $j$ and zero elsewhere, with unit independent Gaussian noise. The code uses SplitMix64 with seed $19+n$ for the observations. Each comparison starts at the same k-means++ rows, with seed 7126 and stream identifiers 0 to 6.

Each cell gives the median CPU time in microseconds and median SSE per row across seven starts. Smaller values indicate faster fits and less distortion respectively. The first row uses `crpx_kmeans_fit()` with a limit of 50 passes, the second uses the new full-pass option with a limit of five. The batch fits use five passes. The refinement allows up to ten additional transfer passes.

| Method | 50 rows, 8 columns, 4 groups | 500 rows, 12 columns, 8 groups | 10,000 rows, 24 columns, 16 groups |
| --- | ---: | ---: | ---: |
| Original Lloyd | 11.6 / 7.817 | 633 / 11.234 | 182,317 / 23.191 |
| Five-pass Lloyd | 9.1 / 7.847 | 258 / 11.498 | 32,242 / 23.825 |
| Cumulative mini-batches | 23.1 / 8.286 | 370 / 11.602 | 29,558 / 23.857 |
| E-means | 31.2 / 7.659 | 373 / 11.202 | 32,176 / 23.190 |
| E-means with transfers | 32.1 / 7.639 | 629 / 11.188 | 71,231 / 23.178 |

At 50 rows, shuffling and updating many small batches cost more than ordinary Lloyd. At 500 rows e-means reduced SSE relative to five-pass Lloyd at all seven starts. Against the original Lloyd fit, only two starts gave lower SSE despite the lower median. Refinement raised that count to six. At 10,000 rows original Lloyd reached the 50-pass limit at the median start. E-means used about a sixth of the time with similar median distortion. These are repeated starts on the same three samples. For other data compare both time and the objective at matched starts.

On the largest sample, e-means with `balance_rate=0.1` and five extra price updates reduced the median coefficient of variation of group sizes from 0.264 to 0.005. This coefficient divides the population standard deviation of the $k$ counts by $n/k$. Median SSE per row rose to 23.341. Equal workloads and recovery of the deliberately unequal generating groups are different goals.

The [saved measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/centroids.tsv) include passes, allocation counts and peak requested heap bytes per fit including the result. At 10,000 rows e-means requested 169,944 bytes at peak in 11 allocation calls over the fit, compared with 163,280 bytes and five calls for original Lloyd. The table excludes storage for inputs and starting indices. Timing includes allocation, fitting, final scoring and release. Each start uses the median of five blocks, following an untimed check of objective and allocation counts. The number of fits in each block appears in `repeats`. CPU timings used one AMD EPYC 9V74 worker and GCC 14.2 with a static Release build.

To repeat the measurements on Linux with GNU ld, set `prefix` to the installation directory. The optional linker wrappers track allocations during the untimed check. Without them both allocation fields contain zero.

```sh
cc -std=c17 -O3 -DTRACK_ALLOCATIONS -I"$prefix/include" tests/benchmarks/centroids.c \
  "$prefix/lib/libcurupixa_core.a" -Wl,--wrap=malloc,--wrap=calloc,--wrap=free \
  -lm -o centroids
./centroids > measurements.tsv
```

### References

- [Arthur and Vassilvitskii (2007)](https://theory.stanford.edu/~sergei/papers/kMeansPP-soda.pdf) derive the k-means++ sampling rule.
- [Dhillon and Modha (2001)](https://doi.org/10.1023/A:1007612920971) develop spherical k-means for directional data.
- [Sculley (2010)](https://doi.org/10.1145/1772690.1772862) describes cumulative mini-batch updates.
- [Bessa et al. (2026), preprint](https://arxiv.org/abs/2611.09501) describe e-means, exponential updates and balancing. Curupixá uses k-means++ seeds, retains unused centres and offers a separate transfer step. The [FAISS implementation](https://github.com/facebookresearch/faiss/tree/main/contrib/e_means) also includes revival heuristics and additional capacity controls.
- [Hartigan and Wong (1979)](https://doi.org/10.2307/2346830) derive the transfer criterion for improving a partition.
