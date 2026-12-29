# Choosing subsets

[Core](core.md) · Include [`<curupixa/diversity.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/diversity.h) or `<curupixa/core.h>` and link `curupixa::core`.

Choose $k$ of $n$ observations. To represent a population, you might want most observations close to a selected one. To preserve extremes, you might prefer observations far from each other. One isolated point can change which rows these two criteria select. The [selection appendix](selection-methods.md) compares the objectives on the same data.

| What should the selection preserve? | Input | Start with |
| --- | --- | --- |
| [Separation or small covering radius](#distances) | Distance callback or packed matrix | `crpx_distance_select_subset()` |
| [Coverage allowing outliers](#distances) | Complete packed metric | `crpx_robust_kcenter_select()` |
| [Distinct features or good representatives](#coverage-and-representation) | Bit sets or similarities | `crpx_coverage_select()` or `crpx_facility_select()` |
| [Extreme points and simplex volume](#extreme-points-and-volume) | Coordinates, Gram matrix or squared distances | `crpx_projection_extreme_counts()` or `crpx_simplex_volume_select()` |
| [Independent directions or random subsets](#determinants-and-sampling) | Feature rows or positive semidefinite kernel | `crpx_logdet_select()` or `crpx_kdpp_new()` |

Use zero-based row IDs. A packed distance matrix stores a single value for each unordered pair. Set up this matrix with `crpx_distance_matrix_new()` and `crpx_distance_matrix_set()`, or supply a function that computes distances on request where the table permits a callback. Supply $1 \le k \le n$ distinct IDs to score a subset, or space for $k$ IDs to select one. The routines borrow input arrays and write to separate caller-owned outputs. Check the returned `crpx_status` before using results. Each worker needs its own mutable buffers, callback state and random stream. All sums and distances use the input units unless specified.

## Distances

For a selection of centres, the covering radius is the greatest distance from any observation to its nearest centre. To control this distance, call `crpx_distance_select_subset()` with a starting row ID and `CRPX_MAXIMIN`. At each step add the point farthest from its nearest selected neighbour. For greater total separation use `CRPX_MAX_SUM`, which adds the point with the largest sum of distances to the selected rows. Both methods make greedy choices and break ties by smaller ID.

Supply an optional array of $k$ entries of type `crpx_distance_scores` to follow the selection. Entry $i$ describes the first $i+1$ selected rows. It gives their minimum pair distance (zero for one row), sum of distances over unordered pairs and covering radius.

```c
#include <curupixa/diversity.h>
#include <assert.h>

int main (void)
{
  /* Three observations on a line at 0, 2 and 7. */
  crpx_distance_matrix_t d;
  if (crpx_distance_matrix_new (3, &d)) return 1;
  size_t ids[2];
  crpx_distance_scores curve[2];
  crpx_status s = crpx_distance_matrix_set (d, 0, 1, 2);
  if (!s) s = crpx_distance_matrix_set (d, 0, 2, 7);
  if (!s) s = crpx_distance_matrix_set (d, 1, 2, 5);
  if (!s) s = crpx_distance_select_subset (3, 2, 0, CRPX_MAXIMIN, crpx_matrix_distance, d, ids, curve);
  /* The middle point is two units from the nearer endpoint. */
  if (!s) assert (ids[1] == 2 && curve[1].radius == 2 && curve[1].sum == 7);
  /* Score the supplied pair of centres without searching. The middle point
     is one of these centres, so the far endpoint is now five units away. */
  const size_t alternative[] = {0, 1};
  crpx_distance_scores fixed;
  if (!s) s = crpx_distance_subset_score (3, 2, alternative, 0, crpx_matrix_distance, d, &fixed, NULL);
  if (!s) assert (fixed.radius == 5 && fixed.sum == 2);
  /* With one centre and one allowed omission, the closer pair fits in radius two. */
  double radius;
  if (!s) s = crpx_robust_kcenter_select (d, 1, 1, ids, &radius, NULL);
  if (!s) assert (radius == 2);
  crpx_distance_matrix_free (d);
  return s != CRPX_OK;
}
```

`crpx_matrix_distance()` adapts a packed `crpx_distance_matrix_t` and returns `CRPX_ERROR_NOT_FOUND` for a missing pair. Alternatively supply a `crpx_bounded_distance` for symmetric nonnegative finite dissimilarities with zero diagonal. An infinite bound requests an exact value. With a finite bound the callback can stop once it can certify a larger distance. Tracking the sum requires exact values. Selection takes $O(nk)$ calls and $O(n)$ scratch. For a random first point see [landmarks in Graphs](graphs.md#nearest-neighbours-and-landmarks).

`crpx_distance_subset_score()` scores supplied IDs. To allow up to $z$ outliers, exclude the $z$ largest distances to a nearest centre when calculating the radius. Choose $0\le z\le n-k$. The pair scores and optional `nearest[n]` retain all their values. Trimming adds a sort.

To choose centres with an outlier budget, pass the packed matrix, $k$, $z$, output IDs, a radius pointer and optional nearest distances to `crpx_robust_kcenter_select()`. For distances satisfying the metric axioms, including the triangle inequality, farthest-first achieves at most twice the optimal untrimmed radius and the robust search at most three times the optimal trimmed radius. The latter costs $O(n^2\log n)$ time and $O(n^2)$ scratch. Check that the distances satisfy these assumptions before relying on the approximation factors. The [selection appendix](selection-methods.md#tree-distances-as-inputs) explains how a matrix of distances along paths between tree tips (patristic distances) can also be used for simplex volume.

## Coverage and representation

Use `crpx_coverage_select()` to maximise the total weight of the features observed at least once in the selected rows. Each feature contributes once even if many selected observations have it. Store each row in $\lceil m/64\rceil$ words for $m$ features, with feature zero in the low bit. Curupixá ignores padding bits.

For observations that can represent each other to a greater or lesser degree, use `crpx_facility_select()`. Supply an $n \times m$ matrix of similarities, stored row by row. Each row describes a candidate representative. Each column describes an observation to be represented (a client). The score sums the best similarity to a selected row for each client. The candidates and clients can be different groups. Both functions accept optional column weights. Pass `NULL` for unit weights. Similarities and weights must be finite and non-negative.

```c
#include <curupixa/diversity.h>
#include <assert.h>

int main (void)
{
  /* Sets {0,1}, {1,2} and {3}. The last feature has weight five. */
  const uint64_t sets[] = {3, 6, 8};
  const double weights[] = {1, 1, 1, 5};
  size_t ids[2];
  crpx_selection_step step[2];
  if (crpx_coverage_select (sets, 3, 4, weights, 2, NULL, ids, step)) return 1;
  assert (ids[0] == 2 && step[0].gain == 5 && step[1].objective == 7);

  /* Compare the two overlapping sets using the same objective. */
  double score;
  const size_t pair[] = {0, 1};
  if (crpx_coverage_score (sets, 3, 4, weights, 2, pair, &score)) return 1;
  assert (score == 3);

  /* Three candidate rows serve two clients. The last row serves both well. */
  const double similarity[] = {1,0, 0,1, 0.8,0.8};
  if (crpx_facility_select (similarity, 3, 2, NULL, 1, NULL, ids, step)) return 1;
  assert (ids[0] == 2 && step[0].objective == 1.6);
  return 0;
}
```

`crpx_facility_score()` and `crpx_coverage_score()` evaluate fixed subsets. For each selection step the optional `crpx_selection_step` records the gain and cumulative objective. To minimise the sum of distances to the nearest representative, set similarity to $B-d$ with $B$ at least the largest distance. For iterative swaps see [k-medoids in Graphs](graphs.md#k-medoids).

A greedy search chooses the row that increases the score most at each step among the candidates examined. Pass `NULL` for the default method (lazy evaluation) or set `crpx_greedy_options.method`. `CRPX_GREEDY_FULL` rescans all remaining rows. `CRPX_GREEDY_LAZY` reuses previous gains as upper bounds and yields the same choices, breaking ties by ID. `CRPX_GREEDY_STOCHASTIC` tests a random subset each round and needs an initialised `rng` and `epsilon` in the open interval $(0,1)$. Smaller values test more candidates. See the [selection appendix](selection-methods.md#diminishing-returns) for bounds and measured costs.

If your own objective has diminishing returns (submodularity), call `crpx_submodular_select()` with a `crpx_selection_gain` callback that reads the state and a `crpx_selection_accept` callback that updates it once per accepted row. Start with an empty set of value zero. Gains must be finite, nonnegative and decrease or stay constant as the set grows. A callback failure stops the search and leaves earlier updates in place.

## Extreme points and volume

To find observations on the edge of a cloud of points, project the points onto random lines and count how often each point appears at either end. To choose a set with a large span, maximise the volume of the simplex formed by its vertices. With two, three or four vertices, the volume is the length of a segment, the area of a triangle or the volume of a tetrahedron, respectively.

Use `crpx_geometry` with `CRPX_FEATURES` for a finite row-major coordinate matrix or `CRPX_KERNEL` for a symmetric positive semidefinite Gram matrix of dot products, setting `columns` to $n$ for a kernel. For simplex calculations `CRPX_SQUARED_DISTANCES` also accepts a complete packed matrix of squared Euclidean distances. Set unused pointers to `NULL`. Choose the feature scales before computing the geometry.

```c
#include <curupixa/diversity.h>
#include <assert.h>
#include <math.h>

int main (void)
{
  /* Three corners and an interior point in the same plane. */
  const double xy[] = {0,0, 2,0, 0,2, 0.5,0.5};
  crpx_geometry points = {CRPX_FEATURES, 4, 2, xy, NULL};
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 71, 0);
  size_t counts[4], ids[3];
  if (crpx_projection_extreme_counts (&points, 256, &stream, counts)) return 1;
  assert (counts[3] == 0);

  /* Improve a triangle that contains the interior point as a vertex. */
  const size_t start[] = {0, 1, 3};
  crpx_report result;
  if (crpx_simplex_volume_select (&points, 3, start, 20, ids, &result)) return 1;
  assert (result.iterations == 1 && fabs (exp (result.objective) - 2) < 1e-12);
  return 0;
}
```

`crpx_projection_extreme_counts()` implements the pixel purity index (PPI) on feature rows. Each random Gaussian direction awards one count to each end of the projection. Ties favour the first ID. The $n$ counts sum to twice the number of directions. Dividing by that sum estimates the frequency with which each row appears at a random end. A zero count can also occur at a vertex of the convex hull if only a narrow range of directions would select it.

`crpx_simplex_log_volume()` scores the natural log of $(k-1)$-dimensional volume for $k \ge 2$. `crpx_simplex_volume_select()` starts with supplied vertices or extends point zero greedily when `initial` is `NULL`. Each pass exchanges the single vertex giving the largest improvement. A zero swap limit returns the starting simplex. `iterations` counts accepted swaps. `CRPX_STOP_RELATIVE` means local convergence within numerical tolerance and `CRPX_STOP_LIMIT` means the swap budget was used. Try several starting subsets for a difficult search. See [N-FINDR and the exchange calculation](selection-methods.md#simplex-exchanges).

## Determinants and sampling

Use a determinant to favour long vectors pointing in different directions from a chosen origin. Parallel vectors contribute no additional dimension. For feature rows $X$ define $L=XX^\mathsf{T}$, or supply $L$ directly with `CRPX_KERNEL`. `crpx_logdet_score()` returns $\log\det L_{S,S}$ for subset $S$. `crpx_logdet_select()` greedily adds the row with the greatest squared residual after projection onto the span of previous rows. Its optional curve gives the natural log of each residual squared and the running log determinant. These quantities can be negative. Moving the origin can change these scores. Simplex volume remains unchanged under translation.

```c
#include <curupixa/diversity.h>
#include <assert.h>
#include <math.h>

int main (void)
{
  /* The first two rows are parallel. Only one can occur in a pair. */
  const double x[] = {1,0, 2,0, 0,1};
  crpx_geometry g = {CRPX_FEATURES, 3, 2, x, NULL};
  size_t ids[2];
  crpx_selection_step step[2];
  if (crpx_logdet_select (&g, 2, ids, step)) return 1;
  assert (ids[0] == 1 && ids[1] == 2);

  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 812, 0);
  crpx_kdpp *model;
  if (crpx_kdpp_new (&g, 2, &model)) return 1;
  /* The two possible pairs have determinants one and four. */
  assert (fabs (crpx_kdpp_log_normaliser (model) - log (5)) < 1e-12);
  crpx_status s = crpx_kdpp_sample (model, &rng, ids);
  if (!s) assert (ids[0] == 2 || ids[1] == 2);
  crpx_kdpp_free (model);
  return s != CRPX_OK;
}
```

A fixed-size determinantal point process ($k$-DPP) samples subsets with probability proportional to their determinants. In this example, the probabilities of $\{0,2\}$ and $\{1,2\}$ are $1/5$ and $4/5$. `crpx_kdpp_new()` copies the required information into an immutable model. Release the input after preparation if desired. Reuse the model for independent draws with each worker's stream. `crpx_kdpp_sample()` returns IDs in draw order. The normaliser is the sum of all size-$k$ principal determinants in the fitted model. Subtract `crpx_kdpp_log_normaliser(model)` from a subset’s log determinant to obtain its log probability. This calculation with the original kernel requires that the numerical rank threshold discarded no positive directions. A singular subset has probability zero. Free the model with `crpx_kdpp_free()`.

For many draws from one model, `crpx_kdpp_sample_batch()` writes `count` consecutive rows of $k$ IDs into caller storage. Draw $i$ uses the common seed and stream `first_id + i`. Use the same IDs to reproduce the draws after changing the [thread budget](parallelism.md) or dividing work among processes. Each successful row has the scalar sampling law. The batch reserves $nk+n+k$ doubles per worker in one allocation for $n$ input rows.

The geometry routines report `CRPX_ERROR_RANK` for insufficient numerical rank. For a kernel, ensure that the matrix is symmetric and positive semidefinite. The search checks only the directions it visits. The sampler checks the full spectrum. For cost, rank thresholds and distributional checks see the [selection appendix](selection-methods.md#determinantal-sampling).
