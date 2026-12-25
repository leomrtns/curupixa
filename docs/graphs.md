# Graphs, assignment and clustering

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use row-major costs to pair objects, a graph for explicit edges or a distance generator for pairwise queries. A prepared distance generator can serve several clustering methods.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Complete missing pairs](#incomplete-distances) | [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_distance_matrix_complete()` |
| [Centroids and exemplars](#centroids-and-exemplars) | [partition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/partition.h) | `crpx_kmeans_run()`, `crpx_kmeans_run_batch()`, `crpx_kmeans_bisect()`, `crpx_affinity_propagation()` |
| [Nearest neighbours and landmarks](#nearest-neighbours-and-landmarks) | [neighbours.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/neighbours.h) | `crpx_queue_new()`, `crpx_neighbours_scan()`, `crpx_landmark_row()` |
| [Minimum-cost pairing](#assignment) · [Ordered subsequences](#ordered-subsequences) | [assignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/assignment.h), [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) | `crpx_assignment_jv()`, `crpx_assignment_solve()` |
| [Cached pair queries](#distance-callbacks) | [distance_generator.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_generator.h) | `crpx_distance_generator_new()`, `crpx_distance_generator_get()` |
| [Paths and spanning forests](#shortest-paths-and-spanning-forests) | [graph.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/graph.h) | `crpx_graph_new()`, `crpx_dijkstra()`, `crpx_prim()`, `crpx_kruskal()` |
| [Binary merges and linkage](#binary-merges-and-linkage) | [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h), [dendrogram.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dendrogram.h) | `crpx_dendrogram_new()`, `crpx_dendrogram_merges()`, `crpx_dendrogram_new_from_mst()` |
| [Density ordering](#optics) | [clustering_goptics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clustering_goptics.h) | `crpx_optics_run()`, `crpx_optics_extract_clusters()` |
| [Density hierarchy](#hdbscan) | [hdbscan.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hdbscan.h) | `crpx_hdbscan_run()`, `crpx_hdbscan_from_mst()` |
| [Partition around medoids](#k-medoids) | [kmedoids.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmedoids.h) | `crpx_kmedoids_run()` |

## Distance callbacks

`crpx_distance_generator_new()` takes sample and component counts, a callback, its data pointer and a cache flag. The callback receives indices `first < second` and fills all components with finite values. A diagonal query gives zero. Negative values are permitted by the generator, though individual clustering methods may require non-negative distances.

A cached generator uses a quadratic pointer index and allocates each pair's vector at first use. Uncached queries reuse one vector. Use `crpx_distance_generator_get_all()` for a complete vector and `crpx_distance_generator_reset()` when the underlying data change. Keep the data alive until all uses finish and release the generator with `crpx_distance_generator_free()`.

A generator serialises its callbacks, cache access, resets and callback changes. A callback that tries to acquire the same generator again on its thread, even through a chain of other callbacks, receives `CRPX_ERROR_INVALID_ARGUMENT`. When using several generators, acquire them in a consistent order across threads and return normally from each callback. Waiting for another thread that needs the current generator can deadlock. The generator reports its own failure after releasing the lock.

Give each calculation its own workspace and iterators. Concurrent readers may share graphs and completed results. Independent generators can run concurrently if their callback data allow it. Constructors set output pointers to `NULL` on failure. Release each result with its matching destructor.

## Ordered subsequences

Use [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) for sequences of integer ranks. `crpx_longest_increasing_subsequence()` returns indices of a longest strictly increasing subsequence. `crpx_longest_ordered_intervals()` takes inclusive lower and upper bounds instead. It selects indices in input order such that every selected interval ends at or before the next one begins. Point intervals permit ties.

```c
#include <curupixa/core.h>

crpx_status retain_order (size_t indices[8], size_t *length)
{
  /* The selected values 1, 3, 4, 5, 7, 8 have original indices 0, 1, 2, 4, 5, 6. */
  const size_t rank[] = {1, 3, 4, 2, 5, 7, 8, 6};
  size_t tails[8], previous[8];  /* Reuse these arrays for other sequences of up to eight values. */
  return crpx_longest_increasing_subsequence (rank, 8, indices, length, tails, previous);
}
```

Supply three separate arrays of $n$ entries for indices and scratch. The search keeps the smallest possible final value for each attainable length. Binary search finds the longest prefix a new item can extend. A predecessor index recovers one witness. For intervals, compare the new lower bound with preceding upper bounds and retain the smaller ending position for each length. The exact calculation takes $O(n\log n)$ time and $O(n)$ caller-owned storage. Reversed intervals return `CRPX_ERROR_INVALID_ARGUMENT`.

- Fredman (1975), *On computing the length of longest increasing subsequences*, describes the algorithmic basis of the increasing subsequence search. Curupixá extends the same rule to ordered intervals for [linked tips](tanglegrams.md#which-tips-to-remove).

## Assignment

Assignment is minimum-cost bipartite matching. Each row must match one column and each column can be used at most once. A square problem gives a perfect matching. The Jonker–Volgenant (`crpx_assignment_jv()`) and Hungarian (`crpx_assignment_solve()`) solvers read a finite non-negative row-major cost matrix with $r$ rows and $c\ge r$ columns. Both return a distinct column for each row and the minimum total cost. Ties can give different assignments. Worst-case time is $O(r^2c)$ with $O(r+c)$ scratch space.

```c
#include <curupixa/core.h>

crpx_status match_rows (size_t assignment[2], double *total)
{
  /* Match two rows to distinct columns. Columns 1 and 0 cost 1 + 2. */
  const double costs[] = {4, 1, 8,  2, 6, 9};
  return crpx_assignment_jv (costs, 2, 3, assignment, total);
}
```

For repeated calculations, create a `crpx_assignment_workspace` with the largest required dimensions, then call `crpx_assignment_jv_with_workspace`. Each call resets the matching and potentials, so it can accept unrelated matrices and smaller dimensions without reallocating. Invalid input or an unrepresentable total leaves the supplied outputs unchanged.

The implementation adapts PM Larsen's BSD-licensed SciPy `rectangular_lsap.cpp`, commit `2dd345a7824adb2af902d939a7ba9385c4de4351`, to C17 and reusable storage. It follows [Crouse (2016)](https://doi.org/10.1109/TAES.2016.140952). The retained notice is `LICENSES/Assignment-SciPy-BSD-3-Clause.txt`.

## Shortest paths and spanning forests

Construct a graph with `crpx_graph_new` from edges whose endpoints are integer IDs. The constructor copies the edges into compressed adjacency arrays. Directed and undirected graphs, parallel edges, loops and zero weights are accepted. Weights are finite; Dijkstra additionally requires non-negative values.

Dijkstra minimises the distance from one source to every reachable vertex. `distances` and `predecessors` are supplied by your program; unreachable distances are `INFINITY`, and missing predecessors are `SIZE_MAX`. A predecessor chain gives the path. The source has no predecessor. Negative weights return an error, including in disconnected components.

Prim and Kruskal minimise the total edge weight of an undirected spanning forest. Negative weights are valid here. A connected graph produces a tree; a disconnected graph produces one tree per component. The returned `crpx_spanning_forest` exposes its edges, component count and total weight. Heap-based Prim takes $O((V+E)\log V)$ time; Kruskal sorts edges in $O(E\log E)$ time.

`crpx_prim_dense` accepts a symmetric pair-weight callback, without constructing graph adjacency or a distance matrix. It takes $O(V^2)$ time and $O(V)$ extra memory. Return `INFINITY` for an absent edge; finite negative weights are accepted. This interface also builds HDBSCAN's mutual-reachability MST. If your distances are expensive, retain them in the existing distance generator or compute/cache suitable graph edges upstream.

- [Dijkstra (1959)](https://doi.org/10.1007/BF01386390). Single-source shortest paths.
- [Prim (1957)](https://doi.org/10.1002/j.1538-7305.1957.tb01515.x) and [Kruskal (1956)](https://doi.org/10.1090/S0002-9939-1956-0078686-7). Minimum spanning trees.

## Binary merges and linkage

Build a `crpx_distance_matrix_t` with `crpx_distance_matrix_new()`. Supply each unordered pair once with `crpx_distance_matrix_set()`. The matrix holds $n(n-1)/2$ doubles. Every pair must have a finite non-negative value for `crpx_dendrogram_new()`. The diagonal is zero.

```c
#include <curupixa/core.h>

crpx_status cluster_three (crpx_dendrogram **out)
{
  /* Observations 0, 1 and 2 lie at positions 0, 2 and 6. */
  crpx_distance_matrix_t m = NULL;
  *out = NULL;
  crpx_status s = crpx_distance_matrix_new (3, &m);
  if (s == CRPX_OK) s = crpx_distance_matrix_set (m, 1, 0, 2);
  if (s == CRPX_OK) s = crpx_distance_matrix_set (m, 2, 0, 6);
  if (s == CRPX_OK) s = crpx_distance_matrix_set (m, 2, 1, 4);
  if (s == CRPX_OK) s = crpx_dendrogram_new (m, CRPX_LINKAGE_AVERAGE, false, out);
  crpx_distance_matrix_free (m);  /* The caller owns the independent result. */
  return s;
}
```

`crpx_dendrogram_size(d)` gives the observation count $n$. Borrow the $n-1$ rows with `crpx_dendrogram_merges(d)`. Row $i$ joins `first` and `second` under node $n+i$. The fields `first_length` and `second_length` give the corresponding child-to-parent distances. For a singleton the sole leaf is the root and the row pointer is `NULL`. Release the result with `crpx_dendrogram_free(d)`.

In the example, row 0 joins observations 0 and 1 under node 3 at height 1. The average distance from that pair to observation 2 is $(6+4)/2=5$. Row 1 joins node 3 and observation 2 at height 2.5. The two lengths are 1.5 for node 3 and 2.5 for observation 2.

| `crpx_dendrogram_method()` | Distance from the merged cluster $A\cup B$ to $C$ |
| --- | --- |
| `CRPX_LINKAGE_SINGLE` | Minimum of the two previous distances |
| `CRPX_LINKAGE_COMPLETE` | Maximum of the two previous distances |
| `CRPX_LINKAGE_AVERAGE` (UPGMA) | $(n_A d_{AC}+n_B d_{BC})/(n_A+n_B)$, weighting each observation equally |

The nearest-neighbour chain joins reciprocal neighbours, preferring the preceding cluster on ties. Each merge has height half the linkage dissimilarity. Independent subtrees can finish in any height order. For a cut at dissimilarity $t$, process all merges of height at most $t/2$. All three rules take $O(n^2)$ time and scratch space. The retained merge table takes $O(n)$ space.

### Additional linkage rules

Pass CRPX_LINKAGE_WPGMA to give both merged clusters equal weight in the update. Ward, centroid and median require ordinary Euclidean distances. For distances $x,y$ to a remaining cluster of size $c$, merge distance $z$ and merging sizes $a,b$, Ward updates to $\sqrt{((a+c)x^2+(b+c)y^2-cz^2)/(a+b+c)}$. Ward and WPGMA also use the quadratic chain algorithm.

Centroid and median update to $\sqrt{p x^2+(1-p)y^2-p(1-p)z^2}$ with $p=a/(a+b)$ or $p=1/2$ respectively. Their heights can decrease. The global minimum search costs $O(n^3)$ time and $O(n^2)$ space. Signed limbs preserve inversions, so cutting by height alone can give an inconsistent partition.

- [Müllner (2013)](https://doi.org/10.18637/jss.v053.i009) compares these linkage rules and describes when reciprocal-neighbour merging applies.

### Single linkage from a minimum spanning tree

An observation can be an internal vertex of a minimum spanning tree (MST). In the dendrogram every observation becomes a leaf. Sorting the MST edges by increasing weight and joining their components creates the internal nodes. At any threshold $t$, keeping edges of weight at most $t$ gives the same components as thresholding the original graph. An omitted edge connecting different components would replace a heavier edge on the MST path, contradicting minimality. Ties permit different binary resolutions at the same height.

```c
#include <curupixa/core.h>

crpx_status single_linkage (size_t n, crpx_graph_weight_callback distance,
                            void *data, crpx_dendrogram **out)
{
  /* Evaluate distances as needed. The connected graph must have nonnegative weights. */
  crpx_spanning_forest *mst = NULL;
  *out = NULL;
  crpx_status s = crpx_prim_dense (n, distance, data, &mst);
  if (s == CRPX_OK) s = crpx_dendrogram_new_from_mst (mst, out);
  crpx_spanning_forest_free (mst);
  return s;  /* Release a successful result with crpx_dendrogram_free(). */
}
```

Dense Prim uses $O(n^2)$ queries and $O(n)$ scratch space. Conversion takes $O(n\log n)$ time and $O(n)$ space. You can also pass the result of `crpx_prim()` or `crpx_kruskal()`. The converter checks connectivity, edge indices, cycles and weights. Verifying minimality requires the original graph.

### Neighbour joining

`CRPX_JOIN_NJ` and `CRPX_JOIN_BIONJ` store unrooted distances in the same rows. With $r$ active clusters and row sums $s_i$, minimise $(r-2)d_{ij}-s_i-s_j$. The limb to $i$ has length $(d_{ij}+(s_i-s_j)/(r-2))/2$ and the other limb receives the remainder. NJ averages the two limb-adjusted distances to each remaining cluster. BioNJ uses their estimated variances to choose a weight. Both take $O(n^3)$ time and $O(n^2)$ storage.

The final join bisects an edge for storage. Leave `preserve_negative` true to retain estimated limbs. With false, a negative limb becomes zero and the other receives the non-negative part of the pair distance. Subsequent reductions still use the original estimates. To attach labels and retain the correct rootedness use [conversion to a phylogenetic tree](distances.md#distance-based-construction).

- [Murtagh (1983)](https://doi.org/10.1093/comjnl/26.4.354). Hierarchical clustering algorithms and nearest-neighbour chains.
- [Gower and Ross (1969)](https://doi.org/10.2307/2346439). Equivalence of minimum spanning trees and single linkage.
- [Saitou and Nei (1987)](https://doi.org/10.1093/oxfordjournals.molbev.a040454). Neighbour joining.
- [Gascuel (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a025808). BioNJ variance reduction.

## OPTICS

`crpx_optics_run()` scans a distance generator and maintains a heap of reachability values. The scan makes $O(n^2)$ distance queries and uses $O(n)$ scratch space. Heap updates add $O(M\log n)$ work for $M$ neighbourhood links.

`crpx_optics_run_neighbours` accepts a radius-query callback instead. Supply all other samples within the inclusive radius, once each, as sample IDs and distances. The query point itself is implicit and counts towards `min_points`. This permits a downstream k-d tree, metric index or precomputed neighbourhood graph to avoid the full scan. The callback need not sort its output. Equal reachability values use sample ID, so callback output order does not change the ordering. Both entry points return the same result type and use the same DBSCAN extraction function.

During DBSCAN extraction, a border point can join a cluster even if it precedes its first adjacent core point in the ordering. Radius-query failures propagate to the caller. [Ankerst et al. (1999)](https://doi.org/10.1145/304182.304187) describe the OPTICS ordering.

## HDBSCAN*

`crpx_hdbscan_run` takes the density parameter `min_points`, a minimum cluster size, the selection method and `allow_single_cluster`. As in OPTICS, `min_points` includes the query itself. Core distance is the corresponding neighbour distance. Mutual reachability between two samples is the maximum of their ordinary distance and both core distances. The implementation obtains a minimum spanning tree (MST) of those weights using `crpx_prim_dense`, then constructs and condenses its hierarchy. Generic distance input needs $O(n^2)$ queries and $O(n)$ extra memory; optional distance-generator caching has a separate quadratic storage cost.

`crpx_hdbscan_from_mst` accepts a connected mutual-reachability MST computed elsewhere. This permits external nearest-neighbour indexes or a previously stored MST to be reused. The function checks the tree's structure and weights; the supplied MST and core-distance convention must describe the intended calculation. An ordinary distance MST generally gives a different hierarchy.

Excess-of-mass selection (`CRPX_HDBSCAN_EOM`) chooses non-overlapping clusters that maximise their summed stability. Leaf selection (`CRPX_HDBSCAN_LEAF`) chooses non-root leaves of the condensed hierarchy. EOM can select the root only when `allow_single_cluster` is true; then points that left before its last density level remain noise. Labels index the returned `selected_clusters` and `stabilities` arrays. Noise is `SIZE_MAX` with membership zero. Membership strength is survival density relative to the selected cluster's maximum density, capped at one. Interpret this value as relative persistence within the cluster.

Condensed edges identify parent cluster, child cluster or point, child size and density $\lambda=1/d$. Point IDs use `0..n-1`; cluster IDs start at `n`. Zero distances can produce infinite densities and stabilities. Membership strengths remain finite, including for identical observations. Internal density arithmetic uses `long double`; returned density/stability doubles may overflow to infinity when the corresponding mathematical value exceeds their range.

All equal-weight edges are processed as one split before the minimum-size rule is applied. A point leaving at that split belongs to the parent history. This avoids zero-lifetime clusters and makes results independent of edge ordering at ties. Implementations that process tied merges one at a time can return different boundary labels or membership normalisations, even on otherwise continuous data because mutual-reachability weights repeat core distances. For the hierarchy and stability definitions see [Campello et al. (2015)](https://doi.org/10.1145/2733381).

## K-medoids

`crpx_kmedoids_run` accepts a distance generator, $k$, optional initial medoid sample IDs and a maximum number of accepted swaps. With no initial IDs it uses deterministic PAM BUILD. Each cluster representative is an observed sample, and the objective is the sum of distances to the nearest representative. The result exposes medoids, labels, distances, objective cost, swap count and convergence flag. Representatives label themselves, including when observations coincide.

FastPAM1 evaluates a candidate against every possible removal using shared sums and each point's nearest two distances. Each swap search takes $O(n^2+nk)$ work and $O(n+k)$ scratch memory; deterministic BUILD takes $O(kn^2)$ work. Accepted swaps decrease the objective. Changes below a scale-dependent bound for summation round-off are ignored. A result with `converged=false` is usable, but the supplied swap limit was reached before a local optimum was established. A limit of zero evaluates the initial medoids. For multiple starts, repeat the call with different initial IDs.

[Schubert and Rousseeuw (2021)](https://doi.org/10.1016/j.is.2021.101804) derive the FastPAM1 swap equations.

## Validation and measured costs

The C tests compare rectangular assignment with exhaustive enumeration and the retained Hungarian solver, Dijkstra with Floyd–Warshall on directed and undirected random graphs, and FastPAM1 with brute-force PAM swap searches. They also exercise negative MST weights, zero edges, disconnected graphs, callback failures, duplicate observations, indexed/full-scan OPTICS equivalence and a 10,000-point hierarchy without recursion.

Pass the path to the shared Core library to `tests/check_graph_clustering_reference.py`. It needs NumPy, SciPy and scikit-learn in its Python environment. It checks 500 assignments against SciPy and 480 HDBSCAN configurations against a separate calculation that repeatedly cuts a SciPy MST and finds connected components. In the recorded run all 480 agreed with the simultaneous-cut calculation; 401 also agreed exactly with scikit-learn's labels and membership strengths. Differences occurred at tied splits. All tested configurations without tied core-distance merges agreed, including both selection methods. The reference packages used were SciPy 1.18.1 and scikit-learn 1.9.1.

Local release-build timings, after warm-up, put 256-by-256 integer-cost assignments at about 4.5–4.6 ms for the retained Hungarian solver and 2.7 ms for JV with a retained workspace. On 2,500 evenly spaced one-dimensional points, radius two and `min_points=3`, the previous uncached OPTICS implementation took about 172–179 ms and the revised full scan 88–91 ms. A direct indexed radius callback took about 0.14–0.29 ms. These timings describe those inputs and this machine; index construction and other distance functions can change the comparison.

## Nearest neighbours and landmarks

A bounded heap keeps the best $k$ numeric scores and IDs. A comparator can change their priority. `crpx_queue_push()` replaces the worst retained item only when the new item improves the set. Read the current size with `crpx_queue_size()` and the worst item with `crpx_queue_peek()`. Pop removes that item. Both operations return NOT_FOUND for an empty queue. Call `crpx_queue_clear()` between queries and free the queue after the last scan. Scanning $n$ references costs at most $O(n\log(k+1))$ heap work and $O(k)$ storage plus distance evaluations.

```c
#include <curupixa/core.h>
#include <math.h>

crpx_status nearest (crpx_bounded_distance distance, void *data, size_t n, crpx_neighbour *hit)
{
  crpx_queue *q;
  crpx_status s = crpx_queue_new (1, NULL, NULL, &q);
  if (s) return s;
  /* Query 0 can belong to an external set. Retain zero distances. */
  s = crpx_neighbours_scan (q, 0, 0, n, INFINITY, false, distance, data, NULL, NULL);
  if (!s) s = crpx_queue_pop (q, hit);
  crpx_queue_free (q);
  return s;
}
```

Scan successive blocks into the same default queue. A callback may truncate only when the distance strictly exceeds its bound. Equal scores favour smaller IDs. For every hit within an inclusive radius, pass a NULL queue and a visitor. On callback failure earlier updates remain visible.

`crpx_landmark_row()` computes $m$ exact distances to arbitrary reference IDs in caller order. Generate one row at a time or fill an $n$ by $m$ feature matrix. Euclidean separation between rows is a surrogate. For metrics the largest absolute coordinate difference lower-bounds the original distance by the triangle inequality. Approximate dSPR requires separate justification.

`crpx_landmarks_select()` draws distinct internal IDs using a worker's RNG. Uniform, farthest-first and squared-distance sampling need $O(n)$ scratch and at most $O(nm)$ work. The latter two update nearest distances incrementally. For a fixed starting point, a curve of covering radii or a budget for outliers, see [Choosing subsets](diversity.md#distances).

- [Gonzalez (1985)](https://doi.org/10.1016/0304-3975(85)90224-5) describes farthest-first traversal for metric clustering.

## Centroids and exemplars

Use k-means for finite row-major Euclidean coordinates. Pass explicit seed row IDs or NULL for k-means++ sampling proportional to squared nearest-centre distance. Each Lloyd iteration assigns points to nearest centres and replaces each centre by its cluster mean. Tied assignments retain their label. Empty groups take the largest residual from a group with several points. The cost is the sum of squared residuals. The result is a local solution. Check `converged` before interpreting an iteration-limited partition. With $n$ rows, $k$ groups and $d$ coordinates the cost per iteration is $O(nkd)$ with $O(n+kd)$ working space.

```c
#include <curupixa/core.h>

crpx_status split_rows (const double *x, size_t n, size_t d, crpx_partition **groups)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 41, 0);
  /* Split the largest group until each has at most 50 rows or a limit applies. */
  crpx_bisection options = {n, 50, 1, 12, 100, 0};
  return crpx_kmeans_bisect (x, n, d, &options, &rng, groups);
}
```

Each bisection fits two centres in a temporary row block. Reject a proposed split if either child is too small or the reduction in squared error is below the threshold. The size threshold triggers an attempt, so terminal groups can exceed it. For $k$ output groups and at most $I$ iterations per split, worst-case work is $O(kn d I)$ and storage $O(nd)$. Use the returned labels for further independent analyses. All three methods return owned partitions with zero-based labels indexing centre rows or exemplar IDs. Release them with `crpx_partition_free()`.

Use `crpx_kmeans_run_batch()` for independent k-means++ starts on the same rows. Supply a seed, first stream ID, number of starts and an array of that many `crpx_partition *` pointers initialised to `NULL`. Start $i$ uses stream `first_id + i` regardless of [thread budget](parallelism.md). Compare `cost` among successful starts and free each returned partition with `crpx_partition_free()`, including successful outputs from a partially failed batch. Keeping every partition stores one label per row and start.

### Affinity propagation

Call `crpx_affinity_propagation()` with a packed matrix, one finite preference per observation, NULL neighbourhood arrays for dense search, damping (e.g. 0.6), a required run of stable exemplar sets and an iteration limit. Similarities are negative distances with preferences on the diagonal. Larger preferences generally favour more exemplars. Each responsibility subtracts the largest competing similarity plus availability. Availability sums positive incoming responsibilities excluding the recipient, includes the candidate's self-responsibility for other recipients and caps off-diagonal values at zero. Damping retains the specified fraction of the old message. A positive diagonal sum selects an exemplar. Each exemplar represents itself, remaining rows choose their nearest permitted exemplar. Cost sums assigned distances.

For restricted search provide row offsets and sorted candidate IDs, including each row itself. The restriction can change the solution. Two row maxima and column sums reduce each iteration to $O(E)$ work for $E$ allowed entries. Messages occupy $16E$ bytes with eight-byte doubles, plus linear scratch and the caller's packed matrix. If no exemplars cover the data the call returns CONVERGENCE. Stable exemplars do not certify global optimality.

- [Lloyd (1982)](https://doi.org/10.1109/TIT.1982.1056489) describes nearest-centre iteration.
- [Arthur and Vassilvitskii (2007)](https://theory.stanford.edu/~sergei/papers/kMeansPP-soda.pdf) describe squared-distance seeding.
- [Frey and Dueck (2007)](https://doi.org/10.1126/science.1136800) derive the exemplar messages.

## Incomplete distances

`crpx_distance_matrix_complete(source, method, rounds, &copy, &remaining)` returns an owned matrix. Each synchronous round uses observations and earlier rounds to fill NaN pairs. Measured distances stay fixed. Stop on completion, lack of progress or the requested round limit. Inspect remaining before reconstruction. Free the copy with `crpx_distance_matrix_free()`.

For missing $d_{ij}$ choose the smallest candidate over distinct witnesses with all required values present.

| Rule | Candidate | Worst-case time per round |
| --- | --- | --- |
| CRPX_COMPLETE_ULTRAMETRIC | $\max(d_{ik},d_{jk})$ | $O(n^3)$ |
| CRPX_COMPLETE_PATH | $d_{ik}+d_{jk}$ | $O(n^3)$ |
| CRPX_COMPLETE_FOUR_POINT | $\max(d_{ik}+d_{jl},d_{il}+d_{jk})-d_{kl}$ | $O(n^4)$ |

For approximately additive distances, start with four-point completion. In the [20-tip additive benchmark](tree-algorithms.md#distance-kernel-experiments), holding out one pair at a time gave mean absolute errors of 0.021 for four-point, 2.684 for path and 4.011 for ultrametric completion. Four-point took about four to five times as long on this example. These results cover one additive matrix and one missing pair per trial.

Each rule uses quadratic storage. The first adapts the [biomcmc-lib](https://github.com/leomrtns/biomcmc-lib/blob/master/lib/distance_matrix.c) ultrametric witness. Unsupported pairs remain missing. The path sum bounds a metric distance from above. For additive distances the two largest quartet sums coincide, so a quartet gives an upper bound and a resolving witness with unequal cross sums gives equality. Negative candidates are skipped. Noise and repeated imputation can bias estimates. Compare held-out errors before selecting a rule. A known topology permits [least squares on observed entries](rooting.md#incomplete-pair-observations).

- Buneman (1971), *The recovery of trees from measures of dissimilarity*, describes tree metrics and the four-point condition.
- [Criscuolo and Gascuel (2008)](https://doi.org/10.1186/1471-2105-9-166) describe NJ-like reconstruction directly from incomplete distances, an alternative to completion.
