# Graphs, assignment and clustering

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Choose the input that represents your observations. For example, use coordinates to fit [k-means](#centroids-and-exemplars) or pairwise distances to choose [representative observations](#k-medoids). If you already know which pairs are connected, store those edges in a [graph](#shortest-paths-and-spanning-forests). To pair two distinct sets of objects, supply an [assignment cost](#assignment) for each possible match.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Complete missing pairs](#incomplete-distances) | [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_distance_matrix_complete()` |
| [Centroids and exemplars](#centroids-and-exemplars) | [partition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/partition.h) | `crpx_kmeans_fit()`, `crpx_kmeans_fit_batch()`, `crpx_kmeans_bisect()`, `crpx_affinity_propagation_fit()` |
| [Nearest neighbours and landmarks](#nearest-neighbours-and-landmarks) | [neighbours.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/neighbours.h) | `crpx_queue_new()`, `crpx_neighbours_scan()`, `crpx_landmark_row()` |
| [Neighbour scores and prediction](#neighbour-scores-and-prediction) | [neighbours.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/neighbours.h) | `crpx_knn_find_training_neighbours()`, `crpx_knn_reference_new()`, `crpx_knn_score()`, `crpx_knn_classify()` |
| [Minimum-cost pairing](#assignment) · [Ordered subsequences](#ordered-subsequences) | [assignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/assignment.h), [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) | `crpx_assignment_solve_jv()`, `crpx_assignment_solve_hungarian()` |
| [Cached pair queries](#distance-callbacks) | [distance_generator.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_generator.h) | `crpx_distance_generator_new()`, `crpx_distance_generator_get()` |
| [Paths and spanning forests](#shortest-paths-and-spanning-forests) | [graph.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/graph.h) | `crpx_graph_new()`, `crpx_graph_find_shortest_paths_dijkstra()`, `crpx_graph_find_minimum_spanning_forest_prim()`, `crpx_graph_find_minimum_spanning_forest_kruskal()` |
| [Binary merges and linkage](#binary-merges-and-linkage) | [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h), [dendrogram.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dendrogram.h) | `crpx_dendrogram_new()`, `crpx_dendrogram_merges()`, `crpx_dendrogram_new_from_mst()` |
| [Density ordering](#optics) | [clustering_goptics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clustering_goptics.h) | `crpx_optics_order_from_distances()`, `crpx_optics_extract_clusters()` |
| [Density hierarchy](#hdbscan) | [hdbscan.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hdbscan.h) | `crpx_hdbscan_fit_from_distances()`, `crpx_hdbscan_fit_from_mst()`, `crpx_hdbscan_glosh()` |
| [Partition around medoids](#k-medoids) | [kmedoids.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmedoids.h) | `crpx_kmedoids_fit()` |

## Distance callbacks

A distance generator computes distances between numbered samples as you request them. A single pair can have several distances, called components, for example the travel time and the length of a route. Use `crpx_distance_generator_get()` to request one component by its zero-based index. The [k-medoids example](#k-medoids) shows how to supply the calculation.

`crpx_distance_generator_new()` takes sample and component counts, a callback, its data pointer and a cache flag. The callback receives indices `first < second` and fills all components with finite values. A diagonal query gives zero. Negative values are permitted by the generator, though individual clustering methods may require non-negative distances.

With `cache=true` the generator reserves one pointer per unordered pair and allocates the corresponding vector on the first query. This index alone takes quadratic space. Uncached queries reuse one vector. Sample IDs run from zero to `crpx_distance_generator_samples(generator) - 1`. For a complete vector, allocate `crpx_distance_generator_components(generator)` doubles and pass that capacity to `crpx_distance_generator_get_all()`.

When the data change in place, clear cached distances with `crpx_distance_generator_reset()`. To compare another dataset of the same dimensions, use `crpx_distance_generator_set_callback()` to replace the callback and its data pointer together. This also clears the cache. Keep the data alive until all uses finish and release the generator with `crpx_distance_generator_free()`.

A lock serialises callbacks, cache access, resets and callback changes on each generator. A callback that tries to acquire the same generator again on its thread, even through a chain of other callbacks, receives `CRPX_ERROR_INVALID_ARGUMENT`. When using several generators, acquire them in a consistent order across threads and return normally from each callback. Waiting for another thread that needs the current generator can deadlock. The generator reports its own failure after releasing the lock.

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

For $n$ observations supply three separate arrays of $n$ entries, one for output indices and two for temporary storage. The search keeps the smallest possible final value for each attainable length. Binary search finds the longest prefix a new item can extend. Following the stored predecessor indices recovers one longest subsequence. For intervals, compare the new lower bound with preceding upper bounds and retain the smaller ending position for each length. The exact calculation takes $O(n\log n)$ time and $O(n)$ caller-owned storage. Reversed intervals return `CRPX_ERROR_INVALID_ARGUMENT`.

- Fredman (1975), *On computing the length of longest increasing subsequences*, describes the algorithmic basis of the increasing subsequence search. Curupixá extends the same rule to ordered intervals for [linked tips](tanglegrams.md#which-tips-to-remove).

## Assignment

Assignment is minimum-cost bipartite matching. Each row must match one column and each column can be used at most once. A square problem gives a perfect matching. The Jonker–Volgenant (`crpx_assignment_solve_jv()`) and Hungarian (`crpx_assignment_solve_hungarian()`) solvers read a finite non-negative row-major cost matrix with $r$ rows and $c\ge r$ columns. Supply an array `assignment[r]` and a pointer to the total cost. On success `assignment[i]` is the zero-based column matched to row $i$. The column IDs are distinct and the sum of the matched costs is minimal. Ties can give different assignments. Worst-case time is $O(r^2c)$ with $O(r+c)$ scratch space.

```c
#include <curupixa/core.h>

crpx_status match_rows (size_t assignment[2], double *total)
{
  /* Match two rows to distinct columns. Columns 1 and 0 cost 1 + 2. */
  const double costs[] = {4, 1, 8,  2, 6, 9};
  return crpx_assignment_solve_jv (costs, 2, 3, assignment, total);
}
```

For repeated calculations allocate a `crpx_assignment_workspace` with `crpx_assignment_workspace_new()` for the largest required dimensions. Call `crpx_assignment_solve_jv_with_workspace()` for each matrix. Each call resets the matching and the row and column adjustments used to compare costs. You can reuse the storage for unrelated matrices of equal or smaller size. Release it with `crpx_assignment_workspace_free()`. Invalid input or an unrepresentable total leaves the supplied outputs unchanged.

The Jonker–Volgenant implementation adapts PM Larsen's BSD-licensed SciPy `rectangular_lsap.cpp`, commit `2dd345a7824adb2af902d939a7ba9385c4de4351`, to C17 and reusable storage. It follows [Crouse (2016)](https://doi.org/10.1109/TAES.2016.140952). The retained notice is `LICENSES/Assignment-SciPy-BSD-3-Clause.txt`.

## Shortest paths and spanning forests

Use shortest paths to find the cheapest route to each destination from a source. Use a minimum spanning tree (MST) to connect all the vertices of an undirected graph at the smallest total cost. For example, suppose edges AB and BC each cost 2 and AC costs 3. The shortest route from A to C is the direct edge. The minimum spanning tree uses AB and BC, so the route through the tree costs 4.

Construct a graph with `crpx_graph_new()` from edges whose endpoints are integer IDs starting at zero. The constructor copies the edges into arrays listing the neighbours of each vertex. You can supply directed or undirected edges, repeated edges between a pair, loops and zero weights. All weights must be finite. Release the graph with `crpx_graph_free()`.

Call `crpx_graph_find_shortest_paths_dijkstra()` with the source ID and arrays `distances` and `predecessors` of length $V$ for $V$ vertices. Unreachable distances are `INFINITY`. The source and unreachable vertices have predecessor `SIZE_MAX`. Follow predecessors backwards from a destination to recover a path. Negative weights anywhere in the graph give an error. For $E$ edges, the search takes $O((V+E)\log V)$ time and $O(V)$ temporary space.

For a disconnected graph the minimum spanning forest contains one minimum spanning tree per connected component. Both `crpx_graph_find_minimum_spanning_forest_prim()` and `crpx_graph_find_minimum_spanning_forest_kruskal()` allow negative weights. The returned `crpx_spanning_forest` contains its edges, component count and total weight. Release it with `crpx_spanning_forest_free()`. Prim’s algorithm uses a priority queue and takes $O((V+E)\log V)$ time. Kruskal’s algorithm sorts the edges in $O(E\log E)$ time.

Use `crpx_graph_find_minimum_spanning_forest_prim_dense()` for a symmetric weight function that computes pair weights on demand. It takes $O(V^2)$ queries and $O(V)$ extra memory. Return `INFINITY` for an absent edge. Finite negative weights are accepted. [HDBSCAN*](#hdbscan) uses this interface to build a minimum spanning tree with weights that reflect local density. For expensive distances, consider [caching pairs](#distance-callbacks).

- [Dijkstra (1959)](https://doi.org/10.1007/BF01386390). Single-source shortest paths.
- [Prim (1957)](https://doi.org/10.1002/j.1538-7305.1957.tb01515.x) and [Kruskal (1956)](https://doi.org/10.1090/S0002-9939-1956-0078686-7). Minimum spanning trees.

## Binary merges and linkage

A dendrogram records how clusters join, starting with individual observations. Each merge joins two clusters. The linkage rule specifies how to measure the distance from the new cluster to the remaining ones.

Build a `crpx_distance_matrix_t` with `crpx_distance_matrix_new()`. Supply each unordered pair once with `crpx_distance_matrix_set()`. For $n$ observations the packed matrix stores only one triangle, using $n(n-1)/2$ doubles. The diagonal is zero. Other entries start as `NAN` and must be finite and non-negative before calling `crpx_dendrogram_new()`.

Use `crpx_distance_matrix_size()` for the number of observations and `crpx_distance_matrix_get()` to look up one pair. To scan all pairs, borrow the lower triangle with `crpx_distance_matrix_data()`. Entries follow row order, starting with $(1,0),(2,0),(2,1)$. Its optional count gives the number of stored doubles. The matrix owns this array.

To try changes on an independent copy, use `crpx_distance_matrix_clone()`. To reuse storage, `crpx_distance_matrix_fill()` assigns the same value to every off-diagonal entry. For example, fill with `NAN` before entering a new set of measurements.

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

For clusters $A$ and $B$ of sizes $n_A$ and $n_B$, denote the current distances to $C$ by $d_{AC}$ and $d_{BC}$. Average linkage is the unweighted pair group method with arithmetic mean (UPGMA).

| `crpx_dendrogram_method()` | Distance from the merged cluster $A\cup B$ to $C$ |
| --- | --- |
| `CRPX_LINKAGE_SINGLE` | Minimum of the two previous distances |
| `CRPX_LINKAGE_COMPLETE` | Maximum of the two previous distances |
| `CRPX_LINKAGE_AVERAGE` (UPGMA) | $(n_A d_{AC}+n_B d_{BC})/(n_A+n_B)$, weighting each observation equally |

To find a pair to merge, follow the nearest neighbour of each successive cluster until two clusters are each other’s nearest neighbours. On ties prefer the preceding cluster in this chain. Each merge has height half the linkage dissimilarity. Independent subtrees can finish in any height order. For a cut at dissimilarity $t$, process all merges of height at most $t/2$. All three rules take $O(n^2)$ time and scratch space. The retained merge table takes $O(n)$ space.

### Additional linkage rules

Pass `CRPX_LINKAGE_WPGMA` for the weighted pair group method with arithmetic mean (WPGMA). This gives both merged clusters equal weight even when their sizes differ. Ward, centroid and median require ordinary Euclidean distances. For distances $x,y$ to a remaining cluster of size $c$, merge distance $z$ and merging sizes $a,b$, Ward updates to $\sqrt{((a+c)x^2+(b+c)y^2-cz^2)/(a+b+c)}$. Ward and WPGMA also use the quadratic chain algorithm.

Centroid and median update to $\sqrt{p x^2+(1-p)y^2-p(1-p)z^2}$ with $p=a/(a+b)$ or $p=1/2$ respectively. Their heights can decrease. The global minimum search costs $O(n^3)$ time and $O(n^2)$ space. When a parent lies below a child, the corresponding branch length is negative (a height inversion). Curupixá retains these signs. Cutting by height alone can then give an inconsistent partition.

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
  crpx_status s = crpx_graph_find_minimum_spanning_forest_prim_dense (n, distance, data, &mst);
  if (s == CRPX_OK) s = crpx_dendrogram_new_from_mst (mst, out);
  crpx_spanning_forest_free (mst);
  return s;  /* Release a successful result with crpx_dendrogram_free(). */
}
```

Dense Prim uses $O(n^2)$ queries and $O(n)$ scratch space. Conversion takes $O(n\log n)$ time and $O(n)$ space. You can also pass the result of `crpx_graph_find_minimum_spanning_forest_prim()` or `crpx_graph_find_minimum_spanning_forest_kruskal()`. The converter checks connectivity, edge indices, cycles and weights. Verifying minimality requires the original graph.

### Neighbour joining

Use `CRPX_JOIN_NJ` for neighbour joining (NJ) or `CRPX_JOIN_BIONJ` for BioNJ to estimate an unrooted tree from distances. The merge rows store branch lengths. There is no common height for the tips. With $r>2$ active clusters and row sums $s_i$, minimise $(r-2)d_{ij}-s_i-s_j$. The limb to $i$ has length $(d_{ij}+(s_i-s_j)/(r-2))/2$ and the other limb receives the remainder. NJ averages the two limb-adjusted distances to each remaining cluster. BioNJ uses their estimated variances to choose a weight. Both take $O(n^3)$ time and $O(n^2)$ storage.

When two clusters remain, bisect their connecting edge for storage. Set `preserve_negative` to `true` to retain estimated limbs. With `false`, a negative limb becomes zero and the other receives the non-negative part of the pair distance. Subsequent reductions still use the original estimates. To attach labels and retain the correct rootedness use [conversion to a phylogenetic tree](distances.md#distance-based-construction).

- [Murtagh (1983)](https://doi.org/10.1093/comjnl/26.4.354). Hierarchical clustering algorithms and nearest-neighbour chains.
- [Gower and Ross (1969)](https://doi.org/10.2307/2346439). Equivalence of minimum spanning trees and single linkage.
- [Saitou and Nei (1987)](https://doi.org/10.1093/oxfordjournals.molbev.a040454). Neighbour joining.
- [Gascuel (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a025808). BioNJ variance reduction.

## OPTICS

OPTICS (Ordering Points To Identify the Clustering Structure) orders observations so that you can examine dense groups at several distance thresholds. Set a maximum search radius `epsilon` and choose `min_points` between 1 and the number of observations. An observation is a core point when its neighbourhood within the radius contains at least that many observations, including itself.

The core distance is the smallest radius reaching that count. From a core point $i$, the reachability distance to a neighbour $j$ is the larger of the core distance at $i$ and the distance between $i$ and $j$. OPTICS visits a point with the smallest reachability distance from previously visited core points, starting a new search when there are no reachable neighbours.

`crpx_optics_order_from_distances()` scans a distance generator and maintains a heap of reachability values. The scan makes $O(n^2)$ distance queries and uses $O(n)$ scratch space. Heap updates add $O(M\log n)$ work for $M$ neighbourhood links.

To use a spatial index, call `crpx_optics_order_from_neighbours()` with a function that lists nearby observations. Supply all other samples within the inclusive radius, once each, as sample IDs and distances. The query point itself is implicit and counts towards `min_points`. This permits a downstream k-d tree, metric index or precomputed neighbourhood graph to avoid the full scan. The callback need not sort its output. Equal reachability values use sample ID, so callback output order does not change the ordering.

To draw a reachability plot, read `crpx_optics_size()` entries from `crpx_optics_order()`. At position $i$, use the original sample ID `order[i]` to index the array from `crpx_optics_reachability_distances()`. The same ID indexes `crpx_optics_core_distances()` and `crpx_optics_predecessors()`. Undefined distances are `INFINITY` and a missing predecessor is `SIZE_MAX`. The ordering owns all four arrays.

For density-based spatial clustering of applications with noise (DBSCAN), call `crpx_optics_extract_clusters()` at any radius up to the search radius. Clusters connect neighbouring core points and include adjacent border points. A border point can join even when it occurs before its first adjacent core point in the ordering. The output labels follow the original sample order, beginning at zero with `SIZE_MAX` for noise. Release the ordering with `crpx_optics_free()`. Radius-query failures propagate to the caller. [Ankerst et al. (1999)](https://doi.org/10.1145/304182.304187) describe the OPTICS ordering.

## HDBSCAN*

Use hierarchical density-based clustering (HDBSCAN*) to extract groups that persist over a range of neighbourhood radii. Call `crpx_hdbscan_fit_from_distances()` with a distance generator and component, `min_points` for the density calculation, a minimum cluster size between 2 and $n$, a selection method and `allow_single_cluster`.

For each sample, rank all observations by distance, counting the sample itself at rank 1. The core distance is the distance at rank `min_points`. The mutual reachability distance between two samples is the maximum of their ordinary distance and both core distances. Curupixá obtains a minimum spanning tree (MST) of those weights using `crpx_graph_find_minimum_spanning_forest_prim_dense()`. As the distance threshold decreases, removing heavier edges divides the tree into smaller components. The condensed hierarchy records clusters meeting the minimum size and the points that leave them. This takes $O(n^2)$ distance queries and $O(n)$ extra memory. Optional distance caching adds quadratic storage.

`crpx_hdbscan_fit_from_mst()` accepts a connected mutual-reachability MST computed elsewhere. You can reuse a stored MST or build one using an external nearest-neighbour index. The function checks the tree's structure and weights. The supplied MST and core-distance convention must describe the intended calculation. An MST of the original distances generally gives a different hierarchy.

At a positive distance threshold $d$, define density as $\lambda=1/d$. The stability of a cluster sums, over its members, the increase in density from the cluster’s formation until each member leaves. Excess-of-mass selection (`CRPX_HDBSCAN_EOM`) chooses non-overlapping clusters that maximise their summed stability. Leaf selection (`CRPX_HDBSCAN_LEAF`) chooses non-root leaves of the condensed hierarchy. EOM can select the root only when `allow_single_cluster` is true. In that case points that left before its last density level remain noise. Labels index the returned `selected_clusters` and `stabilities` arrays. Noise is `SIZE_MAX` with membership zero. Membership strength is survival density relative to the selected cluster's maximum density, capped at one. Interpret this value as relative persistence within the cluster.

Each edge of the condensed hierarchy records the parent cluster, child cluster or point, child size and density. Point IDs run from zero to $n-1$. Cluster IDs start at $n$. Release the result with `crpx_hdbscan_free()`. Zero distances can produce infinite densities and stabilities. Membership strengths remain finite, including for identical observations. Internal density arithmetic uses `long double`. The returned densities and stabilities may overflow to infinity when the corresponding mathematical value exceeds their range.

For an outlier score on every point, including noise, pass the completed hierarchy and a caller-owned array of length $n$ to `crpx_hdbscan_glosh(result, scores)`. The Global-Local Outlier Score from Hierarchies (GLOSH) is $1-\lambda_i/\lambda_{\max}$, where $\lambda_i$ is the density at which point $i$ leaves its last cluster. The maximum includes the cluster's descendants. Thus a point leaving at density 1/8 in a subtree reaching density 1 scores 0.875. Equal densities give zero even when both are infinite. The reverse scan through the condensed edges takes linear time and scratch space and gives the same scores for either flat selection method. See also [other outlier scores](outliers.md).

All equal-weight edges are processed as one split before the minimum-size rule is applied. A point leaving at that split contributes to the parent cluster’s stability. This avoids zero-lifetime clusters and makes results independent of edge ordering at ties. Implementations that process tied merges one at a time can return different boundary labels or membership normalisations, even on otherwise continuous data because mutual-reachability weights repeat core distances. For the hierarchy and stability definitions see [Campello et al. (2015)](https://doi.org/10.1145/2733381).

## K-medoids

A medoid is a representative chosen from the observations. Partitioning Around Medoids (PAM) seeks $k$ representatives that minimise the sum of distances from each observation to its nearest representative. Supply `crpx_kmedoids_fit()` with a distance generator, component index, $k$, optional initial medoid IDs and a limit on accepted swaps. For `NULL` starting IDs the deterministic BUILD procedure adds the candidate giving the greatest reduction in total distance at each step.

```c
#include <curupixa/core.h>
#include <math.h>
#include <stdio.h>

static crpx_status separation (void *data, size_t i, size_t j, double *out, size_t count)
{
  const double *x = data;
  (void)count;  /* The generator below requests one component per pair. */
  out[0] = fabs (x[i] - x[j]);
  return CRPX_OK;
}

int main (void)
{
  double x[] = {0, 1, 2, 10, 11, 12};
  crpx_distance_generator_t pairs = NULL;
  crpx_kmedoids *fit = NULL;
  /* Six observations. Recompute these inexpensive distances as needed. */
  crpx_status s = crpx_distance_generator_new (6, 1, separation, x, false, &pairs);
  if (!s) s = crpx_kmedoids_fit (pairs, 0, 2, NULL, 20, &fit);
  if (!s) {
    /* The representatives are at 1 and 11, with total distance 4. */
    for (size_t i = 0; i < fit->clusters; ++i)
      printf ("Representative %.0f\n", x[fit->medoids[i]]);
    printf ("Total distance %.0f\n", fit->cost);
  }
  crpx_kmedoids_free (fit);
  crpx_distance_generator_free (pairs);
  return s != CRPX_OK;
}
```

For observation `i`, `fit->labels[i]` indexes the medoid array, so `fit->medoids[fit->labels[i]]` is the original row ID of its representative. Each medoid represents itself even if observations coincide. The result also contains the individual distances, total cost, number of accepted swaps and convergence flag.

For each proposed new medoid, FastPAM1 compares the cost of replacing each existing medoid. It reuses sums and each point’s distances to its two nearest medoids. Each swap search takes $O(n^2+nk)$ work and $O(n+k)$ scratch memory. Deterministic BUILD takes $O(kn^2)$ work. Accepted swaps decrease the objective. Changes below a scale-dependent bound for summation round-off are ignored. A result with `converged=false` is usable, but the supplied swap limit was reached before a local optimum was established. A limit of zero evaluates the initial medoids. For multiple starts, repeat the call with different initial IDs.

[Schubert and Rousseeuw (2021)](https://doi.org/10.1016/j.is.2021.101804) derive the FastPAM1 swap equations.

## Validation and measured costs

The C tests compare rectangular assignment with exhaustive enumeration and the retained Hungarian solver, Dijkstra with Floyd–Warshall on directed and undirected random graphs, and FastPAM1 with brute-force PAM swap searches. They also exercise negative MST weights, zero edges, disconnected graphs, callback failures, duplicate observations, indexed/full-scan OPTICS equivalence and a 10,000-point hierarchy without recursion.

Pass the path to the shared Core library to `tests/check_graph_clustering_reference.py`. It needs NumPy, SciPy and scikit-learn in its Python environment. It checks 500 assignments against SciPy and 480 HDBSCAN configurations against a separate calculation that repeatedly cuts a SciPy MST and finds connected components. In the recorded run all 480 agreed with the simultaneous-cut calculation. Of these, 401 also agreed exactly with scikit-learn's labels and membership strengths. Differences occurred at tied splits. All tested configurations without tied core-distance merges agreed, including both selection methods. The reference packages used were SciPy 1.18.1 and scikit-learn 1.9.1.

Local release-build timings, after warm-up, put 256-by-256 integer-cost assignments at about 4.5–4.6 ms for the retained Hungarian solver and 2.7 ms for Jonker–Volgenant with a retained workspace. On 2,500 evenly spaced one-dimensional points, radius two and `min_points=3`, the previous uncached OPTICS implementation took about 172–179 ms and the revised full scan 88–91 ms. A direct indexed radius callback took about 0.14–0.29 ms. These timings apply to the tested inputs and hardware. Index construction and other distance functions can change the comparison.

## Nearest neighbours and landmarks

Use `crpx_queue_new()` to create a priority queue of capacity $k$ that retains the best $k$ scores and IDs. The default order favours smaller distances, breaking ties by smaller ID. A comparator can change their priority. `crpx_queue_push()` replaces the worst retained item only when the new item improves the set. Read the current size with `crpx_queue_size()` and the worst item with `crpx_queue_peek()`. `crpx_queue_pop()` removes that item. Both peek and pop return `CRPX_ERROR_NOT_FOUND` for an empty queue. Call `crpx_queue_clear()` between queries and free the queue after the last scan. Scanning $n$ references costs at most $O(n\log(k+1))$ heap work and $O(k)$ storage plus distance evaluations.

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

For one query, call `crpx_neighbours_scan()` on successive blocks of reference rows using the same default queue. A callback may truncate only when the distance strictly exceeds its bound. Equal scores favour smaller IDs. For every hit within an inclusive radius, pass a `NULL` queue and a callback to receive each match. On callback failure earlier updates remain visible.

A landmark is a fixed reference observation. Represent a new observation by its distances to the same landmarks in the same order as all other rows. `crpx_landmark_row()` computes $m$ exact distances to arbitrary reference IDs in caller order. Generate one row at a time or fill an $n$ by $m$ feature matrix. The Euclidean distance between two such rows approximates the separation between the original observations and may have a different scale. For metrics the largest absolute coordinate difference lower-bounds the original distance by the triangle inequality. Check this assumption before using an approximate subtree prune and regraft distance (dSPR).

`crpx_landmarks_select()` selects distinct observations from the dataset using a worker’s random stream. Uniform, farthest-first and squared-distance sampling need $O(n)$ scratch and at most $O(nm)$ work. The latter two update nearest distances incrementally. For a fixed starting point, a curve of covering radii or a budget for outliers, see [Choosing subsets](diversity.md#distances).

- [Gonzalez (1985)](https://doi.org/10.1016/0304-3975(85)90224-5) describes farthest-first traversal for metric clustering.

## Neighbour scores and prediction

Use the $k$ nearest neighbours of an observation to estimate how isolated it is, predict a class or estimate a quantitative response. A large distance to neighbour $k$ indicates isolation on the scale of the whole dataset. A large local outlier factor (LOF) indicates a sparse neighbourhood relative to neighbouring observations. These measures can disagree when groups have different densities.

### Training observations and new queries

With `crpx_knn_find_training_neighbours()`, each reference observation has a row of neighbours. Its own ID is excluded. With `crpx_knn_find_query_neighbours()`, each new query is compared with the full, fixed reference set. A query and a reference can share the same numeric ID because their IDs index separate collections. Supply a [bounded distance callback](#nearest-neighbours-and-landmarks) or use `crpx_matrix_distance()` with a packed matrix for training.

```c
#include <curupixa/core.h>
#include <math.h>

static crpx_status line_distance (void *data, size_t i, size_t j, double bound, double *d)
{
  const double *x = data;
  (void)bound;  /* Computing the exact distance here costs one subtraction. */
  *d = fabs (x[i] - x[j]);
  return CRPX_OK;
}

crpx_status local_scores (crpx_knn_scores *training, crpx_knn_scores *query)
{
  double x[] = {0, 1, 2, 10, 0};  /* The final position is an independent query. */
  crpx_neighbour rows[4 * 3], held_out[2];
  crpx_knn_reference *ref = NULL;
  crpx_status s = crpx_knn_find_training_neighbours (4, 3, line_distance, x, rows);
  /* Borrow the first two neighbours of each row. Reuse the scan later for k=3. */
  if (!s) s = crpx_knn_reference_new (4, 3, 2, rows, &ref);
  if (!s) s = crpx_knn_score (ref, rows + 3 * 3, training);  /* Position 10. */
  if (!s) s = crpx_knn_find_query_neighbours (4, 2, 4, 1, line_distance, x, held_out);
  if (!s) s = crpx_knn_score (ref, held_out, query);  /* Includes the zero distance. */
  crpx_knn_reference_free (ref);
  return s;
}
```

The training observation at 10 has distances 8 and 9 and LOF about 4.96. The query at 0 has distances 0 and 1 and LOF 0.875. Inserting the query into the training set could change the other observations' scores.

Allocate $nK$ `crpx_neighbour` entries for $n$ training rows of width $K<n$. Each row contains exactly $K$ distinct reference IDs in increasing order of distance and then ID. This fixed count resolves boundary ties differently from including every observation at the boundary. For $m$ new queries, supply $mk$ entries and the first query ID. Scanning costs $O(n\log(K+1))$ work per training row and $O(K)$ scratch, plus the distance evaluations. A failed scan leaves completed rows available.

`crpx_knn_reference_new(n, stride, k, rows, &ref)` also accepts precomputed training rows. It checks the first $k$ entries of each, including valid IDs, order, finite non-negative distances and absence of repeated IDs or self matches. Check the accuracy of any approximate search separately. Building the reverse lists and local scales costs $O(nk)$ time and space. Keep the rows unchanged until `crpx_knn_reference_free()`. When supplying query rows from another search, ensure that each ID occurs at most once. Query scoring checks bounds and order in a single pass. Concurrent readers may share the reference with separate output arrays and thread-safe callback data.

### Local scales and outlier scores

`crpx_knn_score()` reads $k$ distinct neighbours and returns scores in $O(k)$ time. Fields `nearest`, `kth`, `mean`, `median` and `rms` (root mean square) are in distance units. For a row $i$, write $N_i$ for its neighbours, $r_i$ for `kth` and $R_i$ for `rms`. The following ratios use $0/0=1$ for two identical zero scales and positive divided by zero gives infinity. Check for these cases before averaging scores.

| Field | Calculation and interpretation |
| --- | --- |
| `lof` | Compute mean reachability distance $a_i=k^{-1}\sum_{j\in N_i}\max(d_{ij},r_j)$. Average $a_i/a_j$ over $j\in N_i$. Values near one indicate similar local densities. |
| `simplified_lof`, `radius_ratio` | Use the same mean of ratios, replacing $a$ by the mean raw distance or by the radius $r$, respectively. |
| `plof` | Probabilistic local outlier factor $R_i/\operatorname{mean}_{j\in N_i} R_j - 1$. A positive value means greater spread. |
| `dimension` | Local intrinsic dimension $(k-1)/\sum_{j\in N_i}\log(r_i/d_{ij})$ under approximately uniform sampling in a small Euclidean neighbourhood. Returns NaN for $k=1$, any zero distance or all distances equal. |

For a bounded local outlier probability (LoOP) score, call `crpx_knn_loop_score(ref, scores.plof, lambda, &value)`. With $\sigma$ the training root mean square of `plof`, the result is $\max(0,\operatorname{erf}(\mathrm{plof}/(\sqrt{2}\lambda\sigma)))$. A common choice is $\lambda=3$. A zero $\sigma$ gives one for positive scores and zero otherwise. Infinite training scores return `CRPX_ERROR_NUMERIC` here. LoOP requires its own assessment of calibration before interpreting values as probabilities.

For additional geometry, `crpx_knn_geometry()` needs a symmetric distance between reference IDs and $k$ doubles of scratch. The local distance-based outlier factor (LDOF) divides mean query distance by the mean distance between pairs of neighbours. It is undefined (NaN) for $k=1$. During the same $O(k^2)$ calculation, grow a minimum spanning tree from the query. The average chaining distance weights successive edge lengths by $k,k-1,\ldots,1$, divided by the sum of those weights. Ties favour earlier row positions. Compute this distance once for every training row. `crpx_knn_cof()` gives the connectivity-based outlier factor (COF) by dividing a row's chaining distance by the mean chaining distance of its neighbours.

### Directed edges and predictions

`crpx_knn_incoming()` gives a borrowed list of IDs that include a training observation among their neighbours. A small count is the criterion for outlier detection using in-degree number (ODIN). `crpx_knn_connectivity()` counts reciprocal links and computes the influenced outlierness (INFLO) score by averaging $r_i/r_j$ over the union of outgoing and incoming neighbours, including each ID once. For in-degree $h$, this costs $O(h+k\log(h+1)+k)$. `crpx_knn_shared()` counts shared outgoing neighbours of two observations and divides this count $c$ by $2k-c$ for Jaccard similarity. Binary searches of reverse lists take $O(k\log(n+1))$ time.

`crpx_knn_classify()` uses one vote per neighbour. Supply a label for each reference and an output count for each class, numbered from zero. Tied winners favour the lowest label. For class proportions $p_c$ among the neighbours, the entropy $-\sum_{p_c>0}p_c\log p_c$ is in nats. For $C$ classes the work is $O(k+C)$. `crpx_knn_regress()` instead averages the neighbours' finite responses in $O(k)$ time. Both functions accept training or new query rows directly.

- [Breunig et al. (2000)](https://doi.org/10.1145/342009.335388) derive LOF. [Schubert et al. (2014)](https://doi.org/10.1007/s10618-012-0300-z) compare local scale definitions.
- [Kriegel et al. (2009)](https://doi.org/10.1145/1645953.1646195) describe LoOP. Levina and Bickel (2004), *Maximum likelihood estimation of intrinsic dimension*, derive the local dimension estimate.
- Zhang, Hutter and Jin (2009), *A new local distance-based outlier detection approach for scattered real-world data*, introduce LDOF. Tang et al. (2002), *Enhancing effectiveness of outlier detections for low density patterns*, introduce COF.
- Hautamäki, Kärkkäinen and Fränti (2004), *Outlier detection using k-nearest neighbour graph*, describe ODIN. Jin et al. (2006), *Ranking outliers using symmetric neighborhood relationship*, describe INFLO.
- Jarvis and Patrick (1973) describe clustering by shared neighbours. Cover and Hart (1967) analyse nearest-neighbour classification and Stone (1977) studies nonparametric regression.

## Centroids and exemplars

For [e-means, spherical and mini-batch clustering](centroids.md) use `crpx_centroids_fit()`. To improve an existing Euclidean partition one transfer at a time, use `crpx_centroids_refine()`.

Use `crpx_kmeans_fit()` to partition coordinate rows around group means (centroids). Store finite Euclidean coordinates row by row. Supply distinct starting row IDs or pass `NULL` with an initialised random stream for k-means++. With this option the first centre is drawn uniformly and each subsequent centre is drawn in proportion to squared distance from the nearest existing centre. Each Lloyd iteration assigns points to nearest centres and replaces each centre by its cluster mean. Tied assignments retain their label. Empty groups take the largest residual from a group with several points. The cost is the sum of squared residuals. The result is a local solution. Check `converged` before interpreting an iteration-limited partition. With $n$ rows, $k$ groups and $d$ coordinates the cost per iteration is $O(nkd)$ with $O(n+kd)$ working space.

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

For bisecting k-means, `crpx_kmeans_bisect()` repeatedly splits the largest eligible group. Each bisection fits two centres in a temporary row block. Reject a proposed split if either child is too small or the reduction in squared error is below the threshold. The size threshold triggers an attempt, so terminal groups can exceed it. For $k$ output groups and at most $I$ iterations per split, worst-case work is $O(kn d I)$ and storage $O(nd)$. Use the returned labels for further independent analyses. Ordinary and bisecting k-means and affinity propagation return owned partitions with zero-based labels indexing centre rows or exemplar IDs. Release them with `crpx_partition_free()`.

Use `crpx_kmeans_fit_batch()` for independent k-means++ starts on the same rows. Supply a seed, first stream ID, number of starts and an array of that many `crpx_partition *` pointers initialised to `NULL`. Start $i$ uses stream `first_id + i` regardless of [thread budget](parallelism.md). Compare `cost` among successful starts and free each returned partition with `crpx_partition_free()`, including successful outputs from a partially failed batch. Keeping every partition stores one label per row and start.

### Affinity propagation

Affinity propagation finds representative observations (exemplars) by exchanging numerical messages between candidates. Call `crpx_affinity_propagation_fit()` with a packed distance matrix, one finite preference per observation, `NULL` neighbourhood arrays for dense search, damping (e.g. 0.6), a required run of stable exemplar sets and an iteration limit. Similarities are negative distances with preferences on the diagonal. Larger preferences generally favour more exemplars. A responsibility measures how strongly a row favours a candidate. Compute it by subtracting the largest competing sum of similarity and availability from that candidate’s similarity. Availability sums positive incoming responsibilities excluding the recipient, includes the candidate's self-responsibility for other recipients and caps off-diagonal values at zero. Damping retains the specified fraction of the old message. Select a candidate when its diagonal responsibility plus its diagonal availability is positive. Each exemplar represents itself. Remaining rows take their nearest permitted exemplar. Cost sums assigned distances.

For restricted search provide row offsets and sorted distinct candidate IDs, including each row itself and at least one other candidate. The restriction can change the solution. Two row maxima and column sums reduce each iteration to $O(E)$ work for $E$ allowed entries. Messages occupy $16E$ bytes with eight-byte doubles, plus linear scratch and the caller's packed matrix. If no exemplars cover the data the call returns `CRPX_ERROR_CONVERGENCE`. Stable exemplars do not certify global optimality.

- [Lloyd (1982)](https://doi.org/10.1109/TIT.1982.1056489) describes nearest-centre iteration.
- [Arthur and Vassilvitskii (2007)](https://theory.stanford.edu/~sergei/papers/kMeansPP-soda.pdf) describe squared-distance seeding.
- [Frey and Dueck (2007)](https://doi.org/10.1126/science.1136800) derive the exemplar messages.

## Incomplete distances

If only some pairs have measured distances, use `crpx_distance_matrix_complete(source, method, rounds, &copy, &remaining)` to estimate missing values in an independent matrix. Each synchronous round uses observations and earlier rounds to fill NaN pairs. Measured distances stay fixed. Stop on completion, lack of progress or the requested round limit. Check `remaining`, the number of pairs still missing, before reconstruction. Free the copy with `crpx_distance_matrix_free()`.

For a missing distance $d_{ij}$, consider other observations $k$ or distinct pairs $k,l$ with all required distances available. Take the smallest non-negative candidate in the chosen row of the table.

| Rule | Candidate | Worst-case time per round |
| --- | --- | --- |
| `CRPX_COMPLETE_ULTRAMETRIC` | $\max(d_{ik},d_{jk})$ | $O(n^3)$ |
| `CRPX_COMPLETE_PATH` | $d_{ik}+d_{jk}$ | $O(n^3)$ |
| `CRPX_COMPLETE_FOUR_POINT` | $\max(d_{ik}+d_{jl},d_{il}+d_{jk})-d_{kl}$ | $O(n^4)$ |

For approximately additive distances, start with four-point completion. In the [20-tip additive benchmark](tree-algorithms.md#distance-kernel-experiments), holding out one pair at a time gave mean absolute errors of 0.021 for four-point, 2.684 for path and 4.011 for ultrametric completion. Four-point took about four to five times as long on this example. These results cover one additive matrix and one missing pair per trial.

Each rule uses quadratic storage. The first adapts the [biomcmc-lib](https://github.com/leomrtns/biomcmc-lib/blob/master/lib/distance_matrix.c) ultrametric rule. Unsupported pairs remain missing. The path sum bounds a metric distance from above. For additive distances the two largest quartet sums coincide, so a quartet gives an upper bound and a pair $k,l$ with unequal cross sums gives equality. Negative candidates are skipped. Noise and repeated imputation can bias estimates. Compare held-out errors before selecting a rule. A known topology permits [least squares on observed entries](rooting.md#incomplete-pair-observations).

- Buneman (1971), *The recovery of trees from measures of dissimilarity*, describes tree metrics and the four-point condition.
- [Criscuolo and Gascuel (2008)](https://doi.org/10.1186/1471-2105-9-166) describe NJ-like reconstruction directly from incomplete distances, an alternative to completion.
