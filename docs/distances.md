# Tree distances and reconstruction

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

For two trees on the same taxa, choose a distance according to what could differ. Robinson–Foulds (RF) distance counts clades or splits present in just one tree. To estimate how many subtree pruning and regrafting moves separate the trees, use the approximate distance (dSPR). Branch scores also reflect changes in length. Path differences measure how far apart the tips lie, and cophenetic distances measure how much of each path the tips share. If your input is a distance matrix, go to [distance-based construction](#distance-based-construction) to infer a tree.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [RF](#rf-distance) · [Path lengths](#path-matrices) | [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h), [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_tree_rf_distance()`, `crpx_tree_patristic_matrix()` |
| [Groups of tips and diversity shares](#groups-of-tips-and-diversity-shares) | `topology_distance.h` | `crpx_tree_group_distance_sums()`, `crpx_tree_silhouette()`, `crpx_tree_tip_diversity_shares()` |
| [Branch scores, path difference and cophenetic distances](#tree-comparisons) · [Many trees](#one-reference-and-many-trees) | [tree_comparison.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_comparison.h), [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()`, `crpx_tree_comparison_new()` |
| [Split RF and assignment](#choosing-a-distance) | [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h), [splitset_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/splitset_distances.h) | `crpx_splitset_new_from_tree()`, `crpx_splitset_compare()` |
| [Approximate dSPR](#greedy-dspr-and-hdist-conventions) · [Many trees](#one-reference-and-many-trees) | [spr_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) | `crpx_tree_spr_distance()`, `crpx_spr_compare_packed()` |
| [Triplets and quartets](#ordinary-quartet-comparisons) | [quartet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quartet_distance.h), [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_tree_quartet_distance()`, `crpx_tree_triplet_distance()` |
| [Linkage, UPGMA, NJ and BioNJ](#distance-based-construction) | [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_new_upgma()`, `crpx_tree_new_neighbour_joining()`, `crpx_tree_new_bionj()` |
| [Balanced minimum evolution](#balanced-minimum-evolution) | [minimum_evolution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimum_evolution.h) | `crpx_bme_score()`, `crpx_bme_optimise_nni()` |

For trees with several gene copies per species, see [gene-to-species comparisons](paralogs.md#mapped-tree-distances). For linked tip orders or tips whose removal improves agreement, see [tanglegrams](tanglegrams.md) and [taxon scores](taxon-scores.md).

## RF distance

The [Robinson–Foulds distance](https://doi.org/10.1016/0025-5564(81)90043-2) counts groups found in exactly one tree. Pass `true` as the third argument of `crpx_tree_rf_distance()` to compare rooted clades, the descendant tips of each internal node. Both trees must be logically rooted. Pass `false` to compare the two sets of tips separated by each edge (an unrooted split), regardless of the stored roots.

```c
#include <curupixa/phylogenetics.h>

crpx_status split_distance (const crpx_tree *a, const crpx_tree *b, size_t *rf)
{
  /* Compare unrooted bipartitions even when both trees carry roots. */
  return crpx_tree_rf_distance (a, b, false, rf);
}
```

For example, the unrooted trees `((A,B),C,D)` and `((A,C),B,D)` each have one internal split, and the splits differ. Their RF distance is two. Both trees must have the same set of unique tip names. The comparison ignores child order, internal labels, edge lengths and trivial groups such as a single tip. Repeated groups along unary paths count once. Either side of a split identifies the same split. Storing the descendant sets as bits takes $O(V\lceil T/64\rceil)$ words for $V$ nodes and $T$ tips.

## Path matrices

The patristic distance between tips is the sum of lengths on the path connecting them. In [`topology_distance.h`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) you can measure one path or every pair of tips. The calculation supports unary nodes and multifurcations, excludes the root stem and gives the same answer under either interpretation of the root.

For a complete matrix, merge lists of descendant tips in postorder. Add the two downward distances where each pair of paths meets. This avoids subtracting two potentially large root distances. Each pair is written once. Rows follow increasing tip IDs.

Use `crpx_tree_patristic_distance()` for one path. With `crpx_tree_patristic_matrix()` pass `NAN` from `<math.h>` to require lengths, or supply a finite non-negative replacement for each absent length. A replacement of one counts edges on a length-free tree. In a partially annotated tree it combines measured and imputed edges. The packed matrix stores one value per unordered pair, with linear working space and $O(VT)$ work for $V$ nodes and $T$ tips. This example assumes at least two tips.

```c
#include <curupixa/phylogenetics.h>

crpx_status first_pair (const crpx_tree *tree, double *distance)
{
  crpx_distance_matrix_t matrix = NULL;
  crpx_node_id *order = NULL;
  /* Rows follow increasing leaf IDs. Look up their labels via order[0] and order[1]. */
  crpx_status status = crpx_tree_patristic_matrix (tree, 1.0, &matrix, &order);
  if (status == CRPX_OK) status = crpx_distance_matrix_get (matrix, 0, 1, distance);
  crpx_tree_node_ids_free (order);
  crpx_distance_matrix_free (matrix);
  return status;
}
```

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_distance_matrix_new()`, `crpx_distance_matrix_set()`, `crpx_distance_matrix_get()`, `crpx_species_distances_add_genes()` | Use non-negative distances, a zero diagonal and `NAN` for missing pairs. When pooling by species, keep means, minima and counts separately. Missing pairs are skipped and the complete map is checked before mutation. `SIZE_MAX` excludes a gene. |
| [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()`, `crpx_tip_correspondence_free()` | Match the same unique tip names in both trees. Missing tips produce an error. Supply explicit maps for gene copies. |

## Groups of tips and diversity shares

To check whether a proposed classification agrees with a tree, give each tip its group label. A positive silhouette width means that the other members of its group are on average closer than the members of any competing group. A negative width identifies a tip closer on average to another group. For example, compare taxonomic classifications with the tree inferred from a marker. A long branch can also contribute substantial phylogenetic diversity. To quantify that contribution, compute each tip’s share of the total length.

Supply the exact tip count $n$ and arrays in increasing tip node ID, as in `crpx_tree_patristic_matrix()`. Supply every group label from zero to $k-1$. The second argument in all three calls selects the distance. Use `true` for measured lengths or `false` for unit edges even if lengths are present. Measured lengths must be complete and non-negative. An absent length gives `CRPX_ERROR_NOT_FOUND`. In unit mode, count each side of a binary storage root on an unrooted tree as half an edge. Both modes preserve unary paths and multifurcations and exclude the stem above the root.

```c
#include <curupixa/phylogenetics.h>

crpx_status check_groups (double *mean, double shares[4])
{
  crpx_tree *tree = NULL;
  crpx_status s = crpx_tree_new_from_newick ("[&U]((A:1,B:1):4,C:1,D:1);", &tree, NULL);
  /* Increasing tip IDs here give A, B, C, D. Group the two pairs. */
  const size_t labels[] = {0, 0, 1, 1};
  crpx_silhouette items[4];
  if (s == CRPX_OK) s = crpx_tree_silhouette (tree, true, labels, 4, 2, items, mean);
  /* Every tip has within = 2, between = 6 and width = 2/3. */
  if (s == CRPX_OK) s = crpx_tree_tip_diversity_shares (tree, true, 4, shares);
  /* Each tip receives 2 of the 8 length units, including a share of the internal edge. */
  crpx_tree_free (tree);
  return s;
}
```

All arrays belong to the caller. Read results only after success. To use the sums directly, call `crpx_tree_group_distance_sums(tree, true, labels, n, k, sums)` with $1\leq k\leq n$. Entry `sums[i*k+g]` is the sum of distances from tip $i$ to group $g$. Self contributes zero. Divide by the group size for a mean, subtracting one from the denominator for the tip’s own group.

For $2\leq k\leq n$, `crpx_tree_silhouette()` gives the same quantities as the [matrix calculation in Core](partitions.md). Each `crpx_silhouette` contains the within-group mean $a$ (`within`), the smallest competing mean $b$ (`between`), the competing label (`neighbour`, smallest on ties) and `width` $=(b-a)/\max(a,b)$. A singleton has zero within-group mean and width by convention. Two zero means also give zero width. The optional final output is the arithmetic mean of widths across tips.

Both calculations are exact with $O(kV)$ time and $O(V)$ scratch for $V$ nodes. Process one group at a time. An edge of length $l$ separates $m$ members below from $N-m$ members above, where $N$ is the group size. It adds $l(N-m)$ to the sum for each tip below and $lm$ for each tip above. In postorder collect descendant counts and contributions to tips outside each subtree. In reverse order propagate contributions from ancestors and siblings. Adding sibling contributions from both ends of the list avoids subtracting nearly equal totals across long branches. Only the sums API requires an $n$ by $k$ output array.

### Sharing phylogenetic diversity

Phylogenetic diversity (PD) is the length connecting the selected tips, including paths to the root on a logically rooted tree. The Shapley value of a tip is its expected increase in PD when tips enter in uniformly random order. The values sum to the full PD. Use [individual losses](taxon-scores.md#individual-losses) to measure the effect of deleting one tip from the full tree instead.

`crpx_tree_tip_diversity_shares()` computes the expectation exactly in $O(V)$ time and scratch by the same two passes. On a rooted tree, each edge of length $l$ contributes $l/m$ to each of its $m$ descendant tips. Each has probability $1/m$ of arriving first among those descendants. This allocation is called Fair Proportion. On an unrooted tree, an edge contributes when a tip arrives first on its side and at least one tip has already arrived on the other side. For a tip on a side of size $m$, the contribution is $l(1/m-1/n)$. A single tip has zero unrooted PD.

- Rousseeuw (1987), [Silhouettes](https://doi.org/10.1016/0377-0427(87)90125-7), defines the width and its interpretation.
- [The 70S resolution study](https://doi.org/10.1093/nargab/lqz016) provides a marker comparison. The [analysis notebook](https://github.com/quadram-institute-bioscience/70S-resolution/blob/eea65e285b42f0505a80900c2604e3cb05d135b6/028.monophyly_scores.ipynb) illustrates silhouette measurements with path lengths and edge counts.
- Haake, Kashiwada and Su (2008), *The Shapley value of phylogenetic trees*, derive the unrooted split formula.
- Fuchs and Jin (2015), *Equality of Shapley value and fair proportion index in phylogenetic trees*, establish the rooted identity.

## Tree comparisons

Most single comparisons match taxa by name. Triplet and quartet comparisons require explicit arrays of corresponding tip IDs. For repeated comparisons, prepare a numerical copy of each tree once, listing tips in a common order. The table pairs each direct call with its reusable equivalent.

| Quantity | One pair | Prepared tip order, repeated pairs |
| --- | --- | --- |
| Topological RF | `crpx_tree_rf_distance()` | `crpx_splitset_compare()` for unrooted splits |
| Split assignment | Prepare two sets with `crpx_splitset_new_from_tree()` | `crpx_splitset_compare()` |
| [Greedy dSPR](#greedy-dspr-and-hdist-conventions) | `crpx_tree_spr_distance()` | `crpx_splitset_spr_distance()` |
| [Triplets and quartets](#ordinary-quartet-comparisons) | `crpx_tree_triplet_distance()`, `crpx_tree_quartet_distance()` | `crpx_triplet_index_compare()`, `crpx_quartet_index_compare()` |
| [Crossing fraction](#tanglegrams-with-unequal-sizes) | `crpx_tanglegram_workspace_new_matched()` then `crpx_tanglegram_score()` | `crpx_tanglegram_crossing_fraction()` after scoring or search |
| RF, weighted RF and branch score | `crpx_tree_compute_weighted_split_distances()` | `crpx_tree_comparison_compute_split_distances()` |
| Cophenetic edge counts | `crpx_tree_cophenetic_topology_distance()` | `crpx_tree_comparison_cophenetic_topology()` |
| Cophenetic lengths | `crpx_tree_cophenetic_length_distance()` | `crpx_tree_comparison_cophenetic_length()` |
| Rooted Kendall–Colijn (KC) interpolation | `crpx_tree_kendall_colijn_distance()` | `crpx_tree_comparison_kendall_colijn()` |
| Path difference | `crpx_tree_path_difference()` | `crpx_tree_comparison_path_difference()` |

Use `crpx_tip_correspondence_new()` to obtain matching `first` and `second` arrays. Prepare each tree with the corresponding array, then release the arrays with `crpx_tip_correspondence_free()`. For example, this function prepares one side of a weighted unrooted comparison.

```c
#include <curupixa/phylogenetics.h>

crpx_status prepare_unrooted_comparison (const crpx_tree *tree, const crpx_node_id *tips,
                           size_t count, crpx_tree_comparison **out)
{
  /* false selects unrooted splits. true requests length coordinates. */
  return crpx_tree_comparison_new (tree, tips, count, false, true, out);
}
```

To compare lengths, supply complete non-negative edge lengths and pass `true` for `with_lengths`. Otherwise `crpx_tree_comparison_compute_split_distances()` marks its length fields as `NAN` and functions that require lengths return an error. Free each preparation with `crpx_tree_comparison_free()`. For $V$ nodes, $T$ selected tips and $W=\lceil T/64\rceil$, preparation takes $O(VT+T^2+V W\log V)$ worst-case work and $O(VW+T^2)$ storage.

Supply distinct tip IDs. The same position must identify the same taxon in the other tree's array. The object copies the numerical representation, so changes to the original tree require a new preparation. `crpx_tree_comparison_compute_split_distances()` returns RF, weighted RF and branch score together.

Topological RF counts differences in non-trivial clades or splits. For weighted RF, sum the absolute differences in length for corresponding edges, including terminal edges. For the branch score, take the square root of the sum of squared differences. Use length zero for a relationship absent from a tree. Add the lengths of repeated relationships along paths through nodes with a single child. Combine the two halves of an edge divided by a binary storage root in an unrooted tree. Exclude root stems.

The preparation sorts splits once. Repeated comparisons merge the sorted lists in time linear in the number of stored words, with no further allocation.

The result includes the number of selected taxa, the original tip counts and both split counts. For optional normalisation divide RF by the sum of the two split counts, weighted RF by `length_scale` (the sum of lengths in both representations) or branch score by `branch_scale` (the square root of the sum of squared lengths in both). Check that the denominator is positive. Report missing species separately.

Path difference is the Euclidean distance between the two vectors of pairwise tip distances. Choose lengths or edge counts. In the unrooted calculation a degree-two storage root is suppressed. Other unary vertices contribute to edge counts. `crpx_tree_path_difference()` always uses unrooted paths. The prepared comparison follows the requested orientation. All direct calls above require complete, unique matching labels.

### One reference and many trees

Follow the [batch conventions](parallelism.md) for worker budgets and per-item errors. Call `crpx_tree_comparison_compute_split_distances_batch()` with immutable preparations in a common taxon order and rooting convention. Each comparison merges the reference and query split rows once, with constant extra space. Prepare lengths on both sides for weighted RF and branch score. Otherwise those fields are NaN and the topological RF count remains available.

```c
#include <curupixa/phylogenetics.h>

crpx_status compare_many (const crpx_tree_comparison *reference,
                          const crpx_tree_comparison *const *queries, size_t count,
                          crpx_tree_distance_result *results, crpx_status *statuses)
{
  /* Prepare the reference and queries with crpx_tree_comparison_new() before this call.
     The same preparation may appear several times. Read results[i].rf on success. */
  crpx_execution_options options = {.threads = 2};
  return crpx_tree_comparison_compute_split_distances_batch (reference, queries, count, results, &options, statuses);
}
```

For [greedy dSPR](#greedy-dspr-and-hdist-conventions), an estimate of the number of subtree moves, `crpx_tree_spr_distance_batch()` takes trees directly. It indexes the reference labels and extracts unrooted splits once. Each query must contain exactly those unique tip labels. Each worker restores reference tip order before extracting query splits so that ties resolve as in `crpx_tree_spr_distance()` even when node IDs differ. Polytomies are allowed and branch lengths play no part.

Create `crpx_batch_workers(count, &options)` distinct workspaces with `crpx_spr_workspace_new()`. Pass the array and its size immediately before the result array. Reserve these workspaces exclusively until return and reuse them across batches, then release each with `crpx_spr_workspace_free()`. Each worker uses one extra tip permutation alongside the usual query splitset and assignment storage. Batch scoring invalidates pruning traces. To inspect the taxa pruned for one result, enable recording and repeat that pair with the scalar call.

Both calls write `count` results and optionally `count` statuses in input order. Setup errors leave both arrays untouched. Once dispatched, every comparison runs and the call returns the first failure in input order. Read only successful entries, identified by `statuses[i] == CRPX_OK`. Failed entries keep their previous values. Pass `NULL` for the execution options to run serially.

### Cophenetic distances

A cophenetic distance compares the paths shared by pairs of tips. The two direct cophenetic functions require matching logical rootedness. Their prepared equivalents use the orientation selected during preparation. Both accept polytomies. The topology function counts edges. The length function requires complete non-negative lengths.

On a rooted tree build two vectors, $m$ for edge counts and $M$ for lengths. Each contains one entry per pair and one extra entry per tip. For each pair record the distance from the root to the most recent common ancestor, in edges or length units. For each tip record one in $m$ and its terminal length in $M$.

The distances $\lVert m_1-m_2\rVert_2$ and $\lVert M_1-M_2\rVert_2$ give the two endpoints of the [Kendall–Colijn metric](https://doi.org/10.1093/molbev/msw124). For intermediate weights $0\le\lambda\le1$, the rooted interpolation function compares $(1-\lambda)m+\lambda M$.

For an unrooted tree, take each tip $k$ in turn as a reference. The paths from $k$ to two other tips $i,j$ coincide up to the vertex where the paths diverge. Using the pairwise distances $d$, the shared length is

$$
g_k(i,j)=(d_{ik}+d_{jk}-d_{ij})/2.
$$

Compute the Euclidean distance between the two vectors for each $k$, then take the root mean square across all $n$ choices. This Curupixá extension is independent of the storage root and retains differences in terminal lengths. At least three tips are required. The reference tips supply arbitrary starting points for measuring paths and carry no claim of ancestry.

For $\Delta_{ij}=d^{(1)}_{ij}-d^{(2)}_{ij}$, expanding the squared differences and grouping terms by tip gives

$$
D^2=\frac{(3n-4)\sum_{i<j}\Delta_{ij}^2-\sum_i(\sum_{j\ne i}\Delta_{ij})^2}{4n}.
$$

The identity combines all reference tips in quadratic time. The packed preparation stores each path once. It caches exact integer row sums for topology. For lengths it subtracts corresponding coordinates before summing each row to preserve small differences. Each repeated call needs constant additional space. The [comparison test](https://github.com/leomrtns/curupixa/blob/main/tests/test_comparative.c) checks it against explicit enumeration of triples. Both variants are available for [medoid selection](summaries.md#medoids-and-distance-choice).

#### Choosing storage for repeated comparisons

The [tree appendix](tree-algorithms.md#all-possible-reference-tips) derives the quadratic formula and explains the precision trade-off between cached sums and pairwise subtraction.

Use `crpx_tree_comparison_new()` when both preparations fit in memory and will be compared repeatedly. For each pair of distinct tips, storing an edge count takes four bytes and storing the corresponding length takes eight more. Rooted indices store both the path between tips and the distance from the root to their common ancestor. Unrooted indices store paths alone. Allow additional space for the split rows.

For large trees, prepare a `crpx_cophenetic_index` per tree for either edge counts or lengths. Both direct cophenetic functions use this representation. A preorder traversal assigns consecutive positions to each subtree, so the ancestor test reduces to checking an interval. On rooted trees, each tip in a side branch receives the depth at which that branch joins the path from the root to the reference tip. On unrooted trees, add the distances from the reference tip to the joining vertex and down the side branch.

One pass computes a row. Once its contribution has been added to the sums above, discard it. For $V$ nodes, preparation and space are $O(V)$ and a comparison takes $O(nV)$ time. Reuse the immutable reference with any number of partners.

```c
#include <curupixa/phylogenetics.h>

/* Prepare reference once with the same tip order, orientation and units. */
crpx_status compare_lengths (const crpx_cophenetic_index *reference,
                             const crpx_tree *other, const crpx_node_id *tips,
                             size_t taxa, double *distance)
{
  crpx_cophenetic_index *partner = NULL;
  crpx_status s = crpx_cophenetic_index_new (other, tips, taxa, false, true, &partner);
  if (s == CRPX_OK) s = crpx_cophenetic_distance (reference, partner, distance);
  crpx_cophenetic_index_free (partner);
  return s;
}
```

In the [500-tip benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.tsv), preparing one unrooted length index requested 43 kB in total for the linear representation and 1.71 MB for the packed comparison. The packed index also includes split and topology coordinates. These are cumulative allocation requests, including scratch. Comparing two prepared length indices took 2.62 ms and 0.58 ms respectively. For a single unrooted length comparison including preparation, the linear implementation reduced the previous 4.85 ms to 2.43 ms. For repeated unrooted topology scores the packed implementation reduced 518 µs to 65 µs. Prepared length scoring alone showed no consistent speed gain.

### Triplet and quartet indices

A rooted triplet records which two of three tips share the more recent ancestor. An unrooted quartet records which two pairs of four tips lie on opposite sides of an internal edge. A polytomy can leave either relationship unresolved. The results give separate counts for agreement, disagreement and unresolved cases. Enumerating all subsets takes $O(n^3)$ time for triplets and $O(n^4)$ for quartets.

### Missing species and repeated copies

Trees on {A,B,C,D} and {A,B,C,E} fail complete-label matching. To compare A,B,C alone, supply those three tip IDs for each prepared comparison. The original tip counts remain available. Splits with no selected tips disappear and repeated splits on the remaining taxa combine. Kendall–Colijn and path distances retain the original paths through the supplied root and unary vertices.

For gene and species trees, `crpx_gene_species_comparison_new()` uses every gene copy. Several copies mapped to one species expand that species tip into a multifurcation with zero-length edges once during preparation. Read `gene_copies`, `represented_species` and `total_species` alongside a normalised score when comparing gene families. An absent species contributes no tips. This measures distance after expanding species into copies. The ASTRAL-Pro objective instead counts classes of gene-tree quartets.

For rooted RF, Kendall–Colijn distances and rooted triplets, supply a logically rooted tree. Choose rooted preparations for the rooted vector comparisons. Unrooted RF, weighted splits, branch scores, patristic distances and path differences remain available for either logical interpretation. Use quartets to compare groups of four independently of root placement.

Both `splitset_distances.h` and `spr_distance.h` use a consistent orientation to store unrooted splits in `uint64_t` words. Supply prepared split sets or packed rows of bits to the subtree pruning and regrafting (SPR) routines.

### Stable path coordinates and repeated comparisons

Prepared comparisons and stationary Ornstein–Uhlenbeck covariance use the same postorder traversal. At the lowest common ancestor of a pair, add the distances down the two paths. This preserves short distances even when the tips share a long ancestral edge. Each requested pair contributes once. The traversal skips subtrees with no selected tips and omits edges above the common ancestor of all selected tips.

Each operation still validates the stored lengths. An explicit fallback for missing lengths counts as a successful read. Standalone patristic matrices write directly to the output because this was faster in benchmarks. A unary prefix above the first branching node triggers the selected-node traversal to avoid overflow on that prefix.

Comparison indices pack off-diagonal pair coordinates, omit rooted KC coordinates for unrooted preparations, and omit weighted coordinates when `with_lengths=false`. The classification of trivial splits is stored once with each prepared split, so repeated RF/branch-score calls do not recount mask bits. See the [calculation review measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md#calculation-review) for timings, allocations and limitations.

### Choosing a distance

Use RF to count splits present in only one tree. To measure how many taxon memberships would have to change to align disagreeing splits, use minimum-cost assignment. Greedy dSPR estimates how many subtree pruning and regrafting (SPR) moves separate the trees. The two `crpx_gene_species_*` calls below require `<curupixa/gene_species.h>` and `curupixa::gene_species`. See [mapped comparisons](paralogs.md#mapped-tree-distances) for other gene-to-species operations.

| Entry point | Result and assumptions |
| --- | --- |
| `crpx_tree_rf_distance()` in `topology_distance.h` | Exact rooted or unrooted RF for two trees with unique matching tip labels. |
| `crpx_splitset_compare()` in `splitset_distances.h` | Exact unrooted RF and minimum assignment cost (h-distance) with a common taxon order. An unmatched split costs the number of taxa on its smaller side. Request RF alone to avoid assignment work. |
| `crpx_gene_species_split_distances()` | The same RF and assignment costs after expanding each species into its gene copies. |
| `crpx_tree_spr_distance()` in `spr_distance.h` | Estimated unrooted dSPR, exact RF, historical h-distance before and after merging shared tip pairs and the number of removals crossing a remaining split. Requires unique matching labels. |
| `crpx_splitset_spr_distance()` | Same heuristic on precomputed splitsets sharing an explicit taxon bit order. Useful for repeated comparisons. |
| `crpx_gene_species_spr_distance()` | The same heuristic after mapping gene copies to species and expanding each represented species tip. |

The topology scores in this table ignore lengths, stems and internal labels. Split extraction ignores trivial edges, deduplicates identical splits and handles polytomies without resolving them. One expanded species tip represents a multifurcation among its gene copies. Absent species contribute no bits. Within-species gene relationships can consequently remain unresolved in the expanded species tree.

Assign one bit to each taxon. If two rows differ at $d$ positions among $T$ taxa, their cost is $\min(d,T-d)$ because either side represents the same split. `crpx_bipartition_xor_count()` counts differing positions. The Jonker–Volgenant algorithm finds a minimum total assignment on the square cost matrix. For $s$ splits of $W$ words each, sorting takes $O(sW\log s)$ and repeated RF comparisons merge the sorted rows in $O(sW)$ without allocating storage. Original row order can still break ties in dSPR.

`crpx_splitset_get()` gives borrowed access to an individual bipartition. Use `crpx_bipartition_count()` to size a buffer and `crpx_bipartition_get_set_indices()` to list its set bits in increasing order. Iterate over indices below `crpx_splitset_count()`. Keep the taxon-to-bit order identical when preparing a second tree. Release each set with `crpx_splitset_free()`.

To work with one side of a split, read its full width with `crpx_bipartition_size()` and test a taxon’s membership with `crpx_bipartition_get()`. For two sets of the same width, `crpx_bipartition_contains(a, b)` tests whether every member of `b` belongs to `a`. This test depends on which side you chose. Use `crpx_bipartition_complement()` for the opposite side when all taxa are present. With missing taxa, restrict the comparison to [observed species](paralogs.md#missing-species).

For an independent editable side, use `crpx_bipartition_clone()`, or `crpx_bipartition_copy()` to reuse a destination of equal width. To start a new set, `crpx_bipartition_clear()` removes all members and `crpx_bipartition_set_singleton()` sets the specified bit and clears all others. `crpx_bipartition_resize()` preserves the common prefix and clears any new bits. Release owned sets with `crpx_bipartition_free()`.

### Greedy dSPR and hdist conventions

A cherry is a pair of tips sharing an internal neighbour. If both trees have that cherry, the two tips can be treated as a single group when searching for disagreements. See [splits and pruning](tree-algorithms.md#splits-and-pruning) for timings and tie handling.

The heuristic removes shared splits from consideration, merges shared cherries, and matches the remaining splits at minimum cost. It then removes a small set of taxa on which a matched pair disagrees and repeats. `spr` counts pruning rounds. `spr_extra` counts rounds in which the removed set spans both sides of a remaining split of the first tree.

This is a heuristic. The result can differ from the exact SPR distance in either direction and need not satisfy the metric axioms. Ties, taxon order and the order of the two trees can affect it. `crpx_tree_spr_distance()` assigns bits in the first tree's tip ID order. Explicit split sets let you choose this order. The calculation stops when either list of disagreeing splits is empty, so a poorly resolved tree can have positive RF and zero estimated dSPR against a fully resolved tree.

The fields `hdist` and `reduced_hdist` use genefam-dist's historical convention of zero cost for an unmatched split. In `crpx_splitset_compare()` that cost equals the size of the smaller side. Both conventions agree for equal counts of unique splits, including fully resolved unrooted binary trees on the same taxa. Use the positive penalty if unequal resolution should incur a cost. Both report unnormalised costs.

For two quartets with different resolutions, the last pair of splits contributes RF 2, h-distance 2 and dSPR 1. Across 160 seeded random pairs of binary trees with 4–12 taxa, all RF results and all non-degenerate h-distances matched the reference. The reference returned zero in 18 cases with one pair of splits left. SPR counts matched in 134 pairs. Counts of moves and of removals spanning both sides of a split can differ when the assignment solver and split processing resolve ties differently.

For splits extracted from trees, choose the smallest shared cherry in canonical order at each step. Restrict the disagreeing splits to the surviving taxa and sort and remove duplicate rows once after all possible merges. If no cherry merged, preserve row order to break assignment ties. Arbitrary packed rows may be incompatible and require restriction after each merge. Grouping these updates for trees speeds repeated comparison while preserving scores, pruning histories and workspace size.

#### Memory and parallel use

Construct one `crpx_spr_workspace` per concurrent worker. Construction allocates only a small control object. Later calls reuse capacity. `crpx_spr_workspace_storage_size()` reports owned bytes excluding allocator overhead. `crpx_spr_workspace_clear()` releases retained capacity. Input trees and split sets can be shared read-only with separate workspaces. The calculation borrows them only during each call. Synchronise mutation and destruction.

For $a,b$ input splits and $T$ taxa, temporary storage costs $O((a+b)\lceil T/64\rceil + \max(a,b)^2)$. Keep scalar costs for all pairs but recompute the differing bits only for selected matches. This avoids storing a bit set per pair as in the reference. Each square assignment costs $O(\max(a,b)^3)$ time and several may be needed. Extracting descendant sets from a tree also uses $O(V\lceil T/64\rceil)$ storage. Reuse prepared splits for repeated comparisons and request RF alone when that suffices.

#### Original taxa in approximate SPR pruning

Enable `crpx_spr_workspace_set_record_pruned_taxa(workspace, true)` before a comparison to retain its history. Traces follow original taxa through collapsed groups and reduced bit positions. Returned indices use the input splitset bit order or the first tree's leaf-node order. [SPR interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) · [Distance conventions](paralogs.md#mapped-tree-distances)

| Functions | Contract |
| --- | --- |
| `crpx_spr_workspace_set_record_pruned_taxa()` | Enable lazy allocation or disable recording and release its arrays. Clear preserves the setting. |
| `crpx_spr_workspace_prune_count()` | Return available rounds after a successful recorded comparison. |
| `crpx_spr_workspace_pruned_taxa()` | Borrow original indices for one zero-based round. An unavailable round returns `NULL` and zero count. |
| `crpx_spr_compare_packed()` | Compare packed split arrays in a shared taxon-bit order through the selected RF, historical Hdist or approximate dSPR measure. |

Recording adds linear storage in taxa and retains each original taxon at most once per trace. Consume borrowed views before the next comparison, setting change, clear or free. Scalar results use the same algorithm with recording enabled or disabled. The greedy estimate and trace depend on input order and assignment ties and describe one reconstruction. [Algorithm provenance](references.md#split-distances-and-all-root-reconciliation)

With `CRPX_SPR_COMPARE_DSPR` the packed comparison uses the heuristic described above. Use `CRPX_SPR_COMPARE_DSPR_BIOMC2` to reproduce the order of cherry merges, restriction to surviving taxa and reuse of assignment costs in biomc2. Under that convention a round can count towards the distance even if it removes no taxa. Such a round leaves no record in the list of pruned taxa, so the length of that list can differ from the distance. The choice between these two heuristics leaves the RF and h-distance conventions unchanged.

### Ordinary quartet comparisons

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_triplet_index_new()`, `crpx_triplet_index_get_topology()`, `crpx_triplet_index_compare()` | Rooted triples require rooted input and explicit distinct tips. Topology codes distinguish unresolved and the three resolutions. For each pair of tips, store the depth of their most recent common ancestor. Comparing all triples takes cubic time without further allocation. Use quartets for unrooted topology. |

For one pair of trees, pass two arrays of tip IDs in the same taxon order to `crpx_tree_quartet_distance()` or `crpx_tree_triplet_distance()`. Both calls return counts for the selected tips, which can be a subset of either tree. For repeated comparisons prepare `crpx_quartet_index_new()` or `crpx_triplet_index_new()` with the same taxon order. Query an individual resolution with `crpx_quartet_index_get_topology()` or `crpx_triplet_index_get_topology()`. Release indices with `crpx_quartet_index_free()` or `crpx_triplet_index_free()`.

`crpx_quartet_index_new()` prepares topological pairwise distances between selected, distinct tips. The arrays for two trees must list corresponding tips in the same order. Extra unselected tips are permitted. Labels and branch lengths are ignored. `crpx_quartet_index_get_topology()` returns the induced topology of one quartet, including unresolved topology. `crpx_quartet_index_compare()` returns resolved agreement, resolved conflict, one-sided resolution and jointly unresolved counts. `crpx_quartet_disagreements()` counts unequal topologies, treating two unresolved quartets as agreement. The separate counts permit another weighting or normalisation without repeating enumeration.

Preparation uses an ancestry index and costs $O(V\log V+N^2\log V)$ time and $O(N^2)$ retained storage for $V$ nodes and $N$ selected tips. Repeated comparison allocates no memory and enumerates all $\binom{N}{4}$ quartets. Reserve exact enumeration for modest taxon counts. Specialised large-scale packages can count quartets in less than quartic time.

### Tanglegrams with unequal sizes

A tanglegram links tips on two trees. Call `crpx_tanglegram_workspace_new()` with pairs of tip IDs to specify the links. Use `crpx_tanglegram_score()` to count crossings in the original orders or `crpx_tanglegram_optimise()` to seek better orders. Then call `crpx_tanglegram_crossing_fraction()` to divide by the number of link pairs with distinct endpoints on both sides. Distinct trees can share a leaf order and have zero crossings. The separate [Tanglegrams chapter](tanglegrams.md) distinguishes crossings per tip, the minimum number of deletions and the improvement after reoptimisation.

## Distance-based construction

Allocate a matrix with `crpx_distance_matrix_new()` and supply entries with `crpx_distance_matrix_set()`. After construction, release it with `crpx_distance_matrix_free()`. When estimating a species tree, decide whether to [give equal weight to copy pairs or to families](paralogs.md#family-distances). Check for [missing pairs](graphs.md#incomplete-distances) before clustering.

The merge table described in the [Core clustering chapter](graphs.md#binary-merges-and-linkage) stores numbered observations and limb lengths. Pass it to `crpx_tree_new_from_dendrogram(d, labels, &tree)` to copy the labels in matrix order and create the nodes in preorder. A `NULL` label array selects decimal observation IDs. Conversion takes linear time and storage plus the label bytes. The tree survives `crpx_dendrogram_free(d)`. Release it with `crpx_tree_free(tree)`. The direct tree constructors below perform both steps.

For $n$ taxa, average linkage (UPGMA), complete linkage and single linkage use nearest-neighbour chains with $O(n^2)$ time and distance storage. Average linkage weights clusters by their tip counts. Neighbour joining (NJ) and BioNJ use $O(n^3)$ time and $O(n^2)$ storage. All require complete finite matrices, preserve the input and break ties deterministically. For NJ and BioNJ, choose whether to retain negative estimated lengths or set them to zero and adjust the partner's length to preserve the pair distance where possible.

BioNJ follows the variance reduction in [Gascuel (1997)](https://academic.oup.com/mbe/article-pdf/14/7/685/11165731/1gasc.pdf), using the variance difference $V_{bk}-V_{ak}$ when weighting the $a$ distance by $\lambda$. This differs from the sign used in the local biomcmc-lib implementation. The final two-cluster distance is split equally over an artificial binary root, preserving the pair's path distance. These deliberate changes have focused regression examples in `tests/test_topology.c`.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_new_upgma()`, `crpx_tree_new_single_linkage()`, `crpx_tree_new_complete_linkage()`, `crpx_tree_new_from_dendrogram()`, `crpx_tree_new_neighbour_joining()`, `crpx_tree_new_bionj()` | Read-only complete finite matrices and copied labels. All three linkage methods return rooted hierarchies in quadratic time and space. NJ and BioNJ return unrooted trees in cubic time and quadratic space. Choose whether to preserve negative lengths or set them to zero, which can change patristic distances. |

## Balanced minimum evolution

Balanced minimum evolution (BME) estimates total tree length from the topology and observed pair distances. Prefer smaller scores. For a complete finite matrix with at least two taxa, list one distinct leaf ID per row covering every tip. Both calls use unrooted topology and ignore existing lengths. Internal vertices must have degree three except for an optional degree-two storage root. A multifurcation gives `CRPX_ERROR_UNSUPPORTED`. The Pauplin score sums $2^{-h_{ij}}d_{ij}$ over unordered leaf pairs, where $h_{ij}$ counts internal vertices on the path after suppressing the storage root.

```c
#include <curupixa/phylogenetics.h>

/* Query a fixed topology before deciding whether to search its NNI neighbourhood. */
crpx_status improve (const crpx_tree *tree, const crpx_node_id *order,
                     crpx_distance_matrix_t matrix, double *initial,
                     crpx_tree **best, crpx_bme_result *result)
{
  crpx_status s = crpx_bme_score (tree, order, matrix, initial);
  if (s) return s;
  return crpx_bme_optimise_nni (tree, order, matrix, 20, best, result);
}
```

For a nearest-neighbour interchange (NNI), write $AB\mid CD$ for the four subtrees around an internal edge. Let $D_{AB}$ denote the mean distance between tips of $A$ and $B$, giving each child half the weight at every branching. Exchanging $A$ and $C$ reduces the score by $(D_{AB}+D_{CD}-D_{BC}-D_{AD})/4$ when positive. A postorder table holds descendant averages. The path towards the root gives the average for the remaining side.

Each pass takes $O(n^2)$ time and storage. Repeat the best improving move until the budget runs out or no neighbour improves the score within numerical tolerance. Check `result->local_optimum`. The returned unrooted tree preserves IDs and labels and has no lengths, including the stem. Reassess internal labels and [fit lengths](rooting.md#fitting-a-fixed-topology) separately. Free it with `crpx_tree_free()`.

- [Pauplin (2000)](https://doi.org/10.1007/s002390010075) derives tree length from leaf distances.
- [Lefort et al. (2015)](https://doi.org/10.1093/molbev/msv150) discuss balanced minimum evolution and topology search in FastME.
