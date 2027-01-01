# Tree distances and reconstruction

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

For two trees on the same taxa, choose a distance according to what could differ. Robinson–Foulds (RF) distance counts clades or splits present in just one tree. To estimate how many subtree pruning and regrafting moves separate the trees, use the approximate distance (dSPR). Branch scores also reflect changes in length. Path differences measure how far apart the tips lie, and cophenetic distances measure how much of each path the tips share. If your input is a distance matrix, go to [distance-based construction](#distance-based-construction) to infer a tree.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [RF](#rf-distance) · [Path lengths](#path-matrices) | [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h), [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_tree_rf_distance()`, `crpx_tree_patristic_matrix()` |
| [Branch lengths in H-distance](#matching-splits-with-branch-lengths) · [Two cophenetic endpoints](#cophenetic-distances) | `tree_comparison.h` | `crpx_tree_comparison_split_matching_h_distance()`, `crpx_tree_comparison_cophenetic_endpoints()` |
| [Groups of tips and diversity shares](#groups-of-tips-and-diversity-shares) | `topology_distance.h` | `crpx_tree_group_distance_sums()`, `crpx_tree_silhouette()`, `crpx_tree_tip_diversity_shares()` |
| [Branch scores, path difference and cophenetic distances](#tree-comparisons) · [Many trees](#one-reference-and-many-trees) | [tree_comparison.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_comparison.h), [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()`, `crpx_tree_comparison_new()` |
| [Split RF and assignment](#choosing-a-distance) | [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h), [splitset_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/splitset_distances.h) | `crpx_splitset_new_from_tree()`, `crpx_splitset_compare()` |
| [Approximate dSPR](#greedy-dspr-and-hdist-conventions) · [Many trees](#one-reference-and-many-trees) | [spr_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) | `crpx_tree_spr_distance()`, `crpx_spr_compare_packed()` |
| [Triplets and quartets](#ordinary-quartet-comparisons) · [Quartet weights](#comparing-quartet-resolutions-and-weights) | [quartet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quartet_distance.h), [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_tree_quartet_distance()`, `crpx_tree_triplet_distance()` |
| [Linkage, UPGMA, NJ and BioNJ](#distance-based-construction) | [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_new_upgma()`, `crpx_tree_new_neighbour_joining()`, `crpx_tree_new_bionj()` |
| [Balanced minimum evolution](#balanced-minimum-evolution) | [minimum_evolution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimum_evolution.h) | `crpx_bme_score()`, `crpx_bme_optimise_nni()` |

For trees with several gene copies per species, see [gene-to-species comparisons](paralogs.md#distances-between-a-gene-tree-and-a-species-tree). For linked tip orders or tips whose removal improves agreement, see [tanglegrams](tanglegrams.md) and [taxon scores](taxon-scores.md).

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

Use `crpx_tree_patristic_distance()` for one path. With `crpx_tree_patristic_matrix()` pass `NAN` from `<math.h>` to require lengths, or supply a finite non-negative replacement for each absent length. A replacement of one counts biological edges on a length-free tree. At a binary storage root on an unrooted tree, each missing half receives half the replacement. Imputation emits a warning. In a partially annotated tree it combines measured and imputed edges. The packed matrix stores one value per unordered pair, with linear working space and $O(VT)$ work for $V$ nodes and $T$ tips. This example assumes at least two tips.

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

Supply the exact tip count $n$ and arrays in increasing tip node ID, as in `crpx_tree_patristic_matrix()`. Supply every group label from zero to $k-1$. The second argument in all three calls selects the distance. Use `true` for measured lengths or `false` for unit edges even if lengths are present. The weighted calculation preserves observed non-negative lengths, including zero, and supplies one for a missing edge with a warning. In unit mode, count each side of a binary storage root on an unrooted tree as half an edge. Both modes preserve unary paths and multifurcations and exclude the stem above the root.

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
| [Triplets and quartets](#ordinary-quartet-comparisons) · [Quartet weights](#comparing-quartet-resolutions-and-weights) | `crpx_tree_triplet_distance()`, `crpx_tree_quartet_distance()` | `crpx_triplet_index_compare()`, `crpx_quartet_index_compare()` |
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

To compare lengths, pass `true` for `with_lengths`. Each preparation uses the observed non-negative edges, supplies one for missing edges and emits a warning when it fills a gap. Under unrooted interpretation a missing segment at a binary storage root receives half a unit. To require observations throughout, call `crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS)` before preparation. With `with_lengths=false`, `crpx_tree_comparison_compute_split_distances()` marks its length fields as `NAN` and functions that require lengths return an error. Free each preparation with `crpx_tree_comparison_free()`. For $V$ nodes, $T$ selected tips and $W=\lceil T/64\rceil$, preparation takes $O(VT+T^2+V W\log V)$ worst-case work and $O(VW+T^2)$ storage.

Supply distinct tip IDs. The same position must identify the same taxon in the other tree's array. The object copies the numerical representation, so changes to the original tree require a new preparation. `crpx_tree_comparison_compute_split_distances()` returns RF, weighted RF and branch score together.

Topological RF counts differences in non-trivial clades or splits. For weighted RF, sum the absolute differences in length for corresponding edges, including terminal edges. For the branch score, take the square root of the sum of squared differences. Use length zero for a relationship absent from a tree. Add the lengths of repeated relationships along paths through nodes with a single child. Combine the two halves of an edge divided by a binary storage root in an unrooted tree. Exclude root stems.

The preparation sorts splits once. Repeated comparisons merge the sorted lists in time linear in the number of stored words, with no further allocation.

The result includes the number of selected taxa, the original tip counts and both split counts. For optional normalisation divide RF by the sum of the two split counts, weighted RF by `length_scale` (the sum of lengths in both representations) or branch score by `branch_scale` (the square root of the sum of squared lengths in both). Check that the denominator is positive. Report missing species separately.

With every length zero, weighted RF and branch score are zero even for different topologies. Their normalising scales are also zero. A program reporting a normalised dissimilarity can report zero by convention and retain the raw zero denominator.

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

A cophenetic distance compares the paths shared by pairs of tips. The two direct cophenetic functions require matching logical rootedness. Their prepared equivalents use the orientation selected during preparation. Both accept polytomies. The topology function counts edges. The length function uses the same unit fallback on missing edges as split and path comparisons.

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

For both answers in one call, `crpx_tree_comparison_cophenetic_endpoints(a, b, &distance, &bound)` returns `distance.topology` in edges and `distance.length` in the supplied branch-length units. The preparations use the same tip order and both include lengths. Their `rooted` setting selects the published rooted Kendall–Colijn endpoints or Curupixá’s unrooted shared-path definition above. The original rooted interpolation remains available when a particular value of $\lambda$ is of interest.

The optional fourth argument receives a separate upper bound for each endpoint. On rooted trees, each pair coordinate lies between zero and the largest common-ancestor depth observed in either tree. The length endpoint also includes one terminal coordinate per tip, bounded by the longest pendant edge. On unrooted trees, each reference tip has $\binom{n-1}{2}$ coordinates bounded by the largest tip-to-tip path. These ranges give conservative Euclidean bounds. Division by a positive bound expresses the discrepancy as a fraction of that bound. These denominators can vary from pair to pair. The raw distances preserve the original units.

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

In the [500-tip benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/taxon-scores.tsv), preparing one unrooted length index requested 43 kB in total for the linear representation and 1.71 MB for the packed comparison. The packed index also includes split and topology coordinates. These are cumulative allocation requests, including scratch. Comparing two prepared length indices took 2.62 ms and 0.58 ms respectively. For a single unrooted length comparison including preparation, the linear implementation reduced the previous 4.85 ms to 2.43 ms. For repeated unrooted topology scores the packed implementation reduced 518 µs to 65 µs. Prepared length scoring alone showed no consistent speed gain.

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

Comparison indices pack off-diagonal pair coordinates, omit rooted KC coordinates for unrooted preparations, and omit weighted coordinates when `with_lengths=false`. The classification of trivial splits is stored once with each prepared split, so repeated RF/branch-score calls do not recount mask bits. See the [calculation review measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/REPORT.md#calculation-review) for timings, allocations and limitations.

### Choosing a distance

Weighting can change which tree is closest. On 500 genomes the three other 70S alignment partitions each ranked first under a different quartet weight. The [empirical comparison and timings](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/branch-length-distances) include checks against exact quartet counts and compare rooted and unrooted cophenetic distances.

Use RF to count splits present in only one tree. To measure how many taxon memberships would have to change to align disagreeing splits, use minimum-cost assignment. Greedy dSPR estimates how many subtree pruning and regrafting (SPR) moves separate the trees. The two `crpx_gene_species_*` calls below require `<curupixa/gene_species.h>` and `curupixa::gene_species`. See [mapped comparisons](paralogs.md#distances-between-a-gene-tree-and-a-species-tree) for other gene-to-species operations.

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

### Matching splits with branch lengths

H-distance compares the internal edges of two unrooted trees on the same ordered tips. Cutting an edge partitions the tips into two sets. For each possible pair of edges, the matching cost counts how many tips change sides. Curupixá can also charge for differences in the length of the cut edge and in a measurement on each side of the cut. It tries both orientations of the second split and keeps the cheaper one. Thus neither the storage root nor the choice of which side to write first determines the cost.

For aligned sides $A,B$ and $C,D$, let $h=|A\mathbin{\triangle} C|$, let $l_1,l_2$ be the cut-edge lengths, and let $f$ measure one side. The cost for this orientation is $h+u(l_1-l_2)^2+v[(f(A)-f(C))^2+(f(B)-f(D))^2]$. The non-negative coefficients $u,v$ determine the penalty in tip-mismatch units per squared unit of length. Either coefficient may be zero. With both zero the result is the unweighted minimum-cost split matching. All internal splits participate, even identical splits whose lengths differ. For unequal split counts the shorter list is padded with empty splits of zero length. A real split matched to an empty split incurs the smaller-side tip count plus its length penalties. This is a dissimilarity with squared penalties.

| Measurement on one side of the cut | Choice in `tree_comparison.h` |
| --- | --- |
| Sum of all edge lengths on that side, optionally divided by its number of tips | `CRPX_H_SUBTREE_TOTAL_LENGTH`, `CRPX_H_SUBTREE_LENGTH_PER_TIP` |
| Mean, shortest or longest path from the cut endpoint to a tip on that side | `CRPX_H_MEAN_TIP_PATH`, `CRPX_H_SHORTEST_TIP_PATH`, `CRPX_H_LONGEST_TIP_PATH` |
| Shortest or longest branch immediately incident to that endpoint on that side | `CRPX_H_SHORTEST_ADJACENT_BRANCH`, `CRPX_H_LONGEST_ADJACENT_BRANCH` |

All measurements exclude the cut edge. They describe the tree induced by the selected tips, with consecutive edges on a unary path combined. For example, if two tips share a path of length 3 before their paths continue for 1 and 5, total subtree length divided by two is $(3+1+5)/2=4.5$. Mean distance to a tip is $[(3+1)+(3+5)]/2=6$.

```c
#include <curupixa/phylogenetics.h>

/* a and b were prepared with rooted=false, with_lengths=true and matching tip order. */
crpx_status compare_internal_edges (const crpx_tree_comparison *a, const crpx_tree_comparison *b,
                                    double *cost, double *upper_bound)
{
  /* Charge one unit per squared length difference of matched edges.
     Charge half a unit per squared difference between the longest paths on corresponding sides. */
  return crpx_tree_comparison_split_matching_h_distance (a, b, 1.0, CRPX_H_LONGEST_TIP_PATH,
                                                         0.5, cost, upper_bound);
}
```

The solver finds a minimum-cost assignment on the original tips, before any common-cherry collapse. Pairing edges in their stored order supplies a feasible total cost $U$. Because pair costs are non-negative, replacing an entry above $U$ by $U$ preserves the minimum. A result below $U$ cannot use a replaced entry. A result equal to $U$ is achieved by the known matching. This avoids unnecessary overflow in unused pairings. A zero-cost known matching returns immediately. For $t$ tips and $s$ distinct induced edges, the cost matrix and solution take $O(s^2\lceil t/64\rceil+s^3)$ time and $O(s^2)$ temporary space. For optional normalisation, the last argument returns an upper bound of $m(\lfloor t/2\rfloor+uL^2+2vF^2)$, where $m$ is the larger internal-edge count, $L$ is the largest internal-edge length and $F$ is the largest selected side measurement in either input. A finite distance is retained if only this bound overflows. The bound then becomes infinity and the logger reports a warning. Normalisation requires a finite positive bound. Passing `NULL` skips the bound. For frequent topology-only comparisons, `crpx_splitset_compare()` can first remove identical splits at zero cost.

### Greedy dSPR and hdist conventions

A cherry is a pair of tips sharing an internal neighbour. If both trees have that cherry, the two tips can be treated as a single group when searching for disagreements. See [splits and pruning](tree-algorithms.md#splits-and-pruning) for timings and tie handling.

The heuristic removes shared splits from consideration, merges shared cherries, and matches the remaining splits at minimum cost. It then removes a small set of taxa on which a matched pair disagrees and repeats. `spr` counts pruning rounds. `spr_extra` counts rounds in which the removed set spans both sides of a remaining split of the first tree.

This is a heuristic. The result can differ from the exact SPR distance in either direction and need not satisfy the metric axioms. Ties, taxon order and the order of the two trees can affect it. `crpx_tree_spr_distance()` assigns bits in the first tree's tip ID order. Explicit split sets let you choose this order. The calculation stops when either list of disagreeing splits is empty, so a poorly resolved tree can have positive RF and zero estimated dSPR against a fully resolved tree.

The field `hdist` is the first minimum-cost assignment on the original taxon set. The implementation separates identical splits before matching and still counts the individual tips in every common cherry. The field `reduced_hdist` records the first assignment **after** the SPR procedure collapses common cherries. Later pruning rounds do not add to it. This second value describes an intermediate stage of pruning and can differ from H-distance on the original trees. Both legacy fields allow an unmatched split at zero cost. The standalone split comparison charges its smaller-side tip count. These padding conventions agree when the split counts are equal. For `(D,(A,B),((F,E),(G,C)));` and `(B,((C,G),D),(A,(F,E)));`, the original H-distance is 5. After the common cherries E–F and C–G are collapsed, the first reduced assignment costs 3.

For two quartets with different resolutions, the last pair of splits contributes RF 2, h-distance 2 and dSPR 1. Across 160 seeded random pairs of binary trees with 4–12 taxa, all RF results and all non-degenerate h-distances matched the reference. The reference returned zero in 18 cases with one pair of splits left. SPR counts matched in 134 pairs. Counts of moves and of removals spanning both sides of a split can differ when the assignment solver and split processing resolve ties differently.

For splits extracted from trees, choose the smallest shared cherry in canonical order at each step. Restrict the disagreeing splits to the surviving taxa and sort and remove duplicate rows once after all possible merges. If no cherry merged, preserve row order to break assignment ties. Arbitrary packed rows may be incompatible and require restriction after each merge. Grouping these updates for trees speeds repeated comparison while preserving scores, pruning histories and workspace size.

#### Memory and parallel use

Construct one `crpx_spr_workspace` per concurrent worker. Construction allocates only a small control object. Later calls reuse capacity. `crpx_spr_workspace_storage_size()` reports owned bytes excluding allocator overhead. `crpx_spr_workspace_clear()` releases retained capacity. Input trees and split sets can be shared read-only with separate workspaces. The calculation borrows them only during each call. Synchronise mutation and destruction.

For $a,b$ input splits and $T$ taxa, temporary storage costs $O((a+b)\lceil T/64\rceil + \max(a,b)^2)$. Keep scalar costs for all pairs but recompute the differing bits only for selected matches. This avoids storing a bit set per pair as in the reference. Each square assignment costs $O(\max(a,b)^3)$ time and several may be needed. Extracting descendant sets from a tree also uses $O(V\lceil T/64\rceil)$ storage. Reuse prepared splits for repeated comparisons and request RF alone when that suffices.

#### Original taxa in approximate SPR pruning

Enable `crpx_spr_workspace_set_record_pruned_taxa(workspace, true)` before a comparison to retain its history. Traces follow original taxa through collapsed groups and reduced bit positions. Returned indices use the input splitset bit order or the first tree's leaf-node order. [SPR interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) · [Distance conventions](paralogs.md#distances-between-a-gene-tree-and-a-species-tree)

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

### Comparing quartet resolutions and weights

Two trees can display the same quartet resolution with very different internal branch lengths. In each tree, the four tips define a connected subtree with one internal path and four pendant paths. Let $b$ be the internal path length, $p_i$ a pendant path length, and $T=b+\sum_{i=1}^4p_i$. A four-way branching has $b=0$. An internal edge of measured length zero retains its topological resolution. The connectivity determines which quartet is displayed.

| Weight assigned to the displayed resolution | Choice in `quartet_distance.h` |
| --- | --- |
| One observation per quartet, including a star | `CRPX_QUARTET_UNIT` |
| Internal path length $b$ | `CRPX_QUARTET_INTERNAL_LENGTH` |
| Internal / maximum, minimum or mean pendant, with measured minimum fallback | `CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT`, `CRPX_QUARTET_INTERNAL_OVER_SHORTEST_PENDANT`, `CRPX_QUARTET_INTERNAL_OVER_MEAN_PENDANT` |
| Internal fraction using maximum, minimum or mean pendant | `CRPX_QUARTET_INTERNAL_FRACTION_LONGEST_PENDANT`, `CRPX_QUARTET_INTERNAL_FRACTION_SHORTEST_PENDANT`, `CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT` |
| Internal / total | `CRPX_QUARTET_INTERNAL_OVER_TOTAL` |
| Total induced length $T$ | `CRPX_QUARTET_TOTAL_LENGTH` |

Each quartet has four coordinates, one for each of its three resolutions and one for a star. Only the observed coordinate receives weight. For weights 2 and 3 on the same resolution, the squared difference is 1. On different resolutions it is 13. With unit weights, the sum of squared differences is twice the ordinary quartet disagreement count. With internal-length weights, a star and a resolution of length zero contribute equally. All ratio weights are zero when the internal length is zero.

Distinct samples can have identical sequences, giving zero terminal lengths in an inferred tree. In `(A:0,B:0,(C:0,D:0):0.266);`, the internal path separates AB from CD and the internal/total weight is one. For a ratio to a pendant-path summary $p$, preparation measures the smallest positive biological edge $m$ in the entire input tree. The weight is $b/\max(p,m-\epsilon)$. Here $m-\epsilon$ is the representable predecessor of $m$, or $m$ itself when that predecessor is zero or the gap would exceed machine precision times $m$. This prevents a large relative correction at the subnormal limit. Thus $\epsilon$ follows the observed length scale. The ordinary ratio applies wherever $p\geq m$. For this minimum, complete paths through degree-two vertices count as one biological edge, including a binary storage root. A unary prefix above all tips is excluded. Thus `(A:0,B:0,(C:0,D:0):1);` and `(A:0,B:0,((C:0,D:0):.5):.5);` have the same minimum and quartet weights. An all-zero tree gives zero length weights.

The `INTERNAL_FRACTION_*` alternatives give $b/(b+p)$, with zero for $b=p=0$. These weights lie between zero and one. Internal/total uses the sum of the four pendant paths in this denominator. The bounded fractions are invariant to a common change of length units in exact arithmetic. The measured-minimum ratios have only rounding-level changes from the numerical epsilon. The measured-minimum rule can change sharply when a small positive estimate changes $m$, even in a different part of the tree. This is a property of the chosen weighting. The bounded fractions have no dependence on edges outside the quartet. Both definitions are exposed so applications can assess their consequences on their own data. When the score fits in a double but its optional upper bound exceeds that range, the result retains the score and reports an infinite bound with a warning. Normalisation requires a finite, positive bound. A score that itself exceeds the output range gives `CRPX_ERROR_OVERFLOW`. The [branch-length study](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/branch-length-distances) varies data, estimators and length conventions.

```c
#include <curupixa/phylogenetics.h>

/* left and right contain corresponding, distinct tip IDs from the two trees. */
crpx_status compare_quartet_lengths (const crpx_tree *a, const crpx_node_id *left,
                                     const crpx_tree *b, const crpx_node_id *right, size_t n,
                                     crpx_quartet_weight_distance *score)
{
  crpx_quartet_weight_index *x = NULL, *y = NULL;
  crpx_status s = crpx_quartet_weight_index_new (a, left, n, true, &x);
  if (!s) s = crpx_quartet_weight_index_new (b, right, n, true, &y);
  /* Changing the weight method reuses the same two indices. */
  if (!s) s = crpx_quartet_compare_resolution_weights (x, y, CRPX_QUARTET_INTERNAL_OVER_TOTAL, score);
  crpx_quartet_weight_index_free (y);
  crpx_quartet_weight_index_free (x);
  return s;
}
```

The result gives the number of comparisons, the sum of squared differences and an upper bound for that sum. The bound is the sum of the squared input weights and is attained when every quartet with positive weight in both trees has different resolutions. Division by a finite positive bound gives a fraction between zero and one. A zero bound means both scores contain only zeros. These are geometric weights. Their interpretation as statistical support would require a separate model. Weighted ASTRAL also uses branch information, with a different weighting rule. [Zhang and Mirarab (2022)](https://doi.org/10.1093/molbev/msac215)

Preparation requires at least four selected tips. Either rooting and multifurcations are supported. Length mode retains observed finite, non-negative values, including zero. With missing measurements it logs a warning and assigns one unit per missing edge, or half a unit per missing segment at a binary storage root. The index stores pairwise ancestors and paths between the selected tips and their junctions. Direct sums along the paths preserve short internal edges even when the pendant paths are much longer. For $V$ input nodes and $n$ selected tips, preparation takes $O(Vn+n^2)$ time and $O(V+n^2)$ peak space. One quartet costs constant time via `crpx_quartet_get_resolution_weight()`. Comparing two indices enumerates all $\binom{n}{4}$ quartets without storing them. For families with repeated species, see [quartet weights for gene copies](paralogs.md#quartet-weights-for-gene-copies).

### Tanglegrams with unequal sizes

A tanglegram links tips on two trees. Call `crpx_tanglegram_workspace_new()` with pairs of tip IDs to specify the links. Use `crpx_tanglegram_score()` to count crossings in the original orders or `crpx_tanglegram_optimise()` to seek better orders. Then call `crpx_tanglegram_crossing_fraction()` to divide by the number of link pairs with distinct endpoints on both sides. Distinct trees can share a leaf order and have zero crossings. The separate [Tanglegrams chapter](tanglegrams.md) distinguishes crossings per tip, the minimum number of deletions and the improvement after reoptimisation.

## Distance-based construction

Allocate a matrix with `crpx_distance_matrix_new()` and supply entries with `crpx_distance_matrix_set()`. After construction, release it with `crpx_distance_matrix_free()`. When estimating a species tree, decide whether to [give equal weight to copy pairs or to families](paralogs.md#family-distances). Check for [missing pairs](graphs.md#incomplete-distances) before clustering.

The merge table described in the [Core clustering chapter](graphs.md#binary-merges-and-linkage) stores numbered observations and limb lengths. Pass it to `crpx_tree_new_from_dendrogram(d, labels, &tree)` to copy the labels in matrix order and create the nodes in preorder. A `NULL` label array selects decimal observation IDs. Conversion takes linear time and storage plus the label bytes. The tree survives `crpx_dendrogram_free(d)`. Release it with `crpx_tree_free(tree)`. The direct tree constructors below perform both steps.

For $n$ taxa, average linkage (UPGMA), complete linkage and single linkage use nearest-neighbour chains with $O(n^2)$ time and distance storage. Average linkage weights clusters by their tip counts. Neighbour joining (NJ) and BioNJ use $O(n^3)$ time and $O(n^2)$ storage. All require complete finite matrices, preserve the input and break ties deterministically. For NJ and BioNJ, choose whether to retain negative estimated lengths or set them to zero and adjust the partner's length to preserve the pair distance where possible. With non-negative reporting, positive cancellation residuals within the input-scale rounding tolerance are also set to zero. The tolerance is strictly below half the smallest positive input distance and otherwise follows the number of observations times the floating-point spacing at the largest distance. It is recalculated when the distance units change.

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
