# Tree distances and reconstruction

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Choose a distance by the relationships or lengths that matter to the comparison. To reuse a comparison, fix a common tip order and prepare both trees in that order.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [RF](#rf-distance) · [Path lengths](#path-matrices) | [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h), [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_tree_rf_distance()`, `crpx_tree_patristic_matrix()` |
| [Branch scores, path difference and cophenetic distances](#tree-comparisons) · [Many trees](#one-reference-and-many-trees) | [tree_comparison.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_comparison.h), [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()`, `crpx_tree_comparison_new()` |
| [Split RF and assignment](#choosing-a-distance) | [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h), [splitset_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/splitset_distances.h) | `crpx_splitset_from_tree()`, `crpx_splitset_compare()` |
| [Approximate dSPR](#greedy-dspr-and-hdist-conventions) · [Many trees](#one-reference-and-many-trees) | [spr_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) | `crpx_tree_spr_distance()`, `crpx_spr_compare_packed()` |
| [Triplets and quartets](#ordinary-quartet-comparisons) | [quartet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quartet_distance.h), [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_tree_quartet_distance()`, `crpx_tree_triplet_distance()` |
| [Linkage, UPGMA, NJ and BioNJ](#distance-based-construction) | [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_upgma()`, `crpx_tree_neighbour_joining()`, `crpx_tree_bionj()` |
| [Balanced minimum evolution](#balanced-minimum-evolution) | [minimum_evolution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimum_evolution.h) | `crpx_bme_score()`, `crpx_bme_optimise_nni()` |

Related chapters cover [gene–species adapters and paralogs](paralogs.md#mapped-tree-distances), [tanglegram crossing counts](tanglegrams.md) and [the effect of deleting individual taxa](taxon-scores.md). The general phylogenetics library compares corresponding coordinates. The gene–species library constructs those coordinates from a copy map.

## RF distance

Use `crpx_tree_rf_distance()` for topology alone. The third argument selects rooted clades or unrooted splits.

```c
#include <curupixa/phylogenetics.h>

crpx_status split_distance (const crpx_tree *a, const crpx_tree *b, size_t *rf)
{
  /* Compare unrooted bipartitions even when both trees carry roots. */
  return crpx_tree_rf_distance (a, b, false, rf);
}
```

RF comparison requires unique, matching tip labels. It ignores child ordering, internal labels, edge lengths, trivial splits and repeated unary clades. Rooted comparison counts rooted clades; unrooted comparison canonicalises complementary splits. This calculation allocates separate descendant bitsets in `O(nodes × ceil(leaves/64))` space.

## Path matrices

[`topology_distance.h`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) provides direct path queries and complete tip-distance matrices. Matrix construction merges descendant leaf lists in postorder and writes each pair once where its paths meet. Distances are accumulated with non-negative addition, without subtracting two potentially large root distances. Unary nodes and multifurcations remain supported, root stems are excluded, and logical rootedness does not change path distances. The returned leaf order follows increasing node IDs.

`crpx_tree_patristic_distance()` measures one path. For a matrix pass `NAN` from `<math.h>` to require lengths, or supply a finite non-negative replacement for each absent length. A replacement of one counts edges on a length-free tree. In a partially annotated tree it combines measured and imputed edges. The packed output needs quadratic storage in tips, with linear scratch and $O(VT)$ work for $V$ nodes and $T$ tips.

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
| [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_distance_matrix_new()`, `crpx_distance_matrix_set()`, `crpx_distance_matrix_get()`; `crpx_species_distances_add_genes()` | Packed off-diagonal nonnegative distances; diagonal zero and NaN missing. Species aggregation keeps means, minima and counts separately, skips NaNs and validates the complete map before mutation. SIZE_MAX excludes a gene. |
| [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()` / `crpx_tip_correspondence_free()` | Owned arrays match exactly the same unique named tips. Missing tips cause an error rather than automatic pruning; gene-copy identity uses explicit maps instead. |

## Tree comparisons

| Quantity | Matching labels, one pair | Prepared tip order, repeated pairs |
| --- | --- | --- |
| Topological RF | `crpx_tree_rf_distance()` | `crpx_splitset_compare()` for unrooted splits |
| Split assignment | Prepare two sets with `crpx_splitset_from_tree()` | `crpx_splitset_compare()` |
| [Greedy dSPR](#greedy-dspr-and-hdist-conventions) | `crpx_tree_spr_distance()` | `crpx_splitset_spr_distance()` |
| [Triplets and quartets](#ordinary-quartet-comparisons) | `crpx_tree_triplet_distance()`, `crpx_tree_quartet_distance()` | `crpx_triplet_compare()`, `crpx_quartet_compare()` |
| [Crossing fraction](#tanglegrams-with-unequal-sizes) | `crpx_tanglegram_workspace_new_matched()` then `crpx_tanglegram_score()` | `crpx_tanglegram_crossing_fraction()` after scoring or search |
| RF, weighted RF and branch score | `crpx_tree_weighted_distances()` | `crpx_tree_comparison_distance()` |
| Cophenetic edge counts | `crpx_tree_cophenetic_topology_distance()` | `crpx_tree_comparison_cophenetic_topology()` |
| Cophenetic lengths | `crpx_tree_cophenetic_length_distance()` | `crpx_tree_comparison_cophenetic_length()` |
| Rooted Kendall–Colijn (KC) interpolation | `crpx_tree_kendall_colijn_distance()` | `crpx_tree_comparison_kendall_colijn()` |
| Path difference | `crpx_tree_path_difference()` | `crpx_tree_comparison_path_difference()` |

Use `crpx_tip_correspondence_new()` to obtain matching `first` and `second` arrays. Prepare each tree with the corresponding array, then release the arrays with `crpx_tip_correspondence_free()`. For example, this function prepares one side of a weighted unrooted comparison.

```c
#include <curupixa/phylogenetics.h>

crpx_status prepare_paths (const crpx_tree *tree, const crpx_node_id *tips,
                           size_t count, crpx_tree_comparison **out)
{
  /* false selects unrooted splits. true requests length coordinates. */
  return crpx_tree_comparison_new (tree, tips, count, false, true, out);
}
```

Length coordinates require complete non-negative lengths. With `with_lengths=false`, `crpx_tree_comparison_distance()` sets its length fields to NaN. Calls requesting weighted coordinates explicitly return an error if those coordinates are unavailable. Free each preparation with `crpx_tree_comparison_free()`. For $V$ nodes, $T$ selected tips and $W=\lceil T/64\rceil$, preparation takes $O(VT+T^2+V W\log V)$ worst-case work and $O(VW+T^2)$ storage.

Supply distinct tip IDs. The same position must identify the same taxon in the other tree's array. The object copies the numerical representation, so changes to the original tree require a new preparation. `crpx_tree_comparison_distance()` returns RF, weighted RF and branch score together.

RF counts nontrivial split differences. Weighted RF sums absolute edge-length differences. Branch score takes their Euclidean norm. The length measures include pendant edges. Sorted split rows are prepared once. Repeated comparisons merge them in linear work in the number of stored words, without allocation. Repeated splits from unary vertices have their lengths added. An unrooted binary storage root contributes a single combined edge. Root stems are ignored.

The result reports the number of taxa, the original tip counts and the split counts. You can divide RF by the sum of the two split counts, weighted RF by `length_scale`, or branch score by `branch_scale` when the denominator is positive. Branch score's denominator is the square root of the sum of squared edge lengths from both trees. These denominators describe the chosen comparison coordinates. Report missing species separately.

Path difference compares pairwise tip distances directly. Choose lengths or edge counts. A degree-two storage root is suppressed in the unrooted calculation. Other unary vertices contribute to edge counts. The one-off path wrapper always uses unrooted paths. The prepared comparison follows the requested orientation. All one-off wrappers match complete, unique label sets through `tip_correspondence.h`.

### One reference and many trees

Follow the [batch conventions](parallelism.md) for worker budgets and per-item errors. Call `crpx_tree_comparison_distance_batch()` with immutable preparations in a common taxon order and rooting convention. Each comparison merges the reference and query split rows once, with constant extra space. Prepare lengths on both sides for weighted RF and branch score. Otherwise those fields are NaN and the topological RF count remains available.

```c
#include <curupixa/phylogenetics.h>

crpx_status compare_many (const crpx_tree_comparison *reference,
                          const crpx_tree_comparison *const *queries, size_t count,
                          crpx_tree_distance_result *results, crpx_status *statuses)
{
  /* Prepare the reference and queries with crpx_tree_comparison_new() before this call.
     The same preparation may appear several times. Read results[i].rf on success. */
  crpx_execution_options options = {.threads = 2};
  return crpx_tree_comparison_distance_batch (reference, queries, count, results, &options, statuses);
}
```

For [greedy dSPR](#greedy-dspr-and-hdist-conventions), `crpx_tree_spr_distance_batch()` accepts trees directly. It indexes the reference labels and extracts its unrooted splits once. Each query must contain exactly those unique tip labels. The worker restores the reference leaf order before extracting query splits, preserving scalar tie choices even when the node IDs differ. As in `crpx_tree_spr_distance()`, polytomies are allowed and branch lengths play no part.

Create `crpx_batch_workers(count, &options)` distinct workspaces with `crpx_spr_workspace_new()`. Pass the array and its size immediately before the result array. Reserve these workspaces exclusively until return and reuse them across batches, then release each with `crpx_spr_workspace_free()`. Each worker uses one extra tip permutation alongside the usual query splitset and assignment storage. Batch scoring invalidates pruning traces. To inspect the taxa pruned for one result, enable recording and repeat that pair with the scalar call.

Both calls write `count` results and optionally `count` statuses in input order. Setup errors leave both arrays untouched. Once dispatched, every comparison runs and the call returns the first failure in input order. Read only successful entries, identified by `statuses[i] == CRPX_OK`. Failed entries keep their previous values. Pass `NULL` for the execution options to run serially.

### Cophenetic distances

The two one-off cophenetic functions require matching logical rootedness. Their prepared equivalents use the orientation selected during preparation. Both accept polytomies. The topology function uses edge counts and the length function requires complete non-negative lengths.

On rooted trees the topology distance is $\lVert m_1-m_2\rVert_2$. Each pair contributes the depth in edges of its most recent common ancestor. The terminal coordinates are all one. The length distance is $\lVert M_1-M_2\rVert_2$, using root-to-ancestor lengths and each pendant length. These are the two endpoints of the [Kendall–Colijn metric](https://doi.org/10.1093/molbev/msw124). The rooted interpolation function also accepts $0\le\lambda\le1$ and compares $(1-\lambda)m+\lambda M$.

For an unrooted tree Curupixá uses a shared-path extension. Choose each tip $k$ in turn as the start of a path to two other tips $i,j$. The shared part ends at the median of the three tips. From pairwise distances $d$ its length is

$$
g_k(i,j)=(d_{ik}+d_{jk}-d_{ij})/2.
$$

Compute the Euclidean distance between the two vectors for each $k$, then take the root mean square across all $n$ choices. The result is independent of the storage root and retains differences in terminal lengths. At least three tips are required. There is no biological root estimate.

For $\Delta_{ij}=d^{(1)}_{ij}-d^{(2)}_{ij}$, expanding the squared differences and grouping terms by tip gives

$$
D^2=\frac{(3n-4)\sum_{i<j}\Delta_{ij}^2-\sum_i(\sum_{j\ne i}\Delta_{ij})^2}{4n}.
$$

The identity combines all reference tips in quadratic time. The packed preparation stores each path once. It caches exact integer row sums for topology. For lengths it subtracts corresponding coordinates before summing each row to preserve small differences. Each repeated call needs constant additional space. The [comparison test](https://github.com/leomrtns/curupixa/blob/main/tests/test_comparative.c) checks it against explicit enumeration of triples. Both variants are available for [medoid selection](summaries.md#medoids-and-distance-choice).

#### Choosing storage for repeated comparisons

The [tree appendix](tree-algorithms.md#all-possible-reference-tips) derives the quadratic formula and explains the precision trade-off between cached sums and pairwise subtraction.

Use `crpx_tree_comparison_new()` when both preparations fit in memory and will be scored repeatedly. Each off-diagonal tip pair occupies four bytes per topology coordinate and eight more per requested length coordinate. Rooted indices store both paths and ancestor coordinates. Unrooted indices store paths alone. Allow additional space for the split rows.

For large trees, prepare a `crpx_cophenetic_index` per tree and endpoint. This is also the implementation of the two one-off cophenetic functions. A preorder interval identifies every ancestor of the source tip. On rooted trees, a side branch inherits the height where it joins that path. On unrooted trees, accumulate the distance up to the joining vertex and down the side branch. Each pass produces one row, which can be discarded as soon as the sums above have been updated. For $V$ nodes, preparation and space are $O(V)$ and a comparison takes $O(nV)$ time. Reuse the immutable reference with any number of partners.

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

`triplet_distance.h` follows the prepared-index and result conventions of `quartet_distance.h`. Triplets use the supplied root, quartets are unrooted. Both return agreement, disagreement and unresolved counts without picking a treatment of unresolved cases. Exact enumeration costs O(n³) for triplets and O(n⁴) for quartets.

### Missing species and repeated copies

Trees on {A,B,C,D} and {A,B,C,E} fail complete-label matching. If your analysis deliberately compares A,B,C, supply those three tip IDs to the prepared interface; the original tip counts remain available. Splits with no selected tips disappear from the representation and repeated induced splits combine. KC and path coordinates retain distances through the supplied root and unary vertices rather than rerooting or silently contracting the input.

For gene/species comparisons, `crpx_gene_species_comparison_new()` uses every gene copy. Several copies mapped to one species expand that species tip into a zero-length polytomy once during preparation. The object reports `gene_copies`, `represented_species` and `total_species`. An absent gene supplies no observation for its species; it cannot supply a split coordinate. Keep these coverage counts alongside a normalised score when comparing gene families. This explicit copy-expansion distance has different semantics from the ASTRAL-Pro quartet objective.

Rooted RF in `topology_distance.c` and rooted preparations in `tree_comparison.c` require explicit rootedness. Kendall–Colijn comparisons additionally require rooted preparations. Unrooted RF, weighted splits, branch scores, patristic distances and path differences remain available for either logical interpretation. `quartet_distance.c` uses computational ancestry to obtain root-independent paths. Rooted triple preparation in `triplet_distance.c` requires a biological root; use quartets for unrooted topology comparison.

`splitset_distances.c` and `spr_distance.c` compare canonical unrooted bipartitions. The former uses the packed `uint64_t` bipartition representation, and the latter accepts either those splitsets or packed input. Their results do not change when only the storage root changes. `upgma.c` declares UPGMA and single-linkage hierarchies rooted; neighbour joining and BioNJ produce logically unrooted trees.

### Stable path coordinates and repeated comparisons

Prepared comparisons and stationary OU covariance use the same postorder traversal. At the lowest common ancestor of a pair, add the distances down the two paths. This preserves short distances even when the tips share a long ancestral edge. Each requested pair contributes once. The traversal skips subtrees with no selected tips and omits edges above the common ancestor of all selected tips.

Each operation still validates the stored lengths. An explicit fallback for missing lengths counts as a successful read. Standalone patristic matrices write directly to the output because this was faster in benchmarks. A unary prefix above the first branching node triggers the selected-node traversal to avoid overflow on that prefix.

Comparison indices pack off-diagonal pair coordinates, omit rooted KC coordinates for unrooted preparations, and omit weighted coordinates when `with_lengths=false`. The classification of trivial splits is stored once with each prepared split, so repeated RF/branch-score calls do not recount mask bits. See the [calculation review measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md#calculation-review) for timings, allocations and limitations.

### Choosing a distance

Use RF to count splits present in only one tree, assignment to measure their minimum matching cost, or greedy dSPR to estimate the number of pruning moves. The two `crpx_gene_species_*` calls below require `<curupixa/gene_species.h>` and `curupixa::gene_species`. The [mapped comparisons chapter](paralogs.md#mapped-tree-distances) lists the full set of adapters.

| Entry point | Result and assumptions |
| --- | --- |
| `crpx_tree_rf_distance()` in `topology_distance.h` | Exact rooted or unrooted RF for two trees with unique matching tip labels. |
| `crpx_splitset_compare()` in `splitset_distances.h` | Exact unrooted split RF and/or assignment h-distance on explicitly matched taxon bits. Positive smaller-side penalties for unmatched splits. Request RF alone to avoid assignment work. |
| `crpx_gene_species_split_distances()` | Same RF/positive-penalty assignment, with species leaves expanded into the gene-copy taxon space. |
| `crpx_tree_spr_distance()` in `spr_distance.h` | Unrooted greedy dSPR, exact RF, historical h-distance, common-cherry-reduced h-distance and a separate crossing-prune diagnostic. Unique matching labels. |
| `crpx_splitset_spr_distance()` | Same heuristic on precomputed splitsets sharing an explicit taxon bit order. Useful for repeated comparisons. |
| `crpx_gene_species_spr_distance()` | Same heuristic with an explicit gene-leaf to species-leaf map and expanded gene-copy taxon space. |

The topology scores in this table ignore lengths, stems and internal labels. Split extraction ignores trivial edges, deduplicates identical splits and handles polytomies without resolving them. One expanded species tip represents a multifurcation among its gene copies; absent species contribute no bits. Within-species gene relationships can consequently remain unresolved in the expanded species tree.

Each preparation sorts pointers to its canonical rows once. Repeated RF merges those sorted rows without allocating scratch. For $s$ splits and $W$ words per row, sorting takes $O(sW\log s)$ and a merge takes $O(sW)$. Assignment uses `crpx_bipartition_xor_count()` to count differing bits directly, then the Jonker–Volgenant solver on a square cost matrix. The original row order still determines dSPR ties.

`crpx_splitset_get()` gives access to individual bipartitions. Iterate from zero to `crpx_splitset_count() - 1` using a strict less-than test on the count. Keep the taxon-to-bit order identical when preparing a second tree. Release each set with `crpx_splitset_free()`.

### Greedy dSPR and hdist conventions

See [splits and pruning](tree-algorithms.md#splits-and-pruning) for the effect of common-cherry collapse on runtime and assignment ties.

The heuristic removes common splits, compresses common cherries, finds a minimum-cost matching between remaining splits, chooses a small matched disagreement, prunes it, and repeats. `spr` counts these pruning rounds. `spr_extra` counts rounds in which the selected prune straddles both sides of a remaining gene split.

This greedy estimate has no guarantee of equalling, bounding or defining a metric for exact SPR distance. Equal-cost assignment ties, taxon bit order and comparison direction can affect it. The tree adapter uses the first tree's leaf node order for bits; the explicit splitset interface gives the caller control of that order. It stops when either disagreeing split list is empty. An unresolved tree can therefore have positive RF and zero dSPR against a resolved tree.

The `hdist` and `reduced_hdist` fields preserve the historical **zero dummy-edge penalty** used within genefam-dist's dSPR algorithm. In contrast, `crpx_splitset_compare()` charges the smaller-side cardinality for an unmatched split. These agree when both trees have the same number of unique splits, including ordinary strictly binary trees with the same taxa. Use the positive-penalty interface when unequal resolution should incur a cost. Neither interface applies an implicit normalisation.

Curupixá evaluates a single remaining split pair. Discordant quartets therefore have RF 2, h-distance 2 and dSPR 1. Tests against 160 seeded random pairs of binary trees with 4–12 taxa matched every RF result and every non-degenerate h-distance; the reference returned zero in 18 one-pair cases. SPR counts matched in 134 pairs. The remaining counts and crossing-prune diagnostics can differ because the new assignment solver and split processing choose different ties.

Tree-derived splitsets batch unmatched-row restriction across common-cherry collapse. The smallest canonical cherry is still selected at each step; sorting/deduplication happens once after a non-empty collapse sequence. When no cherry collapses, unmatched row order remains intact because it breaks assignment ties. The packed interface retains eager reduction for arbitrary, potentially incompatible rows. This improves repeated tree comparisons without changing their reported scores or pruning traces or allocating more workspace.

#### Memory and parallel use

Construct one `crpx_spr_workspace` per concurrent worker. Construction allocates only its small control object. Subsequent calls reuse capacity; `crpx_spr_workspace_storage_size()` reports owned bytes excluding allocator overhead, and `clear()` releases retained capacity. No borrowed tree or splitset pointers survive a call. Multiple threads may read shared input trees/splitsets with separate workspaces; mutation and destruction require caller synchronisation.

For $a,b$ input splits and $T$ taxon bits, scratch costs $O((a+b)\lceil T/64\rceil + \max(a,b)^2)$ storage. It stores scalar assignment costs and recomputes bitsets only for selected matches, replacing the reference's all-pairs disagreement bitsets. One square assignment costs $O(\max(a,b)^3)$ time; pruning may require several assignments. This remains an optional expensive calculation. Tree adapters additionally extract descendant bitsets in $O(V\lceil T/64\rceil)$ storage. Precompute splitsets when appropriate, and use RF alone when assignment/SPR is unnecessary.

#### Original taxa in approximate SPR pruning

Enable `crpx_spr_workspace_set_record_pruned_taxa(workspace, true)` before a comparison to retain its history. Traces follow original taxa through collapsed groups and reduced bit positions. Returned indices use the input splitset bit order or the first tree's leaf-node order. [SPR interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) · [Distance conventions](paralogs.md#mapped-tree-distances)

| Functions | Contract |
| --- | --- |
| `crpx_spr_workspace_set_record_pruned_taxa()` | Enable lazy allocation or disable recording and release its arrays. Clear preserves the setting. |
| `crpx_spr_workspace_prune_count()` | Return available rounds after a successful recorded comparison. |
| `crpx_spr_workspace_pruned_taxa()` | Borrow original indices for one zero-based round. An unavailable round returns `NULL` and zero count. |
| `crpx_spr_compare_packed()` | Compare packed split arrays in a shared taxon-bit order through the selected RF, historical Hdist or approximate dSPR measure. |

Recording adds linear storage in taxa and retains each original taxon at most once per trace. Consume borrowed views before the next comparison, setting change, clear or free. Scalar results use the same algorithm with recording enabled or disabled. The greedy estimate and trace depend on input order and assignment ties and describe one reconstruction. [Algorithm provenance](references.md#split-distances-and-all-root-reconciliation)

The packed measure `CRPX_SPR_COMPARE_DSPR` follows Curupixa's existing heuristic policy. `CRPX_SPR_COMPARE_DSPR_BIOMC2` explicitly preserves biomc2's cherry-collapse order, split restriction and cached assignment convention while sharing the implementation. A zero-taxon compatibility round can contribute to that policy's scalar count and is omitted from the taxon trace. The trace-round count therefore need not equal the reported dSPR count. RF and Hdist retain their declared units and padding conventions.

### Ordinary quartet comparisons

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_triplet_index_new()`, `crpx_triplet_topology()`, `crpx_triplet_compare()` | Rooted triples require rooted input and explicit distinct tips. Topology codes distinguish unresolved and the three resolutions. Comparison is allocation-free cubic work; preparation stores pairwise MRCA depths. Use quartets for unrooted topology. |

For complete matching labels use `crpx_tree_quartet_distance()` or `crpx_tree_triplet_distance()`. For repeated comparisons prepare `crpx_quartet_index_new()` or `crpx_triplet_index_new()` with the same taxon order. Query an individual resolution with `crpx_quartet_topology()` or `crpx_triplet_topology()`. Release indices with `crpx_quartet_index_free()` or `crpx_triplet_index_free()`.

`crpx_quartet_index_new()` prepares topological pairwise distances between selected, distinct tips. The arrays for two trees must list corresponding tips in the same order. Extra unselected tips are permitted; labels and branch lengths are ignored. `crpx_quartet_topology()` returns the induced topology of one quartet, including unresolved topology. `crpx_quartet_compare()` returns resolved agreement, resolved conflict, one-sided resolution and jointly unresolved counts. `crpx_quartet_disagreements()` counts unequal topologies, treating two unresolved quartets as agreement. The separate counts permit another weighting or normalisation without repeating enumeration.

Preparation uses an ancestry index and costs $O(V\log V+N^2\log V)$ time and $O(N^2)$ retained storage for $V$ nodes and $N$ selected tips. Repeated comparison allocates no memory and enumerates all $\binom{N}{4}$ quartets. This is an exact reference implementation for modest taxon counts, not the subquartic counting machinery of large-scale quartet-distance packages.

### Tanglegrams with unequal sizes

A tanglegram links tips on two trees. Use `crpx_tanglegram_score()` to count crossings as supplied or `crpx_tanglegram_optimise()` for a local search and `crpx_tanglegram_crossing_fraction()` to divide by the number of link pairs with distinct endpoints on both sides. Distinct trees can share a leaf order and have zero crossings. The separate [Tanglegrams chapter](tanglegrams.md#which-tips-to-remove) distinguishes incident crossings, the minimum number of deletions and the improvement after reoptimisation.

## Distance-based construction

Allocate a matrix with `crpx_distance_matrix_new()` and supply entries with `crpx_distance_matrix_set()`. After construction, release it with `crpx_distance_matrix_free()`. To pool distances across genes, create `crpx_species_distances_new()`, add mapped matrices with `crpx_species_distances_add_genes()` and read counts and summaries with `crpx_species_distances_get()`. Combine worker results with `crpx_species_distances_merge()` and export with `crpx_species_distances_export()`. Check for missing pairs before clustering.

The merge table described in the [Core clustering chapter](graphs.md#binary-merges-and-linkage) stores numbered observations and limb lengths. Pass it to `crpx_tree_from_dendrogram(d, labels, &tree)` to copy the labels in matrix order and create the nodes in preorder. A `NULL` label array selects decimal observation IDs. Conversion takes linear time and storage plus the label bytes. The tree survives `crpx_dendrogram_free(d)`. Release it with `crpx_tree_free(tree)`. The direct tree constructors below perform both steps.

UPGMA, complete linkage and single linkage use nearest-neighbour chains with `O(n²)` time and distance storage. NJ and BioNJ use `O(n³)` time and `O(n²)` storage. Inputs remain unchanged, complete finite matrices are required, and tie selection is deterministic. UPGMA weighs clusters by their numbers of tips. NJ/BioNJ callers explicitly choose whether to retain negative estimated limbs or clamp them, redistributing a negative limb's pair distance to its partner where possible.

BioNJ follows the variance reduction in [Gascuel (1997)](https://academic.oup.com/mbe/article-pdf/14/7/685/11165731/1gasc.pdf), using the variance difference $V_{bk}-V_{ak}$ when weighting the $a$ distance by $\lambda$. This differs from the sign used in the local biomcmc-lib implementation. The final two-cluster distance is split equally over an artificial binary root, preserving the pair's path distance. These deliberate changes have focused regression examples in `tests/test_topology.c`.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_upgma()`, `crpx_tree_single_linkage()`, `crpx_tree_complete_linkage()`, `crpx_tree_from_dendrogram()`, `crpx_tree_neighbour_joining()`, `crpx_tree_bionj()` | Read-only complete finite matrices and copied labels. All three linkage methods return rooted hierarchies in quadratic time/storage; NJ/BioNJ return unrooted trees in cubic time/quadratic storage. Negative-limb preservation or clamping is explicit; clamping can change patristic distances. |

## Balanced minimum evolution

Supply a complete finite distance matrix and one leaf ID per row. Both calls use unrooted topology, accepting either logical rooting. Internal vertices must have degree three except for an optional degree-two storage root. A multifurcation gives UNSUPPORTED. The Pauplin score sums $2^{-h_{ij}}d_{ij}$ over unordered leaf pairs, where $h_{ij}$ counts internal vertices on the path after suppressing the storage root. Existing lengths do not enter this criterion.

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

Balanced averages give both children weight one half. For an edge AB|CD, interchanging A and C decreases the score by $(D_{AB}+D_{CD}-D_{BC}-D_{AD})/4$, where D averages over the adjacent subtrees. A postorder table supplies descendant averages and the ancestor path supplies the outside average. Each pass costs $O(n^2)$ time and storage. Search takes the best improving move until the move budget or a local optimum within numerical tolerance. Inspect `result->local_optimum`. The owned output is unrooted with stable IDs and labels. Reassess internal labels after rearrangement and [fit lengths](rooting.md#fitting-a-fixed-topology) separately. Free the output with `crpx_tree_free()`.

- [Pauplin (2000)](https://doi.org/10.1007/s002390010075) derives tree length from leaf distances.
- [Lefort et al. (2015)](https://doi.org/10.1093/molbev/msv150) discuss balanced minimum evolution and topology search in FastME.
