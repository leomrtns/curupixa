# Distances and paralog quartets

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

A species may have several copies of a gene following duplication. These copies are paralogs. To compare a gene tree with a species tree, either expand the species tree to represent individual copies or project gene splits onto species. To combine measurements from many families, reduce copy distances to species distances within each family first.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Species projection](#species-splits) · [Reduce family distances](#family-distances) | [species_projection.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/species_projection.h) | `crpx_species_projection_new_from_gene_splitset()`, `crpx_family_distances_add()` |
| [Gene–species distances and tanglegrams](#distances-between-a-gene-tree-and-a-species-tree) | [gene_species_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) | `crpx_gene_species_split_distances()`, `crpx_gene_species_spr_distance()` |
| [Paralogy-aware quartets](#paralogy-aware-quartet-objective) · [Weights and copy choices](#quartet-weights-for-gene-copies) | [paralog_quartets.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/paralog_quartets.h) | `crpx_paralog_quartets_new()`, `crpx_paralog_quartets_score()` |

For constructing a map from names, see the [reconciliation chapter](reconciliation.md#explicit-taxon-mapping).

<a id="mapped-tree-distances"></a>

## Distances between a gene tree and a species tree

To work at the level of gene copies, give each copy one position in both trees. Use a mapping array indexed by gene node ID with a species tip ID for each gene tip. For each species split, set a bit for every copy from a species on the chosen side. A species absent from this family contributes no bits. Use the resulting pair of split sets with the general phylogenetics distance routines.

| Quantity | Gene–species API function | Reusable calculation |
| --- | --- | --- |
| Unrooted Robinson–Foulds (RF) distance and split assignment | `crpx_gene_species_split_distances()` | `crpx_splitset_compare()` |
| Approximate unrooted subtree prune and regraft distance (dSPR) | `crpx_gene_species_spr_distance()` | `crpx_splitset_spr_distance()` with one `crpx_spr_workspace` per worker |
| Crossings in the supplied or optimised layout | `crpx_gene_species_tanglegram_new()` | `crpx_tanglegram_score()` or `crpx_tanglegram_optimise()` |
| RF, weighted RF and branch score | `crpx_gene_species_comparison_new()` | `crpx_tree_comparison_compute_split_distances()` |
| Edge-count or patristic path difference | Same comparison pair | `crpx_tree_comparison_path_difference()`, `crpx_tree_comparison_path_removal_scores()` |
| Cophenetic distances by edge count or length, or rooted Kendall–Colijn interpolation | Same comparison pair | `crpx_tree_comparison_cophenetic_topology()`, `crpx_tree_comparison_cophenetic_length()`, `crpx_tree_comparison_kendall_colijn()` |

### Split and pruning scores per gene copy

Use `crpx_gene_species_splitsets_new()` once for several topology scores. The example measures how much RF decreases after removing each copy separately. Supply space for one score per copy in ascending gene tip ID. Replacing the scoring call with `crpx_splitset_assignment_scores()` gives the contributions to an optimal split matching. To count how often each copy is pruned when comparing in both directions, use `crpx_splitset_spr_pruning_scores()`.

```c
#include <curupixa/gene_species.h>

crpx_status copy_scores (const crpx_tree *gene, const crpx_tree *species,
                         const crpx_node_id *map, double *scores, size_t capacity,
                         size_t *rf)
{
  crpx_splitset *a = NULL, *b = NULL;
  crpx_status s = crpx_gene_species_splitsets_new (gene, species, map, &a, &b);
  /* scores[i] is the decrease from *rf if copy i is removed. */
  if (s == CRPX_OK) s = crpx_splitset_rf_removal_scores (a, b, scores, capacity, rf);
  crpx_splitset_free (a);
  crpx_splitset_free (b);
  return s;
}
```

When many families share the same ordered map, retain the species splitset. Prepare only the gene side with `crpx_splitset_new_from_tree()` in the same bit order. Rebuild the species split set if the copy number, bit order or mapping changes. The sum of several single-copy scores can count the same split more than once. To measure the joint effect of removing a species, omit all its copies from both tip arrays and compare the induced splitsets again.

The separate [tree distances chapter](distances.md#choosing-a-distance) gives the RF units, assignment penalties and dSPR conventions. The [complete C example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) combines mapping, distances and reconciliation.

### Branch lengths and rooted comparisons

Pass `rooted` and `with_lengths` to `crpx_gene_species_comparison_new()`, then use `pair->gene` and `pair->species` as the two inputs to the repeated calculations above. Rooted comparisons require two rooted trees. Length coordinates preserve non-negative lengths and use the same unit fallback for missing edges as ordinary tree pairs. For distance calculations the species tree becomes a MUL-tree. Each species tip with several gene copies retains its incoming edge and receives one zero-length terminal edge per copy. All copies thus lie at the original species tip for patristic distances. Both the [split-matching H-distance](distances.md#matching-splits-with-branch-lengths) and the [two cophenetic endpoints](distances.md#cophenetic-distances) use the same comparison functions as for ordinary trees, on `pair->gene` and `pair->species`. Reconciliation uses the original species tree. Retain `gene_copies`, `represented_species` and `total_species` alongside the distance to record coverage. Release the pair with `crpx_gene_species_comparison_free()`.

For ordinary quartet or rooted triplet distances, the prepared indices require distinct tip IDs. One-to-one mappings can supply these directly. For paralogs, the species quartet objective below selects speciation relationships. It has different units from a quartet distance among all gene copies.

### Crossing scores

`crpx_gene_species_tanglegram_new()` links each gene tip directly to its mapped species. Select `CRPX_TANGLEGRAM_FIRST` to score copies or `CRPX_TANGLEGRAM_SECOND` to score species and all their incident links. Release the workspace with `crpx_tanglegram_workspace_free()`. The [Tanglegrams chapter](tanglegrams.md#one-reference-and-many-families) shows how to share a species snapshot even when family sizes and mappings vary.

## Paralogy-aware quartet objective

Use groups of four distinct species to compare a gene family with a proposed species tree. Several choices of gene copies may describe the same speciation events. Counting all these choices separately would give more weight to species with additional copies.

For `crpx_paralog_quartets_new()` supply a rooted binary gene tree and two arrays indexed by gene node. At each leaf, `species_of_node` gives the species position in the candidate quartet index, starting at zero. At each internal node, `duplication_nodes` gives 0 for speciation or 1 for duplication. The two descendants of a speciation must have disjoint sets of species. The calculation uses these arrays and tree connectivity, independently of labels and lengths.

For four gene copies from distinct species, examine all four ways of choosing three copies. Their lowest common ancestors (LCAs) must all be speciations. Of those ancestors, the deepest in the gene tree identifies the branching event used to group equivalent quartets. The field `anchor` stores that ancestor's node ID. All qualifying quartets with the same four species and that same ancestor form one class. Copies from duplicated loci may define separate classes.

Call `crpx_paralog_quartets_score()` with a candidate species quartet index in matching species order. The comparison uses unrooted quartet relationships and counts one observation per class. Read `agreement`, `conflict` and `unresolved_species` as counts out of `total` classes. Species absent from the gene family contribute no quartets.

The score follows Definitions 1–5 of [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139). For $g$ gene tips, preparation considers $\binom{g}{4}$ quartets with logarithmic ancestor queries and sorts the qualifying records. Release the input arrays after preparation and the prepared classes with `crpx_paralog_quartets_free()` after the last score. Scoring a candidate takes linear time in the number of retained classes and allocates no memory.

ASTRAL-Pro roots and tags gene trees and searches a constrained set of bipartitions by dynamic programming. For a [local nearest-neighbour interchange search](tree-search.md#independent-optimisation-and-acceptance) in Curupixá, supply the root and tags and minimise the negative agreement count.

### Quartet weights for gene copies

Four species can be represented by several sets of four gene copies, and the copy choices may display conflicting resolutions. `crpx_gene_quartet_weights_new()` accepts one species index per gene tip, given in an array indexed by gene node ID. With `duplication_nodes=NULL`, the calculation groups all choices of one copy per species by their four species names (represented by indices). It works on an unrooted gene tree and retains multifurcations. With duplication tags on a rooted binary gene tree, the calculation uses the speciation classes described above. In both cases, a group records how many choices display each resolution and the variation in their weights. Each group can be compared with many candidate species trees.

```c
#include <curupixa/gene_species.h>

/* species was prepared in the same species order as the integers in species_of_node. */
crpx_status compare_gene_family (const crpx_tree *gene, const size_t *species_of_node,
                                 const crpx_quartet_weight_index *species, crpx_quartet_weight_distance *result)
{
  crpx_gene_quartet_weights *family = NULL;
  /* Use all choices of four different species, with the internal quartet path as weight. */
  crpx_status s = crpx_gene_quartet_weights_new (gene, species_of_node, crpx_quartet_weight_index_taxa (species),
                                                 NULL, CRPX_QUARTET_INTERNAL_LENGTH, &family);
  if (!s) s = crpx_gene_species_quartet_weight_distance (family, species, CRPX_COPY_QUARTETS_MEAN, result);
  crpx_gene_quartet_weights_free (family);
  return s;
}
```

| Policy for several copy choices in one group | Contribution to the squared distance |
| --- | --- |
| `CRPX_COPY_QUARTETS_ALL` | Compare each copy quartet with the species quartet, then add the squared discrepancies. Species with many copies supply more comparisons. |
| `CRPX_COPY_QUARTETS_MEAN`, `MINIMUM`, `MAXIMUM` (same prefix) | For each resolution take the mean, minimum or maximum weight among choices displaying it. Multiply by the fraction of all choices displaying that resolution. Compare the resulting four coordinates with the species quartet once. |
| `CRPX_COPY_QUARTETS_PLURALITY_SHARE_TIES`, `CRPX_COPY_QUARTETS_PLURALITY_SKIP_TIES` | Use the most frequent resolution and its mean weight. If several resolutions tie for most frequent, divide each winning coordinate’s mean weight by the number tied, or omit the group. |

For example, two copies of A can give `AB|CD` and `AC|BD`, both with internal length 2. If the species tree displays `AB|CD` with length 2, the squared distance summed over both copies is 8. Averaging their coordinates gives weights 1 and 1 on the two resolutions and a squared distance of 2. Omitting tied pluralities reports zero comparisons for this group. The returned count distinguishes an omitted group from one that agreed exactly.

The species tree index can be shared across gene families. Preparation examines the four-tip subsets of each gene tree, and stores summaries only for distinct groups. Scoring takes linear time in the number of groups and allocates no memory. The upper bound is the sum of the squared coordinate norms of the observations actually compared, using the selected policy. The same [five quartet weights](distances.md#comparing-quartet-resolutions-and-weights) are available for both inputs.

## Species splits

Use `crpx_species_projection_new_from_gene_split()` for one gene bipartition or `crpx_species_projection_new_from_gene_splitset()` for a [splitset](distances.md#choosing-a-distance). Supply one species index per gene bit, with `SIZE_MAX` for an unmapped copy. Both operations read unrooted edge splits at any resolution. Root position and branch lengths do not affect membership.

For each side of an edge, collect the species occurring on that side and form a split between those species and all other observed species. In `A1 B C1 | A2 D E` both sides contain A, so they give two distinct results.

| Gene side read | Species on that side | Species split | Canonical side |
| --- | --- | --- | --- |
| A1 B C1 | ABC | ABC ∣ DE | DE |
| A2 D E | ADE | ADE ∣ BC | BC |

Each candidate needs at least two observed species on each side. The canonical side is the one stored to represent the unordered split. When every species occurs on only one side of this edge the two projections coincide. The result counts that edge once. Across edges, `rows[i].multiplicity` counts how many input splits produced the same species split.

### Missing species

To represent missing species, use a presence mask with one bit per species. Keep the same bit order and width across families. For the order ABCDEF, `present` is `111110` in the example above, with species zero printed first. A zero in this mask leaves F unconstrained. The stored `side` for DE is `000110`. Its opposite is `present AND NOT side`. Both `ABCF | DE` and `ABC | DEF` match that row. One mask represents all $2^r$ placements of $r$ missing species.

`crpx_bipartition_canonicalise_masked()` stores the smaller observed side and excludes the first observed bit on a tie. `crpx_bipartition_same_split_masked()` compares two sides in either orientation over the selected taxa. dSPR uses a separate optimisation. It moves active taxa into a shorter prefix, reduces the number of words scanned and masks the last word. The [pruning trace](distances.md#greedy-dspr-and-hdist-conventions) retains the original identities on request.

```c
#include <curupixa/gene_species.h>

/* Copies in bit order A1, B, C1, A2, D, E. The species universe also includes F. */
crpx_status family_projection (const crpx_splitset *gene, crpx_species_projection **out)
{
  const size_t species[] = {0, 1, 2, 0, 3, 4};
  if (crpx_splitset_taxa (gene) != 6) return CRPX_ERROR_INVALID_ARGUMENT;
  return crpx_species_projection_new_from_gene_splitset (gene, species, 6, out);
}
```

For $m$ input splits, $g$ gene tips and $s$ species, projection takes expected $O(m(g+s))$ time. A hash table groups equal rows with full mask checks. Release the owned rows and presence mask together with `crpx_species_projection_free()`.

### From families to candidate splits

`crpx_species_projection_sum_family_support()` compares a complete candidate against each family on its observed taxa. A matching family contributes its weight once, regardless of how many gene edges agree. A `NULL` weights array gives the number of supporting families. The cost per candidate is linear in the total number of stored words.

Choose complete candidate splits from full families, proposed species trees or explicit completions. Score each distinct candidate once, then pass the weights to [extended consensus or split sampling](tree-distributions.md#sampling-from-bipartitions-alone). A partial observation can support several incompatible completions. Dividing by the sum of all family weights gives the fraction of all families supporting a candidate, including uninformative families in the denominator. These fractions provide priorities for reconstruction. Conditional division counts require additional observations of the joint relationships within each tree.

## Family distances

Create one `crpx_family_distances_new()` accumulator per worker. For each family pass its distance matrix, species indices in matrix row order and a weight to `crpx_family_distances_add()`. When starting from `crpx_tree_patristic_matrix()`, use its leaf order to translate a node-indexed mapping. When every mapped species has only one copy, the function updates the species distances directly. For families with paralogs, it reuses a temporary triangular array containing one entry per species pair. Missing pairs, same-species pairs and zero-weight families contribute nothing.

`crpx_family_distances_export()` writes into a caller-owned species matrix. For $s$ species, supply an optional coverage array of $s(s-1)/2$ entries in strict lower-triangle order. Each entry counts positive-weight families with at least one observation of that species pair, regardless of the number of copies. Unobserved pairs remain NaN. Use [matrix completion](graphs.md#incomplete-distances) or [fit observed distances](rooting.md#incomplete-pair-observations). Release the accumulator with `crpx_family_distances_free()`.

| Within-family choice | CRPX_ACROSS_MEAN | CRPX_ACROSS_MINIMUM |
| --- | --- | --- |
| CRPX_FAMILY_MEAN | Weighted average of family means | Smallest family mean |
| CRPX_FAMILY_MINIMUM | Weighted average of family minima | Smallest observed pair |
| CRPX_FAMILY_POOLED | Average over copy pairs, each receiving its family weight | Smallest observed pair |

Suppose the distances between copies in two species are (2, 4, 6, 8) in one family and (10) in a second family. With equal family weights, the mean of family means is $(5+10)/2=7.5$, the mean of minima is $(2+10)/2=6$ and the pooled mean is $30/5=6$. Pooling gives families with many copies greater influence. Positive weights affect means only. Single-copy families give the same within-family statistic for every choice. The across-family minimum can still differ from the mean. Adding a family costs $O(g^2+s)$ without duplication and $O(g^2+s^2)$ otherwise. Extra copy statistics are allocated only when a positive-weight multicopy family first arrives. The accumulator retains $O(s^2)$ storage.

To count edges instead of summing branch lengths, apply [edge transformations](rooting.md#edge-transformations) before forming the matrices. Average internode distances can feed [neighbour joining or BioNJ](distances.md#distance-based-construction) or a [balanced minimum-evolution search](distances.md#balanced-minimum-evolution). Choose the distance estimator and reconstruction method separately.

### Pooling observations across workers

If each copy pair should have equal weight and you need the observation count, use the simpler accumulator in [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h), available through Core. In the example above the count is five copy pairs, whereas family coverage is two.

Create one accumulator per worker with `crpx_species_distances_new()`. Add a single non-negative distance with `crpx_species_distances_add()` or a whole gene matrix with `crpx_species_distances_add_genes()`. Map each row to a species index or `SIZE_MAX` to skip it. Same-species pairs and missing values (`NAN`) are skipped. Combine workers with `crpx_species_distances_merge()` using the same species order throughout.

For one species pair, `crpx_species_distances_get()` returns the mean, minimum and observation count. For an unobserved pair of distinct species, both distances are NaN and the count is zero. To fill an existing species matrix, call `crpx_species_distances_export()` with `use_minimum=0` for means or `1` for minima. Reuse storage with `crpx_species_distances_clear()` or release it with `crpx_species_distances_free()`.

## References

- [super_distance](https://github.com/leomrtns/super_distance) describes combining distances across families using within-family means and minima.
- [Liu and Yu (2011)](https://doi.org/10.1093/sysbio/syr027) use neighbour joining with average internode distances in NJst.
- [Vachaspati and Warnow (2015)](https://doi.org/10.1186/1471-2164-16-S10-S3) evaluate distance reconstruction in ASTRID.
- [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139) define the tagged ASTRAL-Pro quartet objective implemented separately above.
