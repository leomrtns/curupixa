# Distances and paralog quartets

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Species projection](#species-splits) · [Reduce family distances](#family-distances) | [species_projection.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/species_projection.h) | `crpx_species_splitset_projection()`, `crpx_family_distances_add()` |
| [Mapped distances and tanglegrams](#mapped-tree-distances) | [gene_species_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) | `crpx_gene_species_split_distances()`, `crpx_gene_species_spr_distance()` |
| [Paralogy-aware quartets](#paralogy-aware-quartet-objective) | [paralog_quartets.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/paralog_quartets.h) | `crpx_paralog_quartets_new()`, `crpx_paralog_quartets_score()` |

For constructing a map from names, see the [reconciliation chapter](reconciliation.md#explicit-taxon-mapping).

## Mapped tree distances

The mapping array is indexed by gene node ID. Each gene tip maps to one species tip. A split in the species tree therefore has one bit per gene copy, and a species absent from the family contributes no bits. The gene–species target prepares the correspondence. All calculations on the resulting coordinates use the general phylogenetics target.

| Quantity | Mapped entry point | Reusable calculation |
| --- | --- | --- |
| Unrooted RF and split assignment | `crpx_gene_species_split_distances()` | `crpx_splitset_compare()` |
| Approximate unrooted dSPR | `crpx_gene_species_spr_distance()` | `crpx_splitset_spr_distance()` with one `crpx_spr_workspace` per worker |
| Crossings in the supplied or optimised layout | `crpx_gene_species_tanglegram_new()` | `crpx_tanglegram_score()` or `crpx_tanglegram_optimise()` |
| RF, weighted RF and branch score | `crpx_gene_species_comparison_new()` | `crpx_tree_comparison_distance()` |
| Edge-count or patristic path difference | Same comparison pair | `crpx_tree_comparison_path_difference()`, `crpx_tree_comparison_path_removal_scores()` |
| Cophenetic endpoints or rooted Kendall–Colijn interpolation | Same comparison pair | `crpx_tree_comparison_cophenetic_topology()`, `crpx_tree_comparison_cophenetic_length()`, `crpx_tree_comparison_kendall_colijn()` |

### Split and pruning scores per gene copy

Use `crpx_gene_species_splitsets()` once for several topology scores. The example writes one RF decrease per gene copy in ascending gene tip ID. Replacing the scoring call with `crpx_splitset_assignment_scores()` gives the contributions to an optimal split matching. For a bidirectional pruning frequency use `crpx_splitset_spr_pruning_scores()`.

```c
#include <curupixa/gene_species.h>

crpx_status copy_scores (const crpx_tree *gene, const crpx_tree *species,
                         const crpx_node_id *map, double *scores, size_t capacity,
                         size_t *rf)
{
  crpx_splitset *a = NULL, *b = NULL;
  crpx_status s = crpx_gene_species_splitsets (gene, species, map, &a, &b);
  /* scores[i] is the decrease from *rf if copy i is removed. */
  if (s == CRPX_OK) s = crpx_splitset_rf_removal_scores (a, b, scores, capacity, rf);
  crpx_splitset_free (a);
  crpx_splitset_free (b);
  return s;
}
```

When many families share the same ordered map, retain the species splitset. Prepare only the gene side with `crpx_splitset_from_tree()` in the same bit order. A change of copy number, position or mapping requires new species coordinates. The sum of several single-copy scores can count the same split more than once. To measure the joint effect of removing a species, omit all its copies from both tip arrays and compare the induced splitsets again.

The separate [tree distances chapter](distances.md#choosing-a-distance) gives the RF units, assignment penalties and dSPR conventions. The [complete C example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) combines mapping, distances and reconciliation.

### Branch lengths and rooted comparisons

Pass `rooted` and `with_lengths` to `crpx_gene_species_comparison_new()`, then use `pair->gene` and `pair->species` as the two inputs to the repeated calculations above. Rooted comparisons require two rooted trees. Length coordinates require complete non-negative edges. Each species tip with several copies becomes a polytomy with zero-length terminal edges. Its original incoming length remains. Retain `gene_copies`, `represented_species` and `total_species` alongside the distance to record coverage. Release the pair with `crpx_gene_species_comparison_free()`.

For ordinary quartet or rooted triplet distances, the prepared indices require distinct tip IDs. One-to-one mappings can supply these directly. For paralogs, the species quartet objective below selects speciation relationships. It has different units from a quartet distance among all gene copies.

### Crossing scores

`crpx_gene_species_tanglegram_new()` links each gene tip directly to its mapped species. Select `CRPX_TANGLEGRAM_FIRST` to score copies or `CRPX_TANGLEGRAM_SECOND` to score species and all their incident links. Release the workspace with `crpx_tanglegram_workspace_free()`. The [Tanglegrams chapter](tanglegrams.md#one-reference-and-many-families) shows how to share a species snapshot even when family sizes and mappings vary.

## Paralogy-aware quartet objective

`crpx_paralog_quartets_new()` accepts a rooted binary gene tree, an explicit gene-copy-to-species map and caller-supplied duplication/speciation tags. Speciation tags must separate disjoint species sets. Eligible quartets contain four distinct species and have speciation at every triple LCA. Records with the same species quartet and anchor LCA form one equivalence class. `crpx_paralog_quartets_score()` counts how many prepared classes agree with a candidate species-tree quartet index. Duplicated copies within one class contribute once; independently duplicated loci may contribute different classes. Absent species contribute no quartets.

The score follows Definitions 1–5 of [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139). Preparation enumerates gene-copy quartets and sorts eligible records. Scoring a candidate takes linear time in the number of retained classes and allocates no memory.

ASTRAL-Pro roots and tags gene trees and searches a constrained set of bipartitions by dynamic programming. In Curupixa, supply the root and tags and use the score directly or as the objective for a [local NNI search](tree-search.md#independent-optimisation-and-acceptance).

## Species splits

Use `crpx_species_edge_projection()` for one gene bipartition or `crpx_species_splitset_projection()` for a [splitset](distances.md#choosing-a-distance). Supply one species index per gene bit, with `SIZE_MAX` for an unmapped copy. Both operations read unrooted edge splits at any resolution. Root position and branch lengths do not affect membership.

For each side of an edge, collect the species occurring on that side and take its complement among the observed species. In `A1 B C1 | A2 D E` both sides contain A, so they give two distinct results.

| Gene side read | Species on that side | Species split | Canonical side |
| --- | --- | --- | --- |
| A1 B C1 | ABC | ABC ∣ DE | DE |
| A2 D E | ADE | ADE ∣ BC | BC |

Each candidate needs at least two observed species on each side. When every species occurs on only one side of this edge the two projections coincide. The result counts that edge once. Across edges, `rows[i].multiplicity` counts how many input splits produced the same species split.

### Missing species

All masks have the same width and species order across families. For the order ABCDEF, `present` is `111110` in the example above, with species zero printed first. A zero in this mask leaves F unconstrained. The stored `side` for DE is `000110`. Its opposite is `present AND NOT side`. Both `ABCF | DE` and `ABC | DEF` match that row. One mask represents all $2^r$ placements of $r$ missing species.

`crpx_bipartition_canonicalise_masked()` stores the smaller observed side and excludes the first observed bit on a tie. `crpx_bipartition_same_split_masked()` compares two sides in either orientation over the selected taxa. dSPR uses a separate optimisation. It moves active taxa into a shorter prefix, reduces the number of words scanned and masks the last word. The [pruning trace](distances.md#greedy-dspr-and-hdist-conventions) retains the original identities on request.

```c
#include <curupixa/gene_species.h>

/* Copies in bit order A1, B, C1, A2, D, E. The species universe also includes F. */
crpx_status family_projection (const crpx_splitset *gene, crpx_species_projection **out)
{
  const size_t species[] = {0, 1, 2, 0, 3, 4};
  if (crpx_splitset_taxa (gene) != 6) return CRPX_ERROR_INVALID_ARGUMENT;
  return crpx_species_splitset_projection (gene, species, 6, out);
}
```

For $m$ input splits, $g$ gene tips and $s$ species, projection takes expected $O(m(g+s))$ time. A hash table groups equal rows with full mask checks. Release the owned rows and presence mask together with `crpx_species_projection_free()`.

### From families to candidate splits

`crpx_species_projection_support()` compares a complete candidate against each family on its observed taxa. A matching family contributes its weight once, regardless of how many gene edges agree. A null weights array gives the number of supporting families. The cost per candidate is linear in the total number of stored words.

Choose complete candidate splits from full families, proposed species trees or explicit completions. Score each distinct candidate once, then pass the weights to [extended consensus or split sampling](tree-distributions.md#sampling-from-bipartitions-alone). A partial observation can support several incompatible completions. Dividing by the sum of all family weights gives the fraction of all families supporting a candidate, including uninformative families in the denominator. These fractions provide priorities for reconstruction. Conditional division counts require additional observations of the joint relationships within each tree.

## Family distances

Create one `crpx_family_distances_new()` accumulator per worker. For each family pass its distance matrix, species indices in matrix row order and a weight to `crpx_family_distances_add()`. When starting from `crpx_tree_patristic_matrix()`, use its leaf order to translate a node-indexed mapping. A species occurring once requires no copy reduction. If all mapped species are unique the accumulator bypasses the temporary triangle. Families with paralogs reuse that triangle. Missing pairs, same-species pairs and zero-weight families contribute nothing.

`crpx_family_distances_export()` writes into a caller-owned species matrix. The optional packed coverage array counts families with an observed pair. Unobserved pairs remain NaN. Use [matrix completion](graphs.md#incomplete-distances) or [fit observed distances](rooting.md#incomplete-pair-observations). Release the accumulator with `crpx_family_distances_free()`.

| Within-family choice | CRPX_ACROSS_MEAN | CRPX_ACROSS_MINIMUM |
| --- | --- | --- |
| CRPX_FAMILY_MEAN | Weighted average of family means | Smallest family mean |
| CRPX_FAMILY_MINIMUM | Weighted average of family minima | Smallest observed pair |
| CRPX_FAMILY_POOLED | Average over copy pairs, each receiving its family weight | Smallest observed pair |

For distances (2,4,6,8) and (10) in two equally weighted families, the three means are 7.5, 6 and 6. Pooling gives families with many copies greater influence. Positive weights affect means only. Single-copy families give the same within-family statistic for every choice. The across-family minimum can still differ from the mean. Adding a family costs $O(g^2+s)$ without duplication and $O(g^2+s^2)$ otherwise. Extra copy statistics are allocated only when a positive-weight multicopy family first arrives. The accumulator retains $O(s^2)$ storage.

Use [edge transformations](rooting.md#edge-transformations) before forming the matrices. Average internode distances can feed [neighbour joining or BioNJ](distances.md#distance-based-construction) or a [balanced minimum-evolution search](distances.md#balanced-minimum-evolution). The caller chooses the estimator and reconstruction method separately.

- [super_distance](https://github.com/leomrtns/super_distance) describes MRD with within-family means and minima.
- [Liu and Yu (2011)](https://doi.org/10.1093/sysbio/syr027) use NJ with average internode distances in NJst.
- [Vachaspati and Warnow (2015)](https://doi.org/10.1186/1471-2164-16-S10-S3) evaluate distance reconstruction in ASTRID.
- [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139) define the tagged ASTRAL-Pro quartet objective implemented separately above.
