# Distances and paralog quartets

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Project splits](#species-splits) · [Reduce family distances](#family-distances) | [species_projection.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/species_projection.h) | `crpx_species_splits_project()`, `crpx_family_distances_add()` |
| [Mapped distances and tanglegrams](#mapped-tree-distances) | [gene_species_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) | `crpx_gene_species_split_distances()`, `crpx_gene_species_spr_distance()` |
| [Paralogy-aware quartets](#paralogy-aware-quartet-objective) | [paralog_quartets.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/paralog_quartets.h) | `crpx_paralog_quartets_new()`, `crpx_paralog_quartets_score()` |

Use the [gene-to-species map](reconciliation.md#explicit-taxon-mapping) to identify the species represented by each gene copy.

## Mapped tree distances

Include `<curupixa/gene_species_distances.h>` for explicitly mapped splitsets, RF/assignment and greedy dSPR. Gene copies remain distinct bits. Each represented species expands into its gene copies. Absent species contribute no bits. `crpx_gene_species_splitsets()` returns owned comparable splitsets for reuse by the ordinary split/distance APIs. The [distance conventions](distances.md#choosing-a-distance) specify RF units, unequal-resolution penalties and the approximate SPR tie policy. The [complete C example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) combines mapping, distances and the recommended reconciliation call.

Use `crpx_gene_species_comparison_new()` to prepare both trees in copy order for path, branch and Kendall–Colijn distances. A species with several copies becomes a polytomy with zero-length terminal edges. Inspect `represented_species` and `total_species` for coverage. Release the pair with `crpx_gene_species_comparison_free()`.

`crpx_gene_species_tanglegram_new()` links each gene tip to its mapped species. Pass the resulting workspace to [`crpx_tanglegram_optimise()`](distances.md#tanglegrams-with-unequal-sizes), then release it with `crpx_tanglegram_workspace_free()`.

## Paralogy-aware quartet objective

`crpx_paralog_quartets_new()` accepts a rooted binary gene tree, an explicit gene-copy-to-species map and caller-supplied duplication/speciation tags. Speciation tags must separate disjoint species sets. Eligible quartets contain four distinct species and have speciation at every triple LCA. Records with the same species quartet and anchor LCA form one equivalence class. `crpx_paralog_quartets_score()` counts how many prepared classes agree with a candidate species-tree quartet index. Duplicated copies within one class contribute once; independently duplicated loci may contribute different classes. Absent species contribute no quartets.

The score follows Definitions 1–5 of [Zhang et al. (2020)](https://doi.org/10.1093/molbev/msaa139). Preparation enumerates gene-copy quartets and sorts eligible records. Scoring a candidate takes linear time in the number of retained classes and allocates no memory.

ASTRAL-Pro roots and tags gene trees and searches a constrained set of bipartitions by dynamic programming. In Curupixa, supply the root and tags and use the score directly or as the objective for a [local NNI search](tree-search.md#independent-optimisation-and-acceptance).

## Species splits

Use `crpx_species_split_project()` for one bipartition and `crpx_species_splits_project()` for a [splitset](distances.md#choosing-a-distance). Supply one species index per bit position, in the order used to build the gene splitset. SIZE_MAX skips an unmapped copy. Both functions use unrooted edge splits on trees of any resolution, ignoring lengths and the storage orientation. The public result owns both sides of each row. Release it with `crpx_species_splits_free()`.

For the split A1 B C1 | A2 D E, species A occurs on both sides. CRPX_SPLIT_OMIT_SHARED gives B C | D E. CRPX_SPLIT_REJECT_SHARED discards the entire row. An unobserved species F is absent from both bitsets. Keeping both masks prevents F from entering a side by complementation. Only rows with at least two distinct species on each side survive. The first mask contains the smallest retained ID. Compare both masks when testing row equality.

```c
#include <curupixa/gene_species.h>

/* Copies in bit order A1, B, C1, A2, D, E. The species universe also includes F. */
crpx_status project_family (const crpx_splitset *gene, crpx_species_splits **out)
{
  const size_t species[] = {0, 1, 2, 0, 3, 4};
  if (crpx_splitset_taxa (gene) != 6) return CRPX_ERROR_INVALID_ARGUMENT;
  return crpx_species_splits_project (gene, species, 6, CRPX_SPLIT_OMIT_SHARED, out);
}
```

For $m$ input splits, $g$ gene tips and $s$ species, two membership bits per species and a hash index give expected $O(m(g+s))$ time. Equality checks resolve hash collisions. Retained storage scales with the unique output masks. Multiplicity counts distinct input splits with identical projections. A family may contribute incompatible partial splits. Projecting edges and scoring tagged quartet classes answer different questions.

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
