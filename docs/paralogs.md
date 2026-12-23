# Distances and paralog quartets

[Gene and species trees](gene_species.md) · Include `<curupixa/gene_species.h>` and link `curupixa::gene_species`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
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
