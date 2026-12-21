# `<curupixa/gene_species_distances.h>`
Prepare mapped tree comparisons, then call the shared split, dSPR and tanglegram calculations.

Include `<curupixa/gene_species_distances.h>` and link `curupixa::gene_species`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species_distances.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [comparison and inference](../comparison-and-inference.md), [cladistic distances](../cladistic-distances.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`spr_distance.h`](spr_distance.md) | Included automatically. |
| [`tanglegram.h`](tanglegram.md) | Included automatically. |
| [`tree_comparison.h`](tree_comparison.md) | Included automatically. |
## Public functions
[`crpx_gene_species_comparison_free()`](#crpx_gene_species_comparison_free), [`crpx_gene_species_comparison_new()`](#crpx_gene_species_comparison_new), [`crpx_gene_species_split_distances()`](#crpx_gene_species_split_distances), [`crpx_gene_species_splitsets()`](#crpx_gene_species_splitsets), [`crpx_gene_species_spr_distance()`](#crpx_gene_species_spr_distance), [`crpx_gene_species_tanglegram_new()`](#crpx_gene_species_tanglegram_new).
### crpx_gene_species_comparison_free
```c
void crpx_gene_species_comparison_free (crpx_gene_species_comparison *comparison);
```
### crpx_gene_species_comparison_new
Prepare explicit gene-copy coordinates for both trees. Multiple copies expand a species leaf into a zero-length polytomy; its original incoming edge remains. Every gene copy contributes; absent species are reported rather than inferred to have a gene state. No intersection of gene-copy labels is performed. Reuse the lower-level comparison functions on result->gene/result->species. Their raw counts and length scales provide denominators; the coverage fields distinguish limited taxon information from genuine agreement. KC here measures the defined copy expansion, not the ASTRAL-Pro paralogy-aware objective.

```c
crpx_status crpx_gene_species_comparison_new (const crpx_tree *gene, const crpx_tree *species,
                                              const crpx_node_id *mapping, bool rooted, bool with_lengths,
                                              crpx_gene_species_comparison **out);
```
### crpx_gene_species_split_distances
```c
crpx_status crpx_gene_species_split_distances (const crpx_tree *gene, const crpx_tree *species,
                                               const crpx_node_id *mapping, size_t *rf, uint64_t *assignment_cost);
```
### crpx_gene_species_splitsets
Prepare comparable splitsets once. Bit order follows gene leaf node IDs. Mapping is indexed by gene node; each gene leaf identifies a species leaf. Several copies may identify the same species. Unrepresented species add no bits. The results own their data and retain no input pointers. Use the ordinary splitset comparison/SPR functions repeatedly without remapping either tree. Rebuild the affected splitset after a topology or mapping change.

```c
crpx_status crpx_gene_species_splitsets (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *mapping,
                                         crpx_splitset **gene_splits, crpx_splitset **species_splits);
```
### crpx_gene_species_spr_distance
```c
crpx_status crpx_gene_species_spr_distance (const crpx_tree *gene, const crpx_tree *species,
                                            const crpx_node_id *mapping, crpx_spr_workspace *workspace,
                                            crpx_spr_result *result);
```
### crpx_gene_species_tanglegram_new
Prepare one link per gene tip to its mapped species tip. Species without copies remain unlinked. Calls the general unequal-size tanglegram kernel.

```c
crpx_status crpx_gene_species_tanglegram_new (const crpx_tree *gene, const crpx_tree *species,
                                              const crpx_node_id *mapping, crpx_tanglegram_workspace **result);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_GENE_SPECIES_DISTANCES_H
#define CURUPIXA_GENE_SPECIES_DISTANCES_H
#include "spr_distance.h"
#include "tanglegram.h"
#include "tree_comparison.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Prepare comparable splitsets once. Bit order follows gene leaf node IDs. Mapping is indexed by gene node; each gene leaf identifies a
   species leaf. Several copies may identify the same species. Unrepresented species add no bits. The results own their data and retain no
   input pointers. Use the ordinary splitset comparison/SPR functions repeatedly without remapping either tree. Rebuild the affected
   splitset after a topology or mapping change. */
crpx_status crpx_gene_species_splitsets (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *mapping,
                                         crpx_splitset **gene_splits, crpx_splitset **species_splits);
crpx_status crpx_gene_species_split_distances (const crpx_tree *gene, const crpx_tree *species,
                                               const crpx_node_id *mapping, size_t *rf, uint64_t *assignment_cost);
crpx_status crpx_gene_species_spr_distance (const crpx_tree *gene, const crpx_tree *species,
                                            const crpx_node_id *mapping, crpx_spr_workspace *workspace,
                                            crpx_spr_result *result);
/* Prepare one link per gene tip to its mapped species tip. Species without copies remain unlinked. Calls the general unequal-size
   tanglegram kernel. */
crpx_status crpx_gene_species_tanglegram_new (const crpx_tree *gene, const crpx_tree *species,
                                              const crpx_node_id *mapping, crpx_tanglegram_workspace **result);
typedef struct {
  crpx_tree_comparison *gene, *species;
  size_t gene_copies, represented_species, total_species;
} crpx_gene_species_comparison;
/* Prepare explicit gene-copy coordinates for both trees. Multiple copies expand a species leaf into a zero-length polytomy; its original
   incoming edge remains. Every gene copy contributes; absent species are reported rather than inferred to have a gene state. No
   intersection of gene-copy labels is performed. Reuse the lower-level comparison functions on result->gene/result->species. Their raw
   counts and length scales provide denominators; the coverage fields distinguish limited taxon information from genuine agreement. KC here
   measures the defined copy expansion, not the ASTRAL-Pro paralogy-aware objective. */
crpx_status crpx_gene_species_comparison_new (const crpx_tree *gene, const crpx_tree *species,
                                              const crpx_node_id *mapping, bool rooted, bool with_lengths,
                                              crpx_gene_species_comparison **out);
void crpx_gene_species_comparison_free (crpx_gene_species_comparison *comparison);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
