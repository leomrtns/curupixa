# `<curupixa/reconciliation.h>`
Map a fixed rooted gene tree onto a rooted species tree and count duplications, losses and extra lineages.

Include `<curupixa/reconciliation.h>` and link `curupixa::gene_species`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [comparison and inference](../comparison-and-inference.md), [cladistic distances](../cladistic-distances.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_reconcile_lca()`](#crpx_reconcile_lca), [`crpx_reconciliation_duplication_nodes()`](#crpx_reconciliation_duplication_nodes), [`crpx_reconciliation_duplications()`](#crpx_reconciliation_duplications), [`crpx_reconciliation_extra_lineages()`](#crpx_reconciliation_extra_lineages), [`crpx_reconciliation_free()`](#crpx_reconciliation_free), [`crpx_reconciliation_gene_nodes()`](#crpx_reconciliation_gene_nodes), [`crpx_reconciliation_losses()`](#crpx_reconciliation_losses), [`crpx_reconciliation_mapping()`](#crpx_reconciliation_mapping), [`crpx_reconciliation_node_losses()`](#crpx_reconciliation_node_losses), [`crpx_reconciliation_species_lineages()`](#crpx_reconciliation_species_lineages).
### crpx_reconcile_lca
Rooted, strictly bifurcating LCA reconciliation. gene_to_species has one entry per gene node; only gene leaf entries are used and must identify species leaves. Multiple gene copies may map to the same species. The result owns arrays of node IDs/counts and retains no tree pointers. Inputs remain unchanged. Losses count missing descendants below the mapped gene root (the represented family's MRCA); species outside this subtree contribute no losses. This does not optimise over possible gene roots. Extra lineages sum max(crossings-1,0) on species edges using the LCA mapping, excluding the species root stem.

```c
crpx_status crpx_reconcile_lca (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *gene_to_species,
                                crpx_reconciliation **out);
```
### crpx_reconciliation_duplication_nodes
```c
const uint8_t *crpx_reconciliation_duplication_nodes (const crpx_reconciliation *result);
```
### crpx_reconciliation_duplications
```c
uint64_t crpx_reconciliation_duplications (const crpx_reconciliation *result);
```
### crpx_reconciliation_extra_lineages
```c
uint64_t crpx_reconciliation_extra_lineages (const crpx_reconciliation *result);
```
### crpx_reconciliation_free
```c
void crpx_reconciliation_free (crpx_reconciliation *result);
```
### crpx_reconciliation_gene_nodes
```c
size_t crpx_reconciliation_gene_nodes (const crpx_reconciliation *result);
```
### crpx_reconciliation_losses
```c
uint64_t crpx_reconciliation_losses (const crpx_reconciliation *result);
```
### crpx_reconciliation_mapping
```c
const crpx_node_id *crpx_reconciliation_mapping (const crpx_reconciliation *result);
```
### crpx_reconciliation_node_losses
```c
const uint64_t *crpx_reconciliation_node_losses (const crpx_reconciliation *result);
```
### crpx_reconciliation_species_lineages
```c
const uint64_t *crpx_reconciliation_species_lineages (const crpx_reconciliation *result, size_t *nodes);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_RECONCILIATION_H
#define CURUPIXA_RECONCILIATION_H
#include "tree.h"
/* Fixed-root reconciliation requires both trees to be logically rooted; unrooted input returns UNSUPPORTED with an error diagnostic. Use reconciliation_roots.h for efficient alternative gene-root scores against a rooted species tree. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_reconciliation crpx_reconciliation;
/* Rooted, strictly bifurcating LCA reconciliation. gene_to_species has one entry per gene node; only gene leaf entries are used and must
   identify species leaves. Multiple gene copies may map to the same species. The result owns arrays of node IDs/counts and retains no tree
   pointers. Inputs remain unchanged. Losses count missing descendants below the mapped gene root (the represented family's MRCA); species
   outside this subtree contribute no losses. This does not optimise over possible gene roots. Extra lineages sum max(crossings-1,0) on
   species edges using the LCA mapping, excluding the species root stem. */
crpx_status crpx_reconcile_lca (const crpx_tree *gene, const crpx_tree *species, const crpx_node_id *gene_to_species,
                                crpx_reconciliation **out);
void crpx_reconciliation_free (crpx_reconciliation *result);
uint64_t crpx_reconciliation_duplications (const crpx_reconciliation *result);
uint64_t crpx_reconciliation_losses (const crpx_reconciliation *result);
uint64_t crpx_reconciliation_extra_lineages (const crpx_reconciliation *result);
size_t crpx_reconciliation_gene_nodes (const crpx_reconciliation *result);
const crpx_node_id *crpx_reconciliation_mapping (const crpx_reconciliation *result);
const uint8_t *crpx_reconciliation_duplication_nodes (const crpx_reconciliation *result);
const uint64_t *crpx_reconciliation_node_losses (const crpx_reconciliation *result);
const uint64_t *crpx_reconciliation_species_lineages (const crpx_reconciliation *result, size_t *nodes);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
