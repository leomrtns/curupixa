# `<curupixa/reconciliation_roots.h>`
Score alternative gene roots and extract their mappings using reusable directional messages.

Include `<curupixa/reconciliation_roots.h>` and link `curupixa::gene_species`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconciliation_roots.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [comparison and inference](../comparison-and-inference.md), [cladistic distances](../cladistic-distances.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`ancestry_index.h`](ancestry_index.md) | Included automatically. |
## Public functions
[`crpx_reconcile_all_roots()`](#crpx_reconcile_all_roots), [`crpx_reconcile_all_roots_into()`](#crpx_reconcile_all_roots_into), [`crpx_reconciliation_root_mapping()`](#crpx_reconciliation_root_mapping), [`crpx_reconciliation_workspace_clear()`](#crpx_reconciliation_workspace_clear), [`crpx_reconciliation_workspace_free()`](#crpx_reconciliation_workspace_free), [`crpx_reconciliation_workspace_new()`](#crpx_reconciliation_workspace_new), [`crpx_reconciliation_workspace_storage_size()`](#crpx_reconciliation_workspace_storage_size), [`crpx_root_reconciliations_free()`](#crpx_root_reconciliations_free), [`crpx_root_reconciliations_minima()`](#crpx_root_reconciliations_minima), [`crpx_root_reconciliations_scores()`](#crpx_root_reconciliations_scores).
### crpx_reconcile_all_roots
Score every edge-rooting of a strictly binary gene tree against a binary species snapshot, using two directional passes. The artificial binary gene root is suppressed; its two children identify the single bridged edge. Branch lengths and labels are ignored, and neither tree nor index is modified or retained. Explicit map has gene_nodes entries; only leaf entries are read. ALL_SPECIES counts losses on the full species tree, within the family's MRCA. REPRESENTED_SPECIES suppresses unrepresented side branches (legacy convention). Extra lineages always use the represented species tree and the legacy identity losses_represented-2*duplications+2*(gene_leaves-distinct_species). Each objective has its own minimum: do not combine minima into a fictitious single rooting. Array order is deterministic by endpoint IDs. A one-tip gene has one degenerate candidate with both endpoints NONE and zero scores. O(species_nodes + gene_nodes*log(species_nodes)) work; O(species_nodes+gene_nodes) extra memory, in addition to the reusable ancestry index.

```c
crpx_status crpx_reconcile_all_roots (const crpx_tree *gene, const crpx_ancestry_index *species,
                                      const crpx_node_id *gene_to_species, crpx_reconciliation_scope scope,
                                      crpx_root_reconciliations **out);
```
### crpx_reconcile_all_roots_into
Workspace-owned view: invalidated by the next evaluation, clear or free. Do not free the view. Failure sets result=NULL and invalidates the old view.

```c
crpx_status crpx_reconcile_all_roots_into (const crpx_tree *gene, const crpx_ancestry_index *species,
                                           const crpx_node_id *gene_to_species, crpx_reconciliation_scope scope,
                                           crpx_reconciliation_workspace *workspace,
                                           const crpx_root_reconciliations **result);
```
### crpx_reconciliation_root_mapping
Extract the node mapping for a scored edge without changing the gene tree. The original artificial root ID denotes the new virtual root; other IDs retain their identity. A one-tip gene uses first=second=NONE. No allocation is required. Output has gene_node_count entries; errors leave it unchanged.

```c
crpx_status crpx_reconciliation_root_mapping (crpx_reconciliation_workspace *workspace, crpx_node_id first,
                                              crpx_node_id second, crpx_node_id *mapping, size_t capacity);
```
### crpx_reconciliation_workspace_clear
```c
void crpx_reconciliation_workspace_clear (crpx_reconciliation_workspace *workspace);
```
### crpx_reconciliation_workspace_free
```c
void crpx_reconciliation_workspace_free (crpx_reconciliation_workspace *workspace);
```
### crpx_reconciliation_workspace_new
One mutable workspace per worker. No tree or species-index pointers survive a call. Scratch arrays and scores retain capacity until clear/free. Structural tree validation still allocates temporary memory internally.

```c
crpx_status crpx_reconciliation_workspace_new (crpx_reconciliation_workspace **result);
```
### crpx_reconciliation_workspace_storage_size
```c
size_t crpx_reconciliation_workspace_storage_size (const crpx_reconciliation_workspace *workspace);
```
### crpx_root_reconciliations_free
```c
void crpx_root_reconciliations_free (crpx_root_reconciliations *result);
```
### crpx_root_reconciliations_minima
Indices into scores(), with first encountered tie.

```c
crpx_status crpx_root_reconciliations_minima (const crpx_root_reconciliations *result, size_t *duplications,
                                              size_t *losses, size_t *extra_lineages);
```
### crpx_root_reconciliations_scores
```c
const crpx_root_reconciliation_score *crpx_root_reconciliations_scores (const crpx_root_reconciliations *result,
                                                                        size_t *count);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_RECONCILIATION_ROOTS_H
#define CURUPIXA_RECONCILIATION_ROOTS_H
#include "ancestry_index.h"
/* The gene tree may be logically unrooted or rooted; a rooted gene input emits a warning because all edge roots are evaluated. The species ancestry snapshot must be logically rooted. Root examination never changes either input. */
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { CRPX_RECONCILE_ALL_SPECIES, CRPX_RECONCILE_REPRESENTED_SPECIES } crpx_reconciliation_scope;
typedef struct {
  crpx_node_id first, second; /* endpoints of an unrooted gene edge, original IDs */
  uint64_t duplications, losses, extra_lineages;
} crpx_root_reconciliation_score;
typedef struct crpx_root_reconciliations {
  size_t count;
  crpx_root_reconciliation_score *scores;
} crpx_root_reconciliations;
typedef struct crpx_reconciliation_workspace crpx_reconciliation_workspace;

/* One mutable workspace per worker. No tree or species-index pointers survive a call. Scratch arrays and scores retain capacity until
   clear/free. Structural tree validation still allocates temporary memory internally. */
crpx_status crpx_reconciliation_workspace_new (crpx_reconciliation_workspace **result);
void crpx_reconciliation_workspace_free (crpx_reconciliation_workspace *workspace);
void crpx_reconciliation_workspace_clear (crpx_reconciliation_workspace *workspace);
size_t crpx_reconciliation_workspace_storage_size (const crpx_reconciliation_workspace *workspace);
/* Workspace-owned view: invalidated by the next evaluation, clear or free. Do not free the view. Failure sets result=NULL and invalidates
   the old view. */
crpx_status crpx_reconcile_all_roots_into (const crpx_tree *gene, const crpx_ancestry_index *species,
                                           const crpx_node_id *gene_to_species, crpx_reconciliation_scope scope,
                                           crpx_reconciliation_workspace *workspace,
                                           const crpx_root_reconciliations **result);
/* Extract the node mapping for a scored edge without changing the gene tree. The original artificial root ID denotes the new virtual root;
   other IDs retain their identity. A one-tip gene uses first=second=NONE. No allocation is required. Output has gene_node_count entries;
   errors leave it unchanged. */
crpx_status crpx_reconciliation_root_mapping (crpx_reconciliation_workspace *workspace, crpx_node_id first,
                                              crpx_node_id second, crpx_node_id *mapping, size_t capacity);
/* Score every edge-rooting of a strictly binary gene tree against a binary species snapshot, using two directional passes. The artificial
   binary gene root is suppressed; its two children identify the single bridged edge. Branch lengths and labels are ignored, and neither
   tree nor index is modified or retained. Explicit map has gene_nodes entries; only leaf entries are read. ALL_SPECIES counts losses on the
   full species tree, within the family's MRCA. REPRESENTED_SPECIES suppresses unrepresented side branches (legacy convention). Extra
   lineages always use the represented species tree and the legacy identity
   losses_represented-2*duplications+2*(gene_leaves-distinct_species). Each objective has its own minimum: do not combine minima into a
   fictitious single rooting. Array order is deterministic by endpoint IDs. A one-tip gene has one degenerate candidate with both endpoints
   NONE and zero scores. O(species_nodes + gene_nodes*log(species_nodes)) work; O(species_nodes+gene_nodes) extra memory, in addition to the
   reusable ancestry index. */
crpx_status crpx_reconcile_all_roots (const crpx_tree *gene, const crpx_ancestry_index *species,
                                      const crpx_node_id *gene_to_species, crpx_reconciliation_scope scope,
                                      crpx_root_reconciliations **out);
void crpx_root_reconciliations_free (crpx_root_reconciliations *result);
const crpx_root_reconciliation_score *crpx_root_reconciliations_scores (const crpx_root_reconciliations *result,
                                                                        size_t *count);
/* Indices into scores(), with first encountered tie. */
crpx_status crpx_root_reconciliations_minima (const crpx_root_reconciliations *result, size_t *duplications,
                                              size_t *losses, size_t *extra_lineages);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
