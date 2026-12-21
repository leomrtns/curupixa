# `<curupixa/topology_distance.h>`
Calculate ancestor queries, path lengths and rooted or unrooted RF distances.

Include `<curupixa/topology_distance.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`distance_matrix.h`](distance_matrix.md) | Included automatically. |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_tree_is_ancestor()`](#crpx_tree_is_ancestor), [`crpx_tree_lca()`](#crpx_tree_lca), [`crpx_tree_node_ids_free()`](#crpx_tree_node_ids_free), [`crpx_tree_patristic_distance()`](#crpx_tree_patristic_distance), [`crpx_tree_patristic_matrix()`](#crpx_tree_patristic_matrix), [`crpx_tree_rf_distance()`](#crpx_tree_rf_distance).
### crpx_tree_is_ancestor
Ancestry includes the node itself. Queries cost O(tree height), without allocating a workspace.

```c
crpx_status crpx_tree_is_ancestor (const crpx_tree *tree, crpx_node_id ancestor, crpx_node_id node, bool *result);
```
### crpx_tree_lca
```c
crpx_status crpx_tree_lca (const crpx_tree *tree, crpx_node_id first, crpx_node_id second, crpx_node_id *result);
```
### crpx_tree_node_ids_free
```c
void crpx_tree_node_ids_free (crpx_node_id *nodes);
```
### crpx_tree_patristic_distance
The root's stem length is excluded. NaN missing_length requests an error for absent edges; a finite missing_length supplies a default. Output arguments remain unchanged on failure.

```c
crpx_status crpx_tree_patristic_distance (const crpx_tree *tree, crpx_node_id first, crpx_node_id second,
                                          double missing_length, double *result);
```
### crpx_tree_patristic_matrix
Leaves use increasing node-ID order. The output is packed symmetric storage. This calculation requires non-negative edge lengths/defaults and costs O(leaves * nodes). The optional leaf_order output must be released with crpx_tree_node_ids_free().

```c
crpx_status crpx_tree_patristic_matrix (const crpx_tree *tree, double missing_length, crpx_distance_matrix_t *result,
                                        crpx_node_id **leaf_order);
```
### crpx_tree_rf_distance
Exact Robinson-Foulds distance: count clades/splits present in exactly one tree. Leaves must have unique labels, and both trees must contain the same labels. Internal labels, child order, branch lengths, unary duplicate splits and trivial splits are ignored. rooted=true compares rooted clades; false compares unrooted bipartitions. Separate temporary bitsets cost O(nodes * ceil(leaves/64)) storage; the backbone is unchanged.

```c
crpx_status crpx_tree_rf_distance (const crpx_tree *first, const crpx_tree *second, bool rooted, size_t *result);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CRPX_TOPOLOGY_DISTANCE_H
#define CRPX_TOPOLOGY_DISTANCE_H
#include "tree.h"
#include "distance_matrix.h"

/* LCA and ancestor queries describe storage orientation and remain available on unrooted trees for path algorithms. A rooted RF request requires both trees to be explicitly logically rooted. */
#ifdef __cplusplus
extern "C" {
#endif

/* Ancestry includes the node itself. Queries cost O(tree height), without allocating a workspace. */
crpx_status crpx_tree_is_ancestor (const crpx_tree *tree, crpx_node_id ancestor, crpx_node_id node, bool *result);
crpx_status crpx_tree_lca (const crpx_tree *tree, crpx_node_id first, crpx_node_id second, crpx_node_id *result);
/* The root's stem length is excluded. NaN missing_length requests an error for absent edges; a finite missing_length supplies a default.
   Output arguments remain unchanged on failure. */
crpx_status crpx_tree_patristic_distance (const crpx_tree *tree, crpx_node_id first, crpx_node_id second,
                                          double missing_length, double *result);
/* Leaves use increasing node-ID order. The output is packed symmetric storage. This calculation requires non-negative edge lengths/defaults
   and costs O(leaves * nodes). The optional leaf_order output must be released with crpx_tree_node_ids_free(). */
crpx_status crpx_tree_patristic_matrix (const crpx_tree *tree, double missing_length, crpx_distance_matrix_t *result,
                                        crpx_node_id **leaf_order);
void crpx_tree_node_ids_free (crpx_node_id *nodes);
/* Exact Robinson-Foulds distance: count clades/splits present in exactly one tree. Leaves must have unique labels, and both trees must
   contain the same labels. Internal labels, child order, branch lengths, unary duplicate splits and trivial splits are ignored. rooted=true
   compares rooted clades; false compares unrooted bipartitions. Separate temporary bitsets cost O(nodes * ceil(leaves/64)) storage; the
   backbone is unchanged. */
crpx_status crpx_tree_rf_distance (const crpx_tree *first, const crpx_tree *second, bool rooted, size_t *result);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
