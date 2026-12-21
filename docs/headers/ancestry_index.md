# `<curupixa/ancestry_index.h>`
Prepare a tree for repeated ancestor and least-common-ancestor queries without storing an all-pairs table.

Include `<curupixa/ancestry_index.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ancestry_index.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_ancestry_index_depth()`](#crpx_ancestry_index_depth), [`crpx_ancestry_index_free()`](#crpx_ancestry_index_free), [`crpx_ancestry_index_is_binary()`](#crpx_ancestry_index_is_binary), [`crpx_ancestry_index_is_leaf()`](#crpx_ancestry_index_is_leaf), [`crpx_ancestry_index_is_rooted()`](#crpx_ancestry_index_is_rooted), [`crpx_ancestry_index_lca()`](#crpx_ancestry_index_lca), [`crpx_ancestry_index_new()`](#crpx_ancestry_index_new), [`crpx_ancestry_index_nodes()`](#crpx_ancestry_index_nodes), [`crpx_ancestry_index_parent()`](#crpx_ancestry_index_parent), [`crpx_ancestry_index_storage_size()`](#crpx_ancestry_index_storage_size).
### crpx_ancestry_index_depth
```c
uint32_t crpx_ancestry_index_depth (const crpx_ancestry_index *index, crpx_node_id node);
```
### crpx_ancestry_index_free
```c
void crpx_ancestry_index_free (crpx_ancestry_index *index);
```
### crpx_ancestry_index_is_binary
```c
bool crpx_ancestry_index_is_binary (const crpx_ancestry_index *index);
```
### crpx_ancestry_index_is_leaf
```c
bool crpx_ancestry_index_is_leaf (const crpx_ancestry_index *index, crpx_node_id node);
```
### crpx_ancestry_index_is_rooted
Logical rootedness is copied with the snapshot. LCA/depth queries refer to the storage orientation even when false.

```c
bool crpx_ancestry_index_is_rooted (const crpx_ancestry_index *index);
```
### crpx_ancestry_index_lca
This LCA is relative to the computational storage root. An unrooted snapshot does not identify biological ancestors.

```c
crpx_status crpx_ancestry_index_lca (const crpx_ancestry_index *index, crpx_node_id a, crpx_node_id b,
                                     crpx_node_id *result);
```
### crpx_ancestry_index_new
Immutable snapshot of connectivity and logical rootedness: O(nodes log nodes) indices, O(log nodes) LCA queries. No tree pointer, labels, lengths or all-pairs MRCA table is retained. IDs refer to the input snapshot. Rebuild explicitly after changing connectivity.

```c
crpx_status crpx_ancestry_index_new (const crpx_tree *tree, crpx_ancestry_index **out);
```
### crpx_ancestry_index_nodes
```c
size_t crpx_ancestry_index_nodes (const crpx_ancestry_index *index);
```
### crpx_ancestry_index_parent
```c
crpx_node_id crpx_ancestry_index_parent (const crpx_ancestry_index *index, crpx_node_id node);
```
### crpx_ancestry_index_storage_size
```c
size_t crpx_ancestry_index_storage_size (const crpx_ancestry_index *index);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_ANCESTRY_INDEX_H
#define CURUPIXA_ANCESTRY_INDEX_H
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_ancestry_index crpx_ancestry_index;
/* Immutable snapshot of connectivity and logical rootedness: O(nodes log nodes) indices, O(log nodes) LCA queries. No tree pointer, labels,
   lengths or all-pairs MRCA table is retained. IDs refer to the input snapshot. Rebuild explicitly after changing connectivity. */
crpx_status crpx_ancestry_index_new (const crpx_tree *tree, crpx_ancestry_index **out);
void crpx_ancestry_index_free (crpx_ancestry_index *index);
size_t crpx_ancestry_index_nodes (const crpx_ancestry_index *index);
size_t crpx_ancestry_index_storage_size (const crpx_ancestry_index *index);
crpx_node_id crpx_ancestry_index_parent (const crpx_ancestry_index *index, crpx_node_id node);
uint32_t crpx_ancestry_index_depth (const crpx_ancestry_index *index, crpx_node_id node);
bool crpx_ancestry_index_is_leaf (const crpx_ancestry_index *index, crpx_node_id node);
bool crpx_ancestry_index_is_binary (const crpx_ancestry_index *index);
/* Logical rootedness is copied with the snapshot. LCA/depth queries refer to the storage orientation even when false. */
bool crpx_ancestry_index_is_rooted (const crpx_ancestry_index *index);
/* This LCA is relative to the computational storage root. An unrooted snapshot does not identify biological ancestors. */
crpx_status crpx_ancestry_index_lca (const crpx_ancestry_index *index, crpx_node_id a, crpx_node_id b,
                                     crpx_node_id *result);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
