# `<curupixa/sampling.h>`
Reusable draws and tree construction, independent of biological prior models.

Include `<curupixa/sampling.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_sample_log_weights()`](#crpx_sample_log_weights), [`crpx_sample_permutation()`](#crpx_sample_permutation), [`crpx_sample_uniform()`](#crpx_sample_uniform), [`crpx_tree_from_binary_history()`](#crpx_tree_from_binary_history), [`crpx_tree_from_parents()`](#crpx_tree_from_parents), [`crpx_tree_insert_tip()`](#crpx_tree_insert_tip), [`crpx_tree_resolve_random()`](#crpx_tree_resolve_random).
### crpx_sample_log_weights
```c
crpx_status crpx_sample_log_weights (const double *weights, size_t count, crpx_uniform_function uniform, void *state,
                                     size_t *selected);
```
### crpx_sample_permutation
```c
crpx_status crpx_sample_permutation (size_t *indices, size_t count, crpx_uniform_function uniform, void *state);
```
### crpx_sample_uniform
Callback returns a finite uniform in [0,1). Each sampling operation checks it.

```c
crpx_status crpx_sample_uniform (crpx_uniform_function uniform, void *state, double *value);
```
### crpx_tree_from_binary_history
Leaves are [0,leaves), internal vertices [leaves,2*leaves-1). children has two entries per internal vertex. Every non-root vertex must occur exactly once. ages=NULL omits lengths, otherwise ages are finite and parent>=child. labels is leaf-indexed and may be NULL. Node IDs in the resulting tree are independent of these input indices. The resulting history is logically rooted, with or without ages. Call crpx_tree_unroot() if only its unrooted topology is wanted. No input pointers survive construction.

```c
crpx_status crpx_tree_from_binary_history (size_t leaves, const size_t *children, size_t root, const double *ages,
                                           const char *const *labels, crpx_tree **out);
```
### crpx_tree_from_parents
Import a parent array in O(nodes) time. Exactly one parent must be NODE_NONE; remaining entries identify input node indices. Child order follows input index. Labels and lengths are node-indexed; NULL omits them, NAN marks missing lengths. The root's optional length is its stem. Input indices need not be topologically sorted; output IDs may differ. Internal labels and unary nodes are supported. The result follows the rooted default; call crpx_tree_unroot() for an unrooted parent-array interpretation.

```c
crpx_status crpx_tree_from_parents (const crpx_node_id *parents, size_t nodes, const char *const *labels,
                                    const double *lengths, crpx_tree **out);
```
### crpx_tree_insert_tip
Insert a new labelled tip on edge child's incoming edge; child=root inserts above the biological root and requires rooted input. Non-root edge length is split by fraction measured from parent. At a root insertion stem_length supplies the new edge to the old root. The pendant length is supplied separately. Input is unchanged; output retains logical rootedness and node IDs may differ. All existing non-root lengths must be finite and nonnegative.

```c
crpx_status crpx_tree_insert_tip (const crpx_tree *tree, crpx_node_id child, double fraction, double pendant_length,
                                  double stem_length, const char *label, crpx_tree **out);
```
### crpx_tree_resolve_random
Uniformly resolve each multifurcation, preserving logical rootedness and each existing incoming length/label; inserted edges have length zero. Unary nodes are retained. Rooted inputs condition on their clades; unrooted inputs condition on their splits. Local rooted resolutions at a degree-d unrooted storage root have equal 2d-3 root multiplicity, so projection gives uniform unrooted resolutions.

```c
crpx_status crpx_tree_resolve_random (const crpx_tree *tree, crpx_uniform_function uniform, void *state,
                                      crpx_tree **out);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_SAMPLING_H
#define CURUPIXA_SAMPLING_H
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef double (*crpx_uniform_function) (void *state);
/* Callback returns a finite uniform in [0,1). Each sampling operation checks it. */
crpx_status crpx_sample_uniform (crpx_uniform_function uniform, void *state, double *value);
crpx_status crpx_sample_log_weights (const double *weights, size_t count, crpx_uniform_function uniform, void *state,
                                     size_t *selected);
crpx_status crpx_sample_permutation (size_t *indices, size_t count, crpx_uniform_function uniform, void *state);
/* Import a parent array in O(nodes) time. Exactly one parent must be NODE_NONE; remaining entries identify input node indices. Child order
   follows input index. Labels and lengths are node-indexed; NULL omits them, NAN marks missing lengths. The root's optional length is its
   stem. Input indices need not be topologically sorted; output IDs may differ. Internal labels and unary nodes are supported. The result
   follows the rooted default; call crpx_tree_unroot() for an unrooted parent-array interpretation. */
crpx_status crpx_tree_from_parents (const crpx_node_id *parents, size_t nodes, const char *const *labels,
                                    const double *lengths, crpx_tree **out);
/* Leaves are [0,leaves), internal vertices [leaves,2*leaves-1). children has two entries per internal vertex. Every non-root vertex must
   occur exactly once. ages=NULL omits lengths, otherwise ages are finite and parent>=child. labels is leaf-indexed and may be NULL. Node
   IDs in the resulting tree are independent of these input indices. The resulting history is logically rooted, with or without ages. Call
   crpx_tree_unroot() if only its unrooted topology is wanted. No input pointers survive construction. */
crpx_status crpx_tree_from_binary_history (size_t leaves, const size_t *children, size_t root, const double *ages,
                                           const char *const *labels, crpx_tree **out);
/* Uniformly resolve each multifurcation, preserving logical rootedness and each existing incoming length/label; inserted edges have length
   zero. Unary nodes are retained. Rooted inputs condition on their clades; unrooted inputs condition on their splits. Local rooted
   resolutions at a degree-d unrooted storage root have equal 2d-3 root multiplicity, so projection gives uniform unrooted resolutions. */
crpx_status crpx_tree_resolve_random (const crpx_tree *tree, crpx_uniform_function uniform, void *state,
                                      crpx_tree **out);
/* Insert a new labelled tip on edge child's incoming edge; child=root inserts above the biological root and requires rooted input. Non-root
   edge length is split by fraction measured from parent. At a root insertion stem_length supplies the new edge to the old root. The pendant
   length is supplied separately. Input is unchanged; output retains logical rootedness and node IDs may differ. All existing non-root
   lengths must be finite and nonnegative. */
crpx_status crpx_tree_insert_tip (const crpx_tree *tree, crpx_node_id child, double fraction, double pendant_length,
                                  double stem_length, const char *label, crpx_tree **out);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
