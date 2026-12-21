# `<curupixa/tree_search.h>`
Search tree topologies by NNI using an objective supplied by the application.

Include `<curupixa/tree_search.h>` and link `curupixa::inference`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_search.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [tree sampling](../tree-sampling.md), [comparison and inference](../comparison-and-inference.md), [molecular clocks](../molecular-clocks.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_status()`](#crpx_status), [`crpx_tree_search_nni()`](#crpx_tree_search_nni), [`crpx_tree_search_unrooted_nni()`](#crpx_tree_search_unrooted_nni).
### crpx_status
```c
typedef crpx_status (*crpx_tree_objective) (const crpx_tree *tree, void *state, double *score);
```
### crpx_tree_search_nni
Minimise a caller-supplied finite score by steepest descent over NNI neighbours. Logical rootedness selects the rooted or unrooted kernel. Each move swaps one child of a non-root internal node with its sibling. Branch lengths remain attached to node IDs, as in swap_subtrees(). Starting tree is cloned once, never modified. Stable tip IDs preserve explicit mappings; callback state/workspaces remain caller-owned and may be reused. Callback must be deterministic for a tree and its fixed parameters, must not mutate/retain the trial tree or cache solely by its address. The final call evaluates the returned topology, so callback-owned caches describe that tree. max_moves=0 continues until no strictly improving neighbour exists; otherwise the move limit can stop before local optimality is established. This is a generic local optimiser, not the constrained dynamic programme of ASTRAL. On success result owns tree (release with crpx_tree_free); on failure result is unchanged. No file handling, random draws or internal worker threads.

```c
crpx_status crpx_tree_search_nni (const crpx_tree *start, crpx_tree_objective objective, void *state, size_t max_moves,
                                  crpx_tree_search_result *result);
```
### crpx_tree_search_unrooted_nni
Same search with NNI alternatives across the edge represented by the two root-child edges. Intended for root- invariant objectives such as unrooted RF and quartet support. A degree-three storage root is supported by inserting a computational degree-two root; existing tip IDs remain stable. Explicitly rooted input emits a warning; its copy becomes logically unrooted. No lengths are combined.

```c
crpx_status crpx_tree_search_unrooted_nni (const crpx_tree *start, crpx_tree_objective objective, void *state,
                                           size_t max_moves, crpx_tree_search_result *result);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_TREE_SEARCH_H
#define CURUPIXA_TREE_SEARCH_H
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef crpx_status (*crpx_tree_objective) (const crpx_tree *tree, void *state, double *score);
typedef struct {
  crpx_tree *tree;
  double score;
  size_t evaluations, moves;
  bool local_optimum;
} crpx_tree_search_result;
/* Minimise a caller-supplied finite score by steepest descent over NNI neighbours. Logical rootedness selects the rooted or unrooted
   kernel. Each move swaps one child of a non-root internal node with its sibling. Branch lengths remain attached to node IDs, as in
   swap_subtrees(). Starting tree is cloned once, never modified. Stable tip IDs preserve explicit mappings; callback state/workspaces
   remain caller-owned and may be reused. Callback must be deterministic for a tree and its fixed parameters, must not mutate/retain the
   trial tree or cache solely by its address. The final call evaluates the returned topology, so callback-owned caches describe that tree.
   max_moves=0 continues until no strictly improving neighbour exists; otherwise the move limit can stop before local optimality is
   established. This is a generic local optimiser, not the constrained dynamic programme of ASTRAL. On success result owns tree (release
   with crpx_tree_free); on failure result is unchanged. No file handling, random draws or internal worker threads. */
crpx_status crpx_tree_search_nni (const crpx_tree *start, crpx_tree_objective objective, void *state, size_t max_moves,
                                  crpx_tree_search_result *result);
/* Same search with NNI alternatives across the edge represented by the two root-child edges. Intended for root- invariant objectives such
   as unrooted RF and quartet support. A degree-three storage root is supported by inserting a computational degree-two root; existing tip
   IDs remain stable. Explicitly rooted input emits a warning; its copy becomes logically unrooted. No lengths are combined. */
crpx_status crpx_tree_search_unrooted_nni (const crpx_tree *start, crpx_tree_objective objective, void *state,
                                           size_t max_moves, crpx_tree_search_result *result);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
