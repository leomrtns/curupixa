# `<curupixa/topology_randomise.h>`
Generate or rearrange tree topologies using an explicit random stream.

Include `<curupixa/topology_randomise.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
| [`tree_edit.h`](tree_edit.md) | Included automatically. |
## Public functions
[`crpx_tree_nni()`](#crpx_tree_nni), [`crpx_tree_proposal_apply()`](#crpx_tree_proposal_apply), [`crpx_tree_proposal_candidates()`](#crpx_tree_proposal_candidates), [`crpx_tree_proposal_random()`](#crpx_tree_proposal_random), [`crpx_tree_proposal_workspace_free()`](#crpx_tree_proposal_workspace_free), [`crpx_tree_proposal_workspace_new()`](#crpx_tree_proposal_workspace_new), [`crpx_tree_proposal_workspace_storage_size()`](#crpx_tree_proposal_workspace_storage_size), [`crpx_tree_random_binary()`](#crpx_tree_random_binary), [`crpx_tree_random_nni()`](#crpx_tree_random_nni), [`crpx_tree_random_spr()`](#crpx_tree_random_spr).
### crpx_tree_nni
Storage-local binary NNI exchanges the selected child (0=first, 1=second) with its parent's other child. The selected node and its parent must both have exactly two children. This explicit local exchange preserves logical rootedness; default random moves select their kernel from that flag.

```c
crpx_status crpx_tree_nni (crpx_tree *tree, crpx_node_id node, unsigned child_choice);
```
### crpx_tree_proposal_apply
Apply one eligible representation through an active tree-edit transaction. On failure neither tree nor info changes. The caller commits or rolls back the edit; its record supplies conservative dirty nodes and exact undo. log_forward/log_reverse are log probabilities of the selected auxiliary representation: choose first uniformly, then second uniformly. They are NOT marginal probabilities of the resulting topology, since descriptions can coincide. The reported inverse gives a bijection on unordered node-labelled topologies and their representations. Consequently acceptance proportional to target(new)/target(old)*exp(log_reverse-log_forward) satisfies detailed balance after summing representations, without counting coincident neighbours. Child order is ancillary; an unrooted target must also ignore the stored root position. Root-dependent models should use rooted kernels. Rollback restores the exact root and ordering as well. Labels remain attached to stable node IDs. Internal labels must be reassessed after rearrangement. References: Hastings (1970), doi:10.1093/biomet/57.1.97; Green (1995), doi:10.1093/biomet/82.4.711; Semple and Steel (2003), Phylogenetics.

```c
crpx_status crpx_tree_proposal_apply (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                      crpx_node_id first, crpx_node_id second, crpx_tree_proposal_workspace *workspace,
                                      crpx_tree_proposal_info *info);
```
### crpx_tree_proposal_candidates
Enumerate eligible first IDs when first=CRPX_NODE_NONE, otherwise its legal second IDs. The borrowed, ascending-ID array lasts until the next workspace call. Rooted proposals ignore anchor; unrooted proposals require a leaf ID. Empty neighbourhoods return OK with count=0. O(nodes) retained storage; enumeration is O(nodes), including topology validation. Outputs change only on success. Use one workspace per concurrent worker.

```c
crpx_status crpx_tree_proposal_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                           crpx_node_id first, crpx_tree_proposal_workspace *workspace,
                                           const crpx_node_id **candidates, size_t *count);
```
### crpx_tree_proposal_random
Draw and apply one representation with an explicit uniform-word stream. Uses bounded rejection draws for first and second. An empty neighbourhood returns NOT_FOUND before consuming a word or changing the tree.

```c
crpx_status crpx_tree_proposal_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                       crpx_tree_random_function random_word, void *state,
                                       crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_info *info);
```
### crpx_tree_proposal_workspace_free
```c
void crpx_tree_proposal_workspace_free (crpx_tree_proposal_workspace *workspace);
```
### crpx_tree_proposal_workspace_new
```c
crpx_status crpx_tree_proposal_workspace_new (crpx_tree_proposal_workspace **out);
```
### crpx_tree_proposal_workspace_storage_size
```c
size_t crpx_tree_proposal_workspace_storage_size (const crpx_tree_proposal_workspace *workspace);
```
### crpx_tree_random_binary
Randomly coalesce pairs of active lineages. Uniform pair choices give unequal probabilities to labelled rooted trees. Leaves receive supplied labels or zero-based decimal names. The result is logically rooted; use crpx_tree_unroot() to discard that interpretation. Branch lengths remain absent. Construction costs O(leaves).

```c
crpx_status crpx_tree_random_binary (size_t leaves, const char *const *labels, crpx_tree_random_function random_word,
                                     void *state, crpx_tree **result);
```
### crpx_tree_random_nni
Logical rootedness selects the proposal law. Rooted input uses eligible node/sister NNI; unrooted input uses the edge kernel below. The unrooted convenience path requires topology-only input and returns UNSUPPORTED for supplied branch lengths.

```c
crpx_status crpx_tree_random_nni (crpx_tree *tree, crpx_tree_random_function random_word, void *state);
```
### crpx_tree_random_spr
Uniformly choose an eligible prune node, then a legal regraft edge for that prune. This proposal is not uniform over all distinct SPR neighbours on rooted inputs. Unrooted inputs dispatch to the topology-only edge kernel and require absent lengths; graft_fraction then has no branch-length effect. The rooted branch-length policy is crpx_tree_spr's explicit graft_fraction policy. Selection costs O(nodes) time and memory.

```c
crpx_status crpx_tree_random_spr (crpx_tree *tree, double graft_fraction, crpx_tree_random_function random_word,
                                  void *state);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CRPX_TOPOLOGY_RANDOMISE_H
#define CRPX_TOPOLOGY_RANDOMISE_H
#include "tree.h"
#include "tree_edit.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The caller owns the generator/state, so MPI ranks and threads select their own streams. The callback must supply uniform 64-bit words;
   bounded draws use rejection sampling. */
typedef uint64_t (*crpx_tree_random_function) (void *state);
/* Randomly coalesce pairs of active lineages. Uniform pair choices give unequal probabilities to labelled rooted trees. Leaves receive
   supplied labels or zero-based decimal names. The result is logically rooted; use crpx_tree_unroot() to discard that interpretation.
   Branch lengths remain absent. Construction costs O(leaves). */
crpx_status crpx_tree_random_binary (size_t leaves, const char *const *labels, crpx_tree_random_function random_word,
                                     void *state, crpx_tree **result);
/* Storage-local binary NNI exchanges the selected child (0=first, 1=second) with its parent's other child. The selected node and its parent
   must both have exactly two children. This explicit local exchange preserves logical rootedness; default random moves select their kernel
   from that flag. */
crpx_status crpx_tree_nni (crpx_tree *tree, crpx_node_id node, unsigned child_choice);
/* Logical rootedness selects the proposal law. Rooted input uses eligible node/sister NNI; unrooted input uses the edge kernel below. The
   unrooted convenience path requires topology-only input and returns UNSUPPORTED for supplied branch lengths. */
crpx_status crpx_tree_random_nni (crpx_tree *tree, crpx_tree_random_function random_word, void *state);
/* Uniformly choose an eligible prune node, then a legal regraft edge for that prune. This proposal is not uniform over all distinct SPR
   neighbours on rooted inputs. Unrooted inputs dispatch to the topology-only edge kernel and require absent lengths; graft_fraction then
   has no branch-length effect. The rooted branch-length policy is crpx_tree_spr's explicit graft_fraction policy. Selection costs O(nodes)
   time and memory. */
crpx_status crpx_tree_random_spr (crpx_tree *tree, double graft_fraction, crpx_tree_random_function random_word,
                                  void *state);

/*! Topology-only Metropolis proposals. These additive interfaces require absent branch lengths (including the root stem); the older random_*
   interfaces and their rooted sampling laws are unchanged. A kernel whose rootedness differs from the tree flag returns UNSUPPORTED. Rooted
   NNI first IDs are eligible internal nodes and second IDs are their two children. Rooted SPR uses prune/regraft IDs. Unrooted first/second
   IDs denote edges by their endpoint farther from anchor; the anchor's neighbour denotes the anchor's pendant edge. A degree-three root may
   be anywhere; edits orient the result at the anchor's neighbour. An artificial binary root is also supported anywhere; it is suppressed
   for edge selection and reinserted on the anchor edge after editing. */
typedef enum {
  CRPX_TREE_PROPOSAL_ROOTED_SPR,
  CRPX_TREE_PROPOSAL_ROOTED_NNI,
  CRPX_TREE_PROPOSAL_UNROOTED_SPR,
  CRPX_TREE_PROPOSAL_UNROOTED_NNI
} crpx_tree_proposal_kind;
typedef struct crpx_tree_proposal_workspace crpx_tree_proposal_workspace;
typedef struct {
  crpx_node_id first, second, inverse_first, inverse_second;
  size_t source_count, target_count, reverse_source_count, reverse_target_count;
  double log_forward, log_reverse;
} crpx_tree_proposal_info;
crpx_status crpx_tree_proposal_workspace_new (crpx_tree_proposal_workspace **out);
void crpx_tree_proposal_workspace_free (crpx_tree_proposal_workspace *workspace);
size_t crpx_tree_proposal_workspace_storage_size (const crpx_tree_proposal_workspace *workspace);
/*! Enumerate eligible first IDs when first=CRPX_NODE_NONE, otherwise its legal second IDs. The borrowed, ascending-ID array lasts until the
   next workspace call. Rooted proposals ignore anchor; unrooted proposals require a leaf ID. Empty neighbourhoods return OK with count=0.
   O(nodes) retained storage; enumeration is O(nodes), including topology validation. Outputs change only on success. Use one workspace per
   concurrent worker. */
crpx_status crpx_tree_proposal_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                           crpx_node_id first, crpx_tree_proposal_workspace *workspace,
                                           const crpx_node_id **candidates, size_t *count);
/*! Apply one eligible representation through an active tree-edit transaction. On failure neither tree nor info changes. The caller commits
   or rolls back the edit; its record supplies conservative dirty nodes and exact undo. log_forward/log_reverse are log probabilities of the
   selected auxiliary representation: choose first uniformly, then second uniformly. They are NOT marginal probabilities of the resulting
   topology, since descriptions can coincide. The reported inverse gives a bijection on unordered node-labelled topologies and their
   representations. Consequently acceptance proportional to target(new)/target(old)*exp(log_reverse-log_forward) satisfies detailed balance
   after summing representations, without counting coincident neighbours. Child order is ancillary; an unrooted target must also ignore the
   stored root position. Root-dependent models should use rooted kernels. Rollback restores the exact root and ordering as well. Labels
   remain attached to stable node IDs. Internal labels must be reassessed after rearrangement. References: Hastings (1970),
   doi:10.1093/biomet/57.1.97; Green (1995), doi:10.1093/biomet/82.4.711; Semple and Steel (2003), Phylogenetics. */
crpx_status crpx_tree_proposal_apply (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                      crpx_node_id first, crpx_node_id second, crpx_tree_proposal_workspace *workspace,
                                      crpx_tree_proposal_info *info);
/*! Draw and apply one representation with an explicit uniform-word stream. Uses bounded rejection draws for first and second. An empty
   neighbourhood returns NOT_FOUND before consuming a word or changing the tree. */
crpx_status crpx_tree_proposal_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id anchor,
                                       crpx_tree_random_function random_word, void *state,
                                       crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_info *info);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
