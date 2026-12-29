/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * General-purpose replacements for biomcmc-lib topology randomisation. */
/*! \file topology_randomise.h
   \brief Generate or rearrange tree topologies using an explicit random stream. */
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
crpx_status crpx_tree_new_random_binary (size_t leaves, const char *const *labels,
                                         crpx_tree_random_function random_word, void *state, crpx_tree **result);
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

/*! Propose a binary topology for a Metropolis–Hastings step. Both unrooted and rooted proposals
   require an active edit for application, matching logical rootedness and absent branch lengths,
   including the root stem. Incompatible rooting or supplied lengths give CRPX_ERROR_UNSUPPORTED.

   For rooted nearest-neighbour interchange (NNI), first identifies an eligible internal node and
   second one of its children. For rooted subtree pruning and regrafting (SPR), first identifies
   the pruned node and second the regraft destination. Rooted proposals ignore reference_tip.

   For an unrooted tree, choose any leaf as reference_tip and use it for both directions of a move.
   Identify each edge by its endpoint farther from that leaf. The leaf's neighbour identifies its
   own terminal edge. A degree-three storage root moves to the neighbour after editing. A degree-two
   storage root is suppressed for edge selection and reinserted on the reference tip's edge. */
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
   next workspace call. Empty neighbourhoods return OK with count=0.
   O(nodes) retained storage; enumeration is O(nodes), including topology validation. Outputs change only on success. Use one workspace per
   concurrent worker. */
crpx_status crpx_tree_proposal_list_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind,
                                                crpx_node_id reference_tip, crpx_node_id first,
                                                crpx_tree_proposal_workspace *workspace,
                                                const crpx_node_id **candidates, size_t *count);
/*! Apply the pair (first, second) within an active edit. On failure the tree and info stay unchanged.
   Commit or roll back the edit after evaluating the proposed tree. Rollback restores the exact root and child order.
   Internal labels stay attached to node IDs and may need reinterpretation after a change of topology.

   Each pair of choices has one inverse pair. log_forward and log_reverse give their log probabilities
   when choosing first uniformly and then second uniformly among its legal partners. Several pairs can
   produce the same topology. For this sampling rule, accept with probability
   min(1, target(new)/target(old) * exp(log_reverse - log_forward)). Pairing each move with its inverse
   gives detailed balance even after summing over pairs. The target must ignore child order and, for
   unrooted proposals, storage root position. Supply your own probabilities if you use another selection rule.
   See Hastings (1970), doi:10.1093/biomet/57.1.97, Green (1995), doi:10.1093/biomet/82.4.711,
   and Semple and Steel (2003), Phylogenetics. */
crpx_status crpx_tree_proposal_apply (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                                      crpx_node_id first, crpx_node_id second, crpx_tree_proposal_workspace *workspace,
                                      crpx_tree_proposal_info *info);
/*! Draw and apply a pair of IDs using bounded rejection sampling of uniform 64-bit words. An empty
   neighbourhood returns NOT_FOUND before consuming a word or changing the tree. */
crpx_status crpx_tree_proposal_apply_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind,
                                             crpx_node_id reference_tip, crpx_tree_random_function random_word,
                                             void *state, crpx_tree_proposal_workspace *workspace,
                                             crpx_tree_proposal_info *info);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_random_binary (size_t leaves, const char *const *labels, crpx_tree_random_function random_word,
                                     void *state, crpx_tree **result);
crpx_status crpx_tree_proposal_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind,
                                           crpx_node_id reference_tip, crpx_node_id first,
                                           crpx_tree_proposal_workspace *workspace, const crpx_node_id **candidates,
                                           size_t *count);
crpx_status crpx_tree_proposal_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                                       crpx_tree_random_function random_word, void *state,
                                       crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_info *info);

#ifdef __cplusplus
}
#endif
#endif
