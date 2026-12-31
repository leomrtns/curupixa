/* Derived from guenomu/genefam-dist topology_splitset (Leonardo de Oliveira Martins, 2009).
 * Copyright (C) 2009-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file spr_distance.h
   \brief Calculate the historical greedy dSPR approximation from ordinary or previously prepared splitsets. */
#ifndef CURUPIXA_SPR_DISTANCE_H
#define CURUPIXA_SPR_DISTANCE_H
#include "execution.h"
#include "splitset_distances.h"
/* Tree/splitset adapters compare canonical unrooted splits, independently of the biological rootedness flag. Packed interfaces have no tree/root metadata. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_spr_workspace crpx_spr_workspace;
typedef struct {
  size_t rf, spr, spr_extra;
  uint64_t hdist;         /**< Assignment before common-cherry collapse, on all original taxa. */
  uint64_t reduced_hdist; /**< First assignment after cherry collapse, a pruning diagnostic. */
} crpx_spr_result;
/* Optional worker-owned scratch: construction allocates no split/assignment arrays. Capacity is reused until clear/free. No borrowed input
   pointers survive a call. */
crpx_status crpx_spr_workspace_new (crpx_spr_workspace **out);
void crpx_spr_workspace_free (crpx_spr_workspace *workspace);
void crpx_spr_workspace_clear (crpx_spr_workspace *workspace);
size_t crpx_spr_workspace_storage_size (const crpx_spr_workspace *workspace);
/* Recording is disabled by default. Enabling it lazily allocates O(taxa) storage on the next comparison; disabling releases that storage.
   Clearing a workspace releases storage but preserves the setting. */
void crpx_spr_workspace_set_record_pruned_taxa (crpx_spr_workspace *workspace, bool record_pruned_taxa);
/* Number of rounds that removed taxa in the most recent comparison. Zero after failure, clear or a setting change, or while recording is
   disabled. */
size_t crpx_spr_workspace_prune_count (const crpx_spr_workspace *workspace);
/* Borrow original taxon indices for a zero-based pruning round, including all descendants of collapsed groups. Each index occurs at most
   once per trace. Indices use the input splitset bit order or the first tree's leaf-node order. The result lasts until the next comparison,
   clear, setting change or free. An unavailable round returns NULL and sets *count to zero when supplied. */
const size_t *crpx_spr_workspace_pruned_taxa (const crpx_spr_workspace *workspace, size_t round, size_t *count);
/* Historical greedy dSPR heuristic, NOT exact SPR or a guaranteed bound/metric. rf is exact unrooted split symmetric difference.
   hdist/reduced_hdist use the historical zero dummy-edge assignment penalty; crpx_splitset_compare() instead uses a positive unmatched
   penalty. spr_extra is the separate crossing-prune diagnostic, not silently added to spr. Polytomies/mapped multi-copy species trees
   follow split compatibility: exhaustion of either splitset stops pruning. Tie choices are deterministic for a fixed taxon bit order;
   heuristics can vary with taxon order and direction. Inputs remain unchanged, result only on success. Workspace O((a+b)*ceil(taxa/64) +
   max(a,b)^2), not all- pairs bitset storage. */
crpx_status crpx_splitset_spr_distance (const crpx_splitset *a, const crpx_splitset *b, crpx_spr_workspace *workspace,
                                        crpx_spr_result *result);
/* Same unique leaf labels, independent of their node order. */
crpx_status crpx_tree_spr_distance (const crpx_tree *a, const crpx_tree *b, crpx_spr_workspace *workspace,
                                    crpx_spr_result *result);

/* Compare reference against each trees[i] in the reference leaf order. Prepare its unrooted
   splits and unique label index once. Supply slots >= crpx_batch_workers(count, options) distinct,
   non-null workspaces for exclusive use until return. Batch scoring invalidates pruning traces
   and preserves the recording setting for subsequent scalar calls. results[count] and optional
   statuses[count] follow input order. Failed items leave their result unchanged. See crpx_batch_run(). */
crpx_status crpx_tree_spr_distance_batch (const crpx_tree *reference, const crpx_tree *const *trees, size_t count,
                                          crpx_spr_workspace *const *workspaces, size_t slots,
                                          crpx_spr_result *results, const crpx_execution_options *options,
                                          crpx_status *statuses);

typedef enum {
  CRPX_SPR_COMPARE_RF,
  CRPX_SPR_COMPARE_HDIST,
  CRPX_SPR_COMPARE_DSPR,
  CRPX_SPR_COMPARE_DSPR_BIOMC2
} crpx_spr_measure;
/* Compare packed split rows with identical taxon bit order. Each row contains ceil(taxa/64) words, with bit i at i%64 in word i/64. The
   workspace copies the rows, masks padding, and removes trivial and duplicate splits. RF is always returned. Only the selected distance and
   its dSPR diagnostics, when applicable, are computed. Hdist uses historical zero-cost padding. CRPX_SPR_COMPARE_DSPR_BIOMC2 explicitly
   uses the biomc2 sampler's original cherry collapse order, split restriction and Jonker–Volgenant assignment. A compatibility round that
   removes no taxa still counts toward its dSPR. CRPX_SPR_COMPARE_DSPR uses the same policy as the tree and splitset adapters. For dSPR,
   return max_spr+1 if the limit is exceeded, without recording the excess pruning round. Use SIZE_MAX for no cutoff. The trace, if enabled,
   uses the input bit indices. The result is unchanged on failure. */
crpx_status crpx_spr_compare_packed (const uint64_t *const *a, size_t a_count, const uint64_t *const *b, size_t b_count,
                                     size_t taxa, crpx_spr_workspace *workspace, crpx_spr_measure measure,
                                     size_t max_spr, crpx_spr_result *result);
#ifdef __cplusplus
}
#endif
#endif
