/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file taxon_scores.h
   \brief Attribute tree disagreements to individual tips. See Taxon scores and diversity. */
#ifndef CURUPIXA_TAXON_SCORES_H
#define CURUPIXA_TAXON_SCORES_H
#include "spr_distance.h"
#include "tree_representatives.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_ROGUE_RF,         /**< Exact decrease in unrooted RF after deleting one tip. */
  CRPX_ROGUE_ASSIGNMENT, /**< Discordance attributed by one optimal matching of splits. */
  CRPX_ROGUE_DSPR,       /**< Frequency in the two directional pruning traces. */
  CRPX_ROGUE_PATH_EDGES, /**< Decrease in path norm on dropping incident pairs, keeping original edge counts. */
  CRPX_ROGUE_PATRISTIC   /**< As above, using nonnegative branch lengths and unit fallback on missing edges. */
} crpx_rogue_method;

/*! Use a worker-owned workspace. Enable tracing and leave the reverse trace available. Each taxon gets 0,
   0.5 or 1 in splitset bit order. Directional means reduce order effects, though ties can still depend on
   bit order. Topology only. See spr_distance.h for time and memory requirements. */
crpx_status crpx_splitset_spr_pruning_scores (const crpx_splitset *a, const crpx_splitset *b,
                                              crpx_spr_workspace *workspace, double *scores, size_t capacity);

/*! Average one score over draws against a fixed reference, or all unordered draw pairs without replacement
   for reference=NULL. Multiplicities count identical draws. All methods compare unrooted paths or splits
   for either logical orientation, preserving polytomies. Only PATRISTIC reads lengths. Unique matching labels
   required. Write one double per tip in ascending reference node ID (first entry if NULL), as for tanglegrams.
   Optional tips receives those IDs. Reuse each preparation, retaining only two with a fixed reference.
   Assignment and greedy dSPR may require quadratic scratch and cubic or greater work per pair. */
crpx_status crpx_tree_space_rogue_scores (const crpx_tree_space *space, const crpx_tree *reference,
                                          crpx_rogue_method method, double *scores, crpx_node_id *tips,
                                          size_t capacity);

/*! MAST only. Write the fraction of returned witnesses excluding each taxon, in result->taxon_labels order.
   complete means all maximum subsets were enumerated. For exact mandatory membership use KAST. */
crpx_status crpx_mast_exclusion_scores (const crpx_tree_representatives *result, double *scores, size_t capacity,
                                        bool *complete);
/*! Descending one-based competition ranks, e.g. 1,1,3. Write in original order. Require finite scores. */
crpx_status crpx_taxon_ranks (const double *scores, size_t count, size_t *ranks);
#ifdef __cplusplus
}
#endif
#endif
