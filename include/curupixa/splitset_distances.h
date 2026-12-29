/* Reimplementation of biomcmc-lib splitset distances (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file splitset_distances.h
   \brief Extract comparable unrooted splits and calculate RF or split-assignment costs.

   Robinson and Foulds (1981), Comparison of phylogenetic trees, doi:10.1016/0025-5564(81)90043-2. Assignment costs are defined separately
   in this interface. */
#ifndef CURUPIXA_SPLITSET_DISTANCES_H
#define CURUPIXA_SPLITSET_DISTANCES_H
#include "tree.h"
#include "bipartition.h"
/* These canonical unrooted split operations accept either logical rootedness and ignore the storage-root placement. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_splitset crpx_splitset;
/* Bit i represents tip_nodes[i]. Repeated node IDs expand a species leaf into multiple gene copies. Unrepresented leaves contribute no
   bits. Extract unique unrooted nontrivial splits, including expanded multi-copy terminal groups. Taxon bit order must match between
   splitsets being compared. */
crpx_status crpx_splitset_new_from_tree (const crpx_tree *tree, const crpx_node_id *tip_nodes, size_t taxa,
                                         crpx_splitset **out);
void crpx_splitset_free (crpx_splitset *splits);
size_t crpx_splitset_taxa (const crpx_splitset *splits);
size_t crpx_splitset_count (const crpx_splitset *splits);
const struct crpx_bipartition_struct *crpx_splitset_get (const crpx_splitset *splits, size_t index);
/* RF is the symmetric difference. Assignment cost matches disagreeing splits by min(|a XOR b|, taxa-|a XOR b|). An
   unmatched split costs its smaller-side size. This positive dummy-edge penalty intentionally replaces biomcmc's zero
   penalty. Either output may be NULL. RF merges sorted rows in linear time in the number of split words without allocation.
   Assignment additionally builds the quadratic cost matrix. */
crpx_status crpx_splitset_compare (const crpx_splitset *a, const crpx_splitset *b, size_t *rf,
                                   uint64_t *assignment_cost);
/* Return RF and every single-taxon RF decrease in bit order, suppressing trivial and duplicate rows.
   O(s^2 ceil(taxa/64) + (s+1) taxa) for s distinct splits. Both functions use topology alone and require
   capacity >= taxa doubles. Use a splitset prepared once for repeated comparisons. */
crpx_status crpx_splitset_rf_removal_scores (const crpx_splitset *a, const crpx_splitset *b, double *scores,
                                              size_t capacity, size_t *rf);
/* Apportion one minimum assignment cost among taxa. Scores sum to cost. Tied orientations split the credit
   equally. Tied assignments can give different vectors. O(s^3 + s^2 ceil(taxa/64) + taxa) time and O(s^2) scratch. */
crpx_status crpx_splitset_assignment_scores (const crpx_splitset *a, const crpx_splitset *b, double *scores,
                                              size_t capacity, uint64_t *cost);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_splitset_from_tree (const crpx_tree *tree, const crpx_node_id *tip_nodes, size_t taxa,
                                     crpx_splitset **out);

#ifdef __cplusplus
}
#endif
#endif
