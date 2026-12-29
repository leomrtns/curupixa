/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * Reimplementation of biomcmc-lib distance-based tree construction. */
/*! \file upgma.h
   \brief Construct trees from pairwise distances using UPGMA or neighbour-joining methods. */
#ifndef CRPX_UPGMA_H
#define CRPX_UPGMA_H
#include "tree.h"
#include "dendrogram.h"

/* UPGMA, complete and single linkage outputs declare their inferred hierarchy rooted. NJ/BioNJ outputs remain logically unrooted even though their
   storage has a traversal root. */
#ifdef __cplusplus
extern "C" {
#endif

/* Convert in O(n) time plus label bytes. Input rows and labels remain
   independent of the owned tree. NULL labels select decimal indices.
   The method determines logical rootedness. Failure sets *result=NULL. */
crpx_status crpx_tree_new_from_dendrogram (const crpx_dendrogram *dendrogram, const char *const *labels,
                                           crpx_tree **result);
crpx_status crpx_tree_new_complete_linkage (const struct crpx_distance_matrix_struct *distances,
                                            const char *const *labels, crpx_tree **result);

/* Matrices are read-only, complete, non-negative and finite; label order follows matrix order. NULL labels generate zero-based decimal
   names. Tree ownership passes to the caller. All three linkage rules use a nearest-neighbour chain: O(n^2) time/storage. NJ/BioNJ use O(n^3)
   time and O(n^2) storage. Ties are deterministic. */
crpx_status crpx_tree_new_upgma (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                 crpx_tree **result);
crpx_status crpx_tree_new_single_linkage (const struct crpx_distance_matrix_struct *distances,
                                          const char *const *labels, crpx_tree **result);
/* preserve_negative=true retains NJ's estimated lengths. Otherwise negative limbs are set to zero and their paired limb receives the pair
   distance where non-negative; reductions still use the original estimates. Clamping can change patristic distances. The final pair
   distance is split equally over an artificial binary root; its stem is absent. */
crpx_status crpx_tree_new_neighbour_joining (const struct crpx_distance_matrix_struct *distances,
                                             const char *const *labels, bool preserve_negative, crpx_tree **result);
crpx_status crpx_tree_new_bionj (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                 bool preserve_negative, crpx_tree **result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_from_dendrogram (const crpx_dendrogram *dendrogram, const char *const *labels,
                                       crpx_tree **result);
crpx_status crpx_tree_complete_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                        crpx_tree **result);
crpx_status crpx_tree_single_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                      crpx_tree **result);
crpx_status crpx_tree_upgma (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                             crpx_tree **result);
crpx_status crpx_tree_neighbour_joining (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                         bool preserve_negative, crpx_tree **result);
crpx_status crpx_tree_bionj (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                             bool preserve_negative, crpx_tree **result);

#ifdef __cplusplus
}
#endif
#endif
