/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file trait_association.h
   \brief Reusable binary-trait pairing and phylogenetic signal calculations.
   Brynildsrud et al. (2016), doi:10.1186/s13059-016-1108-8; Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x. */
#ifndef CURUPIXA_TRAIT_ASSOCIATION_H
#define CURUPIXA_TRAIT_ASSOCIATION_H
#include "tree.h"
/* Contrasting edge-disjoint pairs are root independent. Binary nodal dispersion requires a logically rooted tree because its sequence of mergers affects the result. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_association_workspace crpx_association_workspace;
typedef struct {
  size_t pairs, supporting_minimum, supporting_maximum, observed_tips;
} crpx_pairing_result;
crpx_status crpx_association_workspace_new (crpx_association_workspace **out);
void crpx_association_workspace_free (crpx_association_workspace *workspace);
/* Maximise edge-disjoint tip pairs differing in both binary characters; report support extremes among ALL maximum pairings. 00/11 supports
   positive association, 01/10 opposes it. Each internal node must have two children, including the storage root.
   Paths are independent of logical rootedness and lengths. Supply every leaf exactly once in tips.
   Use 0 or 1 for observed values and UINT8_MAX to exclude a tip. O(nodes) time and retained worker memory. */
crpx_status crpx_trait_maximise_contrasting_pairs (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                                   const uint8_t *first, const uint8_t *second,
                                                   crpx_association_workspace *workspace, crpx_pairing_result *result);
/* Raw sum of absolute child-to-parent changes using inverse adjusted-branch-length nodal means, as in caper phylo.d.
   Requires a logically rooted binary tree, complete binary observations and strictly positive lengths.
   Reuses the Brownian Gaussian-message primitive. Use crpx_trait_compute_d_statistic() for normalisation. */
crpx_status crpx_trait_compute_binary_dispersion (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                                  const uint8_t *values, crpx_association_workspace *workspace,
                                                  double *score);
/* D=(observed-brownian_mean)/(random_mean-brownian_mean). Supply the raw dispersion
   of the observations and mean dispersions from Brownian-threshold simulations and
   random permutations. Equal reference means give INVALID_ARGUMENT. */
crpx_status crpx_trait_compute_d_statistic (double observed, double brownian_mean, double random_mean, double *value);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_trait_binary_dispersion (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *values, crpx_association_workspace *workspace, double *score);
crpx_status crpx_trait_contrasting_pairs (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const uint8_t *first, const uint8_t *second,
                                          crpx_association_workspace *workspace, crpx_pairing_result *result);
crpx_status crpx_trait_d_statistic (double observed, double brownian_mean, double random_mean, double *value);

#ifdef __cplusplus
}
#endif
#endif
