/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file phylogenetic_regression.h
   \brief Prepare Brownian and stationary OU covariances and random effects for Core regression.
   Felsenstein (1985), doi:10.1086/284325; Pagel (1999), doi:10.1038/44766; Hansen and Martins (1996), Evolution 50:1404–1417 (stationary OU
   covariance). */
#ifndef CURUPIXA_PHYLOGENETIC_REGRESSION_H
#define CURUPIXA_PHYLOGENETIC_REGRESSION_H
#include "tree.h"
#include "regression.h"
/* Brownian covariance/prediction requires explicit logical rootedness. Stationary OU covariance depends only on path distance and also accepts unrooted trees. */
/* Tree edge durations retain observed values. Missing durations receive one per biological edge
   with a warning. Model-specific positive-variance and non-negative-length requirements still apply. */
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { CRPX_TRAIT_BROWNIAN, CRPX_TRAIT_OU_STATIONARY } crpx_trait_covariance_kind;
typedef struct {
  crpx_trait_covariance_kind kind;
  double alpha, lambda;
  const double *tip_error_variances;
} crpx_trait_covariance_options;
/* Default Brownian, lambda=1, no measurement error. OU uses a stationary root: Cij=exp(-alpha*path_distance)/(2alpha), alpha>0. Brownian
   Cij=root-to-MRCA length. lambda in [0,1] scales off-diagonals only. Optional errors add to the diagonal in units relative to the overall
   fitted diffusion variance. Tips are explicitly ordered, distinct leaves; subsets allow omission of missing observations without changing
   the tree. Errors and lengths must be finite and nonnegative. Reuse the returned factor in crpx_gaussian_regression_fit() across
   markers/responses. OU uses dimensionless alpha-scaled path sums, never subtraction of root heights; large shared ancestral lengths
   therefore do not erase short local paths. Variance and correlation are combined in log space to retain representable extreme covariances.
   OU observed covariance uses the same postorder pair accumulator as tree distances; prediction uses positive observation-to-node walks. OU
   path preparation costs O(nodes*count + count^2) work and O(nodes + count^2) storage before the Gaussian factorisation. */
void crpx_trait_covariance_options_init (crpx_trait_covariance_options *options);
/* Release the returned factor with crpx_covariance_free(). */
crpx_status crpx_phylogenetic_covariance_new (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                              const crpx_trait_covariance_options *options, crpx_covariance **out);
/* Prepare a phylogenetic random intercept followed by zero or more independent or crossed terms.
   tips[observations] may repeat or omit species. The first scale multiplies the tree process.
   Brownian requires a biological root. Stationary OU also accepts unrooted trees. Finite non-negative
   edge lengths required, root stem ignored, arbitrary degrees. lambda scales between-tip covariance.
   Supply measurement precision through Gaussian regression weights. tip_error_variances must be NULL.
   Optional node_order[crpx_tree_node_count(tree)] receives tree IDs indexing the process effects in
   preorder, i.e. random_effects[j] belongs to node_order[j]. The plan is independent of tree lifetime.
   Preparation O(nodes + observations) before extra terms. See regression.h for fit costs. */
crpx_status crpx_phylogenetic_mixed_plan_new (const crpx_tree *tree, const crpx_node_id *tips, size_t observations,
                                              const crpx_trait_covariance_options *options,
                                              const crpx_random_term *terms, size_t term_count,
                                              crpx_node_id *node_order, crpx_mixed_plan **out);

/* Prepare conditional ancestral moments for every node (including tips) using the same Brownian/OU covariance definition. Call
   crpx_gaussian_predict() with the chosen mean vectors. Brownian root mean is fixed by that vector; this is different from brownian_fit()'s
   flat-root, fitted-rate reconstruction. Observed errors affect conditioning. Release the result with crpx_gaussian_prediction_free(). */
crpx_status crpx_phylogenetic_prediction_new (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                              const crpx_trait_covariance_options *options,
                                              crpx_gaussian_prediction **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_phylogenetic_covariance (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_covariance **out);
crpx_status crpx_phylogenetic_prediction (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                          const crpx_trait_covariance_options *options, crpx_gaussian_prediction **out);

#ifdef __cplusplus
}
#endif
#endif
