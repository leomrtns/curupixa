/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file continuous_traits.h
   \brief Fit Brownian trait models, reconstruct ancestral traits and calculate independent contrasts.

   Felsenstein (1985), Phylogenies and the comparative method, doi:10.1086/284325. */
#ifndef CURUPIXA_CONTINUOUS_TRAITS_H
#define CURUPIXA_CONTINUOUS_TRAITS_H
#include "tree.h"
#include "gaussian.h"
/* Unrooted trees return UNSUPPORTED. Choose and report a biological rooting before fitting.
   For stationary root-independent OU covariance see phylogenetic_regression.h. */
/* Tree edge durations retain observed values. Missing durations receive one per biological edge
   with a warning. Model-specific positive-variance and non-negative-length requirements still apply. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_brownian_result crpx_brownian_result;
typedef struct crpx_pic_result crpx_pic_result;
typedef struct {
  bool reconstruct;
} crpx_brownian_options;
/* The default estimates the root mean and diffusion variance. Set reconstruct=true
   to request a second pass for marginal ancestral means and variances. */
void crpx_brownian_options_init (crpx_brownian_options *options);

/*! Map tip_nodes[i] to the finite observation values[i]. Each leaf must occur exactly once.
   This scalar fit and crpx_pic_calculate() require at least two leaves and finite positive
   non-root lengths. The root stem is ignored. Both use O(nodes) time and space, borrow
   read-only inputs and set *out=NULL on failure. Each result owns its arrays indexed by
   original node ID or contrast order and survives tree destruction.

   Fit the root mean freely and estimate sigma2 as the residual quadratic form divided
   by tip count. Constant data give a boundary estimate and return INVALID_ARGUMENT.
   The score is the natural log density of observed tips at the fitted parameters.
   Reconstruction integrates the root state under a flat prior, conditioning on the tree
   and fitted sigma2. Unary nodes and polytomies are supported. Diffusion has units of
   trait^2 per unit branch length and marginal variances have units of trait^2. */
crpx_status crpx_brownian_fit (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values, size_t count,
                               const crpx_brownian_options *options, crpx_brownian_result **out);
void crpx_brownian_result_free (crpx_brownian_result *result);
size_t crpx_brownian_result_nodes (const crpx_brownian_result *result);
size_t crpx_brownian_result_tips (const crpx_brownian_result *result);
double crpx_brownian_result_root_mean (const crpx_brownian_result *result);
double crpx_brownian_result_sigma2 (const crpx_brownian_result *result);
double crpx_brownian_result_log_likelihood (const crpx_brownian_result *result);
/* Borrowed arrays indexed by node ID, valid until result_free; absent in score-only mode (NULL and count=0). NULL scalar results return
   NAN. */
const double *crpx_brownian_result_means (const crpx_brownian_result *result, size_t *count);
const double *crpx_brownian_result_variances (const crpx_brownian_result *result, size_t *count);

/*! Evaluate the joint Brownian log likelihood for d continuous traits using a supplied
   d-by-d diffusion covariance. Only the root mean can be fitted during this call. Supply the
   factor from crpx_covariance_new() for a positive-definite diffusion covariance per
   unit branch length. Complete, finite values[count*d] are row-major in tip_nodes order.
   As for crpx_brownian_fit(), every leaf occurs once, the tree must be logically rooted
   with >=2 tips and all non-root lengths positive and finite. Unary nodes and polytomies
   are valid. A finite fixed_root[d] conditions the score and node marginals on that
   state. NULL profiles the root for scoring and integrates it under a flat prior for ASR.
   log_likelihood is required. Optional means[nodes*d] use row-major node ID order.
   Optional variance_factors[nodes] multiply the original diffusion covariance to give
   each node's marginal covariance. Inputs are borrowed, outputs caller-owned and
   disjoint. Errors leave outputs unchanged. INVALID_ARGUMENT covers incomplete
   observations, UNSUPPORTED unrooted trees, OVERFLOW
   unrepresentable arithmetic and ALLOCATION failed scratch allocation.
   O(nodes*d + count*d^2) work and O(nodes*d) scratch after covariance preparation. */
crpx_status crpx_brownian_evaluate_multivariate (const crpx_tree *tree, const crpx_node_id *tip_nodes,
                                                 const double *values, size_t count, const crpx_covariance *diffusion,
                                                 const double *fixed_root, double *log_likelihood, double *means,
                                                 double *variance_factors);

/* Standardised phylogenetically independent contrasts on a strictly binary rooted tree. Contrast sign follows first-child minus
   second-child order. Contrasts use trait / sqrt(branch-length) units. Returned variance is the pre-standardisation evolutionary variance
   (adjusted branch-length units). A nonbinary tree returns UNSUPPORTED; constant observations are permitted. */
crpx_status crpx_pic_calculate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values,
                                size_t count, crpx_pic_result **out);
void crpx_pic_result_free (crpx_pic_result *result);
size_t crpx_pic_result_count (const crpx_pic_result *result);
/* Parallel arrays in postorder contrast order; all views last until free. */
const crpx_node_id *crpx_pic_result_nodes (const crpx_pic_result *result);
const double *crpx_pic_result_contrasts (const crpx_pic_result *result);
const double *crpx_pic_result_variances (const crpx_pic_result *result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_brownian_multivariate (const crpx_tree *tree, const crpx_node_id *tip_nodes, const double *values,
                                        size_t count, const crpx_covariance *diffusion, const double *fixed_root,
                                        double *log_likelihood, double *means, double *variance_factors);

#ifdef __cplusplus
}
#endif
#endif
