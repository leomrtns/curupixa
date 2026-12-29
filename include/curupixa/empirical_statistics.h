/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file empirical_statistics.h
   \brief Optional tail extrapolation and empirical-Bayes shrinkage for supplied numerical estimates.
   Link curupixa::core. No tree, RNG, R, or mutable global state is used. */
#ifndef CURUPIXA_EMPIRICAL_STATISTICS_H
#define CURUPIXA_EMPIRICAL_STATISTICS_H
#include "status.h"
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
  size_t observations, exceedances;
  double threshold, shape, scale;
  double tail_mass; /**< Fraction of observations strictly above threshold, exceedances/observations. */
} crpx_pareto_tail;
/* Fit strictly positive excesses above an explicit threshold by probability-weighted moments. Require at least minimum>=20 excesses,
   including distinct values. Output commits only on success. Shape>=1 has no finite mean and is rejected. This is a fitted tail model, not
   a distribution-free bound or a guarantee of conservative p-values. Hosking and Wallis (1987), doi:10.2307/1269343. */
crpx_status crpx_pareto_tail_fit (const double *samples, size_t count, double threshold, size_t minimum,
                                  crpx_pareto_tail *out);
/* For value >= threshold, multiply the fitted survival probability of the excess by tail_mass.
   Supply both output pointers. The natural logarithm can remain finite when probability underflows.
   At or beyond a finite fitted endpoint the probability is zero and the logarithm is -INFINITY. */
crpx_status crpx_pareto_tail_probability (const crpx_pareto_tail *fit, double value, double *probability,
                                          double *log_probability);

typedef struct {
  size_t count, components, iterations;
  double log_likelihood; /**< Data log likelihood at the final mixture weights, excluding the prior penalty. */
  double *scales, *weights, *mean, *standard_deviation, *local_false_sign_rate, *local_false_discovery_rate;
  unsigned converged;
} crpx_shrinkage_result;
/* Normal observation likelihood: estimate[i] ~ N(effect[i], standard_error[i]^2). Fit mixture weights by EM over caller-supplied centred
   normal prior scales; scales[0]=0 is a point mass at zero and subsequent scales are strictly increasing and positive. Independent features
   are the working likelihood. Every standard error must be finite and >0. The result owns every array. Non-convergence returns a usable
   result with converged=0. No automatic hyperparameter uncertainty or dependence correction is made. Stephens (2017),
   doi:10.1093/biostatistics/kxw041. null_weight>=1 is the Dirichlet prior count for the point mass (1 gives unpenalised ML; 10 gives the
   SimPhyNI/ashr null-biased penalty). Other components have count 1. Scale-grid choice remains explicit, making analyses reproducible
   across applications. */
crpx_status crpx_normal_shrinkage_fit (const double *estimates, const double *standard_errors, size_t count,
                                       const double *scales, size_t components, size_t maximum_iterations,
                                       double tolerance, double null_weight, crpx_shrinkage_result **out);
void crpx_shrinkage_result_free (crpx_shrinkage_result *result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_normal_shrinkage (const double *estimates, const double *standard_errors, size_t count,
                                   const double *scales, size_t components, size_t maximum_iterations, double tolerance,
                                   double null_weight, crpx_shrinkage_result **out);
void crpx_shrinkage_free (crpx_shrinkage_result *result);

#ifdef __cplusplus
}
#endif
#endif
