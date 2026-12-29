/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file particle_weights.h
   \brief Normalise importance weights, choose temperatures and resample particle indices.
   Del Moral, Doucet and Jasra (2006), doi:10.1111/j.1467-9868.2006.00553.x. */
#ifndef CURUPIXA_PARTICLE_WEIGHTS_H
#define CURUPIXA_PARTICLE_WEIGHTS_H
#include "sampling.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Convert log weights to probabilities. -INFINITY denotes a zero weight. At least one entry
   must be finite or the call returns NOT_FOUND. NaN and +INFINITY give INVALID_ARGUMENT.
   weights may alias log_weights. Outputs include log_sum = log(sum exp(log_weights))
   and the effective sample size ess = 1/sum(weights^2). */
crpx_status crpx_particle_normalise_log_weights (const double *log_weights, size_t count, double *weights,
                                                 double *log_sum, double *ess);
/* For normalised weights w and finite log likelihoods s, increase the exponent beta
   from [0,1) to the largest next_beta <= 1 that keeps the conditional effective
   sample size at least fraction*count, for 0 < fraction < 1. With d=next_beta-beta,
   this size is count*(sum w exp(d*s))^2/sum w exp(2*d*s). Return CONVERGENCE
   if bisection cannot find a positive step in 64 iterations. */
crpx_status crpx_particle_choose_next_temperature (const double *weights, const double *scores, size_t count,
                                                   double beta, double fraction, double *next_beta);
/* Draw offspring indices into the original particle array from normalised probabilities.
   Systematic resampling (stratified=false) uses one draw. Stratified resampling uses
   one per offspring. A bad draw can leave the output partially written. */
crpx_status crpx_particle_resample_indices (const double *weights, size_t count, size_t offspring, bool stratified,
                                            crpx_uniform_function uniform, void *state, size_t *indices);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_particle_normalise (const double *log_weights, size_t count, double *weights, double *log_sum,
                                     double *ess);
crpx_status crpx_particle_temperature (const double *weights, const double *scores, size_t count, double beta,
                                       double fraction, double *next_beta);
crpx_status crpx_particle_resample (const double *weights, size_t count, size_t offspring, bool stratified,
                                    crpx_uniform_function uniform, void *state, size_t *indices);

#ifdef __cplusplus
}
#endif
#endif
