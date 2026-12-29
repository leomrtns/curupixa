/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "particle_weights.h"
#include <math.h>
#include <float.h>
static crpx_status check_weights (const double *weights, size_t count);
static double conditional_ess (const double *weights, const double *scores, size_t count, double delta);
crpx_status
crpx_particle_normalise_log_weights (const double *log_weights, size_t count, double *weights, double *log_sum,
                                     double *ess)
{
  if (!log_weights || !count || !weights || !log_sum || !ess) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double maximum = -INFINITY;
  for (size_t i = 0; i < count; i++) {
    if (isnan (log_weights[i]) || log_weights[i] == INFINITY) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (log_weights[i] > maximum) maximum = log_weights[i];
  }
  if (!isfinite (maximum)) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  /* Complete the sum before writing weights so log_weights can share its buffer. */
  long double total = 0, sum_squared_weights = 0;
  for (size_t i = 0; i < count; i++) total += expl ((long double)log_weights[i] - maximum);
  for (size_t i = 0; i < count; i++) {
    weights[i] = (double)(expl ((long double)log_weights[i] - maximum) / total);
    sum_squared_weights += (long double)weights[i] * weights[i];
  }
  *log_sum = maximum + (double)logl (total);
  *ess = (double)(1 / sum_squared_weights);
  return CRPX_OK;
}
crpx_status
crpx_particle_choose_next_temperature (const double *weights, const double *scores, size_t count, double beta,
                                       double fraction, double *next_beta)
{ /* Conditional ESS controls the next increment even when current weights are unequal. */
  if (!scores || !next_beta || !isfinite (beta) || beta < 0 || beta >= 1 || !isfinite (fraction) || fraction <= 0 ||
      fraction >= 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = check_weights (weights, count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t i = 0; i < count; i++) if (!isfinite (scores[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double low = beta, high = 1, target_ess = fraction * count;
  if (conditional_ess (weights, scores, count, 1 - beta) >= target_ess) { *next_beta = 1; return CRPX_OK; }
  for (unsigned iteration = 0; iteration < 64; iteration++) {
    double middle = low + (high - low) / 2;
    if (middle == low || middle == high) break;
    if (conditional_ess (weights, scores, count, middle - beta) >= target_ess) low = middle;
    else high = middle;
  }
  if (low == beta) return CRPX_REPORT_STATUS (CRPX_ERROR_CONVERGENCE);
  *next_beta = low;
  return CRPX_OK;
}
crpx_status
crpx_particle_resample_indices (const double *weights, size_t count, size_t offspring, bool stratified,
                                crpx_uniform_function uniform, void *state, size_t *indices)
{
  if (!offspring || !indices || !uniform) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = check_weights (weights, count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  double draw = 0;
  if (!stratified) {
    status = crpx_sample_uniform (uniform, state, &draw);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  /* Draws in successive strata are ordered. Scan the cumulative weights once. */
  size_t source = 0;
  long double cumulative = weights[0];
  for (size_t i = 0; i < offspring; i++) {
    if (stratified) {
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
    long double point = ((long double)i + draw) / offspring;
    while (source + 1 < count && (weights[source] == 0 || point >= cumulative)) cumulative += weights[++source];
    indices[i] = source;
  }
  return CRPX_OK;
}
static crpx_status
check_weights (const double *weights, size_t count)
{
  if (!weights || !count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  long double sum = 0;
  for (size_t i = 0; i < count; i++) {
    if (!isfinite (weights[i]) || weights[i] < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    sum += weights[i];
  }
  return CRPX_REPORT_STATUS (fabsl (sum - 1) <= 64 * DBL_EPSILON * count ? CRPX_OK : CRPX_ERROR_INVALID_ARGUMENT);
}
static double
conditional_ess (const double *weights, const double *scores, size_t count, double delta)
{
  /* Shifting scores by a common constant cancels in the ratio of moments.
     Ignore zero-weight particles when choosing that shift. */
  double maximum = -INFINITY;
  for (size_t i = 0; i < count; i++) if (weights[i] > 0 && scores[i] > maximum) maximum = scores[i];
  long double first_moment = 0, second_moment = 0;
  for (size_t i = 0; i < count; i++) {
    if (weights[i] == 0) continue;
    long double incremental_weight = expl ((long double)delta * ((long double)scores[i] - maximum));
    first_moment += weights[i] * incremental_weight;
    second_moment += weights[i] * incremental_weight * incremental_weight;
  }
  return (double)(count * first_moment * first_moment / second_moment);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_particle_normalise (const double *log_weights, size_t count, double *weights, double *log_sum, double *ess)
{ return crpx_particle_normalise_log_weights (log_weights, count, weights, log_sum, ess); }

crpx_status
crpx_particle_temperature (const double *weights, const double *scores, size_t count, double beta, double fraction,
                           double *next_beta)
{ return crpx_particle_choose_next_temperature (weights, scores, count, beta, fraction, next_beta); }

crpx_status
crpx_particle_resample (const double *weights, size_t count, size_t offspring, bool stratified,
                        crpx_uniform_function uniform, void *state, size_t *indices)
{ return crpx_particle_resample_indices (weights, count, offspring, stratified, uniform, state, indices); }
