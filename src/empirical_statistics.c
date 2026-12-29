/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "empirical_statistics.h"
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int
compare_numbers (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

crpx_status
crpx_pareto_tail_fit (const double *samples, size_t count, double threshold, size_t minimum, crpx_pareto_tail *out)
{
  if (!samples || !out || !isfinite (threshold) || minimum < 20 || count < minimum)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *excesses = malloc (count * sizeof (*excesses));
  if (!excesses) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  size_t n = 0;
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < count; ++i) {
    if (!isfinite (samples[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    if (samples[i] <= threshold) continue;
    double excess = samples[i] - threshold;
    if (!isfinite (excess)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    excesses[n++] = excess;
  }
  if (n < minimum) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
  qsort (excesses, n, sizeof (*excesses), compare_numbers);
  if (excesses[0] == excesses[n - 1]) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
  /* b0 estimates the mean excess. For b1, weight each sorted excess by the
     fraction of the other observations that follow it. */
  long double b0 = 0, b1 = 0;
  for (size_t i = 0; i < n; ++i) { b0 += excesses[i]; b1 += excesses[i] * (long double)(n - i - 1) / (n - 1); }
  b0 /= n;
  b1 /= n;
  long double denominator = b0 - 2 * b1;
  if (!(denominator > 0 && b1 > 0)) { status = CRPX_ERROR_UNSUPPORTED; goto done; }
  double shape = (double)(2 - b0 / denominator), scale = (double)(2 * b0 * b1 / denominator);
  if (!isfinite (shape) || !isfinite (scale) || shape >= 1 || !(scale > 0)) {
    status = CRPX_ERROR_UNSUPPORTED;
    goto done;
  }
  /* A fitted finite endpoint must cover the observations used in the fit. */
  if (shape < 0 && (long double)scale + shape * (long double)excesses[n - 1] <= 0) {
    status = CRPX_ERROR_UNSUPPORTED;
    goto done;
  }
  *out = (crpx_pareto_tail){count, n, threshold, shape, scale, (double)n / count};
done:
  free (excesses);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_pareto_tail_probability (const crpx_pareto_tail *fit, double value, double *probability, double *log_probability)
{
  if (!fit || !probability || !log_probability || !isfinite (value) || !isfinite (fit->threshold) ||
      value < fit->threshold || !isfinite (fit->shape) || !isfinite (fit->scale) || fit->scale <= 0 ||
      !isfinite (fit->tail_mass) || fit->tail_mass <= 0 || fit->tail_mass > 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  long double z = ((long double)value - fit->threshold) / fit->scale;
  long double product = fit->shape * z, log_survival;
  if (fit->shape == 0) log_survival = -z;
  else if (product <= -1) log_survival = -INFINITY;
  else log_survival = -log1pl (product) / fit->shape;
  double logp = (double)(logl (fit->tail_mass) + log_survival);
  if (isnan (logp)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *log_probability = logp;
  *probability = exp (logp);
  return CRPX_OK;
}

void
crpx_shrinkage_result_free (crpx_shrinkage_result *r)
{
  if (!r) return;
  free (r->scales);
  free (r->weights);
  free (r->mean);
  free (r->standard_deviation);
  free (r->local_false_sign_rate);
  free (r->local_false_discovery_rate);
  free (r);
}

/* One normal-mixture posterior row, evaluated in log space. Keeping only one row bounds scratch space by the component count rather than
   feature count. */
static long double
responsibilities (double estimate, double se, const double *scales, const double *weights, size_t k,
                  long double *probabilities)
{
  const long double log_two_pi = 1.83787706640934548356L;
  long double maximum = -INFINITY;
  for (size_t j = 0; j < k; ++j) {
    long double sd = hypotl (se, scales[j]), z = estimate / sd;
    probabilities[j] = weights[j] > 0 ? logl (weights[j]) - logl (sd) - (log_two_pi + z * z) / 2 : -INFINITY;
    maximum = fmaxl (maximum, probabilities[j]);
  }
  long double sum = 0;
  for (size_t j = 0; j < k; ++j) { probabilities[j] = expl (probabilities[j] - maximum); sum += probabilities[j]; }
  for (size_t j = 0; j < k; ++j) probabilities[j] /= sum;
  return maximum + logl (sum);
}

crpx_status
crpx_normal_shrinkage_fit (const double *estimates, const double *errors, size_t n, const double *scales, size_t k,
                           size_t maximum_iterations, double tolerance, double null_weight, crpx_shrinkage_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!estimates || !errors || !scales || !n || !k || !maximum_iterations || !(tolerance > 0) ||
      !isfinite (tolerance) || !isfinite (null_weight) || null_weight < 1 || scales[0] != 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) || k > SIZE_MAX / sizeof (long double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t j = 1; j < k; ++j)
    if (!isfinite (scales[j]) || scales[j] <= scales[j - 1]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < n; ++i)
    if (!isfinite (estimates[i]) || !isfinite (errors[i]) || errors[i] <= 0)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_shrinkage_result *r = calloc (1, sizeof (*r));
  long double *posterior = malloc (k * sizeof (*posterior)), *sums = calloc (k, sizeof (*sums));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!r || !posterior || !sums) goto done;
  r->count = n;
  r->components = k;
  r->scales = malloc (k * sizeof (double));
  r->weights = malloc (k * sizeof (double));
  r->mean = malloc (n * sizeof (double));
  r->standard_deviation = malloc (n * sizeof (double));
  r->local_false_sign_rate = malloc (n * sizeof (double));
  r->local_false_discovery_rate = malloc (n * sizeof (double));
  if (!r->scales || !r->weights || !r->mean || !r->standard_deviation || !r->local_false_sign_rate ||
      !r->local_false_discovery_rate)
    goto done;
  memcpy (r->scales, scales, k * sizeof (double));
  for (size_t j = 0; j < k; ++j) r->weights[j] = 1.0 / k;
  long double previous = -INFINITY;
  for (size_t iteration = 0; iteration < maximum_iterations; ++iteration) {
    memset (sums, 0, k * sizeof (*sums));
    long double penalised_log_likelihood = 0;
    for (size_t i = 0; i < n; ++i) {
      penalised_log_likelihood += responsibilities (estimates[i], errors[i], scales, r->weights, k, posterior);
      for (size_t j = 0; j < k; ++j) sums[j] += posterior[j];
    }
    if (!isfinite (penalised_log_likelihood)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    if (null_weight > 1) penalised_log_likelihood += (null_weight - 1) * logl (r->weights[0]);
    sums[0] += null_weight - 1;
    for (size_t j = 0; j < k; ++j) r->weights[j] = (double)(sums[j] / (n + (long double)null_weight - 1));
    r->iterations = iteration + 1;
    if (iteration && fabsl (penalised_log_likelihood - previous) <= tolerance * (1 + fabsl (previous))) {
      r->converged = 1;
      break;
    }
    previous = penalised_log_likelihood;
  }
  /* Report the data log likelihood at the final weights, excluding the prior penalty. */
  long double data_log_likelihood = 0;
  for (size_t i = 0; i < n; ++i) {
    data_log_likelihood += responsibilities (estimates[i], errors[i], scales, r->weights, k, posterior);
    long double mean = 0, second_moment = 0, below = posterior[0], above = posterior[0];
    for (size_t j = 1; j < k; ++j) {
      long double sd = hypotl (errors[i], scales[j]);
      long double ratio = scales[j] / sd, factor = ratio * ratio;
      long double conditional_mean = factor * estimates[i], conditional_sd = ratio * errors[i];
      mean += posterior[j] * conditional_mean;
      second_moment += posterior[j] * (conditional_sd * conditional_sd + conditional_mean * conditional_mean);
      long double z = conditional_mean / conditional_sd;
      below += posterior[j] * erfcl (z / sqrtl (2)) / 2;
      above += posterior[j] * erfcl (-z / sqrtl (2)) / 2;
    }
    r->mean[i] = (double)mean;
    r->standard_deviation[i] = (double)sqrtl (fmaxl (0, second_moment - mean * mean));
    /* A zero effect counts in both the non-positive and the non-negative tail. */
    r->local_false_sign_rate[i] = (double)fminl (below, above);
    r->local_false_discovery_rate[i] = (double)posterior[0];
    if (!isfinite (r->mean[i]) || !isfinite (r->standard_deviation[i])) { status = CRPX_ERROR_OVERFLOW; goto done; }
  }
  r->log_likelihood = (double)data_log_likelihood;
  if (!isfinite (r->log_likelihood)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  *out = r;
  r = NULL;
  status = CRPX_OK;
done:
  crpx_shrinkage_result_free (r);
  free (posterior);
  free (sums);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_normal_shrinkage (const double *estimates, const double *standard_errors, size_t count, const double *scales,
                       size_t components, size_t maximum_iterations, double tolerance, double null_weight,
                       crpx_shrinkage_result **out)
{
  return crpx_normal_shrinkage_fit (estimates, standard_errors, count, scales, components, maximum_iterations,
                                    tolerance, null_weight, out);
}

void
crpx_shrinkage_free (crpx_shrinkage_result *result)
{ crpx_shrinkage_result_free (result); }
