/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/* Independently implemented from the Kingman pure-death process. SimPhy's
   lineage and bounded-coalescent calculations motivate the public components;
   no SimPhy implementation or third-party numerical code is copied here. */
#include "tree_prior.h"
#include "ctmc.h"
#include "prob_distribution.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

_Static_assert (CRPX_COALESCENT_MAX_LINEAGES <= CRPX_CTMC_MAX_STATES,
                "The coalescent lineage limit must fit the shared Markov evaluator");

static crpx_status
branch_error (crpx_status status, const char *message)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__, message);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
validate_branch (size_t lineages, double duration, double scale)
{
  if (lineages > CRPX_COALESCENT_MAX_LINEAGES)
    return branch_error (CRPX_ERROR_OUT_OF_RANGE, "Coalescent branch calculations support at most 512 lineages");
  if (!isfinite (duration) || duration < 0 || !isfinite (scale) || scale <= 0)
    return branch_error (CRPX_ERROR_INVALID_ARGUMENT,
                         "A coalescent branch needs a finite nonnegative duration and a finite positive pairwise time scale");
  return CRPX_OK;
}

static double
pair_count (size_t lineages)
{ return (double)lineages * (lineages - 1) / 2; }

/* Only use a spectral sum when its first alternating ratio is <=1/2, or
   t/scale>=1. Subsequent ratios decrease; short-time cancellation elsewhere
   requires positive uniformisation instead. */
static bool
spectral_sum_is_stable (size_t lineages, size_t final, long double time)
{
  return time >= 1 || final == lineages ||
         ((long double)(lineages - final) / (lineages + final)) * (2 * final + 1) * expl (-(long double)final * time) <= .5L;
}

static crpx_status
spectral_log_probabilities (size_t lineages, double duration, double scale, bool logarithms, double *values,
                            const double *ordinary, bool *needs_log_series)
{
  long double time = (long double)duration / scale, log_coefficient = 0;
  for (size_t final = 1; final <= lineages; ++final) {
    /* Values far from underflow can use the faster arithmetic Markov action.
       The square-root guard leaves exponent range for intermediate products. */
    if (ordinary && ordinary[final - 1] >= sqrt (DBL_MIN)) values[final] = log (ordinary[final - 1]);
    else if (!spectral_sum_is_stable (lineages, final, time)) *needs_log_series = true;
    else {
      long double term = 1, sum = 1, correction = 0;
      for (size_t k = final + 1; k <= lineages; ++k) {
        term *= -((long double)(lineages - k + 1) / (lineages + k - 1)) *
                ((long double)(2 * k - 1) / (2 * k - 3)) *
                ((long double)(final + k - 2) / (k - final)) * expl (-(long double)(k - 1) * time);
        long double addend = term - correction, next = sum + addend;
        correction = (next - sum) - addend;
        sum = next;
        if (term == 0) break;
      }
      if (!(sum > 0))
        return branch_error (CRPX_ERROR_NUMERIC, "The coalescent spectral sum lost its positive probability");
      /* The last coefficient is exactly one. Avoid accumulating its round-off. */
      long double value = (final == lineages ? 0 : log_coefficient) + logl (sum);
      if (final > 1) value -= (long double)pair_count (final) * time;
      if (value < -DBL_MAX) {
        if (logarithms)
          return branch_error (CRPX_ERROR_OVERFLOW, "A coalescent log probability exceeds the range of double precision");
        value = -INFINITY;
      }
      values[final] = (double)value;
    }
    if (final < lineages)
      log_coefficient += logl (2 * (long double)(2 * final + 1) / (final + 1)) +
                         logl ((long double)(lineages - final) / (lineages + final));
  }
  return CRPX_OK;
}

crpx_status
crpx_coalescent_compute_lineage_count_probabilities (size_t lineages, double duration, double scale, bool logarithms,
                                               double *out, size_t capacity)
{
  crpx_status status = validate_branch (lineages, duration, scale);
  if (status != CRPX_OK) return status;
  if (!out || capacity <= lineages)
    return branch_error (CRPX_ERROR_INVALID_ARGUMENT, "Provide one coalescent probability slot for every count from zero to the initial count");
  double values[CRPX_COALESCENT_MAX_LINEAGES + 1];
  for (size_t j = 0; j <= lineages; ++j) values[j] = -INFINITY;
  values[lineages] = 0;
  if (lineages > 1 && duration > 0) {
    bool needs_log_series = false;
    if (duration >= scale)
      status = spectral_log_probabilities (lineages, duration, scale, logarithms, values, NULL, &needs_log_series);
    else {
      double time = duration / scale, rate = pair_count (lineages);
      if (time * rate < DBL_EPSILON / 4) {
        /* The leading path term has relative error bounded by exp(rate*time)-1.
           Logarithms retain it even when duration/scale underflows. */
        double log_time = log (duration) - log (scale), value = 0;
        values[lineages] = -rate * time;
        for (size_t j = lineages - 1; j > 0; --j) {
          value += log (pair_count (j + 1)) + log_time - log ((double)(lineages - j));
          values[j] = value;
        }
      } else {
        double *rates = calloc (lineages * lineages, sizeof (*rates));
        if (!rates) return branch_error (CRPX_ERROR_ALLOCATION, "Cannot allocate the coalescent lineage rate matrix");
        for (size_t k = 2; k <= lineages; ++k) {
          rates[(k - 1) * lineages + k - 1] = -pair_count (k);
          rates[(k - 1) * lineages + k - 2] = pair_count (k);
        }
        crpx_markov *chain = NULL;
        status = crpx_markov_new (lineages, rates, &chain);
        free (rates);
        /* Each call stays within the shared evaluator's log-series budget.
           Long intervals use the spectral expression above instead. */
        size_t steps = (size_t)ceil (rate * time / 1024);
        if (!steps) steps = 1;
        /* Ordinary arithmetic is much faster for well represented counts.
           Recover very small high-count tails spectrally where stable, and
           use the log action if any remaining rare count needs it. */
        double ordinary[CRPX_COALESCENT_MAX_LINEAGES] = {0};
        ordinary[lineages - 1] = 1;
        for (size_t step = 0; step < steps && status == CRPX_OK; ++step)
          status = crpx_markov_apply_transition (chain, time / steps, false, true, ordinary, ordinary);
        if (status == CRPX_OK)
          status = spectral_log_probabilities (lineages, duration, scale, logarithms, values, ordinary, &needs_log_series);
        if (needs_log_series) {
          for (size_t j = 1; j <= lineages; ++j) values[j] = -INFINITY;
          values[lineages] = 0;
          for (size_t step = 0; step < steps && status == CRPX_OK; ++step)
            status = crpx_markov_apply_transition_log (chain, time / steps, true, values + 1, values + 1);
        }
        crpx_markov_free (chain);
      }
    }
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    double total = -INFINITY;
    for (size_t j = 1; j <= lineages; ++j) total = crpx_logspace_add (total, values[j]);
    for (size_t j = 1; j <= lineages; ++j) values[j] -= total;
  }
  for (size_t j = 0; j <= lineages; ++j) out[j] = logarithms ? values[j] : exp (values[j]);
  return CRPX_OK;
}

static crpx_status
draw_exponential_unit (crpx_uniform_function uniform, void *state, double *value)
{
  double draw;
  crpx_status status = crpx_sample_uniform (uniform, state, &draw);
  if (status != CRPX_OK)
    return branch_error (status, "A coalescent random callback must return a finite value in [0,1)");
  if (draw == 0) draw = 0x1p-54;
  *value = -log1p (-draw);
  return CRPX_OK;
}

crpx_status
crpx_coalescent_sample_branch_merger_times (size_t lineages, double duration, double scale,
                                     crpx_uniform_function uniform, void *state, double *times, size_t capacity,
                                     size_t *remaining)
{
  crpx_status status = validate_branch (lineages, duration, scale);
  if (status != CRPX_OK) return status;
  if (!remaining || (lineages > 1 && duration > 0 && (!times || capacity < lineages - 1 || !uniform)))
    return branch_error (CRPX_ERROR_INVALID_ARGUMENT, "Provide a random callback, merger-time capacity and a remaining-lineage output");
  double draws[CRPX_COALESCENT_MAX_LINEAGES], elapsed = 0;
  size_t count = lineages;
  while (count > 1 && elapsed < duration) {
    double exponential;
    status = draw_exponential_unit (uniform, state, &exponential);
    if (status != CRPX_OK) return status;
    double mean = scale / pair_count (count), wait = mean * exponential;
    if (mean == 0) wait = exp (log (scale) - log (pair_count (count)) + log (exponential));
    if (wait >= duration - elapsed) break;
    double next = elapsed + wait;
    if (!(next > elapsed) || next >= duration)
      return branch_error (CRPX_ERROR_NUMERIC, "Coalescent merger times cannot be distinguished at the supplied time scale");
    draws[lineages - count] = elapsed = next;
    --count;
  }
  if (count < lineages) memcpy (times, draws, (lineages - count) * sizeof (*times));
  *remaining = count;
  return CRPX_OK;
}

/* In fractions of the branch duration, the endpoint-conditioned density is
   proportional to exp(-sum(a_k*w_k)) on sum(w_k)<1, where a_k=(lambda_k-lambda_j)*T.
   Independent Exp(a_k+c) proposals have rejection factor exp(c*(sum(w_k)-1)).
   Choose c so their expected total is one when the unshifted waits are too long. */
static double
tilted_wait_mean (const double *means, size_t count, double shift)
{
  double sum = 0;
  for (size_t i = 0; i < count; ++i) {
    if (means[i] == 0) continue;
    double rate = 1 / means[i];
    if (rate == 0 && shift == 0) return INFINITY;
    sum += 1 / (rate + shift);
  }
  return sum;
}

crpx_status
crpx_coalescent_sample_branch_merger_times_given_final_count (size_t lineages, size_t final, double duration, double scale,
                                                 crpx_uniform_function uniform, void *state, double *times,
                                                 size_t capacity)
{
  crpx_status status = validate_branch (lineages, duration, scale);
  if (status != CRPX_OK) return status;
  if (final > lineages)
    return branch_error (CRPX_ERROR_INVALID_ARGUMENT, "A coalescent branch cannot increase its lineage count");
  size_t events = lineages - final;
  if ((lineages && !final) || (events && duration == 0))
    return branch_error (CRPX_ERROR_NOT_FOUND, "The requested coalescent endpoint has zero probability");
  if (!events) return CRPX_OK;
  if (!uniform || !times || capacity < events)
    return branch_error (CRPX_ERROR_INVALID_ARGUMENT, "Provide a random callback and one time slot for each conditioned merger");
  double log_means[CRPX_COALESCENT_MAX_LINEAGES], means[CRPX_COALESCENT_MAX_LINEAGES];
  double waits[CRPX_COALESCENT_MAX_LINEAGES];
  double log_duration = log (duration), log_ratio = log_duration - log (scale);
  for (size_t i = 0; i < events; ++i) {
    size_t k = lineages - i;
    /* Factoring the rate difference avoids cancellation at adjacent counts. */
    double difference = (double)(k - final) * (k + final - 1) / 2;
    log_means[i] = -log (difference) - log_ratio;
    means[i] = exp (log_means[i]);
  }
  double shift = 0;
  if (tilted_wait_mean (means, events, 0) > 1) {
    double low = 0, high = (double)events;
    for (unsigned step = 0; step < 64; ++step) {
      double middle = low + (high - low) / 2;
      if (middle == low || middle == high) break;
      if (tilted_wait_mean (means, events, middle) > 1) low = middle;
      else high = middle;
    }
    shift = high;
  }
  double log_shift = shift ? log (shift) : -INFINITY;
  /* Cache proposal means once. Ordinary draws then require log1p and products;
     retain log means only for time-unit ratios outside the normal exponent range. */
  for (size_t i = 0; i < events; ++i) {
    log_means[i] = -crpx_logspace_add (-log_means[i], log_shift);
    means[i] = exp (log_means[i]);
  }
  for (size_t attempt = 0; attempt < 1000000; ++attempt) {
    long double fraction = 0;
    for (size_t i = 0; i < events; ++i) {
      double exponential;
      status = draw_exponential_unit (uniform, state, &exponential);
      if (status != CRPX_OK) return status;
      double step_fraction = exponential * means[i];
      fraction += step_fraction;
      waits[i] = duration * step_fraction;
      if (means[i] < DBL_MIN || waits[i] == 0)
        waits[i] = exp (log (exponential) + log_duration + log_means[i]);
    }
    if (fraction >= 1) continue;
    if (shift) {
      double draw;
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) return branch_error (status, "Invalid uniform draw during conditioned coalescent sampling");
      if (draw && log (draw) > shift * (double)(fraction - 1)) continue;
    }
    double elapsed = 0;
    for (size_t i = 0; i < events; ++i) {
      double next = elapsed + waits[i];
      if (!(next > elapsed) || next >= duration)
        return branch_error (CRPX_ERROR_NUMERIC, "Conditioned coalescent merger times cannot be distinguished in double precision");
      waits[i] = elapsed = next;
    }
    memcpy (times, waits, events * sizeof (*times));
    return CRPX_OK;
  }
  return branch_error (CRPX_ERROR_CONVERGENCE, "Conditioned coalescent sampling exhausted 1000000 tilted proposals");
}
