/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "empirical_statistics.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>

static void
close_to (double value, double expected, double tolerance)
{
  assert (isfinite (value) && fabs (value - expected) < tolerance);
}

int
main (void)
{
  /* Exponential and bounded-uniform tails have closed-form survival functions. */
  crpx_pareto_tail model = {100, 20, 2, 0, 3, .2};
  double p, logp;
  assert (crpx_pareto_tail_probability (&model, 8, &p, &logp) == CRPX_OK);
  close_to (p, .2 * exp (-2), 1e-14);
  close_to (logp, log (.2) - 2, 1e-14);
  model.shape = -.5;
  assert (crpx_pareto_tail_probability (&model, 5, &p, &logp) == CRPX_OK);
  close_to (p, .05, 1e-14);
  assert (crpx_pareto_tail_probability (&model, 9, &p, &logp) == CRPX_OK);
  assert (p == 0 && isinf (logp) && logp < 0);
  double samples[10000];
  for (size_t i = 0; i < 10000; ++i) samples[i] = -2 * log1p (-(i + .5) / 10000);
  assert (crpx_pareto_tail_fit (samples, 10000, 0, 20, &model) == CRPX_OK);
  close_to (model.shape, 0, .002);
  close_to (model.scale, 2, .002);
  model.threshold = 123;
  for (size_t i = 0; i < 10000; ++i) samples[i] = 1;
  assert (crpx_pareto_tail_fit (samples, 10000, 0, 20, &model) == CRPX_ERROR_UNSUPPORTED);
  assert (model.threshold == 123); /* Failure retains caller output. */

  double effects[] = {-4, -1, 0, 1, 4}, errors[] = {1, 1, 1, 1, 1}, scales[] = {0, .5, 2, 4};
  crpx_shrinkage_result *fit = NULL, *penalised = NULL;
  assert (crpx_normal_shrinkage_fit (effects, errors, 5, scales, 1, 2000, 1e-10, 1, &fit) == CRPX_OK);
  for (size_t i = 0; i < 5; ++i) {
    assert (fit->mean[i] == 0 && fit->standard_deviation[i] == 0);
    assert (fit->local_false_sign_rate[i] == 1 && fit->local_false_discovery_rate[i] == 1);
  }
  assert (fit->converged && fit->weights[0] == 1);
  crpx_shrinkage_result_free (fit);
  assert (crpx_normal_shrinkage_fit (effects, errors, 5, scales, 4, 10000, 1e-10, 1, &fit) == CRPX_OK);
  assert (crpx_normal_shrinkage_fit (effects, errors, 5, scales, 4, 10000, 1e-10, 10, &penalised) == CRPX_OK);
  assert (penalised->weights[0] > fit->weights[0]);
  crpx_shrinkage_result_free (penalised);
  double sum = 0;
  for (size_t j = 0; j < 4; ++j) sum += fit->weights[j];
  close_to (sum, 1, 1e-14);
  for (size_t i = 0; i < 5; ++i) {
    assert (fabs (fit->mean[i]) <= fabs (effects[i]));
    close_to (fit->mean[i], -fit->mean[4 - i], 1e-14);
    assert (fit->local_false_sign_rate[i] >= 0 && fit->local_false_sign_rate[i] <= 1);
    /* Recompute the posterior directly with elementary normal densities, independently of the log-space implementation. */
    double mass = 0, mean = 0, second = 0;
    for (size_t j = 0; j < 4; ++j) {
      double var = 1 + scales[j] * scales[j], fraction = (var - 1) / var;
      double weight = fit->weights[j] * exp (-effects[i] * effects[i] / (2 * var)) / sqrt (var);
      mass += weight;
      mean += weight * fraction * effects[i];
      second += weight * (fraction + fraction * fraction * effects[i] * effects[i]);
    }
    close_to (fit->mean[i], mean / mass, 1e-12);
    close_to (fit->standard_deviation[i], sqrt (second / mass - mean * mean / (mass * mass)), 1e-12);
  }
  crpx_shrinkage_result_free (fit);
  assert (crpx_normal_shrinkage_fit (effects, errors, 5, scales, 4, 1, 1e-12, 1, &fit) == CRPX_OK);
  assert (!fit->converged && fit->iterations == 1);
  crpx_shrinkage_result_free (fit);
  errors[0] = 0;
  assert (crpx_normal_shrinkage_fit (effects, errors, 5, scales, 4, 10, 1e-10, 1, &fit) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !fit);
  return 0;
}
