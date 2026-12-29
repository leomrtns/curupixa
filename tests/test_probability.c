/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include "prob_distribution.h"
#include <float.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(condition)                                                                                               \
  do {                                                                                                                 \
    if (!(condition)) {                                                                                                \
      fprintf (stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition);                                                 \
      return 1;                                                                                                        \
    }                                                                                                                  \
  } while (0)
#define CLOSE(a, b, tolerance) CHECK (fabs ((a) - (b)) <= (tolerance))

struct diagnostic {
  size_t count;
  crpx_status status;
  const char *file, *function;
  int line;
};

static void
capture_diagnostic (void *user_data, crpx_status status, const char *file, int line, const char *function)
{
  struct diagnostic *diagnostic = user_data;
  diagnostic->count++;
  diagnostic->status = status;
  diagnostic->file = file;
  diagnostic->line = line;
  diagnostic->function = function;
  errno = EDOM; /* A user callback must not overwrite the failing operation's errno. */
}

static int
check_diagnostics (void)
{
  struct diagnostic diagnostic = {0};
  crpx_status_handler previous = crpx_status_set_handler (capture_diagnostic, &diagnostic);
  crpx_status_clear_error ();
  errno = ERANGE;
  CHECK (isnan (crpx_qnorm (2, 0, 1, false)));
  CHECK (diagnostic.count == 1 && diagnostic.status == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (errno == ERANGE);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (diagnostic.line > 0 && strstr (diagnostic.file, "probability_special_internal.c"));
  CHECK (!strcmp (diagnostic.function, "crpx_qnorm"));
  CHECK (isnan (crpx_qweibull (.5, -1, 1, false)));
  CHECK (diagnostic.count == 2 && diagnostic.status == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (isnan (crpx_dchisq (1, 0, false)));
  CHECK (diagnostic.count == 3);
  CHECK (isnan (crpx_logspace_sub (1, 2)));
  CHECK (diagnostic.count == 4);
  CHECK (isnan (crpx_rng_norm (NULL, 0, 1)));
  CHECK (diagnostic.count == 5);
  CHECK (isnan (crpx_splitmix_uniform (NULL)));
  CHECK (diagnostic.count == 6);
  CHECK (isnan (crpx_log1p (-2)));
  CHECK (!(math_errhandling & MATH_ERRNO) || errno == EDOM);
  CHECK (diagnostic.count == 7 && diagnostic.status == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (isinf (crpx_expm1 (DBL_MAX)));
  CHECK (diagnostic.count == 8 && diagnostic.status == CRPX_ERROR_OVERFLOW);
  crpx_status_clear_error ();
  /* Support limits, zero densities and log-gamma poles are legitimate numerical results. */
  CHECK (crpx_qgamma (1, 2, 1, false) == INFINITY);
  CHECK (crpx_qnorm (0, 0, 1, false) == -INFINITY);
  CHECK (crpx_dgamma (0, .5, 1, false) == INFINITY);
  CHECK (crpx_dpois (-1, 2, true) == -INFINITY);
  CHECK (crpx_lgammafn (-2, NULL) == INFINITY);
  CHECK (crpx_logspace_sub (2, 2) == -INFINITY);
  CHECK (diagnostic.count == 8 && crpx_status_last_error () == CRPX_OK);
  crpx_status_set_handler (previous.callback, previous.user_data);
  return 0;
}

/* Verify every word and the final state. The third bound rejects close to half of the raw draws. */
static int
test_stream_batches (void)
{
  crpx_rng_stream s = {{0}}, scalar;
  uint64_t words[513] = {42};
  double values[513];
  CHECK (!crpx_rng_stream_valid (NULL) && !crpx_rng_stream_valid (&s));
  CHECK (crpx_rng_stream_range (&s, 7, words) == CRPX_ERROR_INVALID_ARGUMENT && words[0] == 42);
  CHECK (crpx_rng_stream_fill (&s, 1, words) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (isnan (crpx_rng_stream_double (&s)) && isnan (crpx_rng_norm (&s, 0, 1)));
  CHECK (isnan (crpx_rng_gamma (&s, 1, 1)) && isnan (crpx_rng_pois (&s, 5)));
  crpx_rng_stream_init (&s, 0, 1234);
  CHECK (crpx_rng_stream_valid (&s));
  scalar = s;
  CHECK (crpx_rng_stream_fill_range (&s, 0, 1, words) == CRPX_ERROR_INVALID_ARGUMENT && words[0] == 42);
  CHECK (crpx_rng_stream_fill_double (&s, 1, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_rng_stream_fill_double (&s, 0, NULL) == CRPX_OK);
  CHECK (crpx_rng_stream_fill (&s, SIZE_MAX, words) == CRPX_ERROR_OVERFLOW);
  CHECK (!memcmp (s.state, scalar.state, sizeof (s.state)));

  /* These scalar draws were recorded at cda8ab8. The next raw draw checks rejection consumption. */
  const uint64_t bounds[] = {1, 7, UINT64_C (0x8000000000000001), UINT64_MAX, UINT64_C (0x8000000000000001)};
  const uint64_t expected[] = {0, 4, UINT64_C (0x76531859283f24d9), UINT64_C (0xfff565040802872a),
                              UINT64_C (0x7377e3e181710139)};
  for (size_t i = 0; i < 5; ++i) {
    CHECK (crpx_rng_stream_range (&s, bounds[i], words) == CRPX_OK && words[0] == expected[i]);
  }
  CHECK (crpx_rng_stream_next (&s) == UINT64_C (0x94f813a528acd32b));

  for (size_t job = 0; job < 9; ++job) {
    crpx_rng_stream_init (&s, 123, job);
    scalar = s;
    CHECK (crpx_rng_stream_fill (&s, 513, words) == CRPX_OK);
    for (size_t j = 0; j < 513; ++j) CHECK (words[j] == crpx_rng_stream_next (&scalar));
    CHECK (crpx_rng_stream_fill_double (&s, 513, values) == CRPX_OK);
    for (size_t j = 0; j < 513; ++j) CHECK (values[j] == crpx_rng_stream_double (&scalar));
    for (size_t i = 0; i < 5; ++i) {
      CHECK (crpx_rng_stream_fill_range (&s, bounds[i], 513, words) == CRPX_OK);
      for (size_t j = 0; j < 513; ++j) {
        uint64_t x;
        CHECK (crpx_rng_stream_range (&scalar, bounds[i], &x) == CRPX_OK && x == words[j] && x < bounds[i]);
      }
    }
    CHECK (!memcmp (s.state, scalar.state, sizeof (s.state)));
  }
  crpx_rng_stream stream = {{1, 2, 3, 4}};
  crpx_rng_stream_long_jump (&stream);
  /* biomcmc-lib d3cfbfe, rng_jump_192_xoroshiro256. */
  const uint64_t jumped[] = {UINT64_C (0x096a8eb71295a400), UINT64_C (0xdbf84991e50f4516),
                             UINT64_C (0x534ee745810d2a0e), UINT64_C (0x31655ca1a2215bf1)};
  CHECK (!memcmp (stream.state, jumped, sizeof (jumped)));
  uint64_t seed = 77;
  CLOSE (crpx_splitmix_normal (&seed), -1.382079382207823, 1e-13);
  seed = 77;
  CLOSE (crpx_splitmix_gamma (&seed, 0.5), 0.008535737213344774, 1e-13);
  return 0;
}

int
main (void)
{
  CHECK (!test_stream_batches ());
  CHECK (check_diagnostics () == 0);
  CLOSE (crpx_dnorm (0, 0, 1, false), 0.39894228040143267794, 1e-16);
  CLOSE (crpx_pnorm (0, 0, 1, false), 0.5, 1e-16);
  CLOSE (crpx_qnorm (0.975, 0, 1, false), 1.959963984540054, 1e-14);
  CLOSE (crpx_pnorm (-10, 0, 1, true), -53.23128515051247, 1e-12);
  CHECK (isnan (crpx_pnorm (NAN, 0, 1, false)));
  CHECK (isnan (crpx_qgamma (0.5, INFINITY, 1, false)));
  CHECK (isnan (crpx_qlnorm (0, 0, -1, false)));
  CHECK (isnan (crpx_qlnorm (1, 0, -1, false)));
  CHECK (isnan (crpx_qlnorm (-INFINITY, 0, -1, true)));
  CHECK (isnan (crpx_qlnorm (0, 0, -1, true)));
  CHECK (isnan (crpx_qnorm (2, 0, 0, false)));
  CHECK (isnan (crpx_qnorm (1, 0, 0, true)));
  CHECK (isnan (crpx_dpois (0, -1, false)));
  for (int i = -5; i <= 5; ++i) {
    double probability = crpx_pnorm (i, 1, 2, false);
    CLOSE (crpx_qnorm (probability, 1, 2, false), i, 1e-11);
    CLOSE (crpx_qnorm (log (probability), 1, 2, true), i, 1e-11);
  }
  double shapes[] = {0.1, 0.5, 1, 2, 10, 100};
  double probabilities[] = {1e-8, 0.001, 0.1, 0.5, 0.9, 0.999};
  for (size_t i = 0; i < sizeof (shapes) / sizeof (shapes[0]); ++i)
    for (size_t j = 0; j < sizeof (probabilities) / sizeof (probabilities[0]); ++j) {
      double quantile = crpx_qgamma (probabilities[j], shapes[i], 2, false);
      CLOSE (crpx_pgamma (quantile, shapes[i], 2, false), probabilities[j], 2e-12);
      CLOSE (crpx_pgamma (quantile, shapes[i], 2, true), log (probabilities[j]), 2e-9);
    }
  for (int i = 1; i < 20; ++i) {
    double x = i / 10.0;
    CLOSE (crpx_pgamma (x, 1, 2, false), -expm1 (-2 * x), 2e-15);
    CLOSE (crpx_dgamma (x, 1, 2, false), 2 * exp (-2 * x), 2e-15);
    CLOSE (crpx_pgamma (x, 0.5, 1, false), erf (sqrt (x)), 2e-15);
  }
  CLOSE (crpx_ppois (0, 1000, true), -1000, 1e-12);
  CLOSE (crpx_ppois (0, 2, false), exp (-2), 1e-15);
  for (int lambda = 1; lambda <= 100; lambda += 11) {
    long double term = expl (-lambda), cumulative = 0;
    for (int x = 0; x < lambda + 20; ++x) {
      if (x) term *= (long double)lambda / x;
      cumulative += term;
      CLOSE (crpx_ppois (x, lambda, false), (double)cumulative, 1e-13);
      CLOSE (crpx_dpois (x, lambda, false), (double)term, 1e-14);
    }
    for (size_t j = 0; j < sizeof (probabilities) / sizeof (probabilities[0]); ++j) {
      double quantile = crpx_qpois (probabilities[j], lambda, false);
      CHECK (quantile >= 0 && quantile == floor (quantile));
      CHECK (crpx_ppois (quantile, lambda, false) >= probabilities[j] - 1e-14);
      CHECK (quantile == 0 || crpx_ppois (quantile - 1, lambda, false) < probabilities[j]);
      CHECK (crpx_qpois (log (probabilities[j]), lambda, true) == quantile);
    }
  }
  double rates[8], total = 0;
  CHECK (crpx_discrete_gamma (0.5, 0.5, rates, 8) == CRPX_OK);
  for (size_t i = 0; i < 8; ++i) { CHECK (rates[i] > 0); total += rates[i]; }
  CLOSE (total, 8, 1e-13);
  CHECK (crpx_discrete_gamma (1, DBL_MIN, rates, 8) == CRPX_OK);
  for (size_t i = 0; i < 8; ++i) CHECK (rates[i] > 0 && isfinite (rates[i]));
  CHECK (crpx_discrete_gamma (-1, 1, rates, 8) == CRPX_ERROR_INVALID_ARGUMENT);
  for (int i = 0; i <= 9; ++i) {
    double probability = crpx_pexp_dt (i, 0.3, 9, false);
    CHECK (crpx_qexp_dt (probability - 1e-15, 0.3, 9, false) == i);
  }
  CHECK (crpx_qexp_dt (1e-20, 0.3, 9, false) == 0);
  CHECK (crpx_qexp_dt (-1000, 0.3, 9, true) == 0);
  CLOSE (crpx_logspace_add (1000, 1000), 1000 + log (2), 1e-13);
  CHECK (crpx_logspace_add (-INFINITY, -INFINITY) == -INFINITY);
  CHECK (crpx_logspace_sub (2, 2) == -INFINITY);
  CHECK (isnan (crpx_logspace_sub (1, 2)));
  int sign;
  CLOSE (crpx_lgammafn (-0.5, &sign), log (2 * sqrt (3.14159265358979323846)), 1e-14);
  CHECK (sign == -1);
  /* Independent log-gamma fixtures exercise the portable MSVC path as well as Unix builds. Tiny gamma itself overflows although its
     logarithm does not; the near-overflow fixture detects premature x*log(x) overflow. */
  CLOSE (crpx_lgammafn (-1.5, &sign), .8600470153764810145, 2e-15);
  CHECK (sign == 1);
  CLOSE (crpx_lgammafn (-2.5, &sign), -.05624371649767405067, 2e-15);
  CHECK (sign == -1);
  CLOSE (crpx_lgammafn (DBL_TRUE_MIN, &sign), -log (DBL_TRUE_MIN), 1e-13);
  CHECK (sign == 1);
  CLOSE (crpx_lgammafn (-DBL_TRUE_MIN, &sign), -log (DBL_TRUE_MIN), 1e-13);
  CHECK (sign == -1);
  CLOSE (crpx_lgammafn (2.55e305, NULL) / 1.7906725941420035e308, 1, 3e-15);
  CHECK (crpx_lgammafn (2.56e305, NULL) == INFINITY);
  CLOSE (crpx_lgammafn (1, NULL), 0, 0);
  CLOSE (crpx_lgammafn (2, NULL), 0, 0);
  CLOSE (crpx_lgammafn (32, NULL), 78.09222355331531063, 3e-14);
  CLOSE (crpx_lgammafn (33, NULL), 81.55795945611503718, 3e-14);
  CHECK (crpx_lgammafn (0.0, &sign) == INFINITY && sign == 1);
  CHECK (crpx_lgammafn (-0.0, &sign) == INFINITY && sign == -1);
  CHECK (crpx_lgammafn (-2, &sign) == INFINITY && sign == 1);
  CHECK (crpx_lgammafn (INFINITY, &sign) == INFINITY && sign == 1);
  CHECK (crpx_lgammafn (-INFINITY, &sign) == INFINITY && sign == 1);
  CHECK (isnan (crpx_lgammafn (NAN, &sign)) && sign == 1);

  CLOSE (crpx_pnorm_tail (40, 0, 1, true, true), -804.60844201375378817, 2e-12);
  CLOSE (crpx_pgamma_tail (1000, 1, 1, true, true), -1000, 1e-13);
  CHECK (crpx_pnorm_tail (0, 0, 0, true, false) == 0);
  /* Independent high-precision fixtures, including tails beyond ordinary double probabilities. */
  CLOSE (crpx_pgamma (999000000, 1e9, 1, true), -504.70739622249588484486, 2e-12);
  CLOSE (crpx_qnorm (-1000000, 0, 1, true), -1414.2077829910173, 3e-12);
  CLOSE (crpx_qgamma (1e-100, 2, 1, false) / 1.4142135623730950488e-50, 1, 3e-14);
  CLOSE (crpx_qgamma (1e-20, .1, 1, false) / 6.0730483624078827e-201, 1, 2e-13);
  CLOSE (crpx_qgamma (4.0721538705556334e-95, .29839480218409703, 1, false), 0x0.0000000657116p-1022, DBL_TRUE_MIN);
  double scaled_quantile = crpx_qgamma (-100, .1, 1e-300, true);
  CLOSE (log (scaled_quantile), -309.72319651438469203609, 1e-12);
  CLOSE (crpx_pgamma (scaled_quantile, .1, 1e-300, true), -100, 1e-12);
  CLOSE (crpx_pweibull (1e-300, 2, 1, true), 2 * log (1e-300), 3e-13);
  CLOSE (log (crpx_qweibull (-1000, 2, 1, true)), -500, 1e-13);
  CLOSE (log (crpx_qexp (-1000, 1e-300, true)), -1000 - log (1e-300), 1e-13);
  for (unsigned i = 1; i < 99; i++) {
    double p = (double)i / 100, x = crpx_qweibull (p, 1.7, 2, false);
    CLOSE (crpx_pweibull (x, 1.7, 2, false), p, 3e-15);
    CLOSE (crpx_dweibull (x, 1, 2, false), crpx_dexp (x, .5, false), 2e-15);
    CLOSE (crpx_plogis (crpx_qlogis (p, 1, 2, false), 1, 2, false), p, 3e-15);
    CLOSE (crpx_pchisq (crpx_qchisq (p, 3, false), 3, false), p, 2e-14);
  }

  crpx_rng_stream stream, duplicate;
  crpx_rng_stream_init (&stream, 11, 42);
  crpx_rng_stream_init (&duplicate, 11, 42);
  for (int i = 0; i < 100; ++i) CHECK (crpx_rng_gamma (&stream, 0.5, 2) == crpx_rng_gamma (&duplicate, 0.5, 2));
  double normal_sum = 0, gamma_sum = 0, poisson_sum = 0;
  for (int i = 0; i < 10000; ++i) {
    normal_sum += crpx_rng_norm (&stream, 2, 1);
    gamma_sum += crpx_rng_gamma (&stream, 0.5, 2);
    poisson_sum += crpx_rng_pois (&stream, 10);
  }
  CLOSE (normal_sum / 10000, 2, 0.05);
  CLOSE (gamma_sum / 10000, 0.25, 0.025);
  CLOSE (poisson_sum / 10000, 10, 0.15);

  for (unsigned j = 0; j < 3; j++) {
    double lambda = j == 0 ? 1 : j == 1 ? 100 : 1000000, sum = 0, square = 0;
    for (unsigned i = 0; i < 20000; i++) {
      double x = crpx_rng_pois (&stream, lambda);
      CHECK (x >= 0 && x == floor (x));
      sum += x;
      double d = x - lambda;
      square += d * d;
    }
    CHECK (fabs (sum / 20000 - lambda) < 6 * sqrt (lambda / 20000));
    CHECK (fabs (square / 20000 / lambda - 1) < .08);
  }

  double weights[] = {0, DBL_MAX, DBL_MAX, 0};
  crpx_discrete_sampler_t sampler = NULL;
  CHECK (crpx_discrete_sampler_new (weights, 4, &sampler) == CRPX_OK);
  CHECK (crpx_discrete_sampler_size (sampler) == 4);
  CHECK (crpx_discrete_sampler_get_probability (sampler, 1, &total) == CRPX_OK && total == 0.5);
  size_t first = 0;
  for (int i = 0; i < 10000; ++i) {
    size_t index;
    CHECK (crpx_discrete_sampler_sample (sampler, &stream, &index) == CRPX_OK);
    CHECK (index == 1 || index == 2);
    first += index == 1;
  }
  CHECK (first > 4750 && first < 5250);
  crpx_discrete_sampler_free (sampler);
  double zeros[] = {0, 0};
  CHECK (crpx_discrete_sampler_new (zeros, 2, &sampler) == CRPX_ERROR_INVALID_ARGUMENT && !sampler);
  return 0;
}
