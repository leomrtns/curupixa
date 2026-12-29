/* SPDX-License-Identifier: MIT */
/* Check the matrix functions against analytic values and independent identities. */
#include "ctmc.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define OK(x) assert ((x) == CRPX_OK)

static void
check_binary (void)
{
  double q[] = {-2, 2, 3, -3};
  crpx_markov *m;
  OK (crpx_markov_new (2, q, &m));
  q[1] = 50;
  double signed_values[] = {-1, 2};
  OK (crpx_markov_apply_rate_matrix (m, signed_values, signed_values));
  assert (signed_values[0] == 6 && signed_values[1] == -9);
  double huge[] = {1, DBL_MAX};
  assert (crpx_markov_apply_rate_matrix (m, huge, huge) == CRPX_ERROR_OVERFLOW);
  assert (huge[0] == 1 && huge[1] == DBL_MAX);
  assert (crpx_markov_get_rate_matrix (m)[1] == 2 && crpx_markov_state_count (m) == 2 &&
          crpx_markov_positive_rate_count (m) == 2);
  double times[] = {0, 1e-12, 0.4, 40, 3000, 1e150};
  for (size_t i = 0; i < sizeof (times) / sizeof (*times); ++i) {
    double t = times[i];
    for (int b = 0; b < 2; ++b) {
      double loss = b ? 5 * t / (1 + 5 * t) : -expm1 (-5 * t);
      double p[4], expected[] = {1 - .4 * loss, .4 * loss, .6 * loss, 1 - .6 * loss};
      OK (crpx_markov_compute_transition_matrix (m, t, b, p, 4));
      for (size_t j = 0; j < 4; ++j) assert (fabs (p[j] - expected[j]) < 1e-13);
      for (int tr = 0; tr < 2; ++tr) {
        double v[] = {-1, 2};
        OK (crpx_markov_apply_transition (m, t, b, tr, v, v));
        for (size_t j = 0; j < 2; ++j) {
          double y = tr ? -expected[j] + 2 * expected[2 + j] : -expected[2 * j] + 2 * expected[2 * j + 1];
          assert (fabs (v[j] - y) < 1e-13);
        }
      }
    }
  }
  crpx_markov_free (m);
}

/* A two-state chain has one nonconstant mode with decay rate five. The
   gamma Laplace transform yields all four entries, even at extreme shapes. */
static void
check_gamma (void)
{
  const double q[] = {-2, 2, 3, -3};
  const double shapes[] = {.001, .25, 1, 1.5, 2, 5, 21.5, 1e12, 1e100};
  const double means[] = {0, 1e-12, .1, 1, 30, 1e5, 1e100};
  crpx_markov *m;
  OK (crpx_markov_new (2, q, &m));
  double p[4], exponential[4];
  for (size_t i = 0; i < sizeof (shapes) / sizeof (*shapes); ++i) {
    double shape = shapes[i];
    for (size_t j = 0; j < sizeof (means) / sizeof (*means); ++j) {
      double mean = means[j], loss = -expm1 (-shape * log1p (5 * mean / shape));
      double expected[] = {1 - .4 * loss, .4 * loss, .6 * loss, 1 - .6 * loss};
      OK (crpx_markov_compute_transition_matrix_gamma (m, mean, shape, p, 4));
      for (size_t k = 0; k < 4; ++k) assert (fabs (p[k] - expected[k]) <= 1e-12 * expected[k]);
      if (shape == 1) {
        OK (crpx_markov_compute_transition_matrix (m, mean, true, exponential, 4));
        assert (!memcmp (p, exponential, sizeof p));
      }
    }
  }
  assert (crpx_markov_compute_transition_matrix_gamma (m, -1, .1, p, 4) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_compute_transition_matrix_gamma (m, 1, 0, p, 4) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_compute_transition_matrix_gamma (m, 1, NAN, p, 4) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_compute_transition_matrix_gamma (m, 1, 1, p, 3) == CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_markov_compute_transition_matrix_gamma (m, DBL_MAX, .1, p, 4) == CRPX_ERROR_OVERFLOW);
  crpx_markov_free (m);
}

/* Below the absorbing boundary of a one-way chain the number of jumps
   equals the state. Direct negative-binomial probabilities test nonreversible
   generators with repeated eigenvalues and many successive rare transitions. */
static void
check_gamma_paths (void)
{
  enum { n = 36 };
  double q[n * n] = {0}, p[n * n];
  for (size_t i = 0; i < n - 1; ++i) {
    q[i * n + i] = -1;
    q[i * n + i + 1] = 1;
  }
  crpx_markov *m;
  OK (crpx_markov_new (n, q, &m));
  const double shapes[] = {.1, 2, 3.5, 11};
  const double scales[] = {.00001, .5, 2.5, 10, 1e3};
  for (size_t i = 0; i < sizeof (shapes) / sizeof (*shapes); ++i) {
    double shape = shapes[i];
    for (size_t j = 0; j < sizeof (scales) / sizeof (*scales); ++j) {
      double scale = scales[j], probability = exp (-shape * log1p (scale));
      OK (crpx_markov_compute_transition_matrix_gamma (m, scale * shape, shape, p, n * n));
      for (size_t h = 0; h < n - 1; ++h) {
        assert (fabs (p[h] / probability - 1) < 1e-11);
        probability *= ((shape + h) / (h + 1)) * (scale / (1 + scale));
      }
      for (size_t h = 0; h < n; ++h) {
        double sum = 0;
        for (size_t k = 0; k < n; ++k) {
          double value = p[h * n + k];
          assert (k < h ? value == 0 : value > 0);
          sum += value;
        }
        assert (fabs (sum - 1) < 1e-13);
      }
    }
  }
  crpx_markov_free (m);
}

static void
check_matrix (size_t n, const double *q)
{
  crpx_markov *m;
  OK (crpx_markov_new (n, q, &m));
  double a[64], b[64], v[8], out[8];
  assert (n <= 8);
  for (size_t i = 0; i < n; ++i) v[i] = (double)(i + 1) / n;
  for (int integrate = 0; integrate <= 1; ++integrate) {
    const double t = 1.7;
    OK (crpx_markov_compute_transition_matrix (m, t, integrate, a, n * n));
    OK (crpx_markov_compute_transition_matrix (m, 2 * t, integrate, b, n * n));
    for (size_t i = 0; i < n; ++i) {
      double sum = 0;
      for (size_t j = 0; j < n; ++j) {
        assert (a[i * n + j] >= 0);
        sum += a[i * n + j];
        /* exp(tQ)^2 = exp(2tQ), (I-tQ) R = I. */
        double x = 0;
        for (size_t k = 0; k < n; ++k) x += (integrate ? (i == k) - t * q[i * n + k] : a[i * n + k]) * a[k * n + j];
        assert (fabs (x - (integrate ? (double)(i == j) : b[i * n + j])) < 1e-13);
      }
      assert (fabs (sum - 1) < 1e-14);
    }
    for (int transpose = 0; transpose <= 1; ++transpose) {
      OK (crpx_markov_apply_transition (m, t, integrate, transpose, v, out));
      for (size_t i = 0; i < n; ++i) {
        double expected = 0;
        for (size_t j = 0; j < n; ++j) expected += (transpose ? a[j * n + i] : a[i * n + j]) * v[j];
        assert (fabs (out[i] - expected) < 1e-13);
      }
      if (integrate) continue;
      double cutoff, fast[8], error = 0;
      for (size_t j = 0; j < n; ++j) fast[j] = log (v[j]);
      OK (crpx_markov_apply_transition_log (m, t, transpose, fast, fast));
      for (size_t j = 0; j < n; ++j) assert (fabs (fast[j] - log (out[j])) < 1e-13);
      OK (crpx_markov_apply_transition_truncated (m, t, transpose, v, 1e-5, fast, &cutoff));
      assert (cutoff <= 1e-5);
      for (size_t i = 0; i < n; ++i) {
        double e = fabs (out[i] - fast[i]);
        error = transpose ? error + e : fmax (error, e);
      }
      assert (error <= cutoff * (transpose ? (n + 1) * .5 : 1) + 1e-14);
    }
  }
  /* Independent gamma durations with a common scale add their shapes. */
  double c[64];
  OK (crpx_markov_compute_transition_matrix_gamma (m, .8, .4, a, n * n));
  OK (crpx_markov_compute_transition_matrix_gamma (m, 3.2, 1.6, b, n * n));
  OK (crpx_markov_compute_transition_matrix_gamma (m, 4, 2, c, n * n));
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < n; ++j) {
      double value = 0;
      for (size_t k = 0; k < n; ++k) value += a[i * n + k] * b[k * n + j];
      assert (fabs (value - c[i * n + j]) < 1e-13);
    }
  crpx_markov_free (m);
}

/* With a one-way unit rate and an absorbing final state, state j below the
   boundary has Poisson probability. A mass-only cutoff can falsely return zero. */
static void
check_rare_paths (void)
{
  enum { N = 64 };
  double q[N * N] = {0}, p[N * N], v[N] = {0};
  for (size_t i = 0; i < N - 1; ++i) {
    q[i * N + i] = -1;
    q[i * N + i + 1] = 1;
  }
  crpx_markov *m;
  OK (crpx_markov_new (N, q, &m));
  double t = .1, probability = exp (-t);
  OK (crpx_markov_compute_transition_matrix (m, t, false, p, N * N));
  v[0] = 1;
  OK (crpx_markov_apply_transition (m, t, false, true, v, v));
  for (size_t i = 0; i < N - 1; ++i) {
    assert (fabs (v[i] / probability - 1) < 1e-13);
    assert (fabs (p[i] / probability - 1) < 1e-13);
    probability *= t / (i + 1);
  }
  double x[N] = {0}, bound;
  x[N - 2] = 1;
  OK (crpx_markov_apply_transition (m, t, false, false, x, v));
  assert (v[0] > 0 && fabs (v[0] / p[N - 2] - 1) < 1e-13);
  OK (crpx_markov_apply_transition_truncated (m, t, false, x, 1e-7, v, &bound));
  assert (bound <= 1e-7 && v[0] == 0);
  crpx_markov_free (m);
}

/* A directed chain has Poisson probabilities before the absorbing boundary.
   Check paths below the smallest double, both orientations and split intervals. */
static void
check_log_paths (void)
{
  enum { n = 182, destination = 180 };
  double *q = calloc (n * n, sizeof (*q)), v[n];
  assert (q);
  for (size_t i = 0; i < n - 1; ++i) {
    q[i * n + i] = -1;
    q[i * n + i + 1] = 1;
  }
  crpx_markov *m;
  OK (crpx_markov_new (n, q, &m));
  free (q);
  const double times[] = {1, 100, 2048};
  for (size_t i = 0; i < sizeof (times) / sizeof (*times); ++i) {
    double t = times[i];
    for (size_t j = 0; j < n; ++j) v[j] = j == destination ? 0 : -INFINITY;
    OK (crpx_markov_apply_transition_log (m, t, false, v, v));
    double expected = -t + destination * log (t);
    for (size_t j = 2; j <= destination; ++j) expected -= log ((double)j);
    assert (fabs (v[0] - expected) < 1e-10 && v[n - 1] == -INFINITY);
    if (t == 1) assert (exp (v[0]) == 0 && isfinite (v[0]));
    for (size_t j = 0; j < n; ++j) v[j] = j ? -INFINITY : -1000;
    OK (crpx_markov_apply_transition_log (m, t, true, v, v));
    assert (fabs (v[destination] - (expected - 1000)) < 1e-10);
  }
  for (size_t j = 0; j < n; ++j) v[j] = -INFINITY;
  OK (crpx_markov_apply_transition_log (m, 1, false, v, v));
  for (size_t j = 0; j < n; ++j) assert (v[j] == -INFINITY);
  crpx_markov_free (m);

  double tiny[] = {-DBL_MIN, DBL_MIN, 0, 0}, impulse[] = {-INFINITY, 0};
  OK (crpx_markov_new (2, tiny, &m));
  OK (crpx_markov_apply_transition_log (m, DBL_MIN, false, impulse, impulse));
  assert (fabs (impulse[0] - 2 * log (DBL_MIN)) < 1e-11);
  crpx_markov_free (m);
}

/* Check both action directions without allocating a dense transition matrix. */
static void
check_limit (void)
{
  size_t n = CRPX_CTMC_MAX_STATES;
  double *q = calloc (n * n, sizeof (*q)), v[CRPX_CTMC_MAX_STATES];
  assert (q);
  for (size_t i = 0; i < n; ++i) {
    q[i * n + i] = (i && i + 1 < n) ? -2 : -1;
    if (i) q[i * n + i - 1] = 1;
    if (i + 1 < n) q[i * n + i + 1] = 1;
    v[i] = 1;
  }
  crpx_markov *m;
  OK (crpx_markov_new (n, q, &m));
  free (q);
  for (int b = 0; b < 2; ++b) {
    OK (crpx_markov_apply_transition (m, 1, b, b, v, v));
    for (size_t i = 0; i < n; ++i) assert (fabs (v[i] - 1) < 1e-13);
  }
  crpx_markov_free (m);
}

static void
check_invalid (void)
{
  crpx_markov *m;
  double q[] = {-1, 1, 2, -2}, v[] = {7, 9}, p[4];
  assert (crpx_markov_new (0, q, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  assert (crpx_markov_new (CRPX_CTMC_MAX_STATES + 1, q, &m) == CRPX_ERROR_OUT_OF_RANGE && !m);
  q[0] = -2;
  assert (crpx_markov_new (2, q, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  q[0] = -1;
  q[1] = -1;
  assert (crpx_markov_new (2, q, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  q[1] = NAN;
  assert (crpx_markov_new (2, q, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
  q[1] = 1;
  OK (crpx_markov_new (2, q, &m));
  assert (crpx_markov_compute_transition_matrix (m, 1, false, p, 3) == CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_markov_compute_transition_matrix (m, -1, false, p, 4) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_apply_transition (m, DBL_MAX, false, false, v, v) == CRPX_ERROR_OVERFLOW);
  assert (crpx_markov_apply_transition (m, NAN, false, false, v, v) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_apply_transition_truncated (m, 100, false, v, 1e-6, v, p) == CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_markov_apply_transition_truncated (m, 1, false, v, 0, v, p) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_markov_apply_transition_log (m, 1025, true, v, v) == CRPX_ERROR_OUT_OF_RANGE);
  double bad[] = {INFINITY, 0};
  assert (crpx_markov_apply_transition_log (m, 0, true, bad, v) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_markov_apply_transition_log (m, 0, false, v, v));
  assert (v[0] == 7 && v[1] == 9);
  crpx_markov_free (m);
  crpx_markov_free (NULL);
}

static void
check_markov_fits (void)
{
  double counts[] = {6, 2, 1, 3}, p[4];
  OK (crpx_markov_fit_probabilities_from_pair_counts (2, counts, 0, p));
  assert (p[0] == .75 && p[1] == .25 && p[2] == .25 && p[3] == .75);
  counts[0] = counts[1] = 0;
  assert (crpx_markov_fit_probabilities_from_pair_counts (2, counts, 0, p) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_markov_fit_probabilities_from_pair_counts (2, counts, 1, counts));
  assert (counts[0] == .5 && counts[1] == .5 && counts[2] == 2. / 6);
  double jumps[] = {0, 6, 2, 0}, time[] = {3, 1}, pi[] = {1, 3}, q[4];
  OK (crpx_markov_fit_rates_from_jump_counts_and_times (2, jumps, time, NULL, q));
  assert (q[0] == -2 && q[1] == 2 && q[2] == 2 && q[3] == -2);
  OK (crpx_markov_fit_rates_from_jump_counts_and_times (2, jumps, time, pi, q));
  assert (fabs (q[1] - 2.4) < 1e-14 && fabs (q[2] - .8) < 1e-14);
  assert (q[0] == -q[1] && q[3] == -q[2]);
  time[1] = 0;
  assert (crpx_markov_fit_rates_from_jump_counts_and_times (2, jumps, time, pi, q) == CRPX_ERROR_INVALID_ARGUMENT);
}

/* An application can update its estimators, constructors and readers independently. */
static void
check_markov_compatibility (void)
{
  const double pairs[] = {6, 2, 1, 3}, jumps[] = {0, 6, 2, 0}, hours[] = {3, 1};
  double old_result[4], new_result[4];
  OK (crpx_transition_estimate (2, pairs, 0, old_result));
  OK (crpx_markov_fit_probabilities_from_pair_counts (2, pairs, 0, new_result));
  assert (!memcmp (old_result, new_result, sizeof new_result));

  OK (crpx_ctmc_estimate_generator (2, jumps, hours, NULL, old_result));
  OK (crpx_markov_fit_rates_from_jump_counts_and_times (2, jumps, hours, NULL, new_result));
  assert (!memcmp (old_result, new_result, sizeof new_result));
  crpx_ctmc *chain = NULL;
  OK (crpx_markov_new (2, old_result, &chain));
  assert (crpx_markov_get_rate_matrix (chain) == crpx_ctmc_generator (chain));
  crpx_ctmc_free (chain);
}

int
main (void)
{
  check_markov_fits ();
  check_markov_compatibility ();
  check_invalid ();
  check_binary ();
  check_gamma ();
  check_gamma_paths ();
  check_limit ();
  /* A one-way ring has no short cut to the previous state. Test the
     geometric series against direct elimination, including its tiny tail. */
  enum { n = 45 };
  double ring[n * n] = {0}, column[n] = {1}, p[n * n];
  for (size_t i = 0; i < n; ++i) {
    ring[i * n + i] = -1;
    ring[i * n + (i + 1) % n] = 1;
  }
  crpx_markov *m;
  OK (crpx_markov_new (n, ring, &m));
  OK (crpx_markov_compute_transition_matrix (m, .5, true, p, n * n));
  OK (crpx_markov_apply_transition (m, .5, true, false, column, column));
  for (size_t i = 0; i < n; ++i) assert (fabs (column[i] / p[i * n] - 1) < 1e-12);
  double v[n];
  OK (crpx_markov_apply_rate_matrix (m, column, v));
  for (size_t i = 0; i < n; ++i) assert (v[i] == column[(i + 1) % n] - column[i]);
  crpx_markov_free (m);
  check_rare_paths ();
  check_log_paths ();
  double dense[] = {-2, 1, 1, 0, -1, 1, 2, 1, -3};
  double zero[] = {0};
  double ordered[] = {-3, 3, 0, 0, 2, -3, 1, 0, 0, 4, -4, 0, 0, 0, 0, 0};
  check_matrix (3, dense);
  check_matrix (1, zero);
  check_matrix (4, ordered);
  return 0;
}
