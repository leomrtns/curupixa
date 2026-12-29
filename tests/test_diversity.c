/* SPDX-License-Identifier: MIT */
/* Exhaustive small subsets, direct objective calculations and a fixed-seed distribution check. */
#include <curupixa/core.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static void
close_to (double x, double y)
{ assert (fabs (x - y) <= 1e-9 * fmax (1, fabs (y))); }

static unsigned
count_bits (unsigned x)
{
  unsigned n = 0;
  while (x) {
    x &= x - 1;
    ++n;
  }
  return n;
}

static size_t
draw (crpx_rng_stream *rng, size_t n)
{
  uint64_t i;
  OK (crpx_rng_stream_range (rng, n, &i));
  return i;
}

/* Verify the achieved radii independently by enumerating all subsets on small city-block metrics. */
static void
test_distance (crpx_rng_stream *rng)
{
  for (size_t trial = 0; trial < 50; ++trial) {
    size_t n = 1 + trial % 8;
    crpx_distance_matrix_t m;
    OK (crpx_distance_matrix_new (n, &m));
    double x[8], y[8], d[8][8];
    for (size_t i = 0; i < n; ++i) {
      x[i] = trial < 8 ? 0 : draw (rng, 20);
      y[i] = trial < 8 ? 0 : draw (rng, 10);
      d[i][i] = 0;
      for (size_t j = 0; j < i; ++j) {
        d[i][j] = d[j][i] = fabs (x[i] - x[j]) + fabs (y[i] - y[j]);
        OK (crpx_distance_matrix_set (m, i, j, d[i][j]));
      }
    }
    for (int mode = 0; mode < 2; ++mode) {
      size_t ids[8], other[8];
      crpx_distance_scores steps[8];
      OK (crpx_distance_select_subset (n, n, n - 1, mode, crpx_matrix_distance, m, ids, steps));
      OK (crpx_distance_select_subset (n, n, n - 1, mode, crpx_matrix_distance, m, other, NULL));
      assert (!memcmp (ids, other, n * sizeof (size_t)));
      unsigned used = 0;
      double sum = 0, min = INFINITY;
      for (size_t k = 0; k < n; ++k) {
        size_t best = n - 1;
        double largest = -1;
        for (size_t i = 0; k && i < n; ++i)
          if (!(used & (1u << i))) {
            double v = mode ? 0 : INFINITY;
            for (size_t j = 0; j < k; ++j) v = mode ? v + d[i][ids[j]] : fmin (v, d[i][ids[j]]);
            if (v > largest) {
              best = i;
              largest = v;
            }
          }
        assert (ids[k] == best);
        used |= 1u << best;
        for (size_t j = 0; j < k; ++j) {
          sum += d[best][ids[j]];
          min = fmin (min, d[best][ids[j]]);
        }
        assert (steps[k].sum == sum && steps[k].minimum == (k ? min : 0));
        crpx_distance_scores score;
        OK (crpx_distance_subset_score (n, k + 1, ids, 0, crpx_matrix_distance, m, &score, NULL));
        assert (score.sum == sum && score.radius == steps[k].radius);
      }
    }
    for (size_t k = 1; k <= n; ++k)
      for (size_t z = 0; z <= n - k; ++z) {
        double optimum = INFINITY, near[8], radius;
        size_t ids[8];
        for (unsigned mask = 1; mask < (1u << n); ++mask)
          if (count_bits (mask) == k) {
            double sorted[8];
            for (size_t i = 0; i < n; ++i) {
              double closest = INFINITY;
              for (size_t j = 0; j < n; ++j)
                if (mask & (1u << j)) closest = fmin (closest, d[i][j]);
              size_t at = i;
              while (at && sorted[at - 1] > closest) {
                sorted[at] = sorted[at - 1];
                --at;
              }
              sorted[at] = closest;
            }
            optimum = fmin (optimum, sorted[n - 1 - z]);
          }
        OK (crpx_robust_kcenter_select (m, k, z, ids, &radius, near));
        assert (radius <= 3 * optimum);
        crpx_distance_scores score;
        OK (crpx_distance_subset_score (n, k, ids, z, crpx_matrix_distance, m, &score, NULL));
        assert (radius == score.radius);
        for (size_t i = 0; i < n; ++i) {
          double closest = INFINITY;
          for (size_t j = 0; j < k; ++j) closest = fmin (closest, d[i][ids[j]]);
          assert (near[i] == closest);
        }
      }
    crpx_distance_matrix_free (m);
  }
}

static void
test_greedy (crpx_rng_stream *rng)
{
  for (size_t trial = 0; trial < 30; ++trial) {
    enum { N = 20, D = 67, K = 12 };
    double w[D], binary[N * D], sim[N * D];
    uint64_t sets[2 * N] = {0};
    for (size_t j = 0; j < D; ++j) w[j] = draw (rng, 6);
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < D; ++j) {
        binary[i * D + j] = draw (rng, 8) == 0;
        if (binary[i * D + j]) sets[i * 2 + j / 64] |= UINT64_C (1) << (j % 64);
        sim[i * D + j] = draw (rng, 100);
      }
      sets[i * 2 + 1] |= UINT64_MAX << 3; /* Deliberately dirty padding. */
    }
    const double *weights = trial % 2 ? w : NULL;
    for (int kind = 0; kind < 3; ++kind) {
      size_t ids[K], expected[K];
      crpx_selection_step curve[K], ref[K];
      crpx_greedy_options opt = {.method = CRPX_GREEDY_FULL};
      const double *matrix = kind == 2 ? sim : binary;
      OK (crpx_facility_select (matrix, N, D, weights, K, &opt, expected, ref));
      for (int mode = 0; mode <= 2; ++mode) {
        crpx_rng_stream stream;
        crpx_rng_stream_init (&stream, 42, trial);
        opt = (crpx_greedy_options){mode, .25, &stream};
        if (kind == 0) OK (crpx_coverage_select (sets, N, D, weights, K, &opt, ids, curve));
        else OK (crpx_facility_select (matrix, N, D, weights, K, &opt, ids, curve));
        for (size_t k = 1; k <= K; ++k) {
          double total = 0, observed;
          for (size_t j = 0; j < D; ++j) {
            double max = 0;
            for (size_t i = 0; i < k; ++i) max = fmax (max, matrix[ids[i] * D + j]);
            total += max * (weights ? weights[j] : 1);
          }
          if (!kind) OK (crpx_coverage_score (sets, N, D, weights, k, ids, &observed));
          else OK (crpx_facility_score (matrix, N, D, weights, k, ids, &observed));
          assert (observed == total && curve[k - 1].objective == total);
          assert (curve[k - 1].gain == total - (k == 1 ? 0 : curve[k - 2].objective));
          if (mode != CRPX_GREEDY_STOCHASTIC) assert (expected[k - 1] == ids[k - 1] && ref[k - 1].objective == total);
        }
      }
    }
  }
}

/* Independent determinant by signed permutations of a small matrix. */
static double
determinant (const double *a, size_t n, unsigned mask)
{
  if (!mask) return 1;
  double result = 0, sign = 1;
  for (size_t j = 0; j < n; ++j)
    if (mask & (1u << j)) {
      result += sign * a[j] * determinant (a + n, n, mask ^ (1u << j));
      sign = -sign;
    }
  return result;
}

static double
gram (const double *matrix, size_t n, const size_t *ids, size_t k, bool affine)
{
  double a[36];
  size_t r = k - affine;
  for (size_t i = 0; i < r; ++i)
    for (size_t j = 0; j < r; ++j) {
      size_t x = ids[i + affine], y = ids[j + affine], o = ids[0];
      a[i * r + j] = matrix[x * n + y];
      if (affine) a[i * r + j] += matrix[o * n + o] - matrix[o * n + y] - matrix[x * n + o];
    }
  return determinant (a, r, (1u << r) - 1);
}

static void
test_geometry (crpx_rng_stream *rng)
{
  enum { N = 9, D = 6 };
  double x[N * D], kernel[N * N];
  crpx_distance_matrix_t distances;
  OK (crpx_distance_matrix_new (N, &distances));
  for (size_t trial = 0; trial < 30; ++trial) {
    for (size_t i = 0; i < N * D; ++i) x[i] = (double)draw (rng, 11) - 5;
    for (size_t i = 0; i < N; ++i)
      for (size_t j = 0; j < N; ++j) {
        double dot = 0, square = 0;
        for (size_t t = 0; t < D; ++t) {
          double a = x[i * D + t], b = x[j * D + t];
          dot += a * b;
          square += (a - b) * (a - b);
        }
        kernel[i * N + j] = dot;
        if (i > j) OK (crpx_distance_matrix_set (distances, i, j, square));
      }
    crpx_geometry g[] = {{CRPX_FEATURES, N, D, x, NULL},
                         {CRPX_KERNEL, N, N, kernel, NULL},
                         {CRPX_SQUARED_DISTANCES, N, 0, NULL, distances}};
    for (size_t type = 0; type < 3; ++type) {
      size_t ids[D + 1];
      crpx_selection_step step[D];
      if (type < 2) {
        OK (crpx_logdet_select (g + type, D, ids, step));
        for (size_t k = 1; k <= D; ++k) {
          double value;
          OK (crpx_logdet_score (g + type, k, ids, &value));
          close_to (value, step[k - 1].objective);
          close_to (value, log (gram (kernel, N, ids, k, false)));
        }
      }
      for (size_t k = 2; k <= D + 1; ++k) {
        crpx_report report;
        OK (crpx_simplex_volume_select (g + type, k, NULL, 100, ids, &report));
        assert (report.reason == CRPX_STOP_RELATIVE);
        double value;
        OK (crpx_simplex_log_volume (g + type, k, ids, &value));
        close_to (value, report.objective);
        double best = gram (kernel, N, ids, k, true);
        double expected = 0.5 * log (best);
        for (size_t j = 2; j < k; ++j) expected -= log ((double)j);
        close_to (expected, value);
        for (size_t t = 0; t < k; ++t) {
          size_t old = ids[t];
          for (size_t i = 0; i < N; ++i) {
            ids[t] = i;
            assert (gram (kernel, N, ids, k, true) <= best + 1e-5);
          }
          ids[t] = old;
        }
      }
    }
  }
  crpx_distance_matrix_free (distances);
}

static void
test_dpp (void)
{
  /* A rectangular, non-diagonal example with one zero-minor pair. */
  enum { N = 5, D = 3, K = 2, SAMPLES = 30000 };
  double x[N * D] = {1, 0, 0, 0, 2, 0, 0, 0, 3, 1, 1, 1, 2, 0, 0}, kernel[N * N];
  for (size_t i = 0; i < N; ++i)
    for (size_t j = 0; j < N; ++j) {
      double dot = 0;
      for (size_t t = 0; t < D; ++t) dot += x[i * D + t] * x[j * D + t];
      kernel[i * N + j] = dot;
    }
  crpx_geometry g[] = {{CRPX_FEATURES, N, D, x, NULL}, {CRPX_KERNEL, N, N, kernel, NULL}};
  for (size_t mode = 0; mode < 2; ++mode) {
    crpx_kdpp *model = NULL;
    OK (crpx_kdpp_new (g + mode, K, &model));
    double expected[1 << N] = {0}, total = 0;
    for (size_t i = 0; i < N; ++i)
      for (size_t j = 0; j < i; ++j) {
        size_t subset[] = {j, i};
        double weight = gram (kernel, N, subset, K, false);
        total += weight;
        expected[(1 << i) | (1 << j)] = weight;
      }
    close_to (crpx_kdpp_log_normaliser (model), log (total));
    size_t observed[1 << N] = {0};
    crpx_rng_stream a, b;
    crpx_rng_stream_init (&a, 777, 0);
    b = a;
    for (size_t t = 0; t < SAMPLES; ++t) {
      size_t ids[K], other[K];
      OK (crpx_kdpp_sample (model, &a, ids));
      OK (crpx_kdpp_sample (model, &b, other));
      assert (!memcmp (ids, other, sizeof (ids)) && ids[0] != ids[1] && ids[0] < N && ids[1] < N);
      ++observed[(1 << ids[0]) | (1 << ids[1])];
    }
    for (size_t i = 0; i < 1 << N; ++i) {
      double p = expected[i] / total;
      assert (fabs (observed[i] - p * SAMPLES) <= 7 * sqrt (p * (1 - p) * SAMPLES));
    }
    crpx_kdpp_free (model);
    assert (crpx_kdpp_new (g + mode, 4, &model) == CRPX_ERROR_RANK && !model);
  }
}

/* The discarded normal component alone makes the first exchange profitable. */
static void
test_affine_exchange (void)
{
  const double points[] = {0, 0, 1, 0, 0, 2, 0, 0};
  crpx_geometry g = {CRPX_FEATURES, 4, 2, points, NULL};
  size_t start[] = {0, 1}, ids[3];
  crpx_report report;
  OK (crpx_simplex_volume_select (&g, 2, start, 0, ids, &report));
  assert (!report.iterations && report.reason == CRPX_STOP_LIMIT);
  close_to (report.objective, 0);
  OK (crpx_simplex_volume_select (&g, 2, start, 1, ids, &report));
  assert (report.iterations == 1 && ids[0] == 2 && ids[1] == 1);
  close_to (report.objective, 0.5 * log (5));
  size_t repeated[] = {1, 1}, dependent[] = {0, 3}, outside[] = {1, 4};
  assert (crpx_simplex_volume_select (&g, 2, repeated, 1, ids, &report) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_simplex_volume_select (&g, 2, dependent, 1, ids, &report) == CRPX_ERROR_RANK);
  assert (crpx_simplex_volume_select (&g, 2, outside, 1, ids, &report) == CRPX_ERROR_INVALID_ARGUMENT);
}

/* Orthogonal rows with a repeated singular value. For k=3, the omitted row has weight
   proportional to the inverse of its squared norm. Draw after releasing the feature data. */
static void
test_wide_dpp (void)
{
  double *x = calloc (4 * 6, sizeof (double));
  assert (x);
  for (size_t i = 0; i < 4; ++i) x[i * 6 + i] = i < 2 ? 1 : 2;
  crpx_geometry g = {CRPX_FEATURES, 4, 6, x, NULL};
  crpx_kdpp *model;
  OK (crpx_kdpp_new (&g, 3, &model));
  free (x);
  close_to (crpx_kdpp_log_normaliser (model), log (40));
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 600, 7);
  size_t omitted[4] = {0};
  for (size_t i = 0; i < 10000; ++i) {
    size_t ids[3];
    OK (crpx_kdpp_sample (model, &rng, ids));
    unsigned used = 0;
    for (size_t j = 0; j < 3; ++j) {
      assert (ids[j] < 4 && !(used & (1u << ids[j])));
      used |= 1u << ids[j];
    }
    for (size_t j = 0; j < 4; ++j) omitted[j] += !(used & (1u << j));
  }
  for (size_t i = 0; i < 4; ++i) assert (fabs ((double)omitted[i] - (i < 2 ? 4000 : 1000)) < 300);
  crpx_kdpp_free (model);
}

/* Interior points cannot win a projection. The first row wins exact ties. */
static void
test_extremes (void)
{
  double x[] = {0, 0, 1, 0, 0, 1, 0.25, 0.25, 0, 1};
  crpx_geometry g = {CRPX_FEATURES, 5, 2, x, NULL};
  crpx_rng_stream a, b;
  crpx_rng_stream_init (&a, 432, 2);
  b = a;
  size_t counts[5], copy[5];
  OK (crpx_projection_extreme_counts (&g, 1024, &a, counts));
  OK (crpx_projection_extreme_counts (&g, 1024, &b, copy));
  assert (!memcmp (counts, copy, sizeof (copy)));
  assert (counts[0] && counts[1] && counts[2] && !counts[3] && !counts[4]);
  assert (counts[0] + counts[1] + counts[2] == 2048);
  assert (crpx_projection_extreme_counts (&g, 0, &a, counts) == CRPX_ERROR_INVALID_ARGUMENT);
  g.n = 1;
  OK (crpx_projection_extreme_counts (&g, 5, &a, counts));
  assert (counts[0] == 10);
}

static crpx_status
unit_gain (void *p, size_t id, double *gain)
{
  (void)p;
  (void)id;
  *gain = 1;
  return CRPX_OK;
}

static crpx_status
bad_gain (void *p, size_t id, double *gain)
{
  (void)p;
  (void)id;
  *gain = NAN;
  return CRPX_OK;
}
static crpx_status
reject (void *p, size_t id)
{
  (void)p;
  (void)id;
  return CRPX_ERROR_UNSUPPORTED;
}

static void
test_policy (void)
{
  size_t ids[3] = {0, 1, 2};
  double score;
  crpx_kdpp *model;
  const double invalid[] = {0, 1, 1, 0};
  crpx_geometry g = {CRPX_KERNEL, 2, 2, invalid, NULL};
  assert (crpx_kdpp_new (&g, 1, &model) == CRPX_ERROR_INVALID_ARGUMENT && !model);
  const double tiny[] = {1e-200, 0, 0, 1e-200};
  g = (crpx_geometry){CRPX_FEATURES, 2, 2, tiny, NULL};
  OK (crpx_logdet_score (&g, 2, ids, &score));
  close_to (score, 4 * log (1e-200));
  OK (crpx_kdpp_new (&g, 2, &model));
  close_to (crpx_kdpp_log_normaliser (model), score);
  crpx_kdpp_free (model);
  assert (crpx_submodular_select (3, 2, unit_gain, reject, NULL, NULL, ids, NULL) == CRPX_ERROR_UNSUPPORTED);
  assert (crpx_submodular_select (3, 2, bad_gain, reject, NULL, NULL, ids, NULL) == CRPX_ERROR_NUMERIC);
  assert (crpx_facility_select (invalid, 2, 2, NULL, 1, &(crpx_greedy_options){CRPX_GREEDY_STOCHASTIC, 0, NULL}, ids,
                                NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_facility_score (invalid, 2, 2, NULL, 2, (size_t[]){0, 0}, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_coverage_score (NULL, 2, 2, NULL, 2, ids, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_distance_matrix_t m;
  OK (crpx_distance_matrix_new (3, &m));
  assert (crpx_distance_select_subset (3, 2, 0, CRPX_MAXIMIN, crpx_matrix_distance, m, ids, NULL) ==
          CRPX_ERROR_NOT_FOUND);
  assert (crpx_robust_kcenter_select (m, 1, 0, ids, &score, NULL) == CRPX_ERROR_NOT_FOUND);
  crpx_distance_matrix_free (m);
}

int
main (void)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 2358, 2);
  test_distance (&rng);
  test_greedy (&rng);
  test_geometry (&rng);
  test_dpp ();
  test_extremes ();
  test_affine_exchange ();
  test_wide_dpp ();
  test_policy ();
  return 0;
}
