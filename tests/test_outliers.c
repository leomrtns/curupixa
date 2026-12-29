/* SPDX-License-Identifier: MIT */
#include <curupixa/core.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)
#define CLOSE(a, b) assert (fabs ((a) - (b)) < 1e-10)

static int
order (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

/* Compare both implicit order statistics with a materialised triangle. */
static void
test_scales (void)
{
  double x[50], all[1250], medians[50], row[50], q, s;
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 33, 0);
  for (size_t n = 2; n <= 50; ++n)
    for (size_t trial = 0; trial < 24; ++trial) {
      for (size_t i = 0; i < n; ++i)
        x[i] = trial % 2 ? crpx_rng_stream_double (&rng) : (double)(crpx_rng_stream_next (&rng) % (trial + 1));
      size_t used = 0;
      for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
          row[j] = fabs (x[i] - x[j]);
          if (i < j) all[used++] = row[j];
        }
        qsort (row, n, sizeof (double), order);
        medians[i] = row[n / 2];
      }
      qsort (all, used, sizeof (double), order);
      qsort (medians, n, sizeof (double), order);
      OK (crpx_robust_scales (x, n, &q, &s));
      size_t h = n / 2 + 1;
      CLOSE (q, 2.219144465985076 * all[h * (h - 1) / 2 - 1]);
      CLOSE (s, 1.1926 * medians[(n - 1) / 2]);
    }
  assert (crpx_robust_scales (x, 1, &q, &s) == CRPX_ERROR_INVALID_ARGUMENT);
}

static void
test_projections (void)
{
  double x[] = {1, 2, 2, 2, 3, 2, 4, 2, 5, 2}, v[] = {1, -1}, query[] = {4, 2};
  crpx_projection_reference *r;
  crpx_projection_summary s;
  crpx_projection_score d[2];
  OK (crpx_projection_reference_new (x, 5, 2, NULL, 2, &r));
  OK (crpx_projection_score_query (r, query, d, &s));
  assert (d[0].lower == 4 && d[0].upper == 2 && d[1].lower == 5 && d[1].upper == 5);
  CLOSE (d[0].mad, 1);
  CLOSE (s.outlyingness, 0.6744897501960817);
  CLOSE (s.depth, 0.4);
  CLOSE (s.ecod, log (2.5));
  double histogram;
  OK (crpx_projection_histogram_score (r, query, 2, &histogram));
  CLOSE (histogram, log (10.0 / 3));
  query[1] = 3;
  OK (crpx_projection_histogram_score (r, query, 2, &histogram));
  assert (isinf (histogram));
  OK (crpx_projection_score_query (r, query, d, &s));
  assert (isinf (s.ecod) && isinf (s.outlyingness) && !s.depth);
  crpx_projection_reference_free (r);
  OK (crpx_projection_reference_new (x, 5, 2, v, 1, &r));
  v[0] = 0;
  OK (crpx_projection_score_query (r, query, d, &s));
  CLOSE (d[0].median, 1);
  CLOSE (s.outlyingness, 0);
  crpx_projection_reference_free (r);
  v[1] = 0;
  assert (crpx_projection_reference_new (x, 5, 2, v, 1, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  for (int shift = 0; shift <= 2; shift += 2) {
    /* Perfect symmetry is invariant under translating the observations. */
    double balanced[10], ends[] = {shift, 8 + shift};
    for (size_t i = 0; i < 5; ++i) balanced[2 * i] = balanced[2 * i + 1] = 2 * i + shift;
    OK (crpx_projection_reference_new (balanced, 5, 2, NULL, 2, &r));
    OK (crpx_projection_score_query (r, ends, NULL, &s));
    CLOSE (s.ecod, 2 * log (5));
    crpx_projection_reference_free (r);
  }
  crpx_conformal_reference *c;
  double scores[] = {1, 2, 2, INFINITY}, p;
  OK (crpx_conformal_reference_new (scores, 4, &c));
  OK (crpx_conformal_upper_tail (c, 2, &p));
  CLOSE (p, 0.8);
  OK (crpx_conformal_upper_tail (c, INFINITY, &p));
  CLOSE (p, 0.4);
  crpx_conformal_reference_free (c);
}

static void
test_geometry (void)
{
  double x[] = {1, 0, 2, 0, 3, 0}, y[] = {4, 3}, z[1], t, q;
  crpx_pca_reference *model;
  OK (crpx_pca_reference_new (x, 3, 2, 1, &model));
  OK (crpx_pca_score_query (model, y, z, &t, &q));
  CLOSE (t, 4);
  CLOSE (fabs (z[0]), 2);
  CLOSE (q, 9);
  y[0] = 1e10;
  OK (crpx_pca_score_query (model, y, z, &t, &q));
  CLOSE (q, 9);
  crpx_pca_reference_free (model);
  assert (crpx_pca_reference_new (x, 3, 2, 2, &model) == CRPX_ERROR_RANK && !model);
  double cov[] = {4, 2, 2, 2}, work[2], mean[] = {1, 1}, query[] = {3, 4}, logp;
  crpx_covariance *c;
  OK (crpx_covariance_new (cov, 2, &c));
  OK (crpx_mahalanobis_squared (c, mean, query, work, &t, &logp));
  CLOSE (t, 5);
  CLOSE (logp, -2.5 - log (2) - log (2 * acos (-1)));
  crpx_covariance_free (c);
  OK (crpx_sample_covariance_new (x, 3, 2, 1, 1, mean, &c));
  CLOSE (mean[0], 2);
  CLOSE (mean[1], 0);
  OK (crpx_mahalanobis_squared (c, mean, query, work, &t, NULL));
  CLOSE (t, 16.5);
  crpx_covariance_free (c);
  double tied[] = {1, 1, 2, 2}, offset[] = {1e16, 1e16 + 2};
  assert (crpx_sample_covariance_new (tied, 2, 2, 0, 0, mean, &c) != CRPX_OK && !c);
  OK (crpx_sample_covariance_new (tied, 2, 2, 0.2, 0, mean, &c));
  crpx_covariance_free (c);
  /* The mathematical mean lies between two representable doubles. */
  OK (crpx_sample_covariance_new (offset, 2, 1, 0, 0, mean, &c));
  CLOSE (c->lower[0], sqrt (2));
  crpx_covariance_free (c);
  OK (crpx_pca_reference_new (offset, 2, 1, 1, &model));
  OK (crpx_pca_score_query (model, offset, z, &t, &q));
  CLOSE (t, 0.5);
  crpx_pca_reference_free (model);
  double d[] = {0, 1};
  OK (crpx_gaussian_kernel_log_density (d, 2, 2, 1, &logp));
  CLOSE (logp, log ((1 + exp (-0.5)) / (4 * acos (-1))));
}

static crpx_status
distance (void *data, size_t i, size_t j, double *d)
{
  double *x = data;
  if (!data) return CRPX_ERROR_IO;
  *d = fabs (x[i] - x[j]);
  return CRPX_OK;
}

static crpx_status
linear (void *data, size_t i, size_t j, double *k)
{
  double *x = data;
  *k = x[i] * x[j];
  return CRPX_OK;
}

static void
test_contrasts (void)
{
  double x[] = {0, 2, 1, 2, 3}, ks, w, e, result;
  OK (crpx_empirical_distances (x, 2, x + 2, 3, &ks, &w, &e));
  CLOSE (ks, 0.5);
  CLOSE (w, 1);
  CLOSE (e, 7.0 / 9);
  OK (crpx_two_sample_score (2, 3, distance, x, CRPX_ENERGY_DISTANCE, false, &result));
  CLOSE (result, e);
  OK (crpx_two_sample_score (2, 3, linear, x, CRPX_MMD_SQUARED, false, &result));
  CLOSE (result, 1);
  OK (crpx_two_sample_score (2, 3, linear, x, CRPX_MMD_SQUARED, true, &result));
  CLOSE (result, -1.0 / 3);
  assert (crpx_two_sample_score (2, 3, distance, NULL, CRPX_ENERGY_DISTANCE, true, &result) == CRPX_ERROR_IO);
}

static void
test_forest (void)
{
  double x[] = {0, 0, 0, 0, 0, 1}, score, centre;
  size_t leaves[32], repeat[32];
  for (int i = 0; i < 2; ++i) {
    crpx_rng_stream rng;
    crpx_rng_stream_init (&rng, 17, 2);
    crpx_isolation_forest *f;
    OK (crpx_isolation_forest_new (x, 6, 1, 4, 32, &rng, &f));
    OK (crpx_isolation_forest_score_query (f, x, NULL, &centre));
    OK (crpx_isolation_forest_score_query (f, x + 5, i ? repeat : leaves, &score));
    assert (score > centre);
    crpx_isolation_forest_free (f);
    OK (crpx_isolation_forest_new (x, 5, 1, 5, 1, &rng, &f));
    OK (crpx_isolation_forest_score_query (f, x, NULL, &score));
    CLOSE (score, 0.5);
    crpx_isolation_forest_free (f);
  }
  assert (!memcmp (leaves, repeat, sizeof (leaves)));
}

static void
test_glosh (void)
{
  crpx_graph_edge edges[] = {{0, 1, 1}, {1, 2, 4}, {2, 3, 2}, {3, 4, 8}};
  crpx_spanning_forest mst = {5, 4, 1, edges, 15};
  crpx_hdbscan *fit;
  double s[5];
  OK (crpx_hdbscan_fit_from_mst (&mst, 2, CRPX_HDBSCAN_LEAF, false, &fit));
  OK (crpx_hdbscan_glosh (fit, s));
  for (size_t i = 0; i < 4; ++i) CLOSE (s[i], 0);
  CLOSE (s[4], 0.875);
  crpx_hdbscan_free (fit);
  edges[0].weight = 0;
  OK (crpx_hdbscan_fit_from_mst (&mst, 2, CRPX_HDBSCAN_EOM, false, &fit));
  OK (crpx_hdbscan_glosh (fit, s));
  CLOSE (s[0], 0);
  CLOSE (s[4], 1);
  crpx_hdbscan_free (fit);
}

int
main (void)
{
  test_scales ();
  test_projections ();
  test_geometry ();
  test_contrasts ();
  test_forest ();
  test_glosh ();
  return 0;
}
