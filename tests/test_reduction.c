/* SPDX-License-Identifier: MIT */
/* Verify invariants independent of the orientation or sign of the fitted axes. */
#include "reduction.h"
#include "outliers.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <string.h>

#define OK(call) assert ((call) == CRPX_OK)

static void
random_maps (void)
{
  crpx_rng_stream a, b;
  crpx_rng_stream_init (&a, 15, 3);
  crpx_random_projection *one, *two;
  assert (crpx_random_projection_new (4, 3, 4, &a, &one) == CRPX_ERROR_INVALID_ARGUMENT && !one);
  assert (crpx_random_projection_new (SIZE_MAX, 2, 1, &a, &one) == CRPX_ERROR_OVERFLOW && !one);
  for (size_t s = 1; s <= 3; ++s) {
    b = a;
    OK (crpx_random_projection_new (4, 3, s, &a, &one));
    OK (crpx_random_projection_new (4, 3, s, &b, &two));
    /* Images of the basis vectors are columns of the random matrix. */
    double x[] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 3, 4};
    double z[15], check[15];
    OK (crpx_random_projection_transform (one, x, 5, z));
    OK (crpx_random_projection_transform (two, x, 4, check));
    OK (crpx_random_projection_transform (one, x + 16, 1, check + 12));
    assert (!memcmp (z, check, sizeof (z)));
    for (size_t i = 0; i < 4; ++i) {
      size_t count = 0;
      double norm = 0;
      for (size_t j = 0; j < 3; ++j) {
        count += z[i * 3 + j] != 0;
        norm += z[i * 3 + j] * z[i * 3 + j];
      }
      assert (count == s && fabs (norm - 1) < 1e-14);
    }
    for (size_t j = 0; j < 3; ++j) {
      double expected = 0;
      for (size_t i = 0; i < 4; ++i) expected += (i + 1) * z[i * 3 + j];
      assert (fabs (expected - z[12 + j]) < 1e-14);
    }
    x[0] = NAN;
    assert (crpx_random_projection_transform (one, x, 1, z) == CRPX_ERROR_INVALID_ARGUMENT);
    crpx_random_projection_free (one);
    crpx_random_projection_free (two);
  }
}

static void
pca (void)
{
  /* Centred rows are (+/-2,0) or (0,+/-1). At rank one the second column
     should reconstruct to its mean, including for two held-out rows. */
  double x[] = {6, 3, 2, 3, 4, 4, 4, 2}, query[] = {7, 5, 0, -2}, z[4], y[8];
  crpx_pca_reference *r;
  OK (crpx_pca_reference_new (x, 4, 2, 1, &r));
  assert (fabs (fabs (crpx_pca_axes (r)[0]) - 1) < 1e-12);
  assert (fabs (crpx_pca_standard_deviations (r)[0] - sqrt (8. / 3)) < 1e-12);
  OK (crpx_pca_transform (r, query, 2, z));
  OK (crpx_pca_reconstruct (r, z, 2, y));
  for (size_t i = 0; i < 2; ++i) {
    double score, t2, residual;
    OK (crpx_pca_score_query (r, query + 2 * i, &score, &t2, &residual));
    assert (z[i] == score);
    assert (fabs (y[2 * i] - query[2 * i]) < 1e-12 && fabs (y[2 * i + 1] - 3) < 1e-12);
    assert (fabs (residual - (i ? 25 : 4)) < 1e-12);
  }
  crpx_pca_reference_free (r);
  OK (crpx_pca_reference_new (x, 4, 2, 2, &r));
  OK (crpx_pca_transform (r, x, 4, y));
  double recovered[8];
  OK (crpx_pca_reconstruct (r, y, 4, recovered));
  for (size_t i = 0; i < 8; ++i) assert (fabs (recovered[i] - x[i]) < 1e-12);
  assert (crpx_pca_transform (r, x, SIZE_MAX, y) == CRPX_ERROR_OVERFLOW);
  crpx_pca_reference_free (r);
}

static void
truncated (void)
{
  /* Exact rank two with a redundant third sketch column, in both shapes.
     Scale the matrix across 500 orders of magnitude before power iteration. */
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 7, 0);
  double x[24], u[12], s[3], vt[12];
  for (size_t n = 4; n <= 6; n += 2) {
    size_t p = 24 / n;
    for (int sign = -1; sign <= 1; sign += 2) {
      double scale = sign < 0 ? 1e-250 : 1e250;
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < p; ++j) x[i * p + j] = scale * (1 + i * j);
      OK (crpx_svd_decompose_randomised (x, n, p, 2, 3, 2, &rng, u, s, vt));
      assert (s[0] > s[1] && s[1] > 0);
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < p; ++j) {
          double y = u[i * 2] * s[0] * vt[j] + u[i * 2 + 1] * s[1] * vt[p + j];
          assert (fabs ((y - x[i * p + j]) / scale) < 1e-11);
        }
    }
  }
  /* A rank-one approximation to a diagonal matrix should recover the largest
     singular value once power iterations suppress the smaller ones. */
  double diagonal[] = {8, 0, 0, 0, 2, 0, 0, 0, 1};
  OK (crpx_svd_decompose_randomised (diagonal, 3, 3, 1, 2, 5, &rng, u, s, vt));
  assert (fabs (s[0] - 8) < 1e-10);
  diagonal[8] = diagonal[4] = 0;
  assert (crpx_svd_decompose_randomised (diagonal, 3, 3, 2, 3, 0, &rng, u, s, vt) == CRPX_ERROR_RANK);
  assert (crpx_svd_decompose_randomised (diagonal, 3, 3, 1, 4, 2, &rng, u, s, vt) == CRPX_ERROR_INVALID_ARGUMENT);
}

static void
signed_eigenvalues (void)
{
  double a[] = {0, 2, 0, 2, 0, 0, 0, 0, 1}, values[3], v[9];
  OK (crpx_symmetric_eigen (a, 3, values, v));
  assert (fabs (values[0] - 2) < 1e-12 && fabs (values[1] - 1) < 1e-12 && fabs (values[2] + 2) < 1e-12);
  a[0] = 1;
  a[2] = a[6] = -3;
  OK (crpx_symmetric_eigen (a, 3, values, v));
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j) {
      double x = 0, dot = 0;
      for (size_t k = 0; k < 3; ++k) {
        x += v[i * 3 + k] * values[k] * v[j * 3 + k];
        dot += v[i * 3 + k] * v[j * 3 + k];
      }
      assert (fabs (x - a[i * 3 + j]) < 1e-12 && fabs (dot - (i == j)) < 1e-12);
    }
  a[1] = 7;
  assert (crpx_symmetric_eigen (a, 3, values, v) == CRPX_ERROR_INVALID_ARGUMENT);
}

static void
warn (void *data, crpx_diagnostic_level level, const char *file, int line, const char *function, const char *message)
{
  (void)file;
  (void)line;
  (void)function;
  (void)message;
  if (level == CRPX_DIAGNOSTIC_WARNING) ++*(int *)data;
}

static void
landmarks (void)
{
  /* Four corners of a square with two repeated eigenvalues. Re-embed them
     together with an additional point outside the landmarks' convex hull. */
  double x[] = {0, 0, 0, 1, 1, 1, 1, 0, 2, 3}, d[20], z[10];
  crpx_distance_matrix_t matrix;
  crpx_mds_reference *r;
  OK (crpx_distance_matrix_new (4, &matrix));
  assert (crpx_mds_reference_new (matrix, 2, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  for (size_t i = 0; i < 5; ++i)
    for (size_t j = 0; j < 4; ++j) {
      d[4 * i + j] = hypot (x[2 * i] - x[2 * j], x[2 * i + 1] - x[2 * j + 1]);
      if (i < j) OK (crpx_distance_matrix_set (matrix, i, j, d[4 * i + j]));
    }
  assert (crpx_mds_reference_new (matrix, 3, &r) == CRPX_ERROR_RANK && !r);
  OK (crpx_mds_reference_new (matrix, 2, &r));
  crpx_distance_matrix_free (matrix);
  OK (crpx_mds_transform (r, d, 5, z));
  for (size_t i = 0; i < 8; ++i) assert (fabs (z[i] - crpx_mds_coordinates (r)[i]) < 1e-12);
  for (size_t i = 0; i < 5; ++i)
    for (size_t j = 0; j < 4; ++j)
      assert (fabs (hypot (z[2 * i] - z[2 * j], z[2 * i + 1] - z[2 * j + 1]) - d[4 * i + j]) < 1e-12);
  d[0] = -1;
  assert (crpx_mds_transform (r, d, 1, z) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_mds_reference_free (r);

  /* Unit-edge cycle distances are a metric but have a negative Gram eigenvalue. */
  OK (crpx_distance_matrix_new (4, &matrix));
  OK (crpx_distance_matrix_fill (matrix, 1));
  OK (crpx_distance_matrix_set (matrix, 0, 2, 2));
  OK (crpx_distance_matrix_set (matrix, 1, 3, 2));
  int warnings = 0;
  crpx_diagnostic_handler old = crpx_diagnostic_set_handler (warn, &warnings);
  OK (crpx_mds_reference_new (matrix, 2, &r));
  crpx_diagnostic_set_handler (old.callback, old.user_data);
  assert (warnings == 1);
  const double *ev = crpx_mds_eigenvalues (r);
  assert (fabs (ev[0] - 2) < 1e-12 && fabs (ev[1] - 2) < 1e-12 && fabs (ev[3] + 1) < 1e-12);
  crpx_mds_reference_free (r);
  crpx_distance_matrix_free (matrix);
}

int
main (void)
{
  random_maps ();
  pca ();
  truncated ();
  signed_eigenvalues ();
  landmarks ();
  return 0;
}
