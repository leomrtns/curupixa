/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file reduction.c
    \brief Random projections, approximate low-rank factors and distance coordinates.
    PCA uses the reference shared with outlier scores in outliers.c. */
#include "reduction.h"
#include "numerics_internal.h"
#include "prob_distribution.h"
#include <string.h>

static crpx_status
reduction_error (crpx_status status, const char *function, const char *message)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, function, message);
  return crpx_status_report (status, __FILE__, __LINE__, function);
}

struct crpx_random_projection {
  size_t p, r, s;
  double *dense;
  size_t *index;
};

void
crpx_random_projection_free (crpx_random_projection *projection)
{
  if (projection) {
    free (projection->dense);
    free (projection->index);
    free (projection);
  }
}

crpx_status
crpx_random_projection_new (size_t p, size_t r, size_t s, crpx_rng_stream *rng, crpx_random_projection **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!p || !s || s > r || !crpx_rng_stream_valid (rng))
    return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                            "Supply a seeded stream, positive dimensions and 1..r nonzeros per input feature.");
  if (p > SIZE_MAX / sizeof (double) / s || r > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_random_projection *a = calloc (1, sizeof (*a));
  if (!a) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  a->p = p;
  a->r = r;
  a->s = s;
  if (s == r) {
    /* Dense rows are contiguous for repeated scaled vector additions. */
    a->dense = malloc (p * r * sizeof (double));
    if (!a->dense) goto fail;
    double scale = 1 / sqrt ((double)r);
    for (size_t i = 0; i < p * r; ++i) a->dense[i] = crpx_rng_stream_next (rng) >> 63 ? scale : -scale;
  } else {
    /* A partial Fisher-Yates shuffle of any permutation gives uniform distinct
       destinations. Reuse the permutation between columns. Pack the sign in bit 0. */
    a->index = malloc (p * s * sizeof (size_t));
    if (!a->index) goto fail;
    size_t *order = malloc (r * sizeof (*order));
    if (!order) goto fail;
    for (size_t j = 0; j < r; ++j) order[j] = j;
    for (size_t i = 0; i < p; ++i)
      for (size_t j = 0; j < s; ++j) {
        uint64_t draw;
        crpx_status status = crpx_rng_stream_range (rng, r - j, &draw);
        if (status != CRPX_OK) {
          free (order);
          crpx_random_projection_free (a);
          return status;
        }
        size_t k = j + (size_t)draw, dest = order[k];
        order[k] = order[j];
        order[j] = dest;
        a->index[i * s + j] = 2 * dest + (crpx_rng_stream_next (rng) >> 63);
      }
    free (order);
  }
  *out = a;
  return CRPX_OK;
fail:
  crpx_random_projection_free (a);
  return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
}

crpx_status
crpx_random_projection_transform (const crpx_random_projection *a, const double *x, size_t n, double *coordinates)
{
  if (!a || !coordinates || !crpx_numerics_valid (x, n, a->p))
    return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply finite rows of the original feature width.");
  if (n > SIZE_MAX / sizeof (double) / a->r) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double scale = 1 / sqrt ((double)a->s);
  for (size_t i = 0; i < n; ++i) {
    double *z = coordinates + i * a->r;
    memset (z, 0, a->r * sizeof (double));
    for (size_t j = 0; j < a->p; ++j) {
      double v = x[i * a->p + j];
      if (!v) continue;
      if (a->dense) {
        const double *row = a->dense + j * a->r;
        for (size_t k = 0; k < a->r; ++k) z[k] += v * row[k];
      } else {
        v *= scale;
        for (size_t k = 0; k < a->s; ++k) {
          size_t code = a->index[j * a->s + k];
          z[code >> 1] += code & 1 ? v : -v;
        }
      }
    }
    if (!crpx_numerics_valid (z, 1, a->r)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  }
  return CRPX_OK;
}

/* Multiply a narrow block by A or A' without forming A'A. Scale the input
   once per entry to keep even powers of very small or large matrices usable. */
static void
sketch_product (const double *a, size_t n, size_t p, double scale, const double *in, size_t l, bool transpose,
                double *out)
{
  memset (out, 0, (transpose ? p : n) * l * sizeof (double));
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < p; ++j) {
      double value = a[i * p + j] / scale;
      const double *x = in + (transpose ? i : j) * l;
      double *y = out + (transpose ? j : i) * l;
      for (size_t k = 0; k < l; ++k) y[k] += value * x[k];
    }
}

/* Two passes of modified Gram-Schmidt prevent strong singular directions from
   swamping the others. A redundant sketch column stays zero in later passes. */
static void
orthogonalise (double *q, size_t rows, size_t l)
{
  double energy = 0;
  for (size_t i = 0; i < rows * l; ++i) energy += q[i] * q[i];
  double threshold = 16 * DBL_EPSILON * sqrt (energy);
  for (size_t k = 0; k < l; ++k) {
    for (size_t pass = 0; pass < 2; ++pass)
      for (size_t j = 0; j < k; ++j) {
        long double dot = 0;
        for (size_t i = 0; i < rows; ++i) dot += (long double)q[i * l + k] * q[i * l + j];
        for (size_t i = 0; i < rows; ++i) q[i * l + k] -= (double)dot * q[i * l + j];
      }
    double norm = 0;
    for (size_t i = 0; i < rows; ++i) norm = hypot (norm, q[i * l + k]);
    double multiplier = norm > threshold ? 1 / norm : 0;
    for (size_t i = 0; i < rows; ++i) q[i * l + k] *= multiplier;
  }
}

crpx_status
crpx_svd_decompose_randomised (const double *a, size_t n, size_t p, size_t rank, size_t l, size_t power_steps,
                               crpx_rng_stream *rng, double *u, double *s, double *vt)
{
  if (!rank || rank > l || l > n || l > p || !u || !s || !vt || !crpx_rng_stream_valid (rng) ||
      !crpx_numerics_valid (a, n, p))
    return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                            "Supply finite data, a seeded stream and rank <= sketch width <= min(rows, columns).");
  double scale = 0;
  for (size_t i = 0; i < n * p; ++i) scale = fmax (scale, fabs (a[i]));
  if (!scale) return reduction_error (CRPX_ERROR_RANK, __func__, "The input matrix has zero rank.");
  double *z = malloc (p * l * sizeof (double)), *q = malloc (n * l * sizeof (double));
  double *left = malloc (p * l * sizeof (double)), *values = malloc (l * sizeof (double)),
         *right = malloc (l * l * sizeof (double));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!z || !q || !left || !values || !right) goto done;
  for (size_t i = 0; i < p * l; ++i) z[i] = crpx_rng_norm (rng, 0, 1);
  for (size_t step = 0;; ++step) {
    sketch_product (a, n, p, scale, z, l, false, q);
    orthogonalise (q, n, l);
    sketch_product (a, n, p, scale, q, l, true, z);
    if (step == power_steps) break;
    orthogonalise (z, p, l);
  }
  /* Z=A'Q. If Z=L S R', the approximation Q Z' has factors (Q R) S L'. */
  status = crpx_svd_decompose_array (z, p, l, left, values, right, NULL, NULL);
  if (status != CRPX_OK) goto done;
  if (values[rank - 1] <= 16 * DBL_EPSILON * values[0]) {
    status = CRPX_ERROR_RANK;
    goto done;
  }
  for (size_t j = 0; j < rank; ++j) {
    s[j] = values[j] * scale;
    if (!(s[j] > 0) || !isfinite (s[j])) {
      status = CRPX_ERROR_NUMERIC;
      goto done;
    }
    for (size_t k = 0; k < p; ++k) vt[j * p + k] = left[k * l + j];
    for (size_t i = 0; i < n; ++i) {
      double sum = 0;
      for (size_t k = 0; k < l; ++k) sum += q[i * l + k] * right[j * l + k];
      u[i * rank + j] = sum;
    }
  }
done:
  free (q);
  free (z);
  free (left);
  free (right);
  free (values);
  if (status == CRPX_ERROR_RANK)
    return reduction_error (status, __func__, "Insufficient numerical rank. Reduce the rank or increase sketch width.");
  return CRPX_REPORT_STATUS (status);
}

/* Jacobi rotations keep the sign of each eigenvalue, including when positive
   and negative eigenvalues have the same magnitude. An SVD alone loses it. */
static void
rotate_pair (double *a, double *vectors, size_t n, size_t p, size_t q)
{
  double off = a[p * n + q], diff = a[q * n + q] - a[p * n + p];
  double t = 2 * off / (diff + copysign (hypot (diff, 2 * off), diff));
  double c = 1 / hypot (1, t), s = t * c;
  a[p * n + p] -= t * off;
  a[q * n + q] += t * off;
  a[p * n + q] = a[q * n + p] = 0;
  for (size_t k = 0; k < n; ++k) {
    if (k != p && k != q) {
      double x = a[k * n + p], y = a[k * n + q];
      a[k * n + p] = a[p * n + k] = c * x - s * y;
      a[k * n + q] = a[q * n + k] = s * x + c * y;
    }
    double x = vectors[k * n + p], y = vectors[k * n + q];
    vectors[k * n + p] = c * x - s * y;
    vectors[k * n + q] = s * x + c * y;
  }
}

static crpx_status
symmetric_eigen (double *a, size_t n, double *values, double *vectors)
{
  double scale = 0;
  for (size_t i = 0; i < n * n; ++i) scale = fmax (scale, fabs (a[i]));
  if (scale)
    for (size_t i = 0; i < n * n; ++i) a[i] /= scale;
  memset (vectors, 0, n * n * sizeof (double));
  for (size_t i = 0; i < n; ++i) vectors[i * n + i] = 1;
  /* The threshold refers to the largest input magnitude. The eigenvectors of
     a repeated eigenvalue span a subspace and need no particular orientation. */
  for (size_t sweep = 0; sweep < 100; ++sweep) {
    bool changed = false;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i + 1; j < n; ++j)
        if (fabs (a[i * n + j]) > 8 * DBL_EPSILON) {
          rotate_pair (a, vectors, n, i, j);
          changed = true;
        }
    if (!changed) break;
    if (sweep == 99)
      return reduction_error (CRPX_ERROR_CONVERGENCE, __func__, "Symmetric Jacobi iteration exceeded 100 sweeps.");
  }
  for (size_t i = 0; i < n; ++i) {
    values[i] = scale * a[i * n + i];
    if (!isfinite (values[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  }
  for (size_t i = 0; i < n; ++i) {
    size_t best = i;
    for (size_t j = i + 1; j < n; ++j)
      if (values[j] > values[best]) best = j;
    if (i == best) continue;
    double t = values[i];
    values[i] = values[best];
    values[best] = t;
    for (size_t j = 0; j < n; ++j) {
      t = vectors[j * n + i];
      vectors[j * n + i] = vectors[j * n + best];
      vectors[j * n + best] = t;
    }
  }
  return CRPX_OK;
}

crpx_status
crpx_symmetric_eigen (const double *matrix, size_t n, double *values, double *vectors)
{
  if (!values || !vectors || !crpx_numerics_valid (matrix, n, n))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < i; ++j)
      if (matrix[i * n + j] != matrix[j * n + i])
        return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "The two matrix triangles must agree.");
  double *a = malloc (n * n * sizeof (double));
  if (!a) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  memcpy (a, matrix, n * n * sizeof (double));
  crpx_status status = symmetric_eigen (a, n, values, vectors);
  free (a);
  return status;
}

struct crpx_mds_reference {
  size_t m, r;
  double *means, *eigenvalues, *coordinates;
  double grand;
};

void
crpx_mds_reference_free (crpx_mds_reference *ref)
{
  if (ref) {
    free (ref->means);
    free (ref->eigenvalues);
    free (ref->coordinates);
    free (ref);
  }
}

const double *
crpx_mds_coordinates (const crpx_mds_reference *ref)
{ return ref ? ref->coordinates : NULL; }

const double *
crpx_mds_eigenvalues (const crpx_mds_reference *ref)
{ return ref ? ref->eigenvalues : NULL; }

/* Classical scaling centres squared dissimilarities in both directions.
   Accumulate row means in long double to reduce cancellation on centring. */
static crpx_status
centred_gram (crpx_mds_reference *ref, const double *packed, double *gram)
{
  size_t m = ref->m;
  long double total = 0;
  for (size_t i = 0; i < m; ++i) {
    gram[i * m + i] = 0;
    for (size_t j = 0; j < i; ++j) {
      double d = *packed++;
      if (!(d >= 0) || !isfinite (d))
        return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                                "Landmark distances must be complete and finite.");
      double sq = d * d;
      if (!isfinite (sq) || (d && !sq))
        return reduction_error (CRPX_ERROR_NUMERIC, __func__, "Rescale the distances before squaring.");
      gram[i * m + j] = gram[j * m + i] = sq;
    }
  }
  for (size_t i = 0; i < m; ++i) {
    long double sum = 0;
    for (size_t j = 0; j < m; ++j) sum += gram[i * m + j];
    ref->means[i] = (double)(sum / m);
    total += ref->means[i];
  }
  ref->grand = (double)(total / m);
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j <= i; ++j) {
      double entry = .5 * (ref->means[i] - gram[i * m + j]) + .5 * (ref->means[j] - ref->grand);
      if (!isfinite (entry)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      gram[i * m + j] = gram[j * m + i] = entry;
    }
  return CRPX_OK;
}

crpx_status
crpx_mds_reference_new (const struct crpx_distance_matrix_struct *distances, size_t r, crpx_mds_reference **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  size_t m = crpx_distance_matrix_size (distances);
  if (!r || r >= m)
    return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Choose fewer coordinates than landmarks.");
  if (m > SIZE_MAX / sizeof (double) / m) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_mds_reference *ref = calloc (1, sizeof (*ref));
  if (!ref) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  ref->m = m;
  ref->r = r;
  ref->means = malloc (m * sizeof (double));
  ref->eigenvalues = malloc (m * sizeof (double));
  ref->coordinates = malloc (m * r * sizeof (double));
  double *gram = malloc (m * m * sizeof (double)), *vectors = malloc (m * m * sizeof (double));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!ref->means || !ref->eigenvalues || !ref->coordinates || !gram || !vectors) goto done;
  status = centred_gram (ref, crpx_distance_matrix_data (distances, NULL), gram);
  if (status != CRPX_OK) goto done;
  status = symmetric_eigen (gram, m, ref->eigenvalues, vectors);
  if (status != CRPX_OK) goto done;
  double tol = (32 * DBL_EPSILON * m) * fmax (ref->eigenvalues[0], -ref->eigenvalues[m - 1]);
  if (ref->eigenvalues[r - 1] <= tol) {
    status = reduction_error (CRPX_ERROR_RANK, __func__, "Too few positive eigenvalues. Reduce the coordinate count.");
    goto done;
  }
  if (ref->eigenvalues[m - 1] < -tol)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Non-Euclidean distances. Coordinates omit negative eigenvalues.");
  for (size_t j = 0; j < r; ++j) {
    double length = sqrt (ref->eigenvalues[j]);
    for (size_t i = 0; i < m; ++i) ref->coordinates[i * r + j] = length * vectors[i * m + j];
  }
done:
  free (gram);
  free (vectors);
  if (status == CRPX_OK) *out = ref;
  else crpx_mds_reference_free (ref);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_mds_transform (const crpx_mds_reference *ref, const double *distances, size_t n, double *coordinates)
{
  if (!ref || !coordinates || !crpx_numerics_valid (distances, n, ref->m))
    return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                            "Supply finite distances to the original landmarks.");
  size_t m = ref->m, r = ref->r;
  for (size_t i = 0; i < n; ++i) {
    const double *d = distances + i * m;
    long double sum = 0;
    for (size_t j = 0; j < m; ++j) {
      if (d[j] < 0) return reduction_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Distances must be non-negative.");
      double sq = d[j] * d[j];
      if (!isfinite (sq) || (d[j] && !sq)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      sum += sq;
    }
    /* Centring gives inner products between the query and each landmark.
       Project onto X=V sqrt(Lambda), then divide by Lambda to recover coordinates.
       Scale X first so a common length rescaling does not require cubing it. */
    double mean = (double)(sum / m);
    for (size_t k = 0; k < r; ++k) {
      long double dot = 0;
      double length = sqrt (ref->eigenvalues[k]);
      for (size_t j = 0; j < m; ++j) {
        double g = .5 * (ref->means[j] - d[j] * d[j]) + .5 * (mean - ref->grand);
        dot += (long double)g * (ref->coordinates[j * r + k] / length);
      }
      double value = (double)(dot / length);
      if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      coordinates[i * r + k] = value;
    }
  }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_svd_randomised (const double *a, size_t n, size_t p, size_t rank, size_t l, size_t power_steps,
                     crpx_rng_stream *rng, double *u, double *s, double *vt)
{ return crpx_svd_decompose_randomised (a, n, p, rank, l, power_steps, rng, u, s, vt); }
