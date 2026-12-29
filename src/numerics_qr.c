/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file numerics_qr.c
   \brief Column-pivoted QR least squares over ordinary arrays; no matrix class required. */
#include "numerics_internal.h"

#include <stdbool.h>

/* Solve the leading triangular system for the current free variables. */
static crpx_status
backsolve (const double *r, const double *b, size_t n, size_t count, double *z)
{
  for (size_t jj = count; jj > 0; --jj) {
    size_t j = jj - 1;
    long double value = b[j];
    for (size_t col = j + 1; col < count; ++col) value -= (long double)r[j * n + col] * z[col];
    if (!r[j * n + j]) return CRPX_ERROR_RANK;
    z[j] = (double)(value / r[j * n + j]);
    if (!isfinite (z[j])) return CRPX_ERROR_NUMERIC;
  }
  return CRPX_OK;
}

/* Move a variable across the free/bound partition by adjacent swaps.
   A swap introduces just one subdiagonal entry. Rotate the same two rows
   of R and Q^T y to remove it, keeping the reduced objective unchanged. */
static crpx_status
swap_columns (double *r, double *b, size_t n, size_t j, size_t *order, double *x)
{
  size_t index = order[j];
  order[j] = order[j + 1];
  order[j + 1] = index;
  double value = x[j];
  x[j] = x[j + 1];
  x[j + 1] = value;
  for (size_t i = 0; i <= j + 1; ++i) {
    double *row = r + i * n;
    value = row[j];
    row[j] = row[j + 1];
    row[j + 1] = value;
  }
  double *u = r + j * n, *v = u + n;
  double norm = hypot (u[j], v[j]);
  if (!norm || !isfinite (norm)) return CRPX_ERROR_NUMERIC;
  double c = u[j] / norm, s = v[j] / norm;
  u[j] = norm;
  v[j] = 0;
  for (size_t k = j + 1; k < n; ++k) {
    value = u[k];
    u[k] = c * value + s * v[k];
    v[k] = c * v[k] - s * value;
  }
  value = b[j];
  b[j] = c * value + s * b[j + 1];
  b[j + 1] = c * b[j + 1] - s * value;
  return isfinite (b[j]) && isfinite (b[j + 1]) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* Lawson-Hanson active set on the reduced square problem. Only the first
   n transformed observations affect the optimum. The remaining residual
   sum of squares is constant. Keep feasible x separate from trial z. */
static crpx_status
nonnegative_fit (double *r, double *b, size_t n, size_t *order, double *x, double *z)
{
  size_t count = 0, budget = 3 * n * n;
  double norm = 0;
  for (size_t j = 0; j < n; ++j) {
    norm = hypot (norm, b[j]);
    x[j] = 0;
    /* Discard Householder vectors below the diagonal before rotations. */
    for (size_t i = 0; i < j; ++i) r[j * n + i] = 0;
  }
  if (!isfinite (norm)) return CRPX_ERROR_NUMERIC;
  const long double tolerance = 32.0L * DBL_EPSILON * n * norm;
  while (count < n) {
    /* Free columns span the first count coordinates. Thus the residual
       there vanishes. Select the largest positive scaled dual violation. */
    size_t enter = n;
    long double best = tolerance;
    for (size_t j = count; j < n; ++j) {
      long double dual = 0;
      double length = 0;
      for (size_t i = 0; i <= j; ++i) {
        double entry = r[i * n + j];
        length = hypot (length, entry);
        if (i >= count) dual += (long double)entry * b[i];
      }
      if (!length || !isfinite (dual)) return CRPX_ERROR_NUMERIC;
      if (dual / length > best) { enter = j; best = dual / length; }
    }
    if (enter == n) break;
    for (size_t j = enter; j > count; --j) {
      crpx_status status = swap_columns (r, b, n, j - 1, order, x);
      if (status != CRPX_OK) return status;
    }
    ++count;
    for (;;) {
      if (!budget) return CRPX_ERROR_CONVERGENCE;
      --budget;
      crpx_status status = backsolve (r, b, n, count, z);
      if (status != CRPX_OK) return status;
      /* Stop at the first zero crossing, then solve again without the
         blocking variable. Clipping the unconstrained fit misses this refit. */
      size_t leave = count;
      double step = 1;
      for (size_t j = 0; j < count; ++j) if (z[j] <= 0) {
        double fraction = x[j] == 0 ? 0 : 1 / (1 - z[j] / x[j]);
        if (fraction <= step) { step = fraction; leave = j; }
      }
      if (leave == count) {
        for (size_t j = 0; j < count; ++j) x[j] = z[j];
        break;
      }
      for (size_t j = 0; j < count; ++j)
        x[j] = fmax (0, (1 - step) * x[j] + step * z[j]);
      x[leave] = 0;
      --count;
      for (size_t j = leave; j < count; ++j) {
        status = swap_columns (r, b, n, j, order, x);
        if (status != CRPX_OK) return status;
      }
    }
  }
  return CRPX_OK;
}

static crpx_status
least_squares (const double *a, size_t m, size_t n, const double *y, double *x, bool nonnegative)
{
  if (!x || m < n || !crpx_numerics_valid (a, m, n) || !crpx_numerics_valid (y, m, 1))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double scale = 0;
  /* Scale both sides equally before pivoting, preserving coefficients while avoiding needless overflow in column norms. q will store R and
     reflectors. */
  for (size_t j = 0; j < m * n; ++j) scale = fmax (scale, fabs (a[j]));
  if (!scale) return CRPX_REPORT_STATUS (CRPX_ERROR_RANK);
  double *q = malloc (m * n * sizeof (double)), *b = malloc (m * sizeof (double));
  double *z = calloc (n, sizeof (double));
  size_t *permutation = malloc (n * sizeof (size_t));
  crpx_status status = CRPX_OK;
  if (!q || !b || !z || !permutation) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t j = 0; j < m * n; ++j) q[j] = a[j] / scale;
  for (size_t j = 0; j < m; ++j) {
    b[j] = y[j] / scale;
    if (!isfinite (b[j])) { status = CRPX_ERROR_NUMERIC; goto done; }
  }
  for (size_t j = 0; j < n; ++j) permutation[j] = j;
  double leading = 0;
  /* Recompute trailing column norms instead of downdating inaccurate near-zero norms. permutation records which original coefficient each
     column represents. */
  for (size_t j = 0; j < n; ++j) {
    size_t pivot = j;
    double norm = 0;
    for (size_t col = j; col < n; ++col) {
      double candidate = 0;
      for (size_t row = j; row < m; ++row) candidate = hypot (candidate, q[row * n + col]);
      if (candidate > norm) { norm = candidate; pivot = col; }
    }
    if (!j) leading = norm;
    if (norm <= leading * 16 * DBL_EPSILON * fmax ((double)m, (double)n)) { status = CRPX_ERROR_RANK; goto done; }
    if (pivot != j) {
      size_t index = permutation[j];
      permutation[j] = permutation[pivot];
      permutation[pivot] = index;
      for (size_t row = 0; row < m; ++row) {
        double value = q[row * n + j];
        q[row * n + j] = q[row * n + pivot];
        q[row * n + pivot] = value;
      }
    }
    /* Apply the same shared reflector used by covariance-aware regression. */
    status = crpx_qr_reflector (q, b, m, n, j, norm);
    if (status != CRPX_OK) goto done;
  }
  status = backsolve (q, b, n, n, z);
  if (status != CRPX_OK) goto done;
  /* A feasible unrestricted optimum already solves the constrained problem. */
  if (nonnegative) {
    for (size_t j = 0; j < n; ++j) if (z[j] < 0) {
      double *trial = malloc (n * sizeof (*trial));
      if (!trial) { status = CRPX_ERROR_ALLOCATION; goto done; }
      status = nonnegative_fit (q, b, n, permutation, z, trial);
      free (trial);
      if (status != CRPX_OK) goto done;
      break;
    }
  }
  for (size_t j = 0; j < n; ++j) x[permutation[j]] = z[j];
done:
  free (q);
  free (b);
  free (z);
  free (permutation);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_least_squares_solve (const double *a, size_t m, size_t n, const double *y, double *x)
{
  return least_squares (a, m, n, y, x, false);
}

crpx_status
crpx_least_squares_solve_nonnegative (const double *a, size_t m, size_t n, const double *y, double *x)
{
  return least_squares (a, m, n, y, x, true);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_lstsq (const double *a, size_t m, size_t n, const double *y, double *x)
{ return crpx_least_squares_solve (a, m, n, y, x); }

crpx_status
crpx_nnls (const double *a, size_t m, size_t n, const double *y, double *x)
{ return crpx_least_squares_solve_nonnegative (a, m, n, y, x); }
