/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include "outliers.h"
#include "numerics.h"
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int
ascending (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

static bool
finite_array (const double *x, size_t n)
{
  for (size_t i = 0; i < n; ++i) if (!isfinite (x[i])) return false;
  return true;
}

/* Split a sorted sample into increasing distances on either side of x[i]. Find the smallest distance covering floor(n/2)+1 points,
   including x[i] itself. */
static double
inner_median (const double *x, size_t n, size_t i)
{
  size_t k = n / 2, lo = k > n - i - 1 ? k - (n - i - 1) : 0, hi = i < k ? i : k;
  while (lo < hi) {
    size_t left = lo + (hi - lo) / 2;
    if (x[i] - x[i - left - 1] < x[i + k - left] - x[i]) lo = left + 1;
    else hi = left;
  }
  return fmax (x[i] - x[i - lo], x[i + k - lo] - x[i]);
}

/* Each row of the upper triangle is sorted. Discard all differences on the wrong side of a median of row midpoints. Monotone row boundaries
   make each counting pass linear. Ties are consumed together, including zero distances. */
static double
pair_quantile (const double *x, size_t n, size_t rank, size_t *lo, size_t *hi, double *mid)
{
  for (size_t i = 0; i < n; ++i) { lo[i] = i + 1; hi[i] = n; }
  for (;;) {
    size_t rows = 0;
    for (size_t i = 0; i < n; ++i) if (lo[i] < hi[i]) mid[rows++] = x[lo[i] + (hi[i] - lo[i]) / 2] - x[i];
    qsort (mid, rows, sizeof (*mid), ascending);
    double pivot = mid[rows / 2];
    size_t below = 0, through = 0, l = 1, h = 1;
    for (size_t i = 0; i < n; ++i) {
      if (l <= i) l = i + 1;
      while (l < n && x[l] - x[i] < pivot) ++l;
      if (h < l) h = l;
      while (h < n && x[h] - x[i] <= pivot) ++h;
      below += l - i - 1;
      through += h - i - 1;
    }
    if (below < rank && rank <= through) return pivot;
    size_t j = 1;
    for (size_t i = 0; i < n; ++i) {
      if (j <= i) j = i + 1;
      if (rank <= below) {
        while (j < n && x[j] - x[i] < pivot) ++j;
        hi[i] = j;
      } else {
        while (j < n && x[j] - x[i] <= pivot) ++j;
        lo[i] = j;
      }
    }
  }
}

crpx_status
crpx_robust_scales (const double *x, size_t n, double *qn, double *sn)
{
  if (!x || n < 2 || !qn || !sn) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / n || n > SIZE_MAX / (2 * sizeof (double)) || n > SIZE_MAX / (2 * sizeof (size_t)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *sorted = malloc (2 * n * sizeof (*sorted));
  size_t *index = malloc (2 * n * sizeof (*index));
  if (!sorted || !index) { free (sorted); free (index); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  memcpy (sorted, x, n * sizeof (*x));
  qsort (sorted, n, sizeof (*sorted), ascending);
  double *row = sorted + n;
  size_t h = n / 2 + 1;
  double q = 2.219144465985076 * pair_quantile (sorted, n, h * (h - 1) / 2, index, index + n, row);
  for (size_t i = 0; i < n; ++i) row[i] = inner_median (sorted, n, i);
  qsort (row, n, sizeof (*row), ascending);
  double s = 1.1926 * row[(n - 1) / 2];
  free (index);
  free (sorted);
  if (!isfinite (q) || !isfinite (s)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *qn = q;
  *sn = s;
  return CRPX_OK;
}

/* First index >= value (strict=false) or > value (strict=true). */
static size_t
bound (const double *x, size_t n, double value, bool strict)
{
  size_t lo = 0;
  while (lo < n) {
    size_t mid = lo + (n - lo) / 2;
    if (x[mid] < value || (strict && x[mid] == value)) lo = mid + 1;
    else n = mid;
  }
  return lo;
}

struct crpx_conformal_reference {
  size_t n;
  double *scores;
};

crpx_status
crpx_conformal_reference_new (const double *scores, size_t n, crpx_conformal_reference **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!scores || !n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < n; ++i) if (isnan (scores[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_conformal_reference *r = malloc (sizeof (*r));
  if (!r || !(r->scores = malloc (n * sizeof (*scores)))) {
    free (r);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  r->n = n;
  memcpy (r->scores, scores, n * sizeof (*scores));
  qsort (r->scores, n, sizeof (*scores), ascending);
  *out = r;
  return CRPX_OK;
}

void
crpx_conformal_reference_free (crpx_conformal_reference *r)
{
  if (r) { free (r->scores); free (r); }
}

crpx_status
crpx_conformal_upper_tail (const crpx_conformal_reference *r, double score, double *out)
{
  if (!r || !out || isnan (score)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = (double)(1 + r->n - bound (r->scores, r->n, score, false)) / (1 + r->n);
  return CRPX_OK;
}

struct crpx_projection_reference {
  size_t n, p, count;
  double *directions, *sorted;
  crpx_projection_score *summary;
  int *skew;
};

void
crpx_projection_reference_free (crpx_projection_reference *r)
{
  if (!r) return;
  free (r->directions);
  free (r->sorted);
  free (r->summary);
  free (r->skew);
  free (r);
}

static double
projection_coordinate (const crpx_projection_reference *r, const double *x, size_t j)
{
  if (!r->directions) return x[j];
  const double *direction = r->directions + j * r->p;
  long double value = 0;
  for (size_t i = 0; i < r->p; ++i) value += (long double)direction[i] * x[i];
  return (double)value;
}

/* Linear interpolation at (n-1)*fraction, also for even sample medians. */
static double
quantile (const double *x, size_t n, double fraction)
{
  double pos = (n - 1) * fraction;
  size_t i = (size_t)pos;
  if (pos == i) return x[i];
  return x[i] * (1 - (pos - i)) + x[i + 1] * (pos - i);
}

static crpx_status
fit_column (crpx_projection_reference *r, const double *x, size_t j, double *scratch)
{
  size_t n = r->n;
  double *y = r->sorted + j * n;
  if (r->directions) {
    size_t k = 0;
    while (k < r->p && !r->directions[j * r->p + k]) ++k;
    if (k == r->p) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  for (size_t i = 0; i < n; ++i) {
    y[i] = projection_coordinate (r, x + i * r->p, j);
    if (!isfinite (y[i])) return CRPX_ERROR_NUMERIC;
  }
  qsort (y, n, sizeof (*y), ascending);
  crpx_projection_score *s = r->summary + j;
  s->median = quantile (y, n, 0.5);
  s->q1 = quantile (y, n, 0.25);
  s->q3 = quantile (y, n, 0.75);
  /* Bound the central third moment before cubing. A positive rescaling preserves its sign. */
  long double scale = (long double)y[n - 1] - y[0];
  if (!isfinite (scale)) return CRPX_ERROR_NUMERIC;
  if (!scale) scale = 1;
  long double mean = 0, third = 0, absolute = 0;
  for (size_t i = 0; i < n; ++i) { scratch[i] = fabs (y[i] - s->median); mean += ((long double)y[i] - y[0]) / scale; }
  mean /= n;
  for (size_t i = 0; i < n; ++i) {
    long double z = ((long double)y[i] - y[0]) / scale - mean;
    third += z * z * z;
    absolute += fabsl (z * z * z);
  }
  /* Cancellation in a symmetric sample must not select a tail by round-off. */
  if (fabsl (third) <= 8 * n * LDBL_EPSILON * absolute) third = 0;
  r->skew[j] = (third > 0) - (third < 0);
  qsort (scratch, n, sizeof (*scratch), ascending);
  s->mad = quantile (scratch, n, 0.5);
  return isfinite (s->mad) && isfinite (s->q3 - s->q1) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

crpx_status
crpx_projection_reference_new (const double *x, size_t n, size_t p, const double *directions, size_t count,
                               crpx_projection_reference **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!x || !n || !p || !count || (!directions && count != p)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t limit = SIZE_MAX / sizeof (double);
  if (n > limit / p || n > limit / count || (directions && p > limit / count) ||
      count > SIZE_MAX / sizeof (crpx_projection_score))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n * p) || (directions && !finite_array (directions, count * p)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_projection_reference *r = calloc (1, sizeof (*r));
  if (!r) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  r->n = n;
  r->p = p;
  r->count = count;
  r->sorted = malloc (count * n * sizeof (double));
  r->summary = calloc (count, sizeof (*r->summary));
  r->skew = malloc (count * sizeof (*r->skew));
  if (directions) r->directions = malloc (count * p * sizeof (double));
  double *scratch = malloc (n * sizeof (*scratch));
  crpx_status status = CRPX_OK;
  if (!r->sorted || !r->summary || !r->skew || (directions && !r->directions) || !scratch)
    status = CRPX_ERROR_ALLOCATION;
  else {
    if (directions) memcpy (r->directions, directions, count * p * sizeof (double));
    for (size_t j = 0; j < count && status == CRPX_OK; ++j) status = fit_column (r, x, j, scratch);
  }
  free (scratch);
  if (status != CRPX_OK) crpx_projection_reference_free (r);
  else *out = r;
  return CRPX_REPORT_STATUS (status);
}

static double
ratio (long double value, double scale)
{
  if (scale) return (double)(value / scale);
  return value == 0 ? 0 : copysign (INFINITY, (double)value);
}

crpx_status
crpx_projection_score_query (const crpx_projection_reference *r, const double *query, crpx_projection_score *details,
                             crpx_projection_summary *summary)
{
  if (!r || !query || !summary || !finite_array (query, r->p)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_projection_summary result = {.depth = 1};
  for (size_t j = 0; j < r->count; ++j) {
    double value = projection_coordinate (r, query, j);
    if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
    const double *y = r->sorted + j * r->n;
    crpx_projection_score s = r->summary[j];
    /* Include ties in both tails, including when the query is a reference row. */
    s.lower = bound (y, r->n, value, true);
    s.upper = r->n - bound (y, r->n, value, false);
    long double deviation = (long double)value - s.median;
    s.modified_z = ratio (0.6744897501960817L * deviation, s.mad);
    s.iqr_excess = ratio ((long double)value - fmin (s.q3, fmax (s.q1, value)), s.q3 - s.q1);
    result.outlyingness = fmax (result.outlyingness, fabs (s.modified_z));
    result.depth = fmin (result.depth, fmin (s.lower, s.upper) / r->n);
    double left = s.lower ? log ((double)r->n / s.lower) : INFINITY;
    double right = s.upper ? log ((double)r->n / s.upper) : INFINITY;
    result.left += left;
    result.right += right;
    result.skew += r->skew[j] < 0 ? left : r->skew[j] > 0 ? right : fmax (left, right);
    if (details) details[j] = s;
  }
  result.ecod = fmax (result.skew, fmax (result.left, result.right));
  *summary = result;
  return CRPX_OK;
}

crpx_status
crpx_projection_histogram_score (const crpx_projection_reference *r, const double *query, size_t bins, double *score)
{
  if (!r || !bins || !score || !query || !finite_array (query, r->p))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t used = 0;
  long double total = 0;
  for (size_t j = 0; j < r->count; ++j) {
    double value = projection_coordinate (r, query, j);
    if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
    const double *y = r->sorted + j * r->n;
    double min = y[0], max = y[r->n - 1];
    if (value < min || value > max) { *score = INFINITY; return CRPX_OK; }
    if (max == min) continue;
    long double width = ((long double)max - min) / bins;
    if (!(width > 0) || !isfinite (width)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
    /* Compare bin numbers, avoiding rounding a boundary back onto the query. */
    long double bin = fminl (bins - 1, floorl (((long double)value - min) / width));
    size_t lo = 0, hi = r->n;
    while (lo < hi) {
      size_t mid = lo + (hi - lo) / 2;
      if (((long double)y[mid] - min) / width < bin) lo = mid + 1;
      else hi = mid;
    }
    size_t first = lo;
    hi = r->n;
    if (bin >= bins - 1) lo = hi;
    while (lo < hi) {
      size_t mid = lo + (hi - lo) / 2;
      if (((long double)y[mid] - min) / width < bin + 1) lo = mid + 1;
      else hi = mid;
    }
    if (lo == first) { *score = INFINITY; return CRPX_OK; }
    total += logl (width) + logl ((long double)r->n / (lo - first));
    ++used;
  }
  *score = used ? (double)(total / used) : 0;
  return CRPX_OK;
}

crpx_status
crpx_gaussian_kernel_log_density (const double *distances, size_t n, size_t p, double bandwidth, double *log_density)
{
  if (!distances || !n || !p || !(bandwidth > 0) || !isfinite (bandwidth) || !log_density)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double nearest = INFINITY;
  for (size_t i = 0; i < n; ++i) {
    if (!isfinite (distances[i]) || distances[i] < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (distances[i] < nearest) nearest = distances[i];
  }
  /* Subtract the largest log kernel so at least one exponential equals one. */
  double z = nearest / bandwidth, largest = -0.5 * z * z;
  if (!isfinite (largest)) { *log_density = -INFINITY; return CRPX_OK; }
  long double total = 0;
  for (size_t i = 0; i < n; ++i) { z = distances[i] / bandwidth; total += exp (-0.5 * z * z - largest); }
  *log_density = largest + log ((double)(total / n)) - p * (log (bandwidth) + 0.9189385332046727);
  return CRPX_OK;
}

/* Use the first row as a local origin to preserve small variation on a large offset. */
static void
column_offsets (const double *x, size_t n, size_t p, double *mean)
{
  for (size_t j = 0; j < p; ++j) {
    long double total = 0;
    for (size_t i = 1; i < n; ++i) total += (long double)x[i * p + j] - x[j];
    mean[j] = (double)(total / n);
  }
}

crpx_status
crpx_sample_covariance_new (const double *x, size_t n, size_t p, double shrinkage, double ridge, double *mean,
                            crpx_covariance **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!x || n < 2 || !p || !mean || !(shrinkage >= 0 && shrinkage <= 1) || !(ridge >= 0) || !isfinite (ridge))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) / p || p > SIZE_MAX / sizeof (double) / p)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n * p)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *cov = malloc (p * p * sizeof (*cov));
  if (!cov) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  column_offsets (x, n, p, mean);
  for (size_t j = 0; j < p; ++j) {
    for (size_t k = 0; k <= j; ++k) {
      long double sum = 0;
      for (size_t i = 0; i < n; ++i)
        sum += ((long double)x[i * p + j] - x[j] - mean[j]) * ((long double)x[i * p + k] - x[k] - mean[k]);
      sum /= n - 1;
      cov[k * p + j] = cov[j * p + k] = (double)(k == j ? sum + ridge : sum * (1 - shrinkage));
    }
  }
  for (size_t j = 0; j < p; ++j) mean[j] += x[j];
  crpx_status status = crpx_covariance_new (cov, p, out);
  /* A numerically zero conditional variance can round to a tiny positive pivot. Reject that direction before its reciprocal amplifies the
     noise. */
  if (status == CRPX_OK)
    for (size_t j = 0; j < p; ++j) {
      double pivot = (*out)->lower[j * p + j];
      if ((long double)pivot * pivot <= (long double)p * DBL_EPSILON * cov[j * p + j]) {
        crpx_covariance_free (*out);
        *out = NULL;
        status = CRPX_ERROR_RANK;
        break;
      }
    }
  free (cov);
  if (status == CRPX_ERROR_INVALID_ARGUMENT || status == CRPX_ERROR_RANK)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
        "The sample covariance needs finite, positive pivots. Check scaling or add a positive ridge.");
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_mahalanobis_squared (const crpx_covariance *c, const double *mean, const double *query, double *work,
                          double *squared, double *log_density)
{
  if (!c || !c->size || !c->lower || !mean || !query || !work || !squared || !finite_array (query, c->size) ||
      !finite_array (mean, c->size))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Whitening needs only the forward solve L z = query - mean. */
  long double sum = 0;
  for (size_t i = 0; i < c->size; ++i) {
    const double *row = c->lower + i * c->size;
    long double z = (long double)query[i] - mean[i];
    for (size_t j = 0; j < i; ++j) z -= (long double)row[j] * work[j];
    work[i] = (double)(z / row[i]);
    sum += (long double)work[i] * work[i];
  }
  if (!isfinite ((double)sum)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *squared = (double)sum;
  if (log_density) *log_density = -0.5 * (*squared + c->log_determinant + c->size * 1.8378770664093455);
  return CRPX_OK;
}

struct crpx_pca_reference {
  size_t p, r;
  double *origin, *offset, *sd, *axes;
};

void
crpx_pca_reference_free (crpx_pca_reference *r)
{
  if (r) {
    free (r->origin);
    free (r->offset);
    free (r->sd);
    free (r->axes);
    free (r);
  }
}

crpx_status
crpx_pca_reference_new (const double *x, size_t n, size_t p, size_t rank, crpx_pca_reference **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!x || !rank || rank > p || rank >= n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) / p) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n * p)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t k = n < p ? n : p;
  crpx_pca_reference *r = malloc (sizeof (*r));
  if (!r) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  r->p = p;
  r->r = rank;
  r->origin = malloc (p * sizeof (double));
  r->offset = malloc (p * sizeof (double));
  r->sd = malloc (rank * sizeof (double));
  r->axes = malloc (rank * p * sizeof (double));
  double *a = malloc (n * p * sizeof (*a)), *u = malloc (n * k * sizeof (*u));
  double *s = malloc (k * sizeof (*s)), *vt = malloc (k * p * sizeof (*vt));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!a || !u || !s || !vt || !r->origin || !r->offset || !r->sd || !r->axes) goto done;
  memcpy (r->origin, x, p * sizeof (double));
  column_offsets (x, n, p, r->offset);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < p; ++j) a[i * p + j] = (double)((long double)x[i * p + j] - x[j] - r->offset[j]);
  status = crpx_svd_decompose_array (a, n, p, u, s, vt, NULL, NULL);
  if (status != CRPX_OK) goto done;
  for (size_t j = 0; j < rank; ++j) {
    r->sd[j] = s[j] / sqrt ((double)(n - 1));
    if (!(r->sd[j] > 0)) { status = CRPX_ERROR_RANK; goto done; }
  }
  memcpy (r->axes, vt, rank * p * sizeof (double));
done:
  free (a);
  free (u);
  free (s);
  free (vt);
  if (status != CRPX_OK) crpx_pca_reference_free (r);
  else *out = r;
  return CRPX_REPORT_STATUS (status);
}

const double *
crpx_pca_axes (const crpx_pca_reference *r)
{
  return r ? r->axes : NULL;
}

const double *
crpx_pca_standard_deviations (const crpx_pca_reference *r)
{
  return r ? r->sd : NULL;
}

/* Retain the two-part centre throughout. A rounded mean can hide variation when
   the observations are close together but far from zero. */
crpx_status
crpx_pca_transform (const crpx_pca_reference *r, const double *x, size_t n, double *coordinates)
{
  if (!r || !x || !n || !coordinates) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) / r->p) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n * r->p)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t row = 0; row < n; ++row)
    for (size_t i = 0; i < r->r; ++i) {
      long double z = 0;
      for (size_t j = 0; j < r->p; ++j)
        z += ((long double)x[row * r->p + j] - r->origin[j] - r->offset[j]) * r->axes[i * r->p + j];
      if (!isfinite ((double)z)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      coordinates[row * r->r + i] = (double)z;
    }
  return CRPX_OK;
}

crpx_status
crpx_pca_reconstruct (const crpx_pca_reference *r, const double *coordinates, size_t n, double *x)
{
  if (!r || !x || !n || !coordinates) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) / r->p) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (coordinates, n * r->r)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t row = 0; row < n; ++row)
    for (size_t j = 0; j < r->p; ++j) {
      long double z = r->offset[j];
      for (size_t i = 0; i < r->r; ++i)
        z += (long double)coordinates[row * r->r + i] * r->axes[i * r->p + j];
      z += r->origin[j];
      if (!isfinite ((double)z)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      x[row * r->p + j] = (double)z;
    }
  return CRPX_OK;
}

crpx_status
crpx_pca_score_query (const crpx_pca_reference *r, const double *query, double *coordinates, double *t_squared,
                      double *residual)
{
  if (!t_squared || !residual) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_pca_transform (r, query, 1, coordinates);
  if (status != CRPX_OK) return status;
  long double standardised_sum = 0, squared_error = 0;
  for (size_t i = 0; i < r->r; ++i) {
    long double z = (long double)coordinates[i] / r->sd[i];
    standardised_sum += z * z;
  }
  /* Reconstruct explicitly. Subtracting two squared norms loses small residuals. */
  for (size_t j = 0; j < r->p; ++j) {
    long double z = (long double)query[j] - r->origin[j] - r->offset[j];
    for (size_t i = 0; i < r->r; ++i) z -= (long double)coordinates[i] * r->axes[i * r->p + j];
    squared_error += z * z;
  }
  if (!isfinite ((double)standardised_sum) || !isfinite ((double)squared_error))
    return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *t_squared = (double)standardised_sum;
  *residual = fmax (0, (double)squared_error);
  return CRPX_OK;
}

crpx_status
crpx_empirical_distances (const double *x, size_t n, const double *y, size_t m, double *ks, double *wasserstein,
                          double *energy)
{
  if (!x || !y || !n || !m || !ks || !wasserstein || !energy) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX - m || n + m > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!finite_array (x, n) || !finite_array (y, m)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *a = malloc ((n + m) * sizeof (*a));
  if (!a) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  double *b = a + n;
  memcpy (a, x, n * sizeof (*a));
  memcpy (b, y, m * sizeof (*b));
  qsort (a, n, sizeof (*a), ascending);
  qsort (b, m, sizeof (*b), ascending);
  size_t i = 0, j = 0;
  long double max_gap = 0, gap = 0, w = 0, e = 0, last = fmin (a[0], b[0]);
  while (i < n || j < m) {
    double next = i == n ? b[j] : j == m ? a[i] : fmin (a[i], b[j]);
    if (gap) { w += (next - last) * gap; e += (next - last) * gap * gap; }
    /* Process a whole tie before measuring the new step. */
    while (i < n && a[i] == next) ++i;
    while (j < m && b[j] == next) ++j;
    gap = fabsl ((long double)i / n - (long double)j / m);
    if (gap > max_gap) max_gap = gap;
    last = next;
  }
  free (a);
  if (!isfinite ((double)w) || !isfinite ((double)(2 * e))) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *ks = (double)max_gap;
  *wasserstein = (double)w;
  *energy = (double)(2 * e);
  return CRPX_OK;
}

crpx_status
crpx_two_sample_score (size_t n, size_t m, crpx_graph_weight_callback pair, void *data, crpx_sample_contrast method,
                       bool unbiased, double *out)
{
  if (!pair || !out || n <= (size_t)unbiased || m <= (size_t)unbiased ||
      (method != CRPX_ENERGY_DISTANCE && method != CRPX_MMD_SQUARED))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n >= SIZE_MAX - m) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  long double within_x = 0, within_y = 0, cross = 0;
  bool skip = unbiased || method == CRPX_ENERGY_DISTANCE;
  for (size_t i = 0; i < n + m; ++i) {
    for (size_t j = i + skip; j < n + m; ++j) {
      double value = NAN;
      crpx_status status = pair (data, i, j, &value);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (!isfinite (value) || (method == CRPX_ENERGY_DISTANCE && value < 0))
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      /* Both ordered pairs contribute, except on a kernel diagonal. */
      long double term = (i == j ? 1.0L : 2.0L) * value;
      if (j < n) within_x += term;
      else if (i >= n) within_y += term;
      else cross += term;
    }
  }
  long double delta = cross / n / m - within_x / n / (n - unbiased) - within_y / m / (m - unbiased);
  if (!isfinite ((double)delta)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *out = (double)(method == CRPX_ENERGY_DISTANCE ? delta : -delta);
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_projection_evaluate (const crpx_projection_reference *reference, const double *query,
                          crpx_projection_score *details, crpx_projection_summary *summary)
{ return crpx_projection_score_query (reference, query, details, summary); }

crpx_status
crpx_pca_evaluate (const crpx_pca_reference *reference, const double *query, double *coordinates, double *t_squared,
                   double *residual)
{ return crpx_pca_score_query (reference, query, coordinates, t_squared, residual); }
