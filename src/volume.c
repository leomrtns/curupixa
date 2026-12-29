/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Subset geometry. A pivot represents a new independent direction. For affine volumes the first
   point is the origin. Probability enters only in the fixed-size DPP routines below. */
#include "diversity.h"
#include "execution_internal.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static crpx_status
check_shape (const crpx_geometry *g, size_t k, bool affine)
{
  if (!g || k <= (size_t)affine || k > g->n || (unsigned)g->type > CRPX_SQUARED_DISTANCES)
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (g->n > SIZE_MAX / sizeof (double) || k > SIZE_MAX / sizeof (crpx_selection_step)) return CRPX_ERROR_OVERFLOW;
  if (g->type == CRPX_SQUARED_DISTANCES)
    return affine && !g->values && crpx_distance_matrix_size (g->squared_distances) == g->n
               ? CRPX_OK
               : CRPX_ERROR_INVALID_ARGUMENT;
  if (!g->values || !g->columns || g->squared_distances || (g->type == CRPX_KERNEL && g->columns != g->n))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (g->columns > SIZE_MAX / g->n / sizeof (double)) return CRPX_ERROR_OVERFLOW;
  return k - (size_t)affine > g->columns ? CRPX_ERROR_RANK : CRPX_OK;
}

typedef struct {
  const crpx_geometry *g;
  const size_t *subset; /* NULL for a search. Fixed scoring only visits the supplied rows. */
  size_t n, rank, anchor;
  double scale, inverse;
  double *factor, *residual;
} projection;

static size_t
row_id (const projection *p, size_t i)
{ return p->subset ? p->subset[i] : i; }

static double
distance_entry (const crpx_geometry *g, size_t a, size_t b)
{
  double d;
  crpx_distance_matrix_get (g->squared_distances, a, b, &d);
  return d;
}

static double
kernel_entry (const crpx_geometry *g, size_t i, size_t j)
{
  double a = g->values[i * g->n + j], b = g->values[j * g->n + i];
  if (!isfinite (a) || !isfinite (b) || fabs (a - b) > 64 * DBL_EPSILON * fmax (fabs (a), fabs (b))) return NAN;
  return a;
}

/* Normalise by a common power of two before forming products. This preserves the selected IDs
   and permits returning log volumes even when the unscaled product would overflow or underflow. */
static crpx_status
set_scale (projection *p)
{
  const crpx_geometry *g = p->g;
  double largest = 0;
  for (size_t i = 0; i < p->n; ++i) {
    size_t a = row_id (p, i);
    if (a >= g->n) return CRPX_ERROR_INVALID_ARGUMENT;
    if (g->type == CRPX_FEATURES) {
      const double *x = g->values + a * g->columns;
      for (size_t j = 0; j < g->columns; ++j) {
        if (!isfinite (x[j])) return CRPX_ERROR_INVALID_ARGUMENT;
        largest = fmax (largest, fabs (x[j]));
      }
    } else {
      double value = g->type == CRPX_KERNEL ? g->values[a * g->n + a] : distance_entry (g, a, row_id (p, 0));
      if (!isfinite (value) || value < 0) return CRPX_ERROR_INVALID_ARGUMENT;
      largest = fmax (largest, value);
    }
  }
  /* Bound the exponent so that the reciprocal also fits in a double. */
  p->scale = largest ? scalbn (1, ilogb (fmax (DBL_MIN, largest))) : 1;
  p->inverse = 1 / p->scale;
  return CRPX_OK;
}

/* A direction and its negative identify both exposed vertices in a single pass.
   Scaling the whole cloud equally preserves their order. */
crpx_status
crpx_projection_extreme_counts (const crpx_geometry *input, size_t directions, crpx_rng_stream *rng, size_t *counts)
{
  if (!input || input->type != CRPX_FEATURES || !directions || !crpx_rng_stream_valid (rng) || !counts)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (directions > SIZE_MAX / 2 || input->n > SIZE_MAX / sizeof (*counts))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = check_shape (input, 1, false);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  projection p = {.g = input, .n = input->n};
  status = set_scale (&p);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t d = input->columns;
  double *axis = malloc (d * sizeof (*axis));
  if (!axis) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  uint64_t seed = crpx_rng_stream_next (rng);
  memset (counts, 0, input->n * sizeof (*counts));
  for (size_t t = 0; t < directions; ++t) {
    for (size_t j = 0; j < d; ++j) axis[j] = crpx_splitmix_normal (&seed);
    double low = INFINITY, high = -INFINITY;
    size_t first = 0, last = 0;
    for (size_t i = 0; i < input->n; ++i) {
      const double *row = input->values + i * d;
      double v = 0;
      for (size_t j = 0; j < d; ++j) v += row[j] * p.inverse * axis[j];
      if (v < low) {
        low = v;
        first = i;
      }
      if (v > high) {
        high = v;
        last = i;
      }
    }
    ++counts[first];
    ++counts[last];
  }
  free (axis);
  return CRPX_OK;
}

static double
inner_product (const projection *p, size_t i, size_t j)
{
  const crpx_geometry *g = p->g;
  size_t a = row_id (p, i), b = row_id (p, j), o = p->anchor;
  double scale = p->scale;
  if (g->type == CRPX_SQUARED_DISTANCES) {
    double left = distance_entry (g, a, o) / scale, right = distance_entry (g, b, o) / scale;
    return (left + right - distance_entry (g, a, b) / scale) / 2;
  }
  if (g->type == CRPX_KERNEL) {
    double value = kernel_entry (g, a, b) / scale;
    if (o != SIZE_MAX)
      value += kernel_entry (g, o, o) / scale - kernel_entry (g, a, o) / scale - kernel_entry (g, b, o) / scale;
    return value;
  }
  const double *x = g->values + a * g->columns, *y = g->values + b * g->columns;
  const double *origin = o == SIZE_MAX ? NULL : g->values + o * g->columns;
  long double sum = 0;
  for (size_t v = 0; v < g->columns; ++v) {
    double centre = origin ? origin[v] * p->inverse : 0;
    sum += (long double)(x[v] * p->inverse - centre) * (y[v] * p->inverse - centre);
  }
  return (double)sum;
}

/* Partial pivoted Cholesky. The factor holds all candidate coordinates in the selected basis.
   Negative residuals mark selected rows. Fixed pivots also serve as the scoring oracle for exchanges. */
static crpx_status
factorise (projection *p, bool affine, bool greedy, size_t *ids, crpx_selection_step *curve, double *value)
{
  size_t r = p->rank, offset = affine ? 1 : 0;
  if (affine && ids[0] >= p->n) return CRPX_ERROR_INVALID_ARGUMENT;
  p->anchor = affine ? row_id (p, ids[0]) : SIZE_MAX;
  double maximum = 0;
  for (size_t i = 0; i < p->n; ++i) {
    double d = inner_product (p, i, i);
    if (!isfinite (d) || d < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    p->residual[i] = d;
    if (d > maximum) maximum = d;
  }
  if (affine) p->residual[ids[0]] = -1;
  double tolerance = maximum * (64 * DBL_EPSILON * r);
  double correction = (p->g->type == CRPX_FEATURES ? 2 : 1) * log (p->scale);
  double score = 0;
  for (size_t t = 0; t < r; ++t) {
    size_t pivot = 0;
    if (greedy) {
      for (size_t i = 1; i < p->n; ++i)
        if (p->residual[i] > p->residual[pivot]) pivot = i;
      ids[t + offset] = pivot;
    } else pivot = ids[t + offset];
    if (pivot >= p->n || p->residual[pivot] < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    double d = p->residual[pivot];
    if (d <= tolerance) return CRPX_ERROR_RANK;
    double gain = log (d) + correction;
    score += gain;
    if (curve) curve[t] = (crpx_selection_step){gain, score};
    double *axis = p->factor + pivot * r;
    axis[t] = sqrt (d);
    p->residual[pivot] = -1;
    for (size_t i = 0; i < p->n; ++i)
      if (p->residual[i] >= 0) {
        double *row = p->factor + i * r;
        long double dot = inner_product (p, i, pivot);
        if (!isfinite (dot)) return CRPX_ERROR_INVALID_ARGUMENT;
        for (size_t j = 0; j < t; ++j) dot -= (long double)row[j] * axis[j];
        row[t] = (double)(dot / axis[t]);
        double remaining = p->residual[i] - row[t] * row[t];
        if (!isfinite (remaining) || remaining < -tolerance) return CRPX_ERROR_INVALID_ARGUMENT;
        p->residual[i] = fmax (0, remaining);
      }
  }
  if (affine) {
    score *= 0.5;
    for (size_t i = 2; i <= r; ++i) score -= log ((double)i);
  }
  *value = score;
  return CRPX_OK;
}

/* Rows of the inverse transpose are the gradients of the barycentric coordinates, except for the
   anchor whose gradient is minus their sum. This needs only triangular substitution. */
static void
barycentric_gradients (const projection *p, const size_t *ids, double *gradient, double *squares)
{
  size_t r = p->rank;
  memset (gradient, 0, (r + 1) * r * sizeof (double));
  for (size_t i = 1; i <= r; ++i) {
    double *g = gradient + i * r;
    for (size_t j = i - 1; j < r; ++j) {
      const double *row = p->factor + ids[j + 1] * r;
      long double x = j == i - 1 ? 1 : 0;
      for (size_t l = i - 1; l < j; ++l) x -= (long double)row[l] * g[l];
      g[j] = (double)(x / row[j]);
      gradient[j] -= g[j];
    }
  }
  for (size_t i = 0; i <= r; ++i) {
    double sum = 0;
    for (size_t j = 0; j < r; ++j) sum += gradient[i * r + j] * gradient[i * r + j];
    squares[i] = sum;
  }
}

/* Squared volume ratios are squared barycentric coordinates plus the contribution normal to the
   current affine hull. The latter matters whenever the data have more than k-1 dimensions. */
static crpx_status
best_exchange (const projection *p, const size_t *ids, double *gradient, double *squares, size_t *slot,
               size_t *candidate)
{
  size_t r = p->rank;
  barycentric_gradients (p, ids, gradient, squares);
  double best = 1 + 128 * DBL_EPSILON * r;
  *candidate = SIZE_MAX;
  for (size_t i = 0; i < p->n; ++i)
    if (p->residual[i] >= 0) {
      const double *row = p->factor + i * r;
      for (size_t t = 0; t <= r; ++t) {
        const double *g = gradient + t * r;
        double lambda = t == 0 ? 1 : 0;
        for (size_t j = 0; j < r; ++j) lambda += row[j] * g[j];
        double ratio = lambda * lambda + p->residual[i] * squares[t];
        if (!isfinite (ratio)) return CRPX_ERROR_NUMERIC;
        if (ratio > best) {
          best = ratio;
          *candidate = i;
          *slot = t;
        }
      }
    }
  return CRPX_OK;
}

static crpx_status
project (const crpx_geometry *g, size_t k, bool affine, const size_t *fixed, const size_t *initial, size_t limit,
         size_t *ids, crpx_selection_step *curve, crpx_report *report, double *score)
{
  crpx_status s = check_shape (g, k, affine);
  if (s != CRPX_OK) return s;
  size_t n = fixed ? k : g->n, r = k - (size_t)affine;
  if (r > SIZE_MAX / n / sizeof (double)) return CRPX_ERROR_OVERFLOW;
  projection p = {.g = g, .subset = fixed, .n = n, .rank = r};
  if (fixed) {
    for (size_t i = 0; i < k; ++i)
      for (size_t j = 0; j < i; ++j)
        if (fixed[i] == fixed[j]) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  s = set_scale (&p);
  if (s != CRPX_OK) return s;
  p.factor = malloc (n * r * sizeof (double));
  p.residual = malloc (n * sizeof (double));
  size_t *selected = malloc (k * sizeof (*selected));
  double *gradient = limit ? malloc (k * r * sizeof (double)) : NULL;
  double *squares = limit ? malloc (k * sizeof (double)) : NULL;
  s = CRPX_ERROR_ALLOCATION;
  if (!p.factor || !p.residual || !selected || (limit && (!gradient || !squares))) goto done;
  for (size_t i = 0; i < k; ++i) selected[i] = initial ? initial[i] : i;
  double value;
  s = factorise (&p, affine, !fixed && !initial, selected, curve, &value);
  if (s != CRPX_OK) goto done;
  crpx_report info = {CRPX_STOP_LIMIT, 0, value};
  while (info.iterations < limit) {
    size_t slot = 0, candidate;
    s = best_exchange (&p, selected, gradient, squares, &slot, &candidate);
    if (s != CRPX_OK) goto done;
    if (candidate == SIZE_MAX) {
      info.reason = CRPX_STOP_RELATIVE;
      break;
    }
    size_t old = selected[slot];
    selected[slot] = candidate;
    s = factorise (&p, true, false, selected, NULL, &value);
    if (s != CRPX_OK) goto done;
    /* Verify monotonicity with a fresh factorisation, including after changes of origin. */
    if (value <= info.objective) {
      selected[slot] = old;
      info.reason = CRPX_STOP_RELATIVE;
      break;
    }
    ++info.iterations;
    info.objective = value;
  }
  if (ids) memcpy (ids, selected, k * sizeof (*ids));
  if (report) *report = info;
  if (score) *score = info.objective;
done:
  free (p.factor);
  free (p.residual);
  free (selected);
  free (gradient);
  free (squares);
  return s;
}

crpx_status
crpx_logdet_score (const crpx_geometry *input, size_t k, const size_t *ids, double *value)
{
  if (!ids || !value) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (project (input, k, false, ids, NULL, 0, NULL, NULL, NULL, value));
}

crpx_status
crpx_logdet_select (const crpx_geometry *input, size_t k, size_t *ids, crpx_selection_step *curve)
{
  if (!ids) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (project (input, k, false, NULL, NULL, 0, ids, curve, NULL, NULL));
}

crpx_status
crpx_simplex_log_volume (const crpx_geometry *input, size_t k, const size_t *ids, double *value)
{
  if (!ids || !value) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (project (input, k, true, ids, NULL, 0, NULL, NULL, NULL, value));
}

crpx_status
crpx_simplex_volume_select (const crpx_geometry *input, size_t k, const size_t *initial, size_t limit, size_t *ids,
                            crpx_report *report)
{
  if (!ids || !report) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (project (input, k, true, NULL, initial, limit, ids, NULL, report, NULL));
}

/* A fixed-size L-ensemble. Store log elementary symmetric sums for all prefixes of the spectrum,
   so subsequent draws need neither a new decomposition nor a potentially overflowing determinant. */
struct crpx_kdpp {
  size_t n, k, rank;
  double *vectors, *log_lambda, *table;
};

void
crpx_kdpp_free (crpx_kdpp *model)
{
  if (!model) return;
  free (model->vectors);
  free (model->log_lambda);
  free (model->table);
  free (model);
}

static double
log_add (double a, double b)
{
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  return fmax (a, b) + log1p (exp (-fabs (a - b)));
}

static crpx_status
spectrum (const crpx_geometry *g, crpx_kdpp *model)
{
  size_t n = g->n, d = g->columns, r = model->rank;
  double *a = malloc (n * d * sizeof (double)), *vt = malloc (r * d * sizeof (double));
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!a || !vt) goto done;
  double scale = 0;
  for (size_t i = 0; i < n * d; ++i) {
    if (!isfinite (g->values[i])) {
      s = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    scale = fmax (scale, fabs (g->values[i]));
  }
  if (!scale) {
    s = CRPX_ERROR_RANK;
    goto done;
  }
  for (size_t i = 0; i < n * d; ++i) a[i] = g->values[i] / scale;
  double *u = model->vectors, *singular = model->log_lambda;
  s = crpx_svd_decompose_array (a, n, d, u, singular, vt, NULL, NULL);
  if (s != CRPX_OK) goto done;
  if (g->type == CRPX_KERNEL) {
    /* An SVD loses the signs of negative eigenvalues. Check the reconstructed PSD matrix,
       including in eigenspaces with equal singular values and opposite signs. */
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j <= i; ++j) {
        long double value = 0;
        for (size_t t = 0; t < r; ++t) value += (long double)u[i * r + t] * u[j * r + t] * singular[t];
        if (!isfinite (kernel_entry (g, i, j)) || fabsl (value - a[i * n + j]) > 256 * DBL_EPSILON * n) {
          s = CRPX_ERROR_INVALID_ARGUMENT;
          goto done;
        }
      }
  }
  double threshold = singular[0] * (16 * DBL_EPSILON * r);
  if (singular[model->k - 1] <= threshold) {
    s = CRPX_ERROR_RANK;
    goto done;
  }
  for (size_t i = 0; i < r; ++i)
    singular[i] =
        singular[i] > threshold ? (g->type == CRPX_FEATURES ? 2 : 1) * (log (singular[i]) + log (scale)) : -INFINITY;
done:
  free (a);
  free (vt);
  return s;
}

crpx_status
crpx_kdpp_new (const crpx_geometry *g, size_t k, crpx_kdpp **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_status s = check_shape (g, k, false);
  if (s != CRPX_OK) return CRPX_REPORT_STATUS (s);
  size_t r = g->n < g->columns ? g->n : g->columns;
  if (r + 1 > SIZE_MAX / (k + 1) / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_kdpp *model = calloc (1, sizeof (*model));
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  model->n = g->n;
  model->rank = r;
  model->k = k;
  model->vectors = malloc (g->n * r * sizeof (double));
  model->log_lambda = malloc (r * sizeof (double));
  model->table = malloc ((r + 1) * (k + 1) * sizeof (double));
  if (!model->vectors || !model->log_lambda || !model->table) s = CRPX_ERROR_ALLOCATION;
  else s = spectrum (g, model);
  if (s != CRPX_OK) {
    crpx_kdpp_free (model);
    return CRPX_REPORT_STATUS (s);
  }
  double *row = model->table;
  row[0] = 0;
  for (size_t j = 1; j <= k; ++j) row[j] = -INFINITY;
  for (size_t i = 0; i < r; ++i) {
    double *next = row + k + 1;
    next[0] = 0;
    for (size_t j = 1; j <= k; ++j) next[j] = log_add (row[j], model->log_lambda[i] + row[j - 1]);
    row = next;
  }
  *out = model;
  return CRPX_OK;
}

double
crpx_kdpp_log_normaliser (const crpx_kdpp *model)
{ return model ? model->table[model->rank * (model->k + 1) + model->k] : NAN; }

/* Reflect the selected row onto the final coordinate, then discard that column. The remaining
   columns are orthonormal and span the subspace vanishing at the selected observation. */
static void
condition_basis (double *basis, size_t n, size_t stride, size_t width, size_t id, double norm, double *v)
{
  double *row = basis + id * stride;
  memcpy (v, row, width * sizeof (*v));
  v[width - 1] += copysign (norm, v[width - 1]);
  double denominator = norm * fabs (v[width - 1]);
  for (size_t i = 0; i < n; ++i) {
    double *x = basis + i * stride;
    double dot = 0;
    for (size_t j = 0; j < width; ++j) dot += x[j] * v[j];
    dot /= denominator;
    for (size_t j = 0; j + 1 < width; ++j) x[j] -= dot * v[j];
  }
  memset (row, 0, width * sizeof (*row));
}

/* Refill all k columns on every draw. No state passes between jobs that share scratch. */
static crpx_status
draw_subset (const crpx_kdpp *model, crpx_rng_stream *rng, size_t *ids, double *basis)
{
  size_t n = model->n, k = model->k, r = model->rank;
  double *weights = basis + n * k, *v = weights + n;
  size_t left = k;
  for (size_t i = r; i && left; --i) {
    const double *prev = model->table + (i - 1) * (k + 1);
    double log_probability = model->log_lambda[i - 1] + prev[left - 1] - prev[k + 1 + left];
    if (left < i && crpx_rng_stream_double (rng) >= exp (log_probability)) continue;
    --left;
    for (size_t j = 0; j < n; ++j) basis[j * k + left] = model->vectors[j * r + i - 1];
  }
  if (left) return CRPX_ERROR_NUMERIC;
  for (size_t width = k; width; --width) {
    long double total = 0;
    for (size_t i = 0; i < n; ++i) {
      double norm2 = 0;
      for (size_t j = 0; j < width; ++j) norm2 += basis[i * k + j] * basis[i * k + j];
      weights[i] = norm2;
      total += norm2;
    }
    if (!(total > 0) || !isfinite (total)) return CRPX_ERROR_NUMERIC;
    long double threshold = crpx_rng_stream_double (rng) * total;
    size_t id = SIZE_MAX;
    for (size_t i = 0; i < n; ++i)
      if (weights[i] > 0) {
        id = i;
        threshold -= weights[i];
        if (threshold < 0) break;
      }
    if (id == SIZE_MAX) return CRPX_ERROR_NUMERIC;
    ids[k - width] = id;
    if (width > 1) condition_basis (basis, n, k, width, id, sqrt (weights[id]), v);
  }
  return CRPX_OK;
}

/* Model construction has already checked n*rank doubles and k <= rank <= n. */
static size_t
draw_stride (const crpx_kdpp *m)
{ return m->n * m->k + m->n + m->k; }

crpx_status
crpx_kdpp_sample (const crpx_kdpp *model, crpx_rng_stream *rng, size_t *ids)
{
  if (!model || !crpx_rng_stream_valid (rng) || !ids) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t stride = draw_stride (model);
  if (stride > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *scratch = malloc (stride * sizeof (double));
  if (!scratch) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status s = draw_subset (model, rng, ids, scratch);
  free (scratch);
  return CRPX_REPORT_STATUS (s);
}

typedef struct {
  const crpx_kdpp *model;
  uint64_t seed, first;
  size_t *ids;
  double *scratch;
  size_t stride;
} draw_batch;

static crpx_status
draw_item (void *data, size_t i, unsigned worker)
{
  const draw_batch *b = data;
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, b->seed, b->first + i);
  return draw_subset (b->model, &rng, b->ids + i * b->model->k, b->scratch + worker * b->stride);
}

crpx_status
crpx_kdpp_sample_batch (const crpx_kdpp *model, uint64_t seed, uint64_t first, size_t count, size_t *ids,
                        const crpx_execution_options *options, crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!model || !ids) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_execution_options plan = crpx_batch_plan (options, crpx_batch_block (256, model->n));
  unsigned workers = crpx_batch_workers (count, &plan);
  size_t stride = draw_stride (model);
  if (count - 1 > UINT64_MAX - first || count > SIZE_MAX / sizeof (*ids) / model->k ||
      stride > SIZE_MAX / sizeof (double) / workers)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *scratch = malloc (workers * stride * sizeof (double));
  if (!scratch) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  draw_batch b = {model, seed, first, ids, scratch, stride};
  crpx_status s = crpx_batch_run (count, draw_item, &b, &plan, statuses);
  free (scratch);
  return s;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_subset_logdet (const crpx_geometry *input, size_t k, const size_t *ids, double *logdet)
{ return crpx_logdet_score (input, k, ids, logdet); }
