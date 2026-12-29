/* SPDX-License-Identifier: MIT */
/* Partition numeric observations by centroid or dissimilarities by exemplar. */
#include "partition.h"
#include "execution_internal.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "neighbours.h"
void
crpx_partition_free (crpx_partition *p)
{
  if (!p) return;
  free (p->labels);
  free (p->sizes);
  free (p->centres);
  free (p->exemplars);
  free (p);
}
static crpx_partition *
allocate_partition (size_t n, size_t k, size_t d)
{
  crpx_partition *p = calloc (1, sizeof *p);
  if (!p) return NULL;
  p->n = n;
  p->k = k;
  p->dimensions = d;
  p->labels = calloc (n, sizeof (size_t));
  p->sizes = calloc (k, sizeof (size_t));
  if (d) p->centres = calloc (k * d, sizeof (double));
  else p->exemplars = calloc (k, sizeof (size_t));
  if (!p->labels || !p->sizes || (!p->centres && !p->exemplars)) {
    crpx_partition_free (p);
    return NULL;
  }
  return p;
}
static double
squared_distance (const double *x, const double *y, size_t d)
{
  double s = 0;
  for (size_t j = 0; j < d; j++) {
    double z = x[j] - y[j];
    s += z * z;
  }
  return s;
}
struct rows {
  const double *x;
  size_t d;
};
static crpx_status
euclidean_distance (void *data, size_t i, size_t j, double bound, double *out)
{
  struct rows *r = data;
  (void)bound;
  *out = sqrt (squared_distance (r->x + i * r->d, r->x + j * r->d, r->d));
  return isfinite (*out) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}
static bool
valid_rows (const double *x, size_t n, size_t d)
{
  if (!x || !n || !d || n > SIZE_MAX / sizeof (double) / d || n > SIZE_MAX / sizeof (size_t)) return false;
  for (size_t i = 0; i < n * d; i++)
    if (!isfinite (x[i])) return false;
  return true;
}
/* Online means avoid large intermediate coordinate sums. */
static double
update_centres (crpx_partition *p, const double *x)
{
  size_t d = p->dimensions;
  memset (p->sizes, 0, p->k * sizeof (size_t));
  memset (p->centres, 0, p->k * d * sizeof (double));
  for (size_t i = 0; i < p->n; i++) {
    size_t c = p->labels[i];
    double *centre = p->centres + c * d;
    double count = ++p->sizes[c];
    for (size_t j = 0; j < d; j++) centre[j] += (x[i * d + j] - centre[j]) / count;
  }
  double cost = 0;
  for (size_t i = 0; i < p->n; i++) cost += squared_distance (x + i * d, p->centres + p->labels[i] * d, d);
  return cost;
}
crpx_status
crpx_kmeans_fit (const double *x, size_t n, size_t d, size_t k, const size_t *initial, crpx_rng_stream *rng,
                 size_t limit, crpx_partition **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!valid_rows (x, n, d) || !k || k > n || !limit || (!initial && !rng))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_partition *p = allocate_partition (n, k, d);
  double *error = calloc (n, sizeof (double));
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!p || !error) goto done;
  if (!initial) {
    struct rows r = {x, d};
    s = crpx_landmarks_select (n, k, CRPX_LANDMARK_PLUS_PLUS, rng, euclidean_distance, &r, p->labels);
    if (s) goto done;
    initial = p->labels;
  }
  for (size_t c = 0; c < k; c++) {
    if (initial[c] >= n || error[initial[c]]) {
      s = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    error[initial[c]] = 1;
    memcpy (p->centres + c * d, x + initial[c] * d, d * sizeof (double));
  }
  memset (p->labels, 0, n * sizeof (size_t));
  s = CRPX_OK;
  while (p->iterations < limit) {
    bool changed = false;
    memset (p->sizes, 0, k * sizeof (size_t));
    for (size_t i = 0; i < n; i++) {
      size_t best = p->labels[i];
      double least = squared_distance (x + i * d, p->centres + best * d, d);
      for (size_t c = 0; c < k; c++) {
        if (c == p->labels[i]) continue;
        double v = squared_distance (x + i * d, p->centres + c * d, d);
        if (v < least) {
          best = c;
          least = v;
        }
      }
      if (!isfinite (least)) {
        s = CRPX_ERROR_NUMERIC;
        goto done;
      }
      error[i] = least;
      p->sizes[best]++;
      changed |= p->labels[i] != best;
      p->labels[i] = best;
    }
    for (size_t c = 0; c < k; c++)
      if (!p->sizes[c]) {
        size_t pick = 0;
        double high = -1;
        for (size_t i = 0; i < n; i++)
          if (p->sizes[p->labels[i]] > 1 && error[i] > high) {
            high = error[i];
            pick = i;
          }
        p->sizes[p->labels[pick]]--;
        p->labels[pick] = c;
        p->sizes[c]++;
        changed = true;
      }
    p->cost = update_centres (p, x);
    if (!isfinite (p->cost)) {
      s = CRPX_ERROR_NUMERIC;
      goto done;
    }
    p->iterations++;
    if (!changed && p->iterations > 1) {
      p->converged = true;
      break;
    }
  }
done:
  free (error);
  if (s) crpx_partition_free (p);
  else *out = p;
  return CRPX_REPORT_STATUS (s);
}
crpx_status
crpx_kmeans_bisect (const double *x, size_t n, size_t d, const crpx_bisection *o, crpx_rng_stream *rng,
                    crpx_partition **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!o || !rng || !valid_rows (x, n, d) || !o->k_limit || o->k_limit > n || !o->max_iterations || !o->min_size ||
      !o->max_size || !isfinite (o->min_gain) || o->min_gain < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_partition *p = allocate_partition (n, o->k_limit, d);
  double *block = malloc (n * d * sizeof (double));
  size_t *depth = calloc (o->k_limit, sizeof (size_t));
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!p || !block || !depth) goto done;
  p->k = 1;
  p->cost = update_centres (p, x);
  p->converged = true;
  if (!isfinite (p->cost)) {
    s = CRPX_ERROR_NUMERIC;
    goto done;
  }
  s = CRPX_OK;
  while (p->k < o->k_limit) {
    size_t target = 0, m = o->max_size;
    bool found = false;
    for (size_t j = 0; j < p->k; j++)
      if (depth[j] < o->depth_limit && p->sizes[j] > m && p->sizes[j] / 2 >= o->min_size) {
        m = p->sizes[j];
        target = j;
        found = true;
      }
    if (!found) break;
    double before = 0;
    size_t t = 0;
    for (size_t i = 0; i < n; i++)
      if (p->labels[i] == target) {
        memcpy (block + t++ * d, x + i * d, d * sizeof (double));
        before += squared_distance (x + i * d, p->centres + target * d, d);
      }
    crpx_partition *pair = NULL;
    s = crpx_kmeans_fit (block, m, d, 2, NULL, rng, o->max_iterations, &pair);
    if (s) break;
    p->iterations += pair->iterations;
    p->converged &= pair->converged;
    if (pair->sizes[0] < o->min_size || pair->sizes[1] < o->min_size || before - pair->cost < o->min_gain)
      depth[target] = SIZE_MAX;
    else {
      t = 0;
      for (size_t i = 0; i < n; i++)
        if (p->labels[i] == target && pair->labels[t++]) p->labels[i] = p->k;
      depth[p->k] = ++depth[target];
      p->k++;
      p->cost = update_centres (p, x);
    }
    crpx_partition_free (pair);
  }
done:
  free (block);
  free (depth);
  if (s) crpx_partition_free (p);
  else *out = p;
  return CRPX_REPORT_STATUS (s);
}

/* Dense and sparse neighbourhoods share the same row traversal. */
static double
similarity (const double *triangle, const double *pref, size_t i, size_t j)
{
  if (i == j) return pref[i];
  size_t hi = i > j ? i : j, lo = i > j ? j : i;
  return -triangle[hi * (hi - 1) / 2 + lo];
}
crpx_status
crpx_affinity_propagation_fit (const struct crpx_distance_matrix_struct *matrix, const double *pref,
                               const size_t *offset, const size_t *ids, double damping, size_t stable, size_t limit,
                               crpx_partition **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!matrix || !pref || !(damping >= 0 && damping < 1) || !stable || !limit || (!offset != !ids))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_distance_matrix_size (matrix);
  if (n < 2 || n > SIZE_MAX / n || (offset && offset[0])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t edges = offset ? offset[n] : n * n;
  if (edges > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  const double *triangle = crpx_distance_matrix_data (matrix, NULL);
  double *r = calloc (edges, sizeof (double)), *a = calloc (edges, sizeof (double)),
         *sums = calloc (n, sizeof (double));
  size_t *start = calloc (n + 1, sizeof (size_t)), *diag = calloc (n, sizeof (size_t));
  crpx_partition *p = allocate_partition (n, n, 0);
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!r || !a || !sums || !diag || !start || !p) goto done;
  status = CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i <= n; i++) start[i] = offset ? offset[i] : i * n;
  for (size_t i = 0; i < n; i++) {
    if (start[i + 1] > edges || start[i + 1] <= start[i] || start[i + 1] - start[i] < 2) goto done;
    diag[i] = SIZE_MAX;
    for (size_t t = start[i]; t < start[i + 1]; t++) {
      size_t j = ids ? ids[t] : t - start[i];
      if (j >= n || (ids && t > start[i] && ids[t - 1] >= j) || !isfinite (similarity (triangle, pref, i, j)))
        goto done;
      if (i == j) diag[i] = t;
    }
    if (diag[i] == SIZE_MAX) goto done;
  }
  size_t streak = 0;
  status = CRPX_ERROR_NUMERIC;
  while (p->iterations < limit) {
    memset (sums, 0, n * sizeof (double));
    /* Two maxima per row let each candidate exclude its own support in constant time. */
    for (size_t i = 0; i < n; i++) {
      double top = -INFINITY, second = -INFINITY;
      size_t best = 0;
      for (size_t t = start[i]; t < start[i + 1]; t++) {
        size_t j = ids ? ids[t] : t - start[i];
        double v = a[t] + similarity (triangle, pref, i, j);
        if (v > top) {
          second = top;
          top = v;
          best = t;
        } else if (v > second) second = v;
      }
      for (size_t t = start[i]; t < start[i + 1]; t++) {
        size_t j = ids ? ids[t] : t - start[i];
        double v = similarity (triangle, pref, i, j) - (t == best ? second : top);
        r[t] = damping * r[t] + (1 - damping) * v;
        sums[j] += i == j ? r[t] : fmax (0, r[t]);
        if (!isfinite (r[t]) || !isfinite (sums[j])) goto done;
      }
    }
    bool changed = false;
    p->k = 0;
    for (size_t i = 0; i < n; i++) {
      for (size_t t = start[i]; t < start[i + 1]; t++) {
        size_t j = ids ? ids[t] : t - start[i];
        double v = i == j ? sums[j] - r[t] : fmin (0, sums[j] - fmax (0, r[t]));
        a[t] = damping * a[t] + (1 - damping) * v;
        if (!isfinite (a[t])) goto done;
      }
      size_t exemplar = r[diag[i]] + a[diag[i]] > 0;
      changed |= p->labels[i] != exemplar;
      p->labels[i] = exemplar;
      if (exemplar) p->exemplars[p->k++] = i;
    }
    p->iterations++;
    streak = !p->k ? 0 : changed ? 1 : streak + 1;
    if (streak >= stable) {
      p->converged = true;
      break;
    }
  }
  status = CRPX_ERROR_CONVERGENCE;
  if (!p->k) goto done;
  /* Recycle diagonal indices as an inverse map. */
  for (size_t i = 0; i < n; i++) diag[i] = SIZE_MAX;
  for (size_t c = 0; c < p->k; c++) diag[p->exemplars[c]] = c;
  for (size_t i = 0; i < n; i++) {
    size_t label = diag[i];
    double best = 0;
    if (label == SIZE_MAX) {
      best = INFINITY;
      for (size_t t = start[i]; t < start[i + 1]; t++) {
        size_t j = ids ? ids[t] : t - start[i];
        if (diag[j] == SIZE_MAX) continue;
        double v = -similarity (triangle, pref, i, j);
        if (v < best) {
          best = v;
          label = diag[j];
        }
      }
    }
    if (label == SIZE_MAX) goto done;
    p->labels[i] = label;
    p->sizes[label]++;
    p->cost += best;
  }
  status = isfinite (p->cost) ? CRPX_OK : CRPX_ERROR_NUMERIC;
done:
  free (a);
  free (r);
  free (sums);
  free (diag);
  free (start);
  if (status) crpx_partition_free (p);
  else *out = p;
  return CRPX_REPORT_STATUS (status);
}

typedef struct {
  const double *x;
  size_t n, d, k, limit;
  uint64_t seed, first;
  crpx_partition **results;
} kmeans_batch;

/* A start is the unit of parallelism. Preserve row order for means, ties and residual sums. */
static crpx_status
run_start (void *data, size_t i, unsigned worker)
{
  (void)worker;
  const kmeans_batch *b = data;
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, b->seed, b->first + i);
  return crpx_kmeans_fit (b->x, b->n, b->d, b->k, NULL, &rng, b->limit, b->results + i);
}

crpx_status
crpx_kmeans_fit_batch (const double *x, size_t n, size_t d, size_t k, size_t limit, uint64_t seed, uint64_t first,
                       size_t count, crpx_partition **results, const crpx_execution_options *options,
                       crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!results) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*results) || count - 1 > UINT64_MAX - first)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  kmeans_batch b = {x, n, d, k, limit, seed, first, results};
  crpx_execution_options plan = crpx_batch_plan (options, crpx_batch_block (256, n));
  return crpx_batch_run (count, run_start, &b, &plan, statuses);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_kmeans_run (const double *x, size_t n, size_t dimensions, size_t k, const size_t *initial, crpx_rng_stream *rng,
                 size_t max_iterations, crpx_partition **out)
{ return crpx_kmeans_fit (x, n, dimensions, k, initial, rng, max_iterations, out); }

crpx_status
crpx_kmeans_run_batch (const double *x, size_t n, size_t dimensions, size_t k, size_t max_iterations, uint64_t seed,
                       uint64_t first_id, size_t count, crpx_partition **results, const crpx_execution_options *options,
                       crpx_status *statuses)
{
  return crpx_kmeans_fit_batch (x, n, dimensions, k, max_iterations, seed, first_id, count, results, options, statuses);
}

crpx_status
crpx_affinity_propagation (const struct crpx_distance_matrix_struct *matrix, const double *preference,
                           const size_t *offsets, const size_t *indices, double damping, size_t stable,
                           size_t max_iterations, crpx_partition **out)
{ return crpx_affinity_propagation_fit (matrix, preference, offsets, indices, damping, stable, max_iterations, out); }
