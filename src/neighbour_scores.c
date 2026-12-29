/* SPDX-License-Identifier: MIT */
/* Reuse one distance scan for several neighbourhood sizes and fixed-reference predictions. */
#include "neighbours.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static crpx_status
scan_rows (size_t n, size_t k, size_t first, size_t count, bool training, crpx_bounded_distance distance, void *data,
           crpx_neighbour *rows)
{
  if (!k || k > n || (training && k == n) || !distance || !rows || !count) return CRPX_ERROR_INVALID_ARGUMENT;
  if (count - 1 > SIZE_MAX - first || count > SIZE_MAX / sizeof (*rows) / k) return CRPX_ERROR_OVERFLOW;
  crpx_queue *q;
  crpx_status s = crpx_queue_new (k, NULL, NULL, &q);
  if (s) return s;
  for (size_t i = 0; i < count; ++i) {
    /* Splitting the scan at the diagonal keeps distinct observations at distance zero. */
    size_t after = training ? i + 1 : 0;
    if (training) s = crpx_neighbours_scan (q, i, 0, i, INFINITY, false, distance, data, NULL, NULL);
    if (!s) s = crpx_neighbours_scan (q, first + i, after, n - after, INFINITY, false, distance, data, NULL, NULL);
    if (s) break;
    /* The maximum leaves the queue first, emptying it for reuse on the next row. */
    for (size_t j = k; j; --j) crpx_queue_pop (q, rows + i * k + j - 1);
  }
  crpx_queue_free (q);
  return s;
}

crpx_status
crpx_knn_find_training_neighbours (size_t n, size_t k, crpx_bounded_distance distance, void *data, crpx_neighbour *rows)
{ return CRPX_REPORT_STATUS (scan_rows (n, k, 0, n, true, distance, data, rows)); }

crpx_status
crpx_knn_find_query_neighbours (size_t n, size_t k, size_t first, size_t count, crpx_bounded_distance distance,
                                void *data, crpx_neighbour *rows)
{ return CRPX_REPORT_STATUS (scan_rows (n, k, first, count, false, distance, data, rows)); }

static bool
valid_row (size_t n, size_t k, const crpx_neighbour *row)
{
  if (!row || !k || k > n || k > SIZE_MAX / sizeof (*row)) return false;
  for (size_t j = 0; j < k; ++j) {
    double d = row[j].distance;
    if (row[j].id >= n || !isfinite (d) || d < 0) return false;
    if (j && (d < row[j - 1].distance || (d == row[j - 1].distance && row[j].id <= row[j - 1].id))) return false;
  }
  return true;
}

typedef struct {
  double radius, reach, rms, mean;
} local_scale;

struct crpx_knn_reference {
  size_t n, stride, k;
  const crpx_neighbour *rows;
  size_t *offset, *incoming;
  local_scale *scale;
  double plof_rms;
};

void
crpx_knn_reference_free (crpx_knn_reference *ref)
{
  if (!ref) return;
  free (ref->offset);
  free (ref->incoming);
  free (ref->scale);
  free (ref);
}

/* Identical zero scales give equal densities. This limiting convention avoids tuning an epsilon in the units of a particular application. */
static double
ratio (double x, double y)
{ return x == y ? 1 : y > 0 ? x / y : INFINITY; }

static local_scale
scales (const crpx_knn_reference *ref, const crpx_neighbour *row)
{
  size_t k = ref->k;
  local_scale s = {.radius = row[k - 1].distance};
  double squares = 0;
  for (size_t j = 0; j < k; ++j) {
    /* Divide before squaring to preserve the scale for very large or very small distances. */
    double d = s.radius ? row[j].distance / s.radius : 0;
    squares += d * d;
    s.mean += (row[j].distance - s.mean) / (j + 1);
    double reach = fmax (row[j].distance, ref->scale[row[j].id].radius);
    s.reach += (reach - s.reach) / (j + 1);
  }
  s.rms = s.radius * sqrt (squares / k);
  return s;
}

static double
plof_score (const crpx_knn_reference *ref, const crpx_neighbour *row, double rms)
{
  double mean = 0;
  for (size_t j = 0; j < ref->k; ++j) mean += (ref->scale[row[j].id].rms - mean) / (j + 1);
  return ratio (rms, mean) - 1;
}

/* Accumulate a sum of squares in units of the largest absolute value seen so far. */
static double
plof_rms (const crpx_knn_reference *ref)
{
  double maximum = 0, sum = 0;
  for (size_t i = 0; i < ref->n; ++i) {
    double x = fabs (plof_score (ref, ref->rows + i * ref->stride, ref->scale[i].rms));
    if (!isfinite (x)) return INFINITY;
    if (x > maximum) {
      double r = maximum / x;
      sum = 1 + sum * r * r;
      maximum = x;
    } else if (x > 0) {
      double r = x / maximum;
      sum += r * r;
    }
  }
  return maximum * sqrt (sum / ref->n);
}

static crpx_status
prepare (crpx_knn_reference *ref, size_t *mark)
{
  size_t n = ref->n, k = ref->k;
  /* First count incoming edges and register every radius before computing reachability. */
  for (size_t i = 0; i < n; ++i) {
    const crpx_neighbour *row = ref->rows + i * ref->stride;
    if (!valid_row (n, k, row)) return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t j = 0; j < k; ++j) {
      size_t id = row[j].id;
      if (id == i || mark[id] == i + 1) return CRPX_ERROR_INVALID_ARGUMENT;
      mark[id] = i + 1;
      ++ref->offset[id + 1];
    }
    ref->scale[i].radius = row[k - 1].distance;
  }
  for (size_t i = 0; i < n; ++i) { mark[i] = ref->offset[i]; ref->offset[i + 1] += ref->offset[i]; }
  /* Visiting sources in order produces sorted reverse adjacency lists without an extra sort. */
  for (size_t i = 0; i < n; ++i) {
    const crpx_neighbour *row = ref->rows + i * ref->stride;
    for (size_t j = 0; j < k; ++j) ref->incoming[mark[row[j].id]++] = i;
    ref->scale[i] = scales (ref, row);
  }
  ref->plof_rms = plof_rms (ref);
  return CRPX_OK;
}

crpx_status
crpx_knn_reference_new (size_t n, size_t stride, size_t k, const crpx_neighbour *rows, crpx_knn_reference **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!rows || !k || k >= n || k > stride) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (*rows) / stride || n > SIZE_MAX / sizeof (local_scale))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_knn_reference *ref = calloc (1, sizeof *ref);
  if (!ref) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  ref->n = n;
  ref->k = k;
  ref->stride = stride;
  ref->rows = rows;
  ref->offset = calloc (n + 1, sizeof (*ref->offset));
  ref->incoming = malloc (n * k * sizeof (*ref->incoming));
  ref->scale = malloc (n * sizeof (*ref->scale));
  size_t *mark = calloc (n, sizeof *mark);
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (ref->offset && ref->incoming && ref->scale && mark) s = prepare (ref, mark);
  free (mark);
  if (s) crpx_knn_reference_free (ref);
  else *out = ref;
  return CRPX_REPORT_STATUS (s);
}

crpx_status
crpx_knn_score (const crpx_knn_reference *ref, const crpx_neighbour *row, crpx_knn_scores *scores)
{
  if (!ref || !scores || !valid_row (ref->n, ref->k, row)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t k = ref->k;
  local_scale s = scales (ref, row);
  double lo = row[(k - 1) / 2].distance, hi = row[k / 2].distance;
  crpx_knn_scores result = {.nearest = row[0].distance,
                            .kth = s.radius,
                            .median = lo + (hi - lo) / 2,
                            .rms = s.rms,
                            .mean = s.mean,
                            .plof = plof_score (ref, row, s.rms),
                            .dimension = NAN};
  double logs = 0;
  for (size_t j = 0; j < k; ++j) {
    double d = row[j].distance;
    local_scale neighbour = ref->scale[row[j].id];
    /* Density is reciprocal scale. Averaging the ratios avoids taking either reciprocal separately. */
    result.lof += ratio (s.reach, neighbour.reach) / k;
    result.simplified_lof += ratio (s.mean, neighbour.mean) / k;
    result.radius_ratio += ratio (s.radius, neighbour.radius) / k;
    if (result.nearest > 0 && d < s.radius) {
      /* log1p preserves differences in nearly equidistant shells. */
      if (d > s.radius / 2) logs += log1p ((s.radius - d) / d);
      else logs += log (s.radius) - log (d);
    }
  }
  if (logs > 0) result.dimension = (k - 1) / logs;
  *scores = result;
  return CRPX_OK;
}

crpx_status
crpx_knn_loop_score (const crpx_knn_reference *ref, double plof, double lambda, double *score)
{
  if (!ref || !score || !(plof >= -1) || !(lambda > 0) || !isfinite (lambda))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!isfinite (ref->plof_rms)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  if (plof <= 0) *score = 0;
  else if (ref->plof_rms == 0) *score = 1;
  else *score = erf (plof / ref->plof_rms / lambda / sqrt (2.0));
  return CRPX_OK;
}

crpx_status
crpx_knn_incoming (const crpx_knn_reference *ref, size_t id, const size_t **ids, size_t *count)
{
  if (!ref || id >= ref->n || !ids || !count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *ids = ref->incoming + ref->offset[id];
  *count = ref->offset[id + 1] - ref->offset[id];
  return CRPX_OK;
}

/* Reverse lists are sorted by source ID. Forward lists are in distance order. */
static bool
has_edge (const crpx_knn_reference *ref, size_t from, size_t to)
{
  size_t lo = ref->offset[to], hi = ref->offset[to + 1];
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (ref->incoming[mid] == from) return true;
    if (ref->incoming[mid] < from) lo = mid + 1;
    else hi = mid;
  }
  return false;
}

crpx_status
crpx_knn_connectivity (const crpx_knn_reference *ref, size_t id, size_t *mutual, double *inflo)
{
  if (!ref || id >= ref->n || !mutual || !inflo) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t both = 0, degree = ref->offset[id + 1] - ref->offset[id];
  double radius = ref->scale[id].radius;
  long double sum = 0;
  for (size_t j = ref->offset[id]; j < ref->offset[id + 1]; ++j)
    sum += ratio (radius, ref->scale[ref->incoming[j]].radius);
  for (size_t j = 0; j < ref->k; ++j) {
    size_t other = ref->rows[id * ref->stride + j].id;
    if (has_edge (ref, other, id)) ++both;
    else sum += ratio (radius, ref->scale[other].radius);
  }
  *mutual = both;
  *inflo = (double)(sum / (degree + ref->k - both));
  return CRPX_OK;
}

crpx_status
crpx_knn_shared (const crpx_knn_reference *ref, size_t first, size_t second, size_t *shared, double *jaccard)
{
  if (!ref || first >= ref->n || second >= ref->n || !shared || !jaccard)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t count = 0;
  for (size_t j = 0; j < ref->k; ++j) count += has_edge (ref, second, ref->rows[first * ref->stride + j].id);
  *shared = count;
  *jaccard = (double)count / (2 * ref->k - count);
  return CRPX_OK;
}

crpx_status
crpx_knn_geometry (size_t n, size_t k, const crpx_neighbour *row, crpx_bounded_distance distance, void *data,
                   double *scratch, double *ldof, double *chaining)
{
  if (!distance || !scratch || !ldof || !chaining || !valid_row (n, k, row))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double query_mean = 0, pair_mean = 0, chain = 0, pairs = 0, weights = 0;
  for (size_t j = 0; j < k; ++j) { scratch[j] = row[j].distance; query_mean += (scratch[j] - query_mean) / (j + 1); }
  /* Prim's algorithm starts from the query. Each added point supplies one new edge to each remaining point. This visits each unordered
     reference pair once, also giving the LDOF divisor. */
  for (size_t remaining = k; remaining; --remaining) {
    size_t best = k;
    for (size_t j = 0; j < k; ++j) if (scratch[j] >= 0 && (best == k || scratch[j] < scratch[best])) best = j;
    weights += remaining;
    chain += (scratch[best] - chain) * (remaining / weights);
    scratch[best] = -1;
    for (size_t j = 0; j < k; ++j) {
      if (scratch[j] < 0) continue;
      double d = NAN;
      crpx_status s = distance (data, row[best].id, row[j].id, INFINITY, &d);
      if (s) return CRPX_REPORT_STATUS (s);
      if (!isfinite (d) || d < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      pair_mean += (d - pair_mean) / ++pairs;
      scratch[j] = fmin (scratch[j], d);
    }
  }
  *ldof = k == 1 ? NAN : ratio (query_mean, pair_mean);
  *chaining = chain;
  return CRPX_OK;
}

crpx_status
crpx_knn_cof (size_t n, size_t k, const crpx_neighbour *row, const double *reference_chaining, double chaining,
              double *cof)
{
  if (!reference_chaining || !cof || !isfinite (chaining) || chaining < 0 || !valid_row (n, k, row))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double mean = 0;
  for (size_t j = 0; j < k; ++j) {
    double x = reference_chaining[row[j].id];
    if (!isfinite (x) || x < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    mean += (x - mean) / (j + 1);
  }
  *cof = ratio (chaining, mean);
  return CRPX_OK;
}

crpx_status
crpx_knn_classify (size_t n, size_t k, const crpx_neighbour *row, const size_t *labels, size_t classes, size_t *counts,
                   size_t *winner, double *entropy)
{
  if (!labels || !classes || classes > SIZE_MAX / sizeof (*counts) || !counts || !winner || !entropy ||
      !valid_row (n, k, row))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t j = 0; j < k; ++j)
    if (labels[row[j].id] >= classes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  memset (counts, 0, classes * sizeof (*counts));
  for (size_t j = 0; j < k; ++j) ++counts[labels[row[j].id]];
  size_t best = 0;
  double h = 0;
  for (size_t c = 0; c < classes; ++c) {
    if (!counts[c]) continue;
    if (counts[c] > counts[best]) best = c;
    double p = (double)counts[c] / k;
    h -= p * log (p);
  }
  *winner = best;
  *entropy = h;
  return CRPX_OK;
}

crpx_status
crpx_knn_regress (size_t n, size_t k, const crpx_neighbour *row, const double *responses, double *mean)
{
  if (!responses || !mean || !valid_row (n, k, row)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double m = 0;
  for (size_t j = 0; j < k; ++j) {
    double x = responses[row[j].id];
    if (!isfinite (x)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    /* Opposite signs can overflow in x-m even when the average is finite. */
    if ((x < 0) != (m < 0)) m += x / (j + 1) - m / (j + 1);
    else m += (x - m) / (j + 1);
  }
  *mean = m;
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_knn_training_rows (size_t n, size_t k, crpx_bounded_distance distance, void *data, crpx_neighbour *rows)
{ return crpx_knn_find_training_neighbours (n, k, distance, data, rows); }

crpx_status
crpx_knn_query_rows (size_t n, size_t k, size_t first, size_t count, crpx_bounded_distance distance, void *data,
                     crpx_neighbour *rows)
{ return crpx_knn_find_query_neighbours (n, k, first, count, distance, data, rows); }
