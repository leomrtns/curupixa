/* SPDX-License-Identifier: MIT */
/* Bounded priority queues, streaming neighbours and landmark coordinates. */
#include "diversity.h"
#include <stdlib.h>
#include <float.h>
#include <math.h>
#include <string.h>

struct crpx_queue {
  size_t n, capacity;
  crpx_neighbour *items;
  crpx_priority_compare compare;
  void *context;
};
crpx_status
crpx_queue_new (size_t capacity, crpx_priority_compare compare, void *context, crpx_queue **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!capacity || capacity > SIZE_MAX / sizeof (crpx_neighbour))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_queue *q = calloc (1, sizeof *q);
  if (!q || !(q->items = malloc (capacity * sizeof *q->items))) {
    free (q);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  q->capacity = capacity;
  q->compare = compare;
  q->context = context;
  *out = q;
  return CRPX_OK;
}
void
crpx_queue_free (crpx_queue *q)
{
  if (q) free (q->items);
  free (q);
}
void
crpx_queue_clear (crpx_queue *q)
{
  if (q) q->n = 0;
}
size_t
crpx_queue_size (const crpx_queue *q)
{ return q ? q->n : 0; }
static bool
worse (const crpx_queue *q, crpx_neighbour a, crpx_neighbour b)
{
  if (q->compare) return q->compare (a, b, q->context) > 0;
  return a.distance == b.distance ? a.id > b.id : a.distance > b.distance;
}
/* Replacing the root takes one descent even when the queue is full. */
static void
sink (crpx_queue *q, crpx_neighbour item)
{
  size_t i = 0;
  while (2 * i + 1 < q->n) {
    size_t j = 2 * i + 1;
    if (j + 1 < q->n && worse (q, q->items[j + 1], q->items[j])) j++;
    if (!worse (q, q->items[j], item)) break;
    q->items[i] = q->items[j];
    i = j;
  }
  q->items[i] = item;
}
crpx_status
crpx_queue_push (crpx_queue *q, crpx_neighbour item)
{
  if (!q || !isfinite (item.distance)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (q->n == q->capacity) {
    if (worse (q, q->items[0], item)) sink (q, item);
    return CRPX_OK;
  }
  size_t i = q->n++;
  while (i && worse (q, item, q->items[(i - 1) / 2])) {
    q->items[i] = q->items[(i - 1) / 2];
    i = (i - 1) / 2;
  }
  q->items[i] = item;
  return CRPX_OK;
}
crpx_status
crpx_queue_peek (const crpx_queue *q, crpx_neighbour *out)
{
  if (!q || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!q->n) return CRPX_ERROR_NOT_FOUND;
  *out = q->items[0];
  return CRPX_OK;
}
crpx_status
crpx_queue_pop (crpx_queue *q, crpx_neighbour *out)
{
  crpx_status s = crpx_queue_peek (q, out);
  if (!s && --q->n) sink (q, q->items[q->n]);
  return s;
}
crpx_status
crpx_neighbours_scan (crpx_queue *q, size_t query, size_t first, size_t n, double radius, bool skip_zero,
                      crpx_bounded_distance distance, void *data, crpx_neighbour_visit visit, void *visitor_data)
{
  if (!distance || !(radius >= 0) || n > SIZE_MAX - first || (q ? q->compare != NULL || visit != NULL : !visit))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = first; i < first + n; i++) {
    double limit = q && q->n == q->capacity ? fmin (radius, q->items[0].distance) : radius, d = NAN;
    crpx_status s = distance (data, query, i, limit, &d);
    if (s) return CRPX_REPORT_STATUS (s);
    if (!(d >= 0) || (!isfinite (d) && d <= limit)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
    if (d > limit || (skip_zero && !d)) continue;
    crpx_neighbour item = {i, d};
    s = q ? crpx_queue_push (q, item) : visit (visitor_data, item);
    if (s) return CRPX_REPORT_STATUS (s);
  }
  return CRPX_OK;
}
crpx_status
crpx_landmark_row (size_t query, const size_t *refs, size_t m, crpx_bounded_distance distance, void *data, double *row)
{
  if (!refs || !distance || !row) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < m; i++) {
    crpx_status s = distance (data, query, refs[i], INFINITY, row + i);
    if (s) return CRPX_REPORT_STATUS (s);
    if (!isfinite (row[i]) || row[i] < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  }
  return CRPX_OK;
}
/* Maintain nearest distances to a growing set. A non-NULL sum requests exact distances for every update.
   Selected points carry a negative sentinel, distinct from an unselected duplicate at distance zero. */
static crpx_status
update_distances (size_t n, size_t centre, crpx_bounded_distance distance, void *data, double *near, double *sum,
                  size_t *farthest, double *radius)
{
  *radius = -1;
  for (size_t i = 0; i < n; ++i)
    if (near[i] >= 0) {
      double bound = sum ? INFINITY : near[i], d = NAN;
      crpx_status s = distance (data, i, centre, bound, &d);
      if (s) return s;
      if (!(d >= 0) || (!isfinite (d) && !isfinite (bound))) return CRPX_ERROR_NUMERIC;
      if (sum) {
        sum[i] += d;
        if (!isfinite (sum[i])) return CRPX_ERROR_OVERFLOW;
      }
      near[i] = fmin (d, near[i]);
      if (near[i] > *radius) {
        *radius = near[i];
        *farthest = i;
      }
    }
  return CRPX_OK;
}

crpx_status
crpx_landmarks_select (size_t n, size_t m, crpx_landmark_method method, crpx_rng_stream *rng,
                       crpx_bounded_distance distance, void *data, size_t *refs)
{
  if (!m || m > n || n > SIZE_MAX / sizeof (double) || !crpx_rng_stream_valid (rng) || !refs ||
      (unsigned)method > CRPX_LANDMARK_PLUS_PLUS || (!distance && method != CRPX_LANDMARK_UNIFORM))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *near = malloc (n * sizeof *near);
  if (!near) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < n; i++) near[i] = INFINITY;
  crpx_status s = CRPX_OK;
  for (size_t k = 0; k < m; k++) {
    size_t best = 0;
    double largest = -1;
    /* Negative entries mark selected points, including identical observations. */
    if (k && method != CRPX_LANDMARK_UNIFORM) {
      s = update_distances (n, refs[k - 1], distance, data, near, NULL, &best, &largest);
      if (s) goto done;
    }
    if (largest <= 0) {
      uint64_t r;
      crpx_rng_stream_range (rng, n - k, &r);
      for (size_t i = 0; i < n; i++)
        if (near[i] >= 0 && r-- == 0) {
          best = i;
          break;
        }
    } else if (method == CRPX_LANDMARK_PLUS_PLUS) {
      /* Weighted reservoir avoids summing unscaled squared distances. */
      double total = 0;
      for (size_t i = 0; i < n; i++)
        if (near[i] > 0) {
          double w = near[i] / largest;
          w *= w;
          total += w;
          if (crpx_rng_stream_double (rng) * total < w) best = i;
        }
    }
    refs[k] = best;
    near[best] = -1;
  }
done:
  free (near);
  return CRPX_REPORT_STATUS (s);
}

crpx_status
crpx_matrix_distance (void *data, size_t i, size_t j, double bound, double *distance)
{
  (void)bound;
  crpx_status s = crpx_distance_matrix_get (data, i, j, distance);
  if (!s && isnan (*distance)) s = CRPX_ERROR_NOT_FOUND;
  return CRPX_REPORT_STATUS (s);
}

static int
compare_distance (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

/* Selection writes one score per prefix to curve[k]. With fixed IDs, score only the
   final set in curve[0]. Each added point contributes its distance to all earlier
   points, so each unordered pair enters the sum once. */
static crpx_status
accumulate_subset_distances (size_t n, size_t k, size_t first, crpx_distance_objective objective,
                             crpx_bounded_distance distance, void *data, size_t *ids, crpx_distance_scores *curve,
                             const size_t *fixed, size_t outliers, double *nearest)
{
  if (n > SIZE_MAX / sizeof (double) || k > SIZE_MAX / sizeof (crpx_distance_scores)) return CRPX_ERROR_OVERFLOW;
  bool need_sum = curve || objective == CRPX_MAX_SUM;
  double *near = malloc (n * sizeof (*near)), *sum = need_sum ? calloc (n, sizeof (*sum)) : NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!near || (need_sum && !sum)) goto done;
  for (size_t i = 0; i < n; ++i) near[i] = INFINITY;
  size_t next = first;
  crpx_distance_scores result = {0};
  for (size_t j = 0; j < k; ++j) {
    size_t id = fixed ? fixed[j] : next;
    if (id >= n || near[id] < 0) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    if (ids) ids[j] = id;
    if (j) result.minimum = j == 1 ? near[id] : fmin (near[id], result.minimum);
    if (curve) {
      result.sum += sum[id];
      if (!isfinite (result.sum)) {
        status = CRPX_ERROR_OVERFLOW;
        goto done;
      }
    }
    near[id] = -1;
    if (j + 1 == k && !curve) {
      status = CRPX_OK;
      break;
    }
    status = update_distances (n, id, distance, data, near, sum, &next, &result.radius);
    if (status != CRPX_OK) goto done;
    if (result.radius < 0) result.radius = 0;
    if (objective == CRPX_MAX_SUM && j + 1 < k) {
      for (size_t i = 0; i < n; ++i)
        if (near[i] >= 0 && (sum[i] > sum[next] || (sum[i] == sum[next] && i < next))) next = i;
    }
    if (curve && !fixed) curve[j] = result;
  }
  if (fixed) {
    for (size_t i = 0; i < n; ++i)
      if (near[i] < 0) near[i] = 0;
    /* Preserve observation order for the caller before sorting to trim the radius. */
    if (nearest) memcpy (nearest, near, n * sizeof (*near));
    if (outliers) {
      qsort (near, n, sizeof (*near), compare_distance);
      result.radius = near[n - 1 - outliers];
    }
    *curve = result;
  }
done:
  free (near);
  free (sum);
  return status;
}

crpx_status
crpx_distance_select_subset (size_t n, size_t k, size_t first, crpx_distance_objective objective,
                             crpx_bounded_distance distance, void *data, size_t *ids, crpx_distance_scores *curve)
{
  if (!distance || !ids || !k || k > n || first >= n || (unsigned)objective > CRPX_MAX_SUM)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (
      accumulate_subset_distances (n, k, first, objective, distance, data, ids, curve, NULL, 0, NULL));
}

crpx_status
crpx_distance_subset_score (size_t n, size_t k, const size_t *ids, size_t outliers, crpx_bounded_distance distance,
                            void *data, crpx_distance_scores *scores, double *nearest)
{
  if (!distance || !ids || !scores || !k || k > n || outliers > n - k)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (
      accumulate_subset_distances (n, k, 0, CRPX_MAXIMIN, distance, data, NULL, scores, ids, outliers, nearest));
}

/* The packed matrix has already passed the pair-count and finite-value checks. */
static double
packed_distance (const double *d, size_t i, size_t j)
{
  if (i == j) return 0;
  size_t hi = i > j ? i : j, lo = i > j ? j : i;
  return d[hi * (hi - 1) / 2 + lo];
}

/* Pick a ball with the largest remaining population, then cover its triple-radius neighbourhood.
   Each observation is removed once, so all population updates together take quadratic time. */
static bool
cover_balls (const double *d, size_t n, size_t k, size_t outliers, double radius, size_t *counts, double *near,
             size_t *centres)
{
  for (size_t i = 0; i < n; ++i) {
    counts[i] = 0;
    near[i] = INFINITY;
    for (size_t j = 0; j < n; ++j) counts[i] += packed_distance (d, i, j) <= radius;
  }
  double reach = radius > DBL_MAX / 3 ? DBL_MAX : 3 * radius;
  size_t left = n;
  for (size_t t = 0; t < k; ++t) {
    size_t best = SIZE_MAX;
    for (size_t i = 0; i < n; ++i)
      if (counts[i] != SIZE_MAX && (best == SIZE_MAX || counts[i] > counts[best])) best = i;
    centres[t] = best;
    counts[best] = SIZE_MAX;
    for (size_t i = 0; i < n; ++i) {
      double before = near[i];
      near[i] = fmin (before, packed_distance (d, i, best));
      if (before > reach && near[i] <= reach) {
        --left;
        for (size_t j = 0; j < n; ++j)
          if (counts[j] != SIZE_MAX && packed_distance (d, i, j) <= radius) --counts[j];
      }
    }
  }
  return left <= outliers;
}

crpx_status
crpx_robust_kcenter_select (const struct crpx_distance_matrix_struct *distances, size_t k, size_t outliers, size_t *ids,
                            double *radius, double *nearest)
{
  size_t n = crpx_distance_matrix_size (distances), pairs;
  if (!distances || !k || k > n || outliers > n - k || !ids || !radius)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const double *d = crpx_distance_matrix_data (distances, &pairs);
  if (pairs >= SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *trial = malloc ((pairs + 1) * sizeof (*trial)), *near = malloc (n * sizeof (*near));
  size_t *counts = malloc (n * sizeof (*counts)), *centres = malloc (k * sizeof (*centres));
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!trial || !near || !counts || !centres) goto done;
  trial[0] = 0;
  for (size_t i = 0; i < pairs; ++i) {
    if (!isfinite (d[i])) {
      s = CRPX_ERROR_NOT_FOUND;
      goto done;
    }
    trial[i + 1] = d[i];
  }
  qsort (trial, pairs + 1, sizeof (*trial), compare_distance);
  /* Every radius at or above the optimum succeeds. Smaller radii can also succeed.
     Only a failure certifies that we can discard all smaller radii. */
  size_t low = 0, high = pairs;
  while (low < high) {
    size_t mid = low + (high - low) / 2;
    if (cover_balls (d, n, k, outliers, trial[mid], counts, near, centres)) high = mid;
    else low = mid + 1;
  }
  if (!cover_balls (d, n, k, outliers, trial[low], counts, near, centres)) {
    s = CRPX_ERROR_NUMERIC;
    goto done;
  }
  memcpy (ids, centres, k * sizeof (*ids));
  if (nearest) memcpy (nearest, near, n * sizeof (*near));
  qsort (near, n, sizeof (*near), compare_distance);
  *radius = near[n - 1 - outliers];
  s = CRPX_OK;
done:
  free (trial);
  free (near);
  free (counts);
  free (centres);
  return CRPX_REPORT_STATUS (s);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_distance_select (size_t n, size_t k, size_t first, crpx_distance_objective objective,
                      crpx_bounded_distance distance, void *data, size_t *ids, crpx_distance_scores *curve)
{ return crpx_distance_select_subset (n, k, first, objective, distance, data, ids, curve); }
