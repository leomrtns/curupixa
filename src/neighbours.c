/* SPDX-License-Identifier: MIT */
/* Bounded priority queues, streaming neighbours and landmark coordinates. */
#include "neighbours.h"
#include <stdlib.h>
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
crpx_status
crpx_landmarks_select (size_t n, size_t m, crpx_landmark_method method, crpx_rng_stream *rng,
                       crpx_bounded_distance distance, void *data, size_t *refs)
{
  if (!m || m > n || n > SIZE_MAX / sizeof (double) || !rng || !refs || (unsigned)method > CRPX_LANDMARK_PLUS_PLUS ||
      (!distance && method != CRPX_LANDMARK_UNIFORM))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *near = malloc (n * sizeof *near);
  if (!near) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < n; i++) near[i] = INFINITY;
  crpx_status s = CRPX_OK;
  for (size_t k = 0; k < m; k++) {
    size_t best = 0;
    double largest = -1;
    /* Negative entries mark selected points, including identical observations. */
    if (k && method != CRPX_LANDMARK_UNIFORM)
      for (size_t i = 0; i < n; i++)
        if (near[i] >= 0) {
          double d = NAN;
          s = distance (data, i, refs[k - 1], near[i], &d);
          if (s) goto done;
          if (!(d >= 0) || (!isfinite (d) && !isfinite (near[i]))) {
            s = CRPX_ERROR_NUMERIC;
            goto done;
          }
          near[i] = fmin (d, near[i]);
          if (near[i] > largest) {
            largest = near[i];
            best = i;
          }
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
