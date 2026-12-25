/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Monotone submodular selection. The same search operates on packed sets, similarities and client objectives. */
#include "diversity.h"
#include <math.h>
#include <stdlib.h>

typedef struct {
  crpx_selection_gain gain;
  crpx_selection_accept accept;
  void *state;
  double total;
} objective;

static crpx_status
evaluate (objective *f, crpx_neighbour *item)
{
  item->distance = NAN;
  crpx_status status = f->gain (f->state, item->id, &item->distance);
  if (status != CRPX_OK) return status;
  return isfinite (item->distance) && item->distance >= 0 ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

/* Queue pop returns the greatest key. Prefer smaller IDs on equal gains. */
static int
gain_order (crpx_neighbour a, crpx_neighbour b, void *data)
{
  (void)data;
  if (a.distance != b.distance) return a.distance > b.distance ? 1 : -1;
  return (a.id < b.id) - (a.id > b.id);
}

static crpx_status
record_choice (objective *f, crpx_neighbour best, size_t pos, size_t *ids, crpx_selection_step *curve)
{
  f->total += best.distance;
  if (!isfinite (f->total)) return CRPX_ERROR_OVERFLOW;
  crpx_status s = f->accept (f->state, best.id);
  if (s != CRPX_OK) return s;
  ids[pos] = best.id;
  if (curve) curve[pos] = (crpx_selection_step){best.distance, f->total};
  return CRPX_OK;
}

static crpx_status
lazy_select (objective *f, size_t n, size_t k, size_t *ids, crpx_selection_step *curve)
{
  crpx_queue *q = NULL;
  crpx_status s = crpx_queue_new (n, gain_order, NULL, &q);
  if (s != CRPX_OK) return s;
  for (size_t i = 0; i < n; ++i) {
    crpx_neighbour item = {.id = i};
    s = evaluate (f, &item);
    if (s != CRPX_OK) goto done;
    crpx_queue_push (q, item);
  }
  for (size_t pos = 0; pos < k; ++pos) {
    crpx_neighbour top, next;
    /* Previous gains are upper bounds. Refresh until even the next bound cannot beat the candidate. */
    for (;;) {
      crpx_queue_pop (q, &top);
      if (!pos) break;
      s = evaluate (f, &top);
      if (s != CRPX_OK) goto done;
      if (!crpx_queue_size (q)) break;
      crpx_queue_peek (q, &next);
      if (gain_order (top, next, NULL) >= 0) break;
      crpx_queue_push (q, top);
    }
    s = record_choice (f, top, pos, ids, curve);
    if (s != CRPX_OK) break;
  }
done:
  crpx_queue_free (q);
  return s;
}

static crpx_status
scan_select (objective *f, size_t n, size_t k, size_t sample, crpx_rng_stream *rng, size_t *ids,
             crpx_selection_step *curve)
{
  size_t *pool = malloc (n * sizeof (*pool));
  if (!pool) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) pool[i] = i;
  crpx_status s = CRPX_OK;
  for (size_t pos = 0; pos < k; ++pos) {
    size_t left = n - pos, chosen = 0;
    crpx_neighbour best = {0, -1};
    for (size_t i = 0; i < left && i < sample; ++i) {
      /* Partial Fisher-Yates samples the active prefix without replacement. */
      if (sample < left) {
        uint64_t offset;
        crpx_rng_stream_range (rng, left - i, &offset);
        size_t old = pool[i];
        pool[i] = pool[i + offset];
        pool[i + offset] = old;
      }
      crpx_neighbour item = {.id = pool[i]};
      s = evaluate (f, &item);
      if (s != CRPX_OK) goto done;
      if (gain_order (item, best, NULL) > 0) {
        best = item;
        chosen = i;
      }
    }
    s = record_choice (f, best, pos, ids, curve);
    if (s != CRPX_OK) break;
    pool[chosen] = pool[left - 1];
  }
done:
  free (pool);
  return s;
}

crpx_status
crpx_submodular_select (size_t n, size_t k, crpx_selection_gain gain, crpx_selection_accept accept, void *state,
                        const crpx_greedy_options *options, size_t *ids, crpx_selection_step *curve)
{
  crpx_greedy_method method = options ? options->method : CRPX_GREEDY_LAZY;
  if (!n || !k || k > n || !gain || !accept || !ids || (unsigned)method > CRPX_GREEDY_STOCHASTIC)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (crpx_neighbour) || k > SIZE_MAX / sizeof (*curve))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  objective f = {gain, accept, state, 0};
  if (method == CRPX_GREEDY_LAZY) return CRPX_REPORT_STATUS (lazy_select (&f, n, k, ids, curve));
  size_t sample = n;
  crpx_rng_stream *rng = NULL;
  if (method == CRPX_GREEDY_STOCHASTIC) {
    if (!(options->epsilon > 0 && options->epsilon < 1) || !crpx_rng_stream_valid (options->rng))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    rng = options->rng;
    double target = ceil (-log (options->epsilon) * ((double)n / k));
    if (target < (double)n) sample = (size_t)target;
  }
  return CRPX_REPORT_STATUS (scan_select (&f, n, k, sample, rng, ids, curve));
}

typedef struct {
  size_t width, words;
  const uint64_t *sets;
  const double *similarities, *weights;
  uint64_t *covered;
  double *maximum;
} columns;

static double
bit_weight (uint64_t bits, const double *weights)
{
#if defined(__GNUC__) || defined(__clang__)
  if (!weights) return __builtin_popcountll (bits);
#endif
  double sum = 0;
  while (bits) {
#if defined(__GNUC__) || defined(__clang__)
    unsigned bit = __builtin_ctzll (bits);
#else
    unsigned bit = 0;
    for (uint64_t v = bits; !(v & 1); v >>= 1) ++bit;
#endif
    sum += weights ? weights[bit] : 1;
    bits &= bits - 1;
  }
  return sum;
}

static crpx_status
coverage_gain (void *state, size_t id, double *gain)
{
  columns *c = state;
  const uint64_t *row = c->sets + id * c->words;
  double sum = 0;
  for (size_t i = 0; i < c->words; ++i) {
    uint64_t fresh = row[i] & ~c->covered[i];
    if (fresh) sum += bit_weight (fresh, c->weights ? c->weights + 64 * i : NULL);
  }
  *gain = sum;
  return CRPX_OK;
}

static crpx_status
coverage_accept (void *state, size_t id)
{
  columns *c = state;
  const uint64_t *row = c->sets + id * c->words;
  for (size_t i = 0; i < c->words; ++i) c->covered[i] |= row[i];
  return CRPX_OK;
}

static crpx_status
facility_gain (void *state, size_t id, double *gain)
{
  columns *c = state;
  const double *row = c->similarities + id * c->width;
  double sum = 0;
  for (size_t i = 0; i < c->width; ++i) {
    double delta = row[i] - c->maximum[i];
    if (delta > 0) sum += c->weights ? c->weights[i] * delta : delta;
  }
  *gain = sum;
  return CRPX_OK;
}

static crpx_status
facility_accept (void *state, size_t id)
{
  columns *c = state;
  const double *row = c->similarities + id * c->width;
  for (size_t i = 0; i < c->width; ++i)
    if (row[i] > c->maximum[i]) c->maximum[i] = row[i];
  return CRPX_OK;
}

static bool
valid_weights (const double *values, size_t count)
{
  for (size_t i = 0; i < count; ++i)
    if (!isfinite (values[i]) || values[i] < 0) return false;
  return true;
}

/* Fixed subsets need just the final union or column maxima. */
static crpx_status
score_columns (columns *c, size_t n, size_t k, const size_t *ids, double *total)
{
  bool *seen = calloc (n, sizeof (*seen));
  if (!seen) return CRPX_ERROR_ALLOCATION;
  for (size_t j = 0; j < k; ++j) {
    size_t id = ids[j];
    if (id >= n || seen[id] || (c->similarities && !valid_weights (c->similarities + id * c->width, c->width))) {
      free (seen);
      return CRPX_ERROR_INVALID_ARGUMENT;
    }
    seen[id] = true;
    if (c->sets) coverage_accept (c, id);
    else facility_accept (c, id);
  }
  free (seen);
  double sum = 0;
  if (c->sets) {
    if (c->width % 64) c->covered[c->words - 1] &= (UINT64_C (1) << (c->width % 64)) - 1;
    for (size_t i = 0; i < c->words; ++i) sum += bit_weight (c->covered[i], c->weights ? c->weights + 64 * i : NULL);
  } else {
    for (size_t i = 0; i < c->width; ++i) sum += c->weights ? c->weights[i] * c->maximum[i] : c->maximum[i];
  }
  if (!isfinite (sum)) return CRPX_ERROR_OVERFLOW;
  *total = sum;
  return CRPX_OK;
}

static crpx_status
column_objective (columns *c, size_t n, size_t k, const crpx_greedy_options *options, size_t *ids,
                  crpx_selection_step *curve, const size_t *fixed, double *total)
{
  if (!n || !k || k > n || !c->width || (!c->sets && !c->similarities) || (!ids && !(fixed && total)))
    return CRPX_ERROR_INVALID_ARGUMENT;
  c->words = c->width / 64 + (c->width % 64 != 0);
  size_t stride = c->sets ? c->words : c->width;
  if (stride > SIZE_MAX / n / sizeof (double) || c->width > SIZE_MAX / sizeof (double) || k > SIZE_MAX / sizeof (*ids))
    return CRPX_ERROR_OVERFLOW;
  if ((c->weights && !valid_weights (c->weights, c->width)) ||
      (!fixed && c->similarities && !valid_weights (c->similarities, n * c->width)))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (c->sets) {
    c->covered = calloc (c->words, sizeof (*c->covered));
    if (!c->covered) return CRPX_ERROR_ALLOCATION;
    /* Treat padding as covered so its weight is never read. */
    if (c->width % 64) c->covered[c->words - 1] = UINT64_MAX << (c->width % 64);
  } else {
    c->maximum = calloc (c->width, sizeof (*c->maximum));
    if (!c->maximum) return CRPX_ERROR_ALLOCATION;
  }
  crpx_status status;
  if (fixed) status = score_columns (c, n, k, fixed, total);
  else
    status = crpx_submodular_select (n, k, c->sets ? coverage_gain : facility_gain,
                                     c->sets ? coverage_accept : facility_accept, c, options, ids, curve);
  free (c->covered);
  free (c->maximum);
  return status;
}

crpx_status
crpx_coverage_select (const uint64_t *sets, size_t n, size_t features, const double *weights, size_t k,
                      const crpx_greedy_options *options, size_t *ids, crpx_selection_step *curve)
{
  columns c = {.width = features, .sets = sets, .weights = weights};
  return CRPX_REPORT_STATUS (column_objective (&c, n, k, options, ids, curve, NULL, NULL));
}

crpx_status
crpx_coverage_score (const uint64_t *sets, size_t n, size_t features, const double *weights, size_t k,
                     const size_t *ids, double *total)
{
  columns c = {.width = features, .sets = sets, .weights = weights};
  return CRPX_REPORT_STATUS (column_objective (&c, n, k, NULL, NULL, NULL, ids, total));
}

crpx_status
crpx_facility_select (const double *similarities, size_t n, size_t clients, const double *weights, size_t k,
                      const crpx_greedy_options *options, size_t *ids, crpx_selection_step *curve)
{
  columns c = {.width = clients, .similarities = similarities, .weights = weights};
  return CRPX_REPORT_STATUS (column_objective (&c, n, k, options, ids, curve, NULL, NULL));
}

crpx_status
crpx_facility_score (const double *similarities, size_t n, size_t clients, const double *weights, size_t k,
                     const size_t *ids, double *total)
{
  columns c = {.width = clients, .similarities = similarities, .weights = weights};
  return CRPX_REPORT_STATUS (column_objective (&c, n, k, NULL, NULL, NULL, ids, total));
}
