/* SPDX-License-Identifier: MIT */
/* Sketch arbitrary hashed keys and positive weights independently of their source. */
#include "sketch.h"
#include "random_stream.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "global/hash_functions_generators.h"
struct crpx_minimiser_window {
  size_t width, head, count, run, last;
  crpx_minimiser queue[];
};

crpx_status
crpx_minimiser_window_new (size_t width, crpx_minimiser_window **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!width) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (width > (SIZE_MAX - sizeof (**out)) / sizeof (crpx_minimiser)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *out = malloc (sizeof (**out) + width * sizeof (crpx_minimiser));
  if (!*out) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  (*out)->width = width;
  crpx_minimiser_window_reset (*out);
  return CRPX_OK;
}

void
crpx_minimiser_window_reset (crpx_minimiser_window *w)
{
  if (w) w->head = w->count = w->run = 0;
}

void
crpx_minimiser_window_free (crpx_minimiser_window *w)
{ free (w); }

crpx_status
crpx_minimiser_window_add (crpx_minimiser_window *w, uint64_t hash, size_t position, crpx_minimiser *selected,
                           bool *emitted)
{
  if (!w || !selected || !emitted) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (w->run && (!position || position - 1 != w->last)) crpx_minimiser_window_reset (w);
  w->last = position;
  bool full = w->run == w->width;
  size_t previous = full ? w->queue[w->head].position : 0;
  if (!full) ++w->run;
  else if (position - previous == w->width) {
    if (++w->head == w->width) w->head = 0;
    --w->count;
  }
  /* A later, smaller hash outlives all larger candidates. Keep ties in arrival order. */
  size_t tail = w->head + w->count;
  if (tail >= w->width) tail -= w->width;
  while (w->count) {
    size_t back = tail ? tail - 1 : w->width - 1;
    if (w->queue[back].hash <= hash) break;
    tail = back;
    --w->count;
  }
  w->queue[tail] = (crpx_minimiser){hash, position};
  ++w->count;
  *emitted = w->run == w->width && (!full || previous != w->queue[w->head].position);
  if (*emitted) *selected = w->queue[w->head];
  return CRPX_OK;
}

struct crpx_sketch {
  size_t k, n, capacity;
  uint64_t threshold, *keys;
  double *weights;
};
crpx_status
crpx_sketch_new (size_t k, uint64_t threshold, crpx_sketch **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!k) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_sketch *s = calloc (1, sizeof *s);
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->k = k;
  s->threshold = threshold;
  *out = s;
  return CRPX_OK;
}
void
crpx_sketch_free (crpx_sketch *s)
{
  if (s) {
    free (s->keys);
    free (s->weights);
    free (s);
  }
}
const uint64_t *
crpx_sketch_hashes (const crpx_sketch *s, size_t *count)
{
  if (!s || !count) {
    CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return NULL;
  }
  *count = s->n;
  return s->keys;
}
static crpx_status
grow_sketch (crpx_sketch *s)
{
  size_t c = s->capacity ? 2 * s->capacity : 16;
  if (c > s->k) c = s->k;
  if (c <= s->capacity || c > SIZE_MAX / sizeof (double) || c > SIZE_MAX / sizeof (uint64_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  uint64_t *keys = realloc (s->keys, c * sizeof *keys);
  if (!keys) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->keys = keys;
  double *weights = realloc (s->weights, c * sizeof *weights);
  if (!weights) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->weights = weights;
  s->capacity = c;
  return CRPX_OK;
}
crpx_status
crpx_sketch_add (crpx_sketch *s, uint64_t hash, double weight)
{
  if (!s || !isfinite (weight) || weight <= 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Most keys miss the decreasing cutoff. Keep accepted keys sorted for repeated comparisons. */
  if (hash > s->threshold || (s->n == s->k && hash > s->keys[s->n - 1])) return CRPX_OK;
  size_t lo = 0, hi = s->n;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (s->keys[mid] < hash) lo = mid + 1;
    else hi = mid;
  }
  if (lo < s->n && s->keys[lo] == hash) {
    double v = s->weights[lo] + weight;
    if (!isfinite (v)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    s->weights[lo] = v;
    return CRPX_OK;
  }
  if (s->n < s->k) {
    if (s->n == s->capacity) {
      crpx_status status = grow_sketch (s);
      if (status) return status;
    }
    s->n++;
  }
  size_t shift = s->n - lo - 1;
  memmove (s->keys + lo + 1, s->keys + lo, shift * sizeof (hash));
  memmove (s->weights + lo + 1, s->weights + lo, shift * sizeof (weight));
  s->keys[lo] = hash;
  s->weights[lo] = weight;
  return CRPX_OK;
}
crpx_status
crpx_sketch_compare (const crpx_sketch *a, const crpx_sketch *b, crpx_sketch_overlap *out)
{
  if (!a || !b || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t i = 0, j = 0, sampled_union = 0, k = a->k < b->k ? a->k : b->k, common = 0;
  uint64_t threshold = a->threshold < b->threshold ? a->threshold : b->threshold;
  long double dot = 0, x2 = 0, y2 = 0, sum_min = 0, sum_max = 0;
  /* Merge the sorted keys only up to the common threshold and size limit.
     Equal keys advance both cursors but contribute one member to the union. */
  while (sampled_union < k && (i < a->n || j < b->n)) {
    bool left = j == b->n || (i < a->n && a->keys[i] <= b->keys[j]);
    bool right = i == a->n || (j < b->n && b->keys[j] <= a->keys[i]);
    if ((left ? a->keys[i] : b->keys[j]) > threshold) break;
    long double x = left ? a->weights[i++] : 0, y = right ? b->weights[j++] : 0;
    sampled_union++;
    common += left && right;
    dot += x * y;
    x2 += x * x;
    y2 += y * y;
    sum_min += x < y ? x : y;
    sum_max += x > y ? x : y;
  }
  if (!isfinite (sum_max) || !isfinite (x2) || !isfinite (y2) || !isfinite (dot))
    return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *out = (crpx_sketch_overlap){sampled_union ? (double)common / sampled_union : NAN,
                               i ? (double)common / i : NAN,
                               j ? (double)common / j : NAN,
                               x2 && y2 ? (double)(dot / sqrtl (x2) / sqrtl (y2)) : NAN,
                               sum_max ? (double)(sum_min / sum_max) : NAN,
                               common,
                               sampled_union};
  return CRPX_OK;
}

struct winner {
  uint64_t key;
  double score;
};
struct crpx_minhash {
  size_t width;
  uint64_t seed;
  bool filled;
  struct winner *row;
  size_t *permutation, *swaps;
  double *maximum;
};
crpx_status
crpx_minhash_new (size_t width, uint64_t seed, crpx_minhash **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!width || width > SIZE_MAX / sizeof (struct winner)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_minhash *s = calloc (1, sizeof *s);
  if (!s || !(s->row = malloc (width * sizeof *s->row)) || !(s->permutation = malloc (width * sizeof (size_t))) ||
      !(s->swaps = malloc (width * sizeof (size_t))) || !(s->maximum = malloc (2 * width * sizeof (double)))) {
    crpx_minhash_free (s);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < width; ++i) {
    s->permutation[i] = i;
    s->maximum[i] = s->maximum[i + width] = INFINITY;
  }
  s->width = width;
  s->seed = seed;
  *out = s;
  return CRPX_OK;
}
void
crpx_minhash_free (crpx_minhash *s)
{
  if (s) {
    free (s->row);
    free (s->permutation);
    free (s->swaps);
    free (s->maximum);
  }
  free (s);
}
static uint64_t
hash_row (uint64_t seed, uint64_t key, size_t i)
{ return crpx_hashint_splitmix64 (key ^ crpx_hashint_splitmix64 (seed + i)); }
crpx_status
crpx_minhash_add (crpx_minhash *s, uint64_t key, double weight)
{
  if (!s || !isfinite (weight) || weight <= 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* ProbMinHash2 (Ertl). Generate increasing exponential order statistics, assigning
     their coordinate IDs by a partial Fisher-Yates shuffle. Every subsequent draw
     is larger, so stop as soon as none can improve the largest current minimum. */
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, s->seed, key);
  double log_weight = log (weight), time = 0;
  size_t used = 0;
  for (size_t i = 0; i < s->width; ++i) {
    double u = ((double)(crpx_rng_stream_next (&rng) >> 12) + 0.5) * 0x1p-52;
    time -= log (u) / (s->width - i);
    double score = log (time) - log_weight;
    if (score > s->maximum[1]) break;
    uint64_t offset;
    crpx_rng_stream_range (&rng, s->width - i, &offset);
    size_t j = i + (size_t)offset, id = s->permutation[j];
    s->swaps[used++] = j;
    s->permutation[j] = s->permutation[i];
    s->permutation[i] = id;
    if (s->filled && (score > s->row[id].score || (score == s->row[id].score && key >= s->row[id].key))) continue;
    s->row[id] = (struct winner){key, score};
    size_t p = s->width + id;
    s->maximum[p] = score;
    while (p > 1) {
      p /= 2;
      double high = fmax (s->maximum[2 * p], s->maximum[2 * p + 1]);
      if (s->maximum[p] == high) break;
      s->maximum[p] = high;
    }
  }
  /* Restore the identity in time proportional to the visited prefix. This keeps
     a key's coordinate sequence independent of insertion order and other keys. */
  while (used) {
    size_t i = --used, j = s->swaps[i];
    size_t tmp = s->permutation[j];
    s->permutation[j] = s->permutation[i];
    s->permutation[i] = tmp;
  }
  s->filled = true;
  return CRPX_OK;
}
crpx_status
crpx_minhash_similarity (const crpx_minhash *a, const crpx_minhash *b, double *out)
{
  if (!a || !b || !out || !a->filled || !b->filled || a->width != b->width || a->seed != b->seed)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t hits = 0;
  for (size_t i = 0; i < a->width; i++) hits += a->row[i].key == b->row[i].key;
  *out = (double)hits / a->width;
  return CRPX_OK;
}

struct crpx_count_min {
  size_t width, depth;
  uint64_t seed, *cells;
};
crpx_status
crpx_count_min_new (size_t width, size_t depth, uint64_t seed, crpx_count_min **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!width || !depth || depth > SIZE_MAX / sizeof (uint64_t) / width)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_count_min *s = calloc (1, sizeof *s);
  if (!s || !(s->cells = calloc (width * depth, sizeof (uint64_t)))) {
    free (s);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  s->width = width;
  s->depth = depth;
  s->seed = seed;
  *out = s;
  return CRPX_OK;
}
void
crpx_count_min_free (crpx_count_min *s)
{
  if (s) free (s->cells);
  free (s);
}
static size_t
counter_index (const crpx_count_min *s, size_t i, uint64_t key)
{ return i * s->width + hash_row (s->seed, key, i) % s->width; }
crpx_status
crpx_count_min_add (crpx_count_min *s, uint64_t key, uint64_t count)
{
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Check all rows first. An overflow must leave every counter unchanged. */
  for (size_t i = 0; i < s->depth; i++)
    if (s->cells[counter_index (s, i, key)] > UINT64_MAX - count) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < s->depth; i++) s->cells[counter_index (s, i, key)] += count;
  return CRPX_OK;
}
crpx_status
crpx_count_min_get (const crpx_count_min *s, uint64_t key, uint64_t *out)
{
  if (!s || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  uint64_t least = UINT64_MAX;
  for (size_t i = 0; i < s->depth; i++) {
    uint64_t v = s->cells[counter_index (s, i, key)];
    if (v < least) least = v;
  }
  *out = least;
  return CRPX_OK;
}
