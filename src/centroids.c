/* SPDX-License-Identifier: MIT */
/*! \file centroids.c
    \brief Fit and reuse centroids on caller-provided numerical vectors.

    Euclidean and spherical updates share the same sufficient statistics. For
    spherical data, keep the direction and the unnormalised mean separately.
    Otherwise each batch would lose information about directional dispersion. */
#include "centroids.h"
#include "neighbours.h"
#include "numerics_internal.h"
#include <string.h>

static crpx_status
diagnose (crpx_status s, const char *where)
{
  if (s == CRPX_OK) return s;
  const char *why = s == CRPX_ERROR_NUMERIC ? "Centroid arithmetic exceeded the finite range. Rescale the data."
                    : s == CRPX_ERROR_INVALID_ARGUMENT
                        ? "Check dimensions, finite rows, nonzero directions, cluster indices and centroid controls."
                        : crpx_status_string (s);
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, where, why);
  return crpx_status_report (s, __FILE__, __LINE__, where);
}

static bool
valid_rows (const double *x, size_t n, size_t d, crpx_centroid_metric metric)
{
  return (metric == CRPX_CENTROID_EUCLIDEAN || metric == CRPX_CENTROID_SPHERICAL) && n <= SIZE_MAX / sizeof (size_t) &&
         crpx_numerics_valid (x, n, d);
}

/* Scale before squaring to handle very small or large nonzero directions. */
static bool
normalise_vector (const double *x, size_t d, double *out)
{
  double scale = 0, sum = 0;
  for (size_t j = 0; j < d; j++) scale = fmax (scale, fabs (x[j]));
  if (scale == 0) return false;
  for (size_t j = 0; j < d; j++) {
    out[j] = x[j] / scale;
    sum += out[j] * out[j];
  }
  double factor = 1 / sqrt (sum);
  for (size_t j = 0; j < d; j++) out[j] *= factor;
  return true;
}

crpx_status
crpx_normalise_rows (const double *x, size_t n, size_t d, double *out)
{
  /* Check all directions before touching an in-place input. */
  if (!out || !crpx_numerics_valid (x, n, d)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < n; ++i) {
    size_t j = 0;
    while (j < d && x[i * d + j] == 0) ++j;
    if (j == d) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "A zero row has no direction. Supply nonzero vectors for normalisation.");
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
  }
  for (size_t i = 0; i < n; ++i) normalise_vector (x + i * d, d, out + i * d);
  return CRPX_OK;
}

static double
squared_distance (const double *x, const double *y, size_t d)
{
  double sum = 0;
  for (size_t j = 0; j < d; j++) {
    double diff = x[j] - y[j];
    sum += diff * diff;
  }
  return sum;
}

/* On the unit sphere half the squared chord length equals one minus cosine.
   Subtracting coordinates retains precision for nearly parallel directions. */
static size_t
select_centre (const double *row, const double *centres, size_t k, size_t d, double factor, const double *prices,
               double *loss)
{
  size_t index = 0;
  double best = INFINITY;
  *loss = INFINITY;
  for (size_t c = 0; c < k; c++) {
    double raw = factor * squared_distance (row, centres + c * d, d);
    double cost = prices ? raw + prices[c] : raw;
    if (cost < best) {
      *loss = raw;
      index = c;
      best = cost;
    }
  }
  return index;
}

crpx_status
crpx_centroids_assign (const double *x, size_t n, size_t d, const double *centres, size_t k,
                       crpx_centroid_metric metric, const double *prices, size_t *labels, double *losses, double *total)
{
  if (!labels || !valid_rows (x, n, d, metric) || !valid_rows (centres, k, d, metric) ||
      (prices && !crpx_numerics_valid (prices, 1, k)))
    return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  bool sphere = metric == CRPX_CENTROID_SPHERICAL;
  double *unit_centres = NULL, *row = NULL, sum = 0;
  crpx_status status = CRPX_OK;
  if (sphere) {
    unit_centres = malloc (k * d * sizeof (double));
    row = malloc (d * sizeof (double));
    if (!unit_centres || !row) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
    for (size_t c = 0; c < k; c++)
      if (!normalise_vector (centres + c * d, d, unit_centres + c * d)) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
    centres = unit_centres;
  }
  for (size_t i = 0; i < n; i++) {
    double loss;
    if (sphere && !normalise_vector (x + i * d, d, row)) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    labels[i] = select_centre (sphere ? row : x + i * d, centres, k, d, sphere ? .5 : 1, prices, &loss);
    if (!isfinite (loss)) {
      status = CRPX_ERROR_NUMERIC;
      goto done;
    }
    if (losses) losses[i] = loss;
    if (total) sum += loss;
  }
  if (!isfinite (sum)) status = CRPX_ERROR_NUMERIC;
  else if (total) *total = sum;
done:
  free (unit_centres);
  free (row);
  return diagnose (status, __func__);
}

struct crpx_centroid_stream {
  size_t k, d;
  bool sphere;
  double *centres, *means, *weights;
  /* Scratch for one batch. Updates only commit after validating all new means. */
  double *batch, *row;
  size_t *counts;
};

void
crpx_centroid_stream_free (crpx_centroid_stream *s)
{
  if (!s) return;
  free (s->centres);
  if (s->sphere) free (s->means);
  free (s->weights);
  free (s->batch);
  free (s->row);
  free (s->counts);
  free (s);
}

crpx_status
crpx_centroid_stream_statistics (const crpx_centroid_stream *s, double *sums, double *counts)
{
  if (!s || (!sums && !counts)) return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  if (counts) memcpy (counts, s->weights, s->k * sizeof (double));
  if (sums)
    for (size_t c = 0; c < s->k; c++)
      for (size_t j = c * s->d; j < (c + 1) * s->d; j++) {
        sums[j] = s->weights[c] * s->means[j];
        if (!isfinite (sums[j])) return diagnose (CRPX_ERROR_NUMERIC, __func__);
      }
  return CRPX_OK;
}

const double *
crpx_centroid_stream_centres (const crpx_centroid_stream *s)
{ return s ? s->centres : NULL; }

crpx_status
crpx_centroid_stream_new (const double *centres, size_t k, size_t d, crpx_centroid_metric metric,
                          crpx_centroid_stream **out)
{
  if (!out) return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  *out = NULL;
  if (!valid_rows (centres, k, d, metric)) return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  crpx_centroid_stream *s = calloc (1, sizeof (*s));
  if (!s) return diagnose (CRPX_ERROR_ALLOCATION, __func__);
  s->k = k;
  s->d = d;
  s->sphere = metric == CRPX_CENTROID_SPHERICAL;
  size_t bytes = k * d * sizeof (double);
  s->centres = malloc (bytes);
  s->means = s->sphere ? malloc (bytes) : s->centres;
  s->weights = calloc (k, sizeof (double));
  s->batch = malloc (bytes);
  s->row = malloc (d * sizeof (double));
  s->counts = calloc (k, sizeof (size_t));
  if (!s->centres || !s->means || !s->weights || !s->batch || !s->row || !s->counts) {
    crpx_centroid_stream_free (s);
    return diagnose (CRPX_ERROR_ALLOCATION, __func__);
  }
  memcpy (s->centres, centres, bytes);
  if (s->sphere) {
    for (size_t c = 0; c < k; c++)
      if (!normalise_vector (s->centres + c * d, d, s->centres + c * d)) {
        crpx_centroid_stream_free (s);
        return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
      }
    memcpy (s->means, s->centres, bytes);
  }
  *out = s;
  return CRPX_OK;
}

/* step = 0 accumulates counts without forgetting. Positive steps implement
   N' = (1-step) N + step n and the corresponding update for the vector sum.
   Storing their ratio avoids multiplying a large historical count by a mean. */
static crpx_status
merge_batch (crpx_centroid_stream *s, double step)
{
  double keep = 1 - step, add = step == 0 ? 1 : step;
  size_t d = s->d;
  for (size_t c = 0; c < s->k; c++) {
    if (!s->counts[c]) continue;
    double past = keep * s->weights[c], current = add * s->counts[c];
    if (!isfinite (past + current)) return CRPX_ERROR_NUMERIC;
    double fraction = current / (past + current);
    for (size_t j = c * d; j < (c + 1) * d; j++) {
      if (past > 0) s->batch[j] = s->means[j] + fraction * (s->batch[j] - s->means[j]);
      if (!isfinite (s->batch[j])) return CRPX_ERROR_NUMERIC;
    }
  }
  for (size_t c = 0; c < s->k; c++) {
    s->weights[c] = keep * s->weights[c] + add * s->counts[c];
    if (!s->counts[c]) continue;
    memcpy (s->means + c * d, s->batch + c * d, d * sizeof (double));
    /* A zero resultant gives no preferred direction. Keep the previous centre. */
    if (s->sphere) normalise_vector (s->means + c * d, d, s->centres + c * d);
  }
  return CRPX_OK;
}

/* The order array indexes original rows during shuffled passes. The public
   streaming interface consumes a contiguous batch with no permutation. */
static crpx_status
update_batch (crpx_centroid_stream *s, const double *x, size_t n, const size_t *order, bool normalise,
              const double *prices, size_t *labels, bool *changed, double step)
{
  size_t d = s->d;
  memset (s->counts, 0, s->k * sizeof (size_t));
  for (size_t t = 0; t < n; t++) {
    size_t i = order ? order[t] : t;
    const double *row = x + i * d;
    if (normalise) {
      if (!normalise_vector (row, d, s->row)) return CRPX_ERROR_INVALID_ARGUMENT;
      row = s->row;
    }
    double loss;
    size_t c = select_centre (row, s->centres, s->k, d, s->sphere ? .5 : 1, prices, &loss);
    if (!isfinite (loss)) return CRPX_ERROR_NUMERIC;
    if (labels) {
      if (changed && labels[i] != c) *changed = true;
      labels[i] = c;
    }
    double *b = s->batch + c * d;
    double count = ++s->counts[c];
    if (count == 1) memcpy (b, row, d * sizeof (double));
    else
      for (size_t j = 0; j < d; j++) b[j] += (row[j] - b[j]) / count;
  }
  return merge_batch (s, step);
}

crpx_status
crpx_centroid_stream_update (crpx_centroid_stream *s, const double *x, size_t n, double step, size_t *labels)
{
  if (!s || !(step >= 0 && step <= 1) || !crpx_numerics_valid (x, n, s->d))
    return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  return diagnose (update_batch (s, x, n, NULL, s->sphere, NULL, labels, NULL, step), __func__);
}

void
crpx_centroid_options_init (crpx_centroid_options *o)
{
  if (o) *o = (crpx_centroid_options){CRPX_CENTROID_EMEANS, CRPX_CENTROID_EUCLIDEAN, 5, 0, 0, 0, 5, true};
}

static crpx_partition *
new_partition (size_t n, size_t k, size_t d)
{
  crpx_partition *p = calloc (1, sizeof (*p));
  if (!p) return NULL;
  p->n = n;
  p->k = k;
  p->dimensions = d;
  p->labels = calloc (n, sizeof (size_t));
  p->sizes = calloc (k, sizeof (size_t));
  p->centres = calloc (k * d, sizeof (double));
  if (!p->labels || !p->sizes || !p->centres) {
    crpx_partition_free (p);
    return NULL;
  }
  return p;
}

/* Reuse the landmark sampler. It squares the callback's distances to obtain
   k-means++ weights. On the sphere the common factor of two cancels. */
typedef struct {
  const double *x;
  size_t d;
} centroid_rows;

static crpx_status
row_distance (void *context, size_t i, size_t j, double bound, double *out)
{
  const centroid_rows *r = context;
  (void)bound;
  *out = sqrt (squared_distance (r->x + i * r->d, r->x + j * r->d, r->d));
  return isfinite (*out) ? CRPX_OK : CRPX_ERROR_NUMERIC;
}

static crpx_status
seed_centres (crpx_partition *p, const double *x, const size_t *initial, crpx_rng_stream *rng)
{
  if (!initial) {
    centroid_rows rows = {x, p->dimensions};
    crpx_status s = crpx_landmarks_select (p->n, p->k, CRPX_LANDMARK_PLUS_PLUS, rng, row_distance, &rows, p->labels);
    if (s) return s;
    initial = p->labels;
  }
  for (size_t c = 0; c < p->k; c++) {
    if (initial[c] >= p->n) return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t j = 0; j < c; j++)
      if (initial[j] == initial[c]) return CRPX_ERROR_INVALID_ARGUMENT;
    memcpy (p->centres + c * p->dimensions, x + initial[c] * p->dimensions, p->dimensions * sizeof (double));
  }
  return CRPX_OK;
}

/* Empirical laws from the FAISS e-means CPU recipe. Round in log space,
   clamp to the available rows and use the shorter batch for d <= 16. */
static size_t
batch_size (size_t n, size_t d, size_t k, const crpx_centroid_options *o)
{
  if (o->method == CRPX_CENTROID_LLOYD) return n;
  if (o->batch_size) return o->batch_size < n ? o->batch_size : n;
  bool quality = d <= 16 || o->balance_rate > 0;
  double scale = quality ? .00181075 : .014486;
  double target = scale * pow ((double)k, -.023788) * pow ((double)n, 1.028066) * pow ((double)o->passes, .900220);
  double cap = quality ? (double)(n / 2) : exp2 (round (log2 (.5 * n)));
  return (size_t)fmax (1, fmin (cap, exp2 (round (log2 (target)))));
}

static double
starting_step (size_t n, size_t k, size_t b, const crpx_centroid_options *o)
{
  if (o->initial_step > 0) return o->initial_step;
  double a = 1.1171 * pow ((double)k, -.5596) * pow ((double)b, .9644) * pow ((double)n, -.4310) *
             pow ((double)o->passes, -.1379);
  return fmin (1, fmax (.0001, a));
}

/* Price updates have units of loss. Use the variation around the overall mean
   to keep the balance rate invariant to translations and common rescaling. */
static double
variation (const double *x, size_t n, size_t d, double *mean)
{
  memcpy (mean, x, d * sizeof (double));
  double result = 0;
  for (size_t i = 1; i < n; i++) {
    double delta = squared_distance (mean, x + i * d, d) * ((double)i / (i + 1));
    result += (delta - result) / (i + 1);
    for (size_t j = 0; j < d; j++) mean[j] += (x[i * d + j] - mean[j]) / (i + 1);
  }
  return result;
}

/* Gradient ascent on sum_i min_j(loss_ij + price_j) - n/k sum_j price_j.
   A positive excess raises the price. Divide by the full pass target so
   that splitting a pass into finer batches does not multiply the total step. */
static crpx_status
update_prices (double *prices, const size_t *counts, size_t k, size_t rows, size_t n, double rate)
{
  double target = (double)rows / k;
  for (size_t c = 0; c < k; c++) {
    prices[c] += rate * ((counts[c] - target) / (double)n * k);
    if (!isfinite (prices[c])) return CRPX_ERROR_NUMERIC;
  }
  return CRPX_OK;
}

/* Prices can oscillate at ties. Keep the least imbalanced set visited with
   the final centres fixed. Break ties by the original unpriced objective. */
static crpx_status
finalise (crpx_partition *p, const double *x, double *prices, double rate, const crpx_centroid_options *o)
{
  size_t k = p->k, d = p->dimensions, n = p->n;
  double factor = o->metric == CRPX_CENTROID_SPHERICAL ? .5 : 1;
  double best = INFINITY, best_loss = INFINITY;
  size_t limit = prices ? o->balance_passes : 0;
  /* One extra scan suffices to restore the best price vector without saving n labels. */
  bool restore = false;
  for (size_t pass = 0;; pass++) {
    memset (p->sizes, 0, k * sizeof (size_t));
    p->cost = 0;
    for (size_t i = 0; i < n; i++) {
      double loss;
      if (o->reassign || limit) p->labels[i] = select_centre (x + i * d, p->centres, k, d, factor, prices, &loss);
      else loss = factor * squared_distance (x + i * d, p->centres + p->labels[i] * d, d);
      p->sizes[p->labels[i]]++;
      p->cost += loss;
    }
    if (!isfinite (p->cost)) return CRPX_ERROR_NUMERIC;
    if (!limit || restore) return CRPX_OK;
    double excess = 0;
    for (size_t c = 0; c < k; c++) {
      double diff = (double)p->sizes[c] - (double)n / k;
      excess += diff * diff;
    }
    bool improved = excess < best || (excess == best && p->cost <= best_loss);
    if (improved) {
      memcpy (prices + k, prices, k * sizeof (double));
      best = excess;
      best_loss = p->cost;
    }
    if (excess == 0) return CRPX_OK;
    if (pass == limit) {
      if (improved) return CRPX_OK;
      restore = true;
      memcpy (prices, prices + k, k * sizeof (double));
    } else {
      crpx_status s = update_prices (prices, p->sizes, k, n, n, rate / sqrt (pass + 1.));
      if (s) return s;
    }
  }
}

static crpx_status
train (crpx_partition *p, const double *x, crpx_centroid_stream *s, size_t *order, crpx_rng_stream *rng, double *prices,
       const crpx_centroid_options *o)
{
  size_t n = p->n, k = p->k, d = p->dimensions, b = batch_size (n, d, k, o);
  size_t batches = 1 + (n - 1) / b;
  if (o->passes > SIZE_MAX / batches || o->passes == SIZE_MAX) return CRPX_ERROR_OVERFLOW;
  double rate = 0;
  if (prices) {
    rate = o->balance_rate * variation (x, n, d, s->row) * (s->sphere ? .5 : 1);
    if (!isfinite (rate)) return CRPX_ERROR_NUMERIC;
  }
  double alpha = 0;
  if (o->method == CRPX_CENTROID_EMEANS) {
    alpha = starting_step (n, k, b, o);
    /* A tiny positive prior count anchors each initial direction until first use. */
    for (size_t c = 0; c < k; c++) s->weights[c] = 1e-10;
  }
  for (size_t i = 0; i < n; i++) order[i] = i;
  while (p->iterations < o->passes) {
    if (b < n) {
      for (size_t i = n; i > 1; i--) {
        uint64_t j;
        crpx_status status = crpx_rng_stream_range (rng, i, &j);
        if (status) return status;
        size_t tmp = order[i - 1];
        order[i - 1] = order[j];
        order[j] = tmp;
      }
    }
    bool changed = false;
    for (size_t begin = 0; begin < n; begin += b) {
      size_t count = b < n - begin ? b : n - begin;
      double step = o->method == CRPX_CENTROID_LLOYD ? 1 : 0;
      if (o->method == CRPX_CENTROID_EMEANS) {
        double fraction = (double)(p->iterations * batches + begin / b) / (o->passes * batches);
        step = alpha * (.55 + .45 * cos (acos (-1.) * fraction));
      }
      crpx_status status = update_batch (s, x, count, order + begin, false, prices, p->labels, &changed, step);
      if (status) return status;
      if (prices) {
        status = update_prices (prices, s->counts, k, count, n, rate);
        if (status) return status;
      }
    }
    p->iterations++;
    if (o->method == CRPX_CENTROID_LLOYD && !prices && p->iterations > 1 && !changed) {
      p->converged = true;
      break;
    }
  }
  memcpy (p->centres, s->centres, k * d * sizeof (double));
  return finalise (p, x, prices, rate, o);
}

crpx_status
crpx_centroids_fit (const double *x, size_t n, size_t d, size_t k, const size_t *initial, crpx_rng_stream *rng,
                    const crpx_centroid_options *o, double *prices, crpx_partition **out)
{
  if (!out) return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  *out = NULL;
  if (!o || !valid_rows (x, n, d, o->metric) || !k || k > n || !o->passes || !crpx_rng_stream_valid (rng) ||
      (unsigned)o->method > CRPX_CENTROID_LLOYD || !(o->initial_step >= 0 && o->initial_step <= 1) ||
      o->balance_rate < 0 || !isfinite (o->balance_rate) || o->balance_passes == SIZE_MAX)
    return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  if (o->balance_rate && k > SIZE_MAX / sizeof (double) / 2) return diagnose (CRPX_ERROR_OVERFLOW, __func__);
  crpx_partition *p = new_partition (n, k, d);
  crpx_centroid_stream *stream = NULL;
  size_t *order = malloc (n * sizeof (size_t));
  double *dual = o->balance_rate ? calloc (2 * k, sizeof (double)) : NULL;
  double *scaled = NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!p || !order || (o->balance_rate && !dual)) goto done;
  if (o->metric == CRPX_CENTROID_SPHERICAL) {
    scaled = malloc (n * d * sizeof (double));
    if (!scaled) goto done;
    for (size_t i = 0; i < n; i++)
      if (!normalise_vector (x + i * d, d, scaled + i * d)) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
    x = scaled;
  }
  status = seed_centres (p, x, initial, rng);
  if (!status) status = crpx_centroid_stream_new (p->centres, k, d, o->metric, &stream);
  if (!status) status = train (p, x, stream, order, rng, dual, o);
  if (!status && prices) {
    if (dual) memcpy (prices, dual, k * sizeof (double));
    else memset (prices, 0, k * sizeof (double));
  }
done:
  free (order);
  free (dual);
  free (scaled);
  crpx_centroid_stream_free (stream);
  if (status) crpx_partition_free (p);
  else *out = p;
  return diagnose (status, __func__);
}

/* Removing x shifts the donor mean away from x. Adding x shifts the receiving
   mean towards x. Both operations are constant work per coordinate. */
static void
transfer (crpx_partition *p, const double *row, size_t i, size_t to)
{
  size_t from = p->labels[i], d = p->dimensions;
  double *a = p->centres + from * d, *b = p->centres + to * d;
  double left = --p->sizes[from], right = ++p->sizes[to];
  for (size_t j = 0; j < d; j++) {
    a[j] += (a[j] - row[j]) / left;
    b[j] += (row[j] - b[j]) / right;
  }
  p->labels[i] = to;
}

static crpx_status
restore_groups (crpx_partition *p, const double *x, const size_t *labels)
{
  size_t d = p->dimensions;
  for (size_t i = 0; i < p->n; i++) {
    size_t c = labels[i];
    if (c >= p->k) return CRPX_ERROR_INVALID_ARGUMENT;
    p->labels[i] = c;
    double count = ++p->sizes[c], *a = p->centres + c * d;
    for (size_t j = 0; j < d; j++) a[j] += (x[i * d + j] - a[j]) / count;
  }
  /* Any split of a non-singleton cannot increase the exact within-group SSE.
     This handles initial labels from a fit with unused centroids. */
  for (size_t c = 0; c < p->k; c++) {
    if (p->sizes[c]) continue;
    size_t take = SIZE_MAX;
    double high = -1;
    for (size_t i = 0; i < p->n; i++) {
      size_t from = p->labels[i];
      if (p->sizes[from] < 2) continue;
      double loss = squared_distance (x + i * d, p->centres + from * d, d);
      if (!isfinite (loss)) return CRPX_ERROR_NUMERIC;
      if (loss > high) {
        high = loss;
        take = i;
      }
    }
    if (take == SIZE_MAX) return CRPX_ERROR_NUMERIC;
    transfer (p, x + take * d, take, c);
  }
  return CRPX_OK;
}

crpx_status
crpx_centroids_refine (const double *x, size_t n, size_t d, size_t k, const size_t *labels, size_t limit,
                       crpx_partition **out)
{
  if (!out) return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  *out = NULL;
  if (!labels || !limit || !k || k > n || !valid_rows (x, n, d, CRPX_CENTROID_EUCLIDEAN))
    return diagnose (CRPX_ERROR_INVALID_ARGUMENT, __func__);
  crpx_partition *p = new_partition (n, k, d);
  if (!p) return diagnose (CRPX_ERROR_ALLOCATION, __func__);
  crpx_status status = restore_groups (p, x, labels);
  if (status) goto done;
  while (p->iterations < limit) {
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
      size_t from = p->labels[i], best = from;
      double count = (double)p->sizes[from];
      if (count <= 1) continue;
      const double *row = x + i * d;
      /* The exact reduction on removal bounds how much we can spend on
         insertion. Ignore changes at rounding precision to avoid cycles. */
      double least = squared_distance (row, p->centres + from * d, d) * (count / (count - 1));
      if (!isfinite (least)) {
        status = CRPX_ERROR_NUMERIC;
        goto done;
      }
      least *= 1 - 32 * DBL_EPSILON;
      for (size_t c = 0; c < k; c++) {
        if (c == from) continue;
        double size = (double)p->sizes[c];
        double cost = squared_distance (row, p->centres + c * d, d) * (size / (size + 1));
        if (cost < least) {
          least = cost;
          best = c;
        }
      }
      if (best != from) {
        transfer (p, row, i, best);
        changed = true;
      }
    }
    p->iterations++;
    if (!changed) {
      p->converged = true;
      break;
    }
  }
  for (size_t i = 0; i < n; i++) p->cost += squared_distance (x + i * d, p->centres + p->labels[i] * d, d);
  if (!isfinite (p->cost)) status = CRPX_ERROR_NUMERIC;
done:
  if (status) crpx_partition_free (p);
  else *out = p;
  return diagnose (status, __func__);
}
