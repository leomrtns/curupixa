/* SPDX-License-Identifier: MIT */
/* Shared finite-time transitions. Averaging a matrix integrates one duration
   independently on each edge for every character (docs/tree-algorithms.md). */
#include "substitution_model_internal.h"
#include <float.h>
#include <math.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* All entries and the keys occupy one allocation. Only incremental sessions
   need to retain this storage independently of the model object. */
struct crpx_transition_grid {
  atomic_size_t references;
  size_t count, width;
  crpx_length_lookup lookup;
  double zero;
  bool reversible, constant;
  double data[]; /* count keys, then count consecutive probability matrices */
};

double
crpx_private_grid_zero (const crpx_substitution_model *model)
{ return model->grid ? model->grid->zero : 0; }

bool
crpx_private_grid_constant (const crpx_substitution_model *model)
{ return model->grid && model->grid->constant; }

bool
crpx_private_grid_reversible (const crpx_transition_grid *grid)
{ return grid->reversible; }

crpx_status
crpx_private_grid_retain (crpx_transition_grid *grid)
{
  if (!grid) return CRPX_OK;
  size_t count = atomic_load_explicit (&grid->references, memory_order_relaxed);
  do {
    if (count == SIZE_MAX) return CRPX_ERROR_OVERFLOW;
  } while (!atomic_compare_exchange_weak_explicit (&grid->references, &count, count + 1, memory_order_relaxed,
                                                   memory_order_relaxed));
  return CRPX_OK;
}

void
crpx_private_grid_free (crpx_transition_grid *grid)
{
  if (grid && atomic_fetch_sub_explicit (&grid->references, 1, memory_order_acq_rel) == 1) free (grid);
}

const double *
crpx_substitution_model_grid_points (const crpx_substitution_model *m, size_t *count)
{
  const crpx_transition_grid *g = m ? m->grid : NULL;
  if (g && g->constant) g = NULL;
  if (count) *count = g ? g->count : 0;
  return g ? g->data : NULL;
}

size_t
crpx_substitution_model_grid_storage_size (const crpx_substitution_model *m)
{
  if (!m || !m->grid) return 0;
  const crpx_transition_grid *g = m->grid;
  return sizeof (*m) + sizeof (*g) + sizeof (double) * (m->states + (1 + g->width) * g->count);
}

const double *
crpx_substitution_model_grid_matrix (const crpx_substitution_model *m, size_t index)
{
  const crpx_transition_grid *g = m ? m->grid : NULL;
  return g && index < g->count ? g->data + g->count + index * g->width : NULL;
}

static crpx_status
allocate_table (const crpx_substitution_model *base, size_t count, crpx_substitution_model **out)
{
  size_t n = base->states;
  if (n > CRPX_CTMC_MAX_STATES) return CRPX_ERROR_OUT_OF_RANGE;
  size_t overhead = sizeof (crpx_transition_grid) + sizeof (*base) + n * sizeof (double);
  if (count > (SIZE_MAX - overhead) / sizeof (double) / (1 + n * n)) return CRPX_ERROR_OVERFLOW;
  crpx_substitution_model *m = calloc (1, sizeof (*m));
  if (!m) return CRPX_ERROR_ALLOCATION;
  crpx_transition_grid *g = malloc (sizeof (*g) + count * (1 + n * n) * sizeof (double));
  m->pi = malloc (n * sizeof (double));
  if (!g || !m->pi) {
    free (g);
    crpx_substitution_model_free (m);
    return CRPX_ERROR_ALLOCATION;
  }
  memcpy (m->pi, base->pi, n * sizeof (double));
  m->states = n;
  m->grid = g;
  atomic_init (&g->references, 1);
  g->count = count;
  g->width = n * n;
  g->constant = false;
  g->lookup = CRPX_LENGTH_EXACT;
  g->zero = CRPX_LENGTH_FLOOR;
  g->reversible = crpx_substitution_model_is_reversible (base);
  *out = m;
  return CRPX_OK;
}

/* The equal-input generator has just one nonzero decay rate. Average
   its scalar exponential directly and preserve changes on short edges.
   Retain the initial state with probability E[exp(-decay*T)], otherwise
   draw from pi. A redraw can return to the initial state. */
static crpx_status
average_gamma_transition (const crpx_substitution_model *m, double mean, double shape, double *out)
{
  size_t n = m->states;
  if (!m->process && !m->rates && !m->hky) {
    long double mean_decay = (long double)m->base_decay * mean;
    long double scaled_decay = mean_decay / shape;
    long double log_retention = isfinite (scaled_decay) ? -shape * log1pl (scaled_decay)
                                                        : -shape * (logl (m->base_decay) + logl (mean) - logl (shape));
    if (!scaled_decay) log_retention = -mean_decay;
    double redraw = (double)-expm1l (log_retention), retention = (double)expl (log_retention);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j) out[i * n + j] = m->pi[j] * redraw + (i == j ? retention : 0);
    return CRPX_OK;
  }
  /* The specialised four-state models store their parameters separately. */
  crpx_markov *chain = NULL;
  crpx_status status = CRPX_OK;
  if (!m->process) {
    double q[16];
    status = crpx_substitution_model_copy_rate_matrix (m, q, 16);
    if (!status) status = crpx_markov_new (4, q, &chain);
  }
  if (!status)
    status = crpx_markov_compute_transition_matrix_gamma (m->process ? m->process : chain, mean, shape, out, n * n);
  crpx_markov_free (chain);
  return status;
}

crpx_status
crpx_substitution_model_compute_transition_matrix_gamma (const crpx_substitution_model *m, double mean, double shape,
                                                         double *matrix, size_t capacity)
{
  if (!m || !matrix || !isfinite (mean) || mean < 0 || !isfinite (shape) || shape <= 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (m->grid) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  size_t n = m->states;
  if (n > SIZE_MAX / n / sizeof (double) || capacity < n * n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  double *tmp = malloc (n * n * sizeof (*tmp));
  if (!tmp) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = average_gamma_transition (m, mean, shape, tmp);
  if (!status) memcpy (matrix, tmp, n * n * sizeof (*matrix));
  free (tmp);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
prepare_transition_table (const crpx_substitution_model *base, const double *points, size_t count, double shape,
                          crpx_length_lookup lookup, double zero, bool common, crpx_substitution_model **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!base || !points || !count || !isfinite (zero) || zero <= 0 ||
      (lookup != CRPX_LENGTH_EXACT && lookup != CRPX_LENGTH_NEAREST && lookup != CRPX_LENGTH_INTERPOLATE))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (base->grid) return CRPX_ERROR_UNSUPPORTED;
  crpx_substitution_model *m;
  crpx_status status = allocate_table (base, count, &m);
  if (status) return status;
  crpx_transition_grid *g = m->grid;
  g->zero = zero;
  g->lookup = lookup;
  g->constant = common;
  for (size_t i = 0; i < count; ++i) {
    double t = points[i] == 0 ? zero : points[i];
    if (!isfinite (t) || t < 0 || (i && t <= g->data[i - 1])) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      break;
    }
    g->data[i] = t;
    double *matrix = g->data + count + i * g->width;
    if (shape) status = average_gamma_transition (base, t, shape, matrix);
    else if (base->process) status = crpx_markov_compute_transition_matrix (base->process, t, false, matrix, g->width);
    else status = crpx_substitution_model_compute_transition_matrix (base, t, CRPX_BRANCH_FIXED, matrix, g->width);
    if (status) break;
  }
  if (status) crpx_substitution_model_free (m);
  else *out = m;
  return status;
}

crpx_status
crpx_substitution_model_new_length_grid (const crpx_substitution_model *base, const double *points, size_t count,
                                         crpx_length_lookup lookup, double zero, crpx_substitution_model **out)
{ return CRPX_REPORT_STATUS (prepare_transition_table (base, points, count, 0, lookup, zero, false, out)); }

crpx_status
crpx_substitution_model_new_gamma_grid (const crpx_substitution_model *base, const double *means, size_t count,
                                        double shape, crpx_length_lookup lookup, double zero,
                                        crpx_substitution_model **out)
{
  if (!(shape > 0) || !isfinite (shape)) {
    if (out) *out = NULL;
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  return CRPX_REPORT_STATUS (prepare_transition_table (base, means, count, shape, lookup, zero, false, out));
}

crpx_status
crpx_substitution_model_new_gamma_lengths (const crpx_substitution_model *base, double mean, double shape,
                                           crpx_substitution_model **out)
{
  if (!(shape > 0) || !isfinite (shape)) {
    if (out) *out = NULL;
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  return CRPX_REPORT_STATUS (
      prepare_transition_table (base, &mean, 1, shape, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, true, out));
}

crpx_status
crpx_substitution_model_new_length_mixture (const crpx_substitution_model *grid, const double *weights, size_t count,
                                            crpx_substitution_model **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!grid || !grid->grid || grid->grid->constant || grid->grid->count != count || !weights)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double maximum = 0;
  for (size_t i = 0; i < count; ++i) {
    if (weights[i] < 0 || !isfinite (weights[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    maximum = fmax (weights[i], maximum);
  }
  if (!maximum) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_substitution_model *m;
  crpx_status status = allocate_table (grid, 1, &m);
  if (status) return CRPX_REPORT_STATUS (status);
  m->grid->constant = true;
  m->grid->data[0] = 0;
  long double sum = 0;
  for (size_t i = 0; i < count; ++i) sum += (long double)weights[i] / maximum;
  size_t width = grid->grid->width;
  const double *matrices = grid->grid->data + count;
  for (size_t j = 0; j < width; ++j) {
    long double entry = 0;
    for (size_t i = 0; i < count; ++i) entry += ((long double)weights[i] / maximum) * matrices[i * width + j];
    m->grid->data[1 + j] = (double)(entry / sum);
  }
  *out = m;
  return CRPX_OK;
}

/* Keep only the first matrix and the adjacent matrix's weight per edge.
   All nodes can therefore share exactly the same immutable table. */
crpx_status
crpx_private_grid_lookup (const crpx_transition_grid *g, double length, const double **matrix, double *fraction)
{
  const double *points = g->data;
  *fraction = 0;
  *matrix = points + g->count;
  if (g->constant) return CRPX_OK;
  if (!length) length = g->zero;
  size_t lo = 0, hi = g->count;
  while (lo < hi) {
    size_t mid = lo + (hi - lo) / 2;
    if (points[mid] < length) lo = mid + 1;
    else hi = mid;
  }
  if (lo == g->count || points[lo] != length) {
    if (g->lookup == CRPX_LENGTH_EXACT) return CRPX_ERROR_OUT_OF_RANGE;
    if (g->lookup == CRPX_LENGTH_NEAREST) {
      if (lo == g->count || (lo && length - points[lo - 1] <= points[lo] - length)) --lo;
    } else {
      if (!lo || lo == g->count) return CRPX_ERROR_OUT_OF_RANGE;
      /* Keep the weight of a close endpoint through both subtractions. */
      long double lower = points[lo - 1];
      *fraction = (double)((length - lower) / (points[lo] - lower));
      --lo;
    }
  }
  *matrix += lo * g->width;
  return CRPX_OK;
}

crpx_status
crpx_private_grid_transition (const crpx_substitution_model *m, double length, const double *input, double *out)
{
  double upper_weight;
  const double *matrix;
  crpx_status status = crpx_private_grid_lookup (m->grid, length, &matrix, &upper_weight);
  if (status) return status;
  size_t states = m->states;
  /* A NULL input requests the matrix. Otherwise apply the same interpolation
     during the matrix-vector product, allowing input and out to coincide. */
  if (!input) {
    if (!upper_weight) memcpy (out, matrix, states * states * sizeof (*out));
    else
      for (size_t i = 0; i < states * states; ++i)
        out[i] = (1 - upper_weight) * matrix[i] + upper_weight * matrix[states * states + i];
  } else {
    double result[CRPX_CTMC_MAX_STATES];
    for (size_t i = 0; i < states; ++i) {
      long double sum = 0;
      for (size_t j = 0; j < states; ++j) {
        size_t index = i * states + j;
        double value = upper_weight
                           ? (1 - upper_weight) * matrix[index] + upper_weight * matrix[states * states + index]
                           : matrix[index];
        sum += (long double)value * input[j];
      }
      if (sum > DBL_MAX) return CRPX_ERROR_OVERFLOW;
      result[i] = (double)sum;
    }
    memcpy (out, result, states * sizeof (*out));
  }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_substitution_model_transition_gamma (const crpx_substitution_model *model, double mean, double shape,
                                          double *matrix, size_t capacity)
{ return crpx_substitution_model_compute_transition_matrix_gamma (model, mean, shape, matrix, capacity); }

crpx_status
crpx_substitution_model_grid (const crpx_substitution_model *base, const double *points, size_t count,
                              crpx_length_lookup lookup, double zero, crpx_substitution_model **out)
{ return crpx_substitution_model_new_length_grid (base, points, count, lookup, zero, out); }

crpx_status
crpx_substitution_model_gamma_grid (const crpx_substitution_model *base, const double *means, size_t count,
                                    double shape, crpx_length_lookup lookup, double zero, crpx_substitution_model **out)
{ return crpx_substitution_model_new_gamma_grid (base, means, count, shape, lookup, zero, out); }

crpx_status
crpx_substitution_model_gamma (const crpx_substitution_model *base, double mean, double shape,
                               crpx_substitution_model **out)
{ return crpx_substitution_model_new_gamma_lengths (base, mean, shape, out); }

crpx_status
crpx_substitution_model_length_mixture (const crpx_substitution_model *grid, const double *weights, size_t count,
                                        crpx_substitution_model **out)
{ return crpx_substitution_model_new_length_mixture (grid, weights, count, out); }
