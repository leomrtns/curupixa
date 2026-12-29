/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Shared by full/incremental pruning and full-data reconstruction. */
/* Internal transition and projection calculations shared by likelihood and ancestral reconstruction. */
#include "likelihood_kernel_internal.h"
#include <math.h>
#include <float.h>
#include <string.h>

double
crpx_private_likelihood_log_add (double a, double b)
{
  if (a == -INFINITY) return b;
  if (b == -INFINITY) return a;
  if (a < b) { double swap = a; a = b; b = swap; }
  return a + log1p (exp (b - a));
}
crpx_status
crpx_private_likelihood_prepare_kernel (const crpx_substitution_model *m, double t, crpx_branch_mode mode,
                                        crpx_log_kernel *k, double *dense)
{
  /* Canonical unused fields permit content-based, lifetime-safe session comparisons. */
  memset (k, 0, sizeof *k);
  if (m->grid) {
    if (mode != CRPX_BRANCH_FIXED) return CRPX_ERROR_UNSUPPORTED;
    return crpx_private_grid_lookup (m->grid, t, &k->dense, &k->factor);
  }
  if (m->process) {
    k->time = t;
    k->mode = mode;
    k->dense = dense;
    if (!dense) return CRPX_OK;
    if (mode == CRPX_BRANCH_FIXED_LOG) {
      /* Max-product traceback needs individual entries even for rare transitions. */
      double row[CRPX_CTMC_MAX_STATES];
      for (size_t i = 0; i < m->states; ++i) {
        for (size_t j = 0; j < m->states; ++j) row[j] = i == j ? 0 : -INFINITY;
        crpx_status status = crpx_markov_apply_transition_log (m->process, t, true, row, dense + i * m->states);
        if (status) return status;
      }
      return CRPX_OK;
    }
    size_t count = m->states * m->states;
    crpx_status status =
        crpx_markov_compute_transition_matrix (m->process, t, mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL, dense, count);
    if (status) return status;
    for (size_t i = 0; i < count; ++i) dense[i] = log (dense[i]);
    return CRPX_OK;
  }
  if (mode == CRPX_BRANCH_FIXED_LOG) mode = CRPX_BRANCH_FIXED;
  if (m->rates) crpx_private_rates_log_matrix (m, t, mode, k->matrix);
  else if (m->hky) crpx_private_hky_log_matrix (m, t, mode, k->matrix);
  else if (!t || !m->base_decay) {
    k->factor = 0;
    k->loss = -INFINITY;
  } else {
    double logx = log (m->base_decay) + log (t);
    if (mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL) {
      double denom = crpx_private_likelihood_log_add (0, logx);
      k->factor = -denom;
      k->loss = logx - denom;
    } else {
      double x = m->base_decay * t;
      k->factor = -x;
      k->loss = x ? log (-expm1 (-x)) : logx;
    }
  }
  if (m->hky || m->rates)
    for (size_t i = 0; i < 16; ++i)
      if (isnan (k->matrix[i]) || k->matrix[i] == INFINITY) return CRPX_ERROR_OVERFLOW;
  return CRPX_OK;
}

/* Factor out a common log scale before applying a sparse generator. An extreme
   dynamic range needs log sums instead, so tiny but informative inputs survive. */
static crpx_status
project_process (const crpx_substitution_model *m, const crpx_log_kernel *k, bool transpose, const double *input,
                 double *out)
{
  size_t n = m->states;
  const double *matrix = k->dense;
  if (!matrix) {
    if (k->mode == CRPX_BRANCH_FIXED_LOG)
      return crpx_markov_apply_transition_log (m->process, k->time, transpose, input, out);
    double largest = -INFINITY, smallest = INFINITY;
    for (size_t i = 0; i < n; ++i)
      if (input[i] != -INFINITY) {
        if (input[i] > largest) largest = input[i];
        if (input[i] < smallest) smallest = input[i];
      }
    if (largest == -INFINITY || !k->time) {
      memcpy (out, input, n * sizeof *out);
      return CRPX_OK;
    }
    if (largest - smallest < 600) {
      for (size_t i = 0; i < n; ++i) out[i] = exp (input[i] - largest);
      crpx_status s = crpx_markov_apply_transition (m->process, k->time, k->mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL,
                                                    transpose, out, out);
      if (s) return s;
      for (size_t i = 0; i < n; ++i) out[i] = log (out[i]) + largest;
      return CRPX_OK;
    }
    /* Split a long log range into bands. Linearity lets us combine their
       contributions without materialising a potentially very large matrix. */
    double band[CRPX_CTMC_MAX_STATES], upper = INFINITY;
    for (size_t i = 0; i < n; ++i) out[i] = -INFINITY;
    while (isfinite (largest)) {
      double next = -INFINITY;
      for (size_t i = 0; i < n; ++i) {
        band[i] = 0;
        if (input[i] >= upper) continue;
        if (input[i] - largest >= -400) band[i] = exp (input[i] - largest);
        else next = fmax (next, input[i]);
      }
      crpx_status s = crpx_markov_apply_transition (m->process, k->time, k->mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL,
                                                    transpose, band, band);
      if (s) return s;
      for (size_t i = 0; i < n; ++i)
        if (band[i] > 0) out[i] = crpx_private_likelihood_log_add (out[i], largest + log (band[i]));
      upper = nextafter (next, INFINITY);
      largest = next;
    }
    return CRPX_OK;
  }
  for (size_t i = 0; i < n; ++i) {
    double log_sum = -INFINITY;
    for (size_t j = 0; j < n; ++j)
      if (input[j] != -INFINITY)
        log_sum = crpx_private_likelihood_log_add (log_sum, input[j] + matrix[transpose ? j * n + i : i * n + j]);
    out[i] = log_sum;
  }
  return CRPX_OK;
}

/* Grid kernels share ordinary matrices. A NULL matrix here is the exact
   identity on the unused half of a collapsed storage root. */
static inline double
grid_entry (const crpx_log_kernel *k, size_t n, size_t i, size_t j)
{
  if (!k->dense) return i == j ? 1 : 0;
  size_t index = i * n + j;
  double probability = k->dense[index];
  return k->factor ? (1 - k->factor) * probability + k->factor * k->dense[n * n + index] : probability;
}

/* Contiguous row updates and a single scale per vector make table reuse
   inexpensive. Fall back to log summation for extreme observation weights. */
static void
project_grid (const crpx_log_kernel *k, size_t n, bool transpose, const double *input, double *out)
{
  double largest = -INFINITY;
  size_t support = 0, selected = 0;
  for (size_t i = 0; i < n; ++i)
    if (input[i] != -INFINITY) {
      if (input[i] > largest) largest = input[i];
      selected = i;
      ++support;
    }
  if (!k->dense || largest == -INFINITY) {
    memcpy (out, input, n * sizeof (*out));
    return;
  }
  /* An unambiguous observation selects one column. Avoid scanning the
     other K-1 columns, particularly for codons and large ordered traits. */
  if (support == 1) {
    for (size_t i = 0; i < n; ++i) {
      double p = transpose ? grid_entry (k, n, selected, i) : grid_entry (k, n, i, selected);
      out[i] = p ? largest + log (p) : -INFINITY;
    }
    return;
  }
  double x[CRPX_CTMC_MAX_STATES];
  bool wide = false;
  for (size_t i = 0; i < n; ++i) {
    double log_value = input[i] - largest;
    if (log_value < -600 && isfinite (log_value)) wide = true;
    x[i] = exp (log_value);
    out[i] = 0;
  }
  if (!wide) {
    for (size_t i = 0; i < n; ++i) {
      const double *p = k->dense + i * n;
      if (transpose) {
        if (!x[i]) continue;
        if (!k->factor)
          for (size_t j = 0; j < n; ++j) out[j] += x[i] * p[j];
        else
          for (size_t j = 0; j < n; ++j) out[j] += x[i] * ((1 - k->factor) * p[j] + k->factor * p[n * n + j]);
      } else {
        double sum = 0;
        if (!k->factor)
          for (size_t j = 0; j < n; ++j) sum += x[j] * p[j];
        else
          for (size_t j = 0; j < n; ++j) sum += x[j] * ((1 - k->factor) * p[j] + k->factor * p[n * n + j]);
        out[i] = sum;
      }
    }
  }
  for (size_t i = 0; i < n; ++i) {
    if (!wide && out[i] >= DBL_MIN) out[i] = largest + log (out[i]);
    else {
      double sum = -INFINITY;
      for (size_t j = 0; j < n; ++j)
        if (input[j] != -INFINITY) {
          double p = transpose ? grid_entry (k, n, j, i) : grid_entry (k, n, i, j);
          if (p) sum = crpx_private_likelihood_log_add (sum, input[j] + log (p));
        }
      out[i] = sum;
    }
  }
}

crpx_status
crpx_private_likelihood_project (const crpx_substitution_model *m, const crpx_log_kernel *k, const double *child,
                                 const double *log_pi, double *out)
{
  if (m->grid) {
    project_grid (k, m->states, false, child, out);
    return CRPX_OK;
  }
  if (m->process) return project_process (m, k, false, child, out);
  if (m->hky || m->rates) {
    for (size_t i = 0; i < 4; ++i) {
      double value = -INFINITY;
      for (size_t j = 0; j < 4; ++j) value = crpx_private_likelihood_log_add (value, k->matrix[i * 4 + j] + child[j]);
      out[i] = value;
    }
  } else {
    double value = -INFINITY;
    for (size_t j = 0; j < m->states; ++j)
      value = crpx_private_likelihood_log_add (value, (log_pi ? log_pi[j] : log (m->pi[j])) + child[j]);
    for (size_t i = 0; i < m->states; ++i)
      out[i] = crpx_private_likelihood_log_add (k->loss + value, k->factor + child[i]);
  }
  return CRPX_OK;
}
crpx_status
crpx_private_likelihood_project_transpose (const crpx_substitution_model *m, const crpx_log_kernel *k,
                                           const double *parent, const double *log_pi, double *scratch, double *out)
{
  if (m->grid) {
    project_grid (k, m->states, true, parent, out);
    return CRPX_OK;
  }
  if (m->process) return project_process (m, k, true, parent, out);
  if (m->rates) {
    for (size_t child = 0; child < 4; child++) {
      out[child] = -INFINITY;
      for (size_t state = 0; state < 4; state++)
        out[child] = crpx_private_likelihood_log_add (out[child], parent[state] + k->matrix[state * 4 + child]);
    }
    return CRPX_OK;
  }
  for (size_t i = 0; i < m->states; ++i) scratch[i] = parent[i] - (log_pi ? log_pi[i] : log (m->pi[i]));
  crpx_private_likelihood_project (m, k, scratch, log_pi, out);
  for (size_t i = 0; i < m->states; ++i) out[i] += log_pi ? log_pi[i] : log (m->pi[i]);
  return CRPX_OK;
}

/* One transition entry shared by joint reconstruction and conditional sampling. */
double
crpx_private_likelihood_log_transition (const crpx_substitution_model *model, const crpx_log_kernel *kernel,
                                        size_t parent, size_t child)
{
  if (model->grid) return log (grid_entry (kernel, model->states, parent, child));
  if (model->process) return kernel->dense[parent * model->states + child];
  if (model->hky || model->rates) return kernel->matrix[parent * 4 + child];
  double value = kernel->loss + log (model->pi[child]);
  return parent == child ? crpx_private_likelihood_log_add (value, kernel->factor) : value;
}
void
crpx_private_likelihood_project_max (const crpx_substitution_model *model, const crpx_log_kernel *kernel,
                                     const double *child, double *out)
{ /* F81's rank-one off-diagonal part needs only the best two weighted states. */
  if (model->grid || model->hky || model->rates || model->process) {
    const double *matrix = model->process ? kernel->dense : kernel->matrix;
    for (size_t parent = 0; parent < model->states; parent++) {
      out[parent] = -INFINITY;
      for (size_t state = 0; state < model->states; state++) {
        double entry = model->grid ? log (grid_entry (kernel, model->states, parent, state))
                                   : matrix[parent * model->states + state];
        double value = entry + child[state];
        if (value > out[parent]) out[parent] = value;
      }
    }
  } else {
    double best = -INFINITY, second = -INFINITY;
    size_t selected = 0;
    for (size_t state = 0; state < model->states; state++) {
      double value = child[state] + log (model->pi[state]);
      if (value > best) {
        second = best;
        best = value;
        selected = state;
      } else if (value > second) second = value;
    }
    for (size_t parent = 0; parent < model->states; parent++) {
      double diagonal = child[parent] + crpx_private_likelihood_log_transition (model, kernel, parent, parent);
      double other = kernel->loss + (parent == selected ? second : best);
      out[parent] = diagonal > other ? diagonal : other;
    }
  }
}
