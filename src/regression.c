/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file regression.c
    \brief Generalised linear models with fixed effects and optional penalties. */
#include "regression_internal.h"

void
crpx_glm_options_init (crpx_glm_options *options, crpx_glm_family family)
{
  if (options) *options = (crpx_glm_options){family, 1, NULL, false, 1e-8, 100};
}

void
crpx_glm_result_free (crpx_glm_result *result)
{
  if (result) {
    free (result->coefficients);
    free (result->fitted);
    free (result);
  }
}

crpx_status
crpx_glm_predict (crpx_glm_family family, size_t n, size_t p, const double *design, const double *coefficients,
                  const double *offset, const double *latent, double *means)
{
  if (!means || !reg_family (family) || !crpx_numerics_valid (design, n, p) ||
      !crpx_numerics_valid (coefficients, 1, p) || (offset && !crpx_numerics_valid (offset, n, 1)) ||
      (latent && !crpx_numerics_valid (latent, n, 1)))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Supply finite prediction rows and coefficients.");
  for (size_t i = 0; i < n; i++) {
    double eta = reg_dot (design + i * p, coefficients, p) + (offset ? offset[i] : 0) + (latent ? latent[i] : 0);
    means[i] = family == CRPX_GLM_GAUSSIAN ? eta : family == CRPX_GLM_BINOMIAL ? reg_logistic (eta) : exp (eta);
    if (!isfinite (eta) || !isfinite (means[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  return CRPX_OK;
}

crpx_status
crpx_glm_log_likelihood (const crpx_regression_data *data, crpx_glm_family family, double shape,
                         const double *coefficients, double variance, double *out)
{
  crpx_status status = reg_validate (data, family, shape);
  if (status != CRPX_OK)
    return reg_error (status, __func__, "Check the design, observations, trials and family parameters.");
  if (!out || !crpx_numerics_valid (coefficients, 1, data->predictors) ||
      (family == CRPX_GLM_GAUSSIAN && (!(variance > 0) || !isfinite (variance))))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                      "Supply output storage, finite coefficients and a positive variance for Gaussian responses.");
  double ll = 0;
  for (size_t i = 0; i < data->observations; i++) {
    double eta = offset_at (data, i) + reg_dot (data->design + i * data->predictors, coefficients, data->predictors);
    reg_row row = reg_observation (data, i, family, shape, eta, reg_constant (data, i, family, shape));
    /* For Gaussian rows reg_observation stores minus half the weighted squared
       residual. Include the supplied variance and normalising constant here. */
    if (family == CRPX_GLM_GAUSSIAN)
      ll += row.ll / variance - .5 * weight_at (data, i) * (log (2 * acos (-1.0)) + log (variance));
    else ll += row.ll;
  }
  if (!isfinite (ll)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
  *out = ll;
  return CRPX_OK;
}

typedef struct {
  const crpx_regression_data *data;
  const crpx_glm_options *options;
  size_t rows;
  double *matrix, *rhs, *trial, *step, *constant, *leverage;
  double sum_weights, ll, objective, penalty;
} glm_work;

/* Solve R'v=x for a design row. Its weighted squared length is the leverage. */
static double
hat_diagonal (const double *r, const double *x, size_t p, double w, double *v)
{
  for (size_t j = 0; j < p; j++) {
    double sum = x[j];
    for (size_t k = 0; k < j; k++) sum -= r[k * p + j] * v[k];
    v[j] = sum / r[j * p + j];
  }
  return w * reg_dot (v, v, p);
}

/* Use QR of the weighted rows augmented by the square roots of ridge penalties.
   The right hand side is the working change, so offsets stay fixed. */
static crpx_status
glm_step (glm_work *work, const double *beta, double *means)
{
  const crpx_regression_data *d = work->data;
  const crpx_glm_options *o = work->options;
  const size_t p = d->predictors, n = d->observations, rows = work->rows;
  double *a = work->matrix, *b = work->rhs;
  work->ll = work->penalty = 0;
  for (size_t i = 0; i < n; i++) {
    const double *x = d->design + i * p;
    double eta = offset_at (d, i) + reg_dot (x, beta, p);
    reg_row r = reg_observation (d, i, o->family, o->shape, eta, work->constant[i]);
    if (!isfinite (r.mean) || !isfinite (r.ll) || !isfinite (r.information) || !isfinite (r.score))
      return CRPX_ERROR_NUMERIC;
    means[i] = r.mean;
    work->ll += r.ll;
    double root = sqrt (fmax (r.information, DBL_MIN));
    for (size_t j = 0; j < p; j++) a[i * p + j] = root * x[j];
    b[i] = r.score / root;
    if (o->firth) work->leverage[i] = r.information;
  }
  if (o->ridge) {
    memset (a + n * p, 0, p * p * sizeof (double));
    for (size_t j = 0; j < p; j++) {
      a[(n + j) * p + j] = sqrt (o->ridge[j]);
      b[n + j] = -a[(n + j) * p + j] * beta[j];
      work->penalty -= .5 * b[n + j] * b[n + j];
    }
  }
  double largest = 0;
  for (size_t j = 0; j < p; j++) {
    double norm = 0;
    for (size_t i = j; i < rows; i++) norm = hypot (norm, a[i * p + j]);
    largest = fmax (largest, norm);
    if (!isfinite (norm)) return CRPX_ERROR_NUMERIC;
    if (norm <= 32 * DBL_EPSILON * largest) return CRPX_ERROR_RANK;
    crpx_status status = crpx_qr_reflector (a, b, rows, p, j, norm);
    if (status != CRPX_OK) return status;
    /* The diagonal magnitudes of R multiply to the square root of the information determinant. */
    if (o->firth) work->penalty += log (norm);
  }
  work->objective = work->ll + work->penalty;
  if (!isfinite (work->objective)) return CRPX_ERROR_NUMERIC;
  if (o->firth) {
    /* Add the Jeffreys score X' h(1/2-p) after transforming by R^{-T}. */
    for (size_t i = 0; i < n; i++) {
      double h = hat_diagonal (a, d->design + i * p, p, work->leverage[i], work->step);
      for (size_t j = 0; j < p; j++) b[j] += work->step[j] * h * (.5 - means[i]);
    }
  }
  for (size_t j = p; j-- > 0;) {
    double s = b[j];
    for (size_t k = j + 1; k < p; k++) s -= a[j * p + k] * work->step[k];
    work->step[j] = s / a[j * p + j];
    if (!isfinite (work->step[j])) return CRPX_ERROR_NUMERIC;
  }
  return CRPX_OK;
}

/* Try the full scoring step, then halve it until the penalised criterion is non-decreasing. */
static crpx_status
glm_iterate (glm_work *w, crpx_glm_result *r)
{
  const crpx_glm_options *o = w->options;
  size_t p = r->predictors;
  crpx_status status = glm_step (w, r->coefficients, r->fitted);
  if (status != CRPX_OK) return status;
  double *direction = w->trial + p;
  for (size_t it = 0; it < o->max_iterations; it++) {
    double change = 0, previous = w->objective;
    memcpy (direction, w->step, p * sizeof (double));
    /* Check the proposed change on the predictor scale. A tiny coefficient can
       still have a large effect when a column is expressed in different units. */
    for (size_t i = 0; i < r->observations; i++) {
      const double *x = w->data->design + i * p;
      double delta = reg_dot (x, direction, p);
      if (!isfinite (delta)) return CRPX_ERROR_NUMERIC;
      change = fmax (change, fabs (delta) / (1 + fabs (reg_dot (x, r->coefficients, p))));
    }
    if (change < o->tolerance && o->family != CRPX_GLM_GAUSSIAN) return CRPX_OK;
    bool accepted = false;
    for (double rate = 1; rate >= 0x1p-40; rate *= .5) {
      for (size_t j = 0; j < p; j++) w->trial[j] = r->coefficients[j] + rate * direction[j];
      status = glm_step (w, w->trial, r->fitted);
      if (status != CRPX_OK || w->objective < previous - 64 * DBL_EPSILON * (1 + fabs (previous))) continue;
      memcpy (r->coefficients, w->trial, p * sizeof (double));
      r->iterations = it + 1;
      accepted = true;
      break;
    }
    if (!accepted) return CRPX_ERROR_CONVERGENCE;
    /* The Gaussian working weights are fixed. One weighted least-squares solve suffices. */
    if (o->family == CRPX_GLM_GAUSSIAN) return CRPX_OK;
  }
  return CRPX_ERROR_CONVERGENCE;
}

crpx_status
crpx_glm_fit (const crpx_regression_data *d, const crpx_glm_options *o, crpx_glm_result **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!o || !o->max_iterations || !(o->tolerance > 0 && o->tolerance < 1) ||
      (o->firth && (o->family != CRPX_GLM_BINOMIAL || o->ridge)))
    return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__,
                      "Check GLM controls. Firth requires binomial data without ridge.");
  crpx_status status = reg_validate (d, o->family, o->shape);
  if (status != CRPX_OK)
    return reg_error (status, __func__, "Check the design, response range, offset, weights, trials and shape.");
  size_t n = d->observations, p = d->predictors;
  if (o->ridge)
    for (size_t j = 0; j < p; j++)
      if (!isfinite (o->ridge[j]) || o->ridge[j] < 0)
        return reg_error (CRPX_ERROR_INVALID_ARGUMENT, __func__, "Ridge penalties must be finite and non-negative.");
  glm_work w = {.data = d, .options = o, .rows = n + (o->ridge ? p : 0)};
  if (w.rows > SIZE_MAX / sizeof (double) / p) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_glm_result *r = calloc (1, sizeof (*r));
  if (!r) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  r->observations = n;
  r->predictors = p;
  r->coefficients = calloc (p, sizeof (double));
  r->fitted = malloc (n * sizeof (double));
  w.matrix = malloc (w.rows * p * sizeof (double));
  w.rhs = malloc (w.rows * sizeof (double));
  w.step = malloc (p * sizeof (double));
  w.trial = calloc (p, 2 * sizeof (double));
  w.constant = malloc (n * sizeof (double));
  if (o->firth) w.leverage = malloc (n * sizeof (double));
  if (!r->coefficients || !r->fitted || !w.matrix || !w.rhs || !w.step || !w.trial || !w.constant ||
      (o->firth && !w.leverage))
    status = CRPX_ERROR_ALLOCATION;
  else {
    for (size_t i = 0; i < n; i++) {
      w.constant[i] = reg_constant (d, i, o->family, o->shape);
      w.sum_weights += weight_at (d, i);
    }
    status = isfinite (w.sum_weights) ? glm_iterate (&w, r) : CRPX_ERROR_OVERFLOW;
    if (status == CRPX_OK) {
      r->log_likelihood = w.ll;
      if (o->family == CRPX_GLM_GAUSSIAN) {
        r->variance = -2 * (w.ll / w.sum_weights);
        r->log_likelihood =
            r->variance == 0 ? INFINITY : -.5 * w.sum_weights * (log (2 * acos (-1.0)) + log (r->variance) + 1);
        if (!isfinite (r->variance) || (r->variance != 0 && !isfinite (r->log_likelihood)))
          status = CRPX_ERROR_NUMERIC;
      }
      r->objective = w.objective;
    }
  }
  free (w.matrix);
  free (w.rhs);
  free (w.step);
  free (w.trial);
  free (w.constant);
  free (w.leverage);
  if (status == CRPX_OK) {
    *out = r;
    return status;
  }
  crpx_glm_result_free (r);
  return reg_error (status, __func__,
                    status == CRPX_ERROR_CONVERGENCE
                        ? "GLM failed to converge. Check for separation or rescale predictors."
                        : "GLM fit failed. Check design rank and numerical range.");
}
