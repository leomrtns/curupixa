/* SPDX-License-Identifier: MIT */
/* Likelihood, score and curvature shared by fixed fits and conditional mode calculations. */
#ifndef CRPX_REGRESSION_INTERNAL_H
#define CRPX_REGRESSION_INTERNAL_H
#include "regression.h"
#include "numerics_internal.h"
#include "prob_distribution.h"
#include <string.h>

static inline crpx_status
reg_error (crpx_status s, const char *function, const char *reason)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, function, reason);
  return crpx_status_report (s, __FILE__, __LINE__, function);
}

static inline double
weight_at (const crpx_regression_data *d, size_t i)
{
  return d->weights ? d->weights[i] : 1;
}
static inline double
trials_at (const crpx_regression_data *d, size_t i)
{
  return d->trials ? d->trials[i] : 1;
}
static inline double
offset_at (const crpx_regression_data *d, size_t i)
{
  return d->offset ? d->offset[i] : 0;
}
static inline double
reg_dot (const double *a, const double *b, size_t p)
{
  double s = 0;
  for (size_t j = 0; j < p; j++) s += a[j] * b[j];
  return s;
}
static inline bool
reg_family (crpx_glm_family f)
{
  return f >= CRPX_GLM_GAUSSIAN && f <= CRPX_GLM_GAMMA;
}
static inline crpx_status
reg_validate (const crpx_regression_data *d, crpx_glm_family f, double shape)
{
  if (!d || !reg_family (f) || !d->response || !d->predictors || d->observations < d->predictors ||
      (f != CRPX_GLM_BINOMIAL && d->trials) ||
      ((f == CRPX_GLM_GAMMA || f == CRPX_GLM_NEGATIVE_BINOMIAL) && (!(shape > 0) || !isfinite (shape))))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (d->observations > SIZE_MAX / sizeof (double) / d->predictors) return CRPX_ERROR_OVERFLOW;
  if (!crpx_numerics_valid (d->design, d->observations, d->predictors)) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < d->observations; i++) {
    double y = d->response[i], w = weight_at (d, i), m = trials_at (d, i);
    if (!isfinite (y) || !isfinite (offset_at (d, i)) || !(w > 0) || !isfinite (w)) return CRPX_ERROR_INVALID_ARGUMENT;
    if (f == CRPX_GLM_GAUSSIAN) continue;
    if (f == CRPX_GLM_GAMMA) {
      if (y <= 0) return CRPX_ERROR_INVALID_ARGUMENT;
      continue;
    }
    if (y < 0 || floor (y) != y || !isfinite (m) || m < 1 || m != floor (m) || (f == CRPX_GLM_BINOMIAL && y > m))
      return CRPX_ERROR_INVALID_ARGUMENT;
  }
  return CRPX_OK;
}

/* Precompute all normalising terms once per response, outside the optimisation loop. */
static inline double
reg_constant (const crpx_regression_data *d, size_t i, crpx_glm_family f, double k)
{
  double y = d->response[i], m = trials_at (d, i);
  switch (f) {
  case CRPX_GLM_BINOMIAL:
    return m == 1 ? 0 : crpx_lgammafn (m + 1, NULL) - crpx_lgammafn (y + 1, NULL) - crpx_lgammafn (m - y + 1, NULL);
  case CRPX_GLM_POISSON:
    return -crpx_lgammafn (y + 1, NULL);
  case CRPX_GLM_NEGATIVE_BINOMIAL:
    return crpx_lgammafn (y + k, NULL) - crpx_lgammafn (k, NULL) - crpx_lgammafn (y + 1, NULL);
  case CRPX_GLM_GAMMA:
    return k * log (k) - crpx_lgammafn (k, NULL) + (k - 1) * log (y);
  default:
    return 0;
  }
}

typedef struct {
  double mean, ll, score, curvature, information;
} reg_row;
static inline double
reg_logistic (double x)
{
  return x >= 0 ? 1 / (1 + exp (-x)) : exp (x) / (1 + exp (x));
}
static inline double
reg_softplus (double x)
{
  return fmax (0, x) + log1p (exp (-fabs (x)));
}

/* Derivatives are with respect to eta. Newton needs observed curvature for integration,
   Fisher scoring uses the expected information. Gaussian working variance is one. */
static inline reg_row
reg_observation (const crpx_regression_data *d, size_t i, crpx_glm_family f, double k, double eta, double constant)
{
  double y = d->response[i], w = weight_at (d, i), m = trials_at (d, i);
  reg_row r = {0};
  if (f == CRPX_GLM_GAUSSIAN) {
    r.mean = eta;
    r.score = y - eta;
    r.ll = -.5 * r.score * r.score;
    r.curvature = r.information = 1;
  } else if (f == CRPX_GLM_BINOMIAL) {
    double q = reg_logistic (-eta);
    r.mean = reg_logistic (eta);
    r.score = y * q - (m - y) * r.mean;
    r.ll = constant - y * reg_softplus (-eta) - (m - y) * reg_softplus (eta);
    r.curvature = r.information = m * r.mean * q;
  } else {
    r.mean = exp (eta);
    if (f == CRPX_GLM_POISSON) {
      r.ll = constant + y * eta - r.mean;
      r.score = y - r.mean;
      r.curvature = r.information = r.mean;
    } else if (f == CRPX_GLM_NEGATIVE_BINOMIAL) {
      double t = eta - log (k), a = reg_logistic (t), b = reg_logistic (-t);
      r.ll = constant - y * reg_softplus (-t) - k * reg_softplus (t);
      r.score = y * b - k * a;
      r.curvature = (y + k) * a * b;
      r.information = k * a;
    } else {
      double ratio = exp (log (y) - eta);
      r.ll = constant - k * (eta + ratio);
      r.score = k * (ratio - 1);
      r.curvature = k * ratio;
      r.information = k;
    }
  }
  r.ll *= w;
  r.score *= w;
  r.curvature *= w;
  r.information *= w;
  return r;
}
#endif
