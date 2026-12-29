/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file gaussian.h
   \brief Reuse a positive-definite covariance factor across generalised least-squares fits.
   Link curupixa::core; no tree object or runtime context is required. Matrices use contiguous row-major storage. Inputs are borrowed,
   finite and read-only. Constructors require out and set *out=NULL on failure; each result owns its arrays. Use its matching destructor,
   which accepts NULL. Unless explicitly allowed, input/output buffers must not overlap. Concurrent reads are safe; each concurrent fit
   needs its own workspace. Public fields are inspectable, but callers must preserve their storage/shape invariants. Breslow and Clayton
   (1993), doi:10.2307/2290687 (PQL). */
#ifndef CURUPIXA_GAUSSIAN_H
#define CURUPIXA_GAUSSIAN_H
#include "status.h"
#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
  size_t size;            /**< Positive covariance dimension. */
  double *lower;          /**< Owned size*size lower Cholesky factor, row-major. */
  double log_determinant; /**< Natural logarithm of the original covariance determinant. */
} crpx_covariance;
typedef struct crpx_regression_workspace crpx_regression_workspace;
typedef struct {
  size_t observations, predictors;                       /**< n and p, with n>p>0. */
  double *coefficients, *coefficient_covariance;         /**< Owned p and p*p row-major values. */
  double residual_sum_squares, variance, log_likelihood; /**< Whitened RSS, fitted scale and ML/REML log likelihood. */
} crpx_regression_result;
/* Factor a symmetric positive-definite row-major covariance; owns a copy.
   matrix has size*size finite entries and size>0. Relative symmetry tolerance
   is 1e-12*max(1,|Cij|,|Cji|); non-positive pivots return INVALID_ARGUMENT.
   ALLOCATION/OVERFLOW describe storage failure. The covariance is independent
   of how it was constructed; there is no phylogenetic assumption. */
crpx_status crpx_covariance_new (const double *matrix, size_t size, crpx_covariance **out);
/* Destroy the factor and its owned array; NULL is accepted. */
void crpx_covariance_free (crpx_covariance *covariance);
/* Allocate an empty reusable workspace; INVALID_ARGUMENT for NULL out, ALLOCATION on failure. Each fitting call may grow its private
   scratch. */
crpx_status crpx_regression_workspace_new (crpx_regression_workspace **out);
/* Free workspace and its buffers; never free while a fit is using it. */
void crpx_regression_workspace_free (crpx_regression_workspace *workspace);
/* X is observations*predictors row-major, including an intercept column if wanted. Missing observations must be removed explicitly before
   covariance preparation. Fits y~N(X beta,variance*C). reml=false uses ML variance RSS/n, true RSS/(n-p) and the restricted log likelihood.
   Returns coefficient covariance at fitted variance. Householder QR avoids forming X' C^-1 X. Singular designs return INVALID_ARGUMENT.
   Constant residuals give variance=0 and log_likelihood=+INFINITY (boundary fit). Require 0<predictors<n=covariance->size, response[n],
   design[n*predictors], covariance and workspace. Reuse workspace for many responses/designs; each result owns its arrays.
   ALLOCATION/OVERFLOW may arise during scratch growth or arithmetic; *out=NULL on every failure. Workspace contents may change on error. */
crpx_status crpx_gaussian_regression_fit (const crpx_covariance *covariance, const double *design, size_t predictors,
                                          const double *response, bool reml, crpx_regression_workspace *workspace,
                                          crpx_regression_result **out);
/* Destroy owned coefficients, covariance and metadata; NULL is accepted. */
void crpx_regression_result_free (crpx_regression_result *result);
/* Solve C*x=input using the retained factor; input/output may alias exactly. Require count=covariance->size and count readable/writable
   entries. No scratch is allocated. INVALID_ARGUMENT rejects non-finite input/shape; OVERFLOW means arithmetic failure. Output can be
   partially written on failure. */
crpx_status crpx_covariance_solve (const crpx_covariance *covariance, const double *input, double *output,
                                   size_t count);
typedef struct {
  size_t observations, predictors, iterations; /**< n, p and completed PQL iterations. */
  double *coefficients, *latent,
      *probabilities; /**< Owned p coefficients, n latent effects and n fitted probabilities. */
  double
      log_penalised_likelihood; /**< Bernoulli log likelihood minus half the Gaussian quadratic penalty; excludes constants. */
} crpx_logistic_result;
/* Binary logistic mixed regression by penalised quasi-likelihood (PQL), with
   supplied positive-definite Gaussian random-effect covariance. A phylogenetic
   covariance gives phylogenetic logistic regression. The covariance and its scale
   remain fixed throughout the fit. The result reports a penalised conditional log likelihood.
   X includes any intercept. Outputs remain NULL on non-convergence/separation.
   Require 0<predictors<n, finite design[n*predictors], binary response[n],
   tolerance>0 finite and max_iterations>0. Stop when the maximum observation-wise
   change in linear predictor, |eta_new-eta_old|/max(1,|eta_old|), is <tolerance.
   This parameter-change rule is not an objective-monotonicity guarantee.
   CONVERGENCE reports exhaustion; INVALID_ARGUMENT also covers singular working
   designs. ALLOCATION/OVERFLOW propagate preparation/arithmetic failures.
   Each working fit uses O(n^3) time for dense Gaussian regression. Supply a separate
   mutable workspace per worker. Release the result with crpx_logistic_result_free(). */
crpx_status crpx_logistic_mixed_fit_pql (const crpx_covariance *random_covariance, const double *design,
                                         size_t predictors, const uint8_t *response, double tolerance,
                                         size_t max_iterations, crpx_regression_workspace *workspace,
                                         crpx_logistic_result **out);
/* Destroy all owned result arrays; NULL is accepted. */
void crpx_logistic_result_free (crpx_logistic_result *result);
typedef struct {
  size_t observations, targets; /**< Positive observed and target counts. */
  double *gain, *variances;     /**< Owned targets*observations gains and targets marginal conditional variances. */
} crpx_gaussian_prediction;
/* cross_covariance is targets*observations; target_variances is its unconditional diagonal (targets entries). Require targets>0 and a valid
   observed factor. All arrays are copied/consumed during preparation; none is retained by alias. Conditional variance is v-c*C^-1*c';
   values below -1e-10*max(1,v) return INVALID_ARGUMENT and smaller negative round-off is set to zero. Only marginal target variances are
   returned, not their full joint covariance. ALLOCATION and OVERFLOW propagate storage/solve failures. */
crpx_status crpx_gaussian_prediction_new (const crpx_covariance *observed, const double *cross_covariance,
                                          const double *target_variances, size_t targets,
                                          crpx_gaussian_prediction **out);
/* Destroy retained gains/variances and metadata; NULL is accepted. */
void crpx_gaussian_prediction_free (crpx_gaussian_prediction *prediction);
/* Allocation-free prediction with supplied mean vectors. Arrays must not overlap; covariance already includes any diffusion scale. No
   parameters are fitted. response and observed_means have observations entries; target_means, means and variances have targets entries. All
   pointers are required and means/ variances are caller-owned writable outputs. means=m_t+gain*(response-m_o). INVALID_ARGUMENT rejects
   non-finite input; OVERFLOW can leave partial output. The prepared object is unchanged and can be reused for many responses. */
crpx_status crpx_gaussian_predict (const crpx_gaussian_prediction *prediction, const double *response,
                                   const double *observed_means, const double *target_means, double *means,
                                   double *variances);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_gaussian_regression (const crpx_covariance *covariance, const double *design, size_t predictors,
                                      const double *response, bool reml, crpx_regression_workspace *workspace,
                                      crpx_regression_result **out);
crpx_status crpx_logistic_mixed_fit (const crpx_covariance *random_covariance, const double *design, size_t predictors,
                                     const uint8_t *response, double tolerance, size_t max_iterations,
                                     crpx_regression_workspace *workspace, crpx_logistic_result **out);

#ifdef __cplusplus
}
#endif
#endif
