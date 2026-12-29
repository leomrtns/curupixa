/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file regression.h
    \brief Fixed and mixed regression on row-major tables. Link curupixa::core.
    Inputs are borrowed for each call. Plans copy their inputs and can be shared by workers.
    Fits allocate private scratch and return independent owned results. Free functions accept NULL.
    On error constructors and fits return a diagnostic status and leave *out NULL. See docs/regression.md
    for likelihood conventions, integration, complexity and worked examples. */
#ifndef CURUPIXA_REGRESSION_H
#define CURUPIXA_REGRESSION_H
#include "gaussian.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_GLM_GAUSSIAN,          /**< Identity link, fitted common variance. */
  CRPX_GLM_BINOMIAL,          /**< Logit link, counts of successes. Bernoulli when trials=NULL. */
  CRPX_GLM_POISSON,           /**< Log link for counts. */
  CRPX_GLM_NEGATIVE_BINOMIAL, /**< Log link, variance mu + mu^2/shape. */
  CRPX_GLM_GAMMA              /**< Log link for positive measurements, variance mu^2/shape. */
} crpx_glm_family;

typedef struct {
  size_t observations, predictors; /**< n >= p > 0. Mixed fits require n > p. */
  const double *design, *response; /**< n*p, including any intercept, and n finite responses. */
  const double *weights; /**< Optional n positive frequency weights. Gaussian mixed models use relative precisions. */
  const double *offset;  /**< Optional n known additions to the linear predictor. */
  const double *trials;  /**< Optional n positive integers for binomial only. */
} crpx_regression_data;

typedef struct {
  crpx_glm_family family;
  double shape;        /**< Fixed positive NB size or Gamma shape. */
  const double *ridge; /**< Optional p non-negative quadratic penalties, including any intercept. */
  bool firth;          /**< Binomial Jeffreys penalty for separation. Incompatible with ridge. */
  double tolerance;
  size_t max_iterations;
} crpx_glm_options;

typedef struct {
  size_t observations, predictors, iterations;
  double *coefficients, *fitted; /**< p estimates and n means (probabilities for binomial). */
  double log_likelihood; /**< Full unpenalised log likelihood, +infinity at a perfect Gaussian fit. */
  double objective; /**< Penalised objective. Gaussian fits start from -RSS/2. */
  double variance; /**< Gaussian ML residual variance, zero for other families. */
} crpx_glm_result;

/* Initialise with shape=1, no penalties, tolerance 1e-8 and 100 iterations. */
void crpx_glm_options_init (crpx_glm_options *options, crpx_glm_family family);
/* IRLS with Householder QR and step halving, O(n p^2 + p^3) per step. Rank deficiency and
   failure to converge return errors. Firth (1993), doi:10.1093/biomet/80.1.27. */
crpx_status crpx_glm_fit (const crpx_regression_data *data, const crpx_glm_options *options, crpx_glm_result **out);
void crpx_glm_result_free (crpx_glm_result *result);
/* Unpenalised log likelihood at supplied coefficients. Gaussian variance must be positive.
   Other families ignore variance. No fitting or testing. */
crpx_status crpx_glm_log_likelihood (const crpx_regression_data *data, crpx_glm_family family, double shape,
                                     const double *coefficients, double variance, double *out);
/* Write n conditional means to caller storage. Supply optional n offsets and/or n latent effects.
   Output cannot alias inputs and may be partially written on arithmetic failure. */
crpx_status crpx_glm_predict (crpx_glm_family family, size_t n, size_t p, const double *design,
                              const double *coefficients, const double *offset, const double *latent, double *means);

/* One variance component. group[i] indexes one of levels coefficients. Optional loading[i]
   multiplies that coefficient (NULL means random intercept). Optional covariance describes
   dependence between levels, default identity. Separate terms are independent a priori.
   For nested designs encode the lower level by a unique parent/child pair ID. */
typedef struct {
  size_t levels;
  const size_t *group;
  const double *loading;
  const crpx_covariance *covariance;
} crpx_random_term;

/* Optional Gaussian process on an ordered forest. For each node j, parent[j]<j or SIZE_MAX.
   Effect = transition[j]*parent effect + independent innovation. A missing parent has effect zero.
   Non-negative innovation variances share one fitted multiplier squared. node[i] maps each
   observation to its node. Repeated indices and unobserved nodes are allowed. */
typedef struct {
  size_t nodes;
  const size_t *parent;
  const double *transition, *innovation;
  const size_t *node;
} crpx_random_process;

typedef struct crpx_mixed_plan crpx_mixed_plan;
/* Supply a process, one or more terms, or both. Eliminate the process (otherwise the largest
   independent grouping factor) in linear time for fixed remaining dimension q. Count remaining
   random coefficients and, for Gaussian fits, the fixed columns in q. A working solve costs
   O((n+nodes)(1+q)^2+q^3) time and O((n+nodes)(1+q)+q^2) storage. */
crpx_status crpx_mixed_plan_new (size_t observations, const crpx_random_process *process, const crpx_random_term *terms,
                                 size_t term_count, crpx_mixed_plan **out);
void crpx_mixed_plan_free (crpx_mixed_plan *plan);

typedef struct {
  crpx_glm_family family;
  double shape;                       /**< As in crpx_glm_options. */
  bool reml;                          /**< Gaussian only. Default false (ML). */
  size_t quadrature;                  /**< 1 = Laplace. 7, 15 or 31 adaptive nodes for one independent scalar term. */
  double tolerance;                   /**< Outer parameter tolerance. Default 1e-6. */
  size_t max_iterations;              /**< Outer simplex updates. Default 1000. */
  const double *initial_coefficients; /**< Optional p starting coefficients for non-Gaussian fits. */
  const double *initial_scales;       /**< Optional non-negative component scales, default 0.5. */
} crpx_mixed_options;

typedef struct {
  size_t observations, predictors, components, effects, iterations;
  double log_likelihood;                  /**< Gaussian ML/REML or approximated marginal log likelihood. */
  double variance;                        /**< Gaussian residual variance, otherwise zero. */
  double *coefficients, *fitted, *latent; /**< p fixed effects, n conditional means, n summed random contributions. */
  double *scales; /**< Process first, then terms. For Gaussian SD multipliers also multiply by sqrt(variance). */
  double *random_effects; /**< BLUPs or conditional modes. Process nodes first, then each term in level order. */
} crpx_mixed_result;

/* Initialise all controls including NULL starting values. */
void crpx_mixed_options_init (crpx_mixed_options *options, crpx_glm_family family);
/* Score one set of non-negative scales, one per component in plan order. For Gaussian responses
   pass coefficients=NULL. At these scales, estimate the coefficients and residual variance and
   return the ML or REML log likelihood. For other families supply p fixed coefficients. The
   inner solve finds the random-effect modes used to approximate the marginal log likelihood. */
crpx_status crpx_mixed_score_at_scales (const crpx_mixed_plan *plan, const crpx_regression_data *data,
                                        const crpx_mixed_options *options, const double *coefficients,
                                        const double *scales, crpx_mixed_result **out);
/* Search over scales, also varying fixed coefficients for non-Gaussian families. Nelder–Mead
   gives a local solution. Inspect zero scales and compare starts. Release either result with
   crpx_mixed_result_free(). See Bates et al. (2015), doi:10.18637/jss.v067.i01. */
crpx_status crpx_mixed_fit (const crpx_mixed_plan *plan, const crpx_regression_data *data,
                            const crpx_mixed_options *options, crpx_mixed_result **out);
void crpx_mixed_result_free (crpx_mixed_result *result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_mixed_evaluate (const crpx_mixed_plan *plan, const crpx_regression_data *data,
                                 const crpx_mixed_options *options, const double *coefficients, const double *scales,
                                 crpx_mixed_result **out);

#ifdef __cplusplus
}
#endif
#endif
