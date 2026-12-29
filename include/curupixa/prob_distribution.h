/* Copyright (C) 2019-2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file prob_distribution.h
   \brief Evaluate probability distributions and draw variates with an explicit random stream. */
#ifndef CURUPIXA_PROB_DISTRIBUTION_H
#define CURUPIXA_PROB_DISTRIBUTION_H
#include <stdbool.h>
#include <stddef.h>
#include "status.h"
#include "random_stream.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Distribution and sampling functions return NAN for invalid parameters or failure and report through the calling thread's status handler.
   They never terminate or share mutable caches. Support boundaries (including legitimate infinities) are not errors. CDFs use the lower
   tail. log_p means log output for density/CDF functions and log input for quantile functions. Gamma uses shape alpha and RATE beta, so
   E[X] = alpha/beta. */
double crpx_dgamma (double x, double alpha, double beta, bool log_p);
double crpx_pgamma (double x, double alpha, double beta, bool log_p);
double crpx_qgamma (double p, double alpha, double beta, bool log_p);
double crpx_dnorm (double x, double mu, double sigma, bool log_p);
double crpx_pnorm (double x, double mu, double sigma, bool log_p);
double crpx_qnorm (double p, double mu, double sigma, bool log_p);
double crpx_dlnorm (double x, double meanlog, double sdlog, bool log_p);
double crpx_plnorm (double x, double meanlog, double sdlog, bool log_p);
double crpx_qlnorm (double p, double meanlog, double sdlog, bool log_p);
double crpx_dpois (double x, double lambda, bool log_p);
double crpx_ppois (double x, double lambda, bool log_p);
/* Quantiles and sampling restrict lambda to <= 2^52 so integer search progresses. */
double crpx_qpois (double p, double lambda, bool log_p);
/* Discrete exponential support is the integers 0..maximum. */
double crpx_dexp_dt (double x, double lambda, double maximum, bool log_p);
double crpx_pexp_dt (double x, double lambda, double maximum, bool log_p);
double crpx_qexp_dt (double p, double lambda, double maximum, bool log_p);
/* Equal-probability categories represented by their conditional means. */
crpx_status crpx_discrete_gamma (double alpha, double beta, double *rates, size_t count);

/*! \brief Evaluate log(abs(Gamma(x))) using portable C maths and a local sign.
   x may be any double. Optional sign receives +1/-1 for finite non-pole arguments. Poles return +infinity with sign +1, except negative
   zero has sign -1; either infinity returns +infinity and NaN returns NaN, with sign +1. The implementation uses tgamma on a bounded
   positive interval, recurrence, reflection and a Stirling expansion. It requires neither POSIX lgamma_r nor the process-global signgam
   used by some lgamma implementations. */
double crpx_lgammafn (double x, int *sign);
double crpx_gammafn (double x);
double crpx_log1p (double x);
double crpx_log1pmx (double x);
double crpx_expm1 (double x);
double crpx_logspace_add (double log_x, double log_y);
double crpx_logspace_sub (double log_x, double log_y);

/* Streams belong to one worker at a time. Sampling never accesses a global RNG. */
double crpx_rng_norm (crpx_rng_stream *stream, double mu, double sigma);
double crpx_rng_lnorm (crpx_rng_stream *stream, double meanlog, double sdlog);
double crpx_rng_gamma (crpx_rng_stream *stream, double alpha, double beta);
double crpx_rng_pois (crpx_rng_stream *stream, double lambda);

typedef struct crpx_discrete_sampler_struct *crpx_discrete_sampler_t;
/* Finite non-negative weights are normalised; at least one must be positive. Independent samplers own their arrays. Concurrent reads with
   separate streams are safe. Construction takes O(n) time. Each sample takes O(1) expected time. */
crpx_status crpx_discrete_sampler_new (const double *weights, size_t size, crpx_discrete_sampler_t *out);
void crpx_discrete_sampler_free (crpx_discrete_sampler_t sampler);
size_t crpx_discrete_sampler_size (const struct crpx_discrete_sampler_struct *sampler);
crpx_status crpx_discrete_sampler_sample (const struct crpx_discrete_sampler_struct *sampler, crpx_rng_stream *stream,
                                          size_t *out);
/* Read the normalised probability of a zero-based category without drawing from the stream. */
crpx_status crpx_discrete_sampler_get_probability (const struct crpx_discrete_sampler_struct *sampler, size_t index,
                                                   double *out);

/* Direct tails: upper=true evaluates P(X>x), false evaluates P(X<=x). Use these for small upper-tail probabilities instead of subtracting
   from one. */
double crpx_pnorm_tail (double x, double mu, double sigma, bool upper, bool log_p);
double crpx_pgamma_tail (double x, double alpha, double beta, bool upper, bool log_p);
/* Additional families follow the same d/p/q and log_p conventions. Exponential uses rate; Weibull uses shape and scale; logistic uses
   location and scale. */
double crpx_dexp (double x, double rate, bool log_p);
double crpx_pexp (double x, double rate, bool log_p);
double crpx_qexp (double p, double rate, bool log_p);
double crpx_dchisq (double x, double degrees_freedom, bool log_p);
double crpx_pchisq (double x, double degrees_freedom, bool log_p);
double crpx_qchisq (double p, double degrees_freedom, bool log_p);
double crpx_dweibull (double x, double shape, double scale, bool log_p);
double crpx_pweibull (double x, double shape, double scale, bool log_p);
double crpx_qweibull (double p, double shape, double scale, bool log_p);
double crpx_dlogis (double x, double location, double scale, bool log_p);
double crpx_plogis (double x, double location, double scale, bool log_p);
double crpx_qlogis (double p, double location, double scale, bool log_p);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_discrete_sampler_pdf (const struct crpx_discrete_sampler_struct *sampler, size_t index, double *out);

#ifdef __cplusplus
}
#endif
#endif
