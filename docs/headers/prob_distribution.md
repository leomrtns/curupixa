# `<curupixa/prob_distribution.h>`
Evaluate probability distributions and draw variates with an explicit random stream.

Include `<curupixa/prob_distribution.h>` and link `curupixa::core`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/prob_distribution.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [foundation](../foundation.md), [probability numerics](../probability-numerics.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`random_stream.h`](random_stream.md) | Included automatically. |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_dchisq()`](#crpx_dchisq), [`crpx_dexp()`](#crpx_dexp), [`crpx_dexp_dt()`](#crpx_dexp_dt), [`crpx_dgamma()`](#crpx_dgamma), [`crpx_discrete_gamma()`](#crpx_discrete_gamma), [`crpx_discrete_sampler_free()`](#crpx_discrete_sampler_free), [`crpx_discrete_sampler_new()`](#crpx_discrete_sampler_new), [`crpx_discrete_sampler_pdf()`](#crpx_discrete_sampler_pdf), [`crpx_discrete_sampler_sample()`](#crpx_discrete_sampler_sample), [`crpx_discrete_sampler_size()`](#crpx_discrete_sampler_size), [`crpx_dlnorm()`](#crpx_dlnorm), [`crpx_dlogis()`](#crpx_dlogis), [`crpx_dnorm()`](#crpx_dnorm), [`crpx_dpois()`](#crpx_dpois), [`crpx_dweibull()`](#crpx_dweibull), [`crpx_expm1()`](#crpx_expm1), [`crpx_gammafn()`](#crpx_gammafn), [`crpx_lgammafn()`](#crpx_lgammafn), [`crpx_log1p()`](#crpx_log1p), [`crpx_log1pmx()`](#crpx_log1pmx), [`crpx_logspace_add()`](#crpx_logspace_add), [`crpx_logspace_sub()`](#crpx_logspace_sub), [`crpx_pchisq()`](#crpx_pchisq), [`crpx_pexp()`](#crpx_pexp), [`crpx_pexp_dt()`](#crpx_pexp_dt), [`crpx_pgamma()`](#crpx_pgamma), [`crpx_pgamma_tail()`](#crpx_pgamma_tail), [`crpx_plnorm()`](#crpx_plnorm), [`crpx_plogis()`](#crpx_plogis), [`crpx_pnorm()`](#crpx_pnorm), [`crpx_pnorm_tail()`](#crpx_pnorm_tail), [`crpx_ppois()`](#crpx_ppois), [`crpx_pweibull()`](#crpx_pweibull), [`crpx_qchisq()`](#crpx_qchisq), [`crpx_qexp()`](#crpx_qexp), [`crpx_qexp_dt()`](#crpx_qexp_dt), [`crpx_qgamma()`](#crpx_qgamma), [`crpx_qlnorm()`](#crpx_qlnorm), [`crpx_qlogis()`](#crpx_qlogis), [`crpx_qnorm()`](#crpx_qnorm), [`crpx_qpois()`](#crpx_qpois), [`crpx_qweibull()`](#crpx_qweibull), [`crpx_rng_gamma()`](#crpx_rng_gamma), [`crpx_rng_lnorm()`](#crpx_rng_lnorm), [`crpx_rng_norm()`](#crpx_rng_norm), [`crpx_rng_pois()`](#crpx_rng_pois).
### crpx_dchisq
```c
double crpx_dchisq (double x, double degrees_freedom, bool log_p);
```
### crpx_dexp
Additional families follow the same d/p/q and log_p conventions. Exponential uses rate; Weibull uses shape and scale; logistic uses location and scale.

```c
double crpx_dexp (double x, double rate, bool log_p);
```
### crpx_dexp_dt
Discrete exponential support is the integers 0..maximum.

```c
double crpx_dexp_dt (double x, double lambda, double maximum, bool log_p);
```
### crpx_dgamma
Distribution and sampling functions return NAN for invalid parameters or failure and report through the calling thread's status handler. They never terminate or share mutable caches. Support boundaries (including legitimate infinities) are not errors. CDFs use the lower tail. log_p means log output for density/CDF functions and log input for quantile functions. Gamma uses shape alpha and RATE beta, so E[X] = alpha/beta.

```c
double crpx_dgamma (double x, double alpha, double beta, bool log_p);
```
### crpx_discrete_gamma
Equal-probability categories represented by their conditional means.

```c
crpx_status crpx_discrete_gamma (double alpha, double beta, double *rates, size_t count);
```
### crpx_discrete_sampler_free
```c
void crpx_discrete_sampler_free (crpx_discrete_sampler_t sampler);
```
### crpx_discrete_sampler_new
Finite non-negative weights are normalised; at least one must be positive. Independent samplers own their arrays. Concurrent reads with separate streams are safe. Construction takes O(n); each sample takes O(1).

```c
crpx_status crpx_discrete_sampler_new (const double *weights, size_t size, crpx_discrete_sampler_t *out);
```
### crpx_discrete_sampler_pdf
```c
crpx_status crpx_discrete_sampler_pdf (const struct crpx_discrete_sampler_struct *sampler, size_t index, double *out);
```
### crpx_discrete_sampler_sample
```c
crpx_status crpx_discrete_sampler_sample (const struct crpx_discrete_sampler_struct *sampler, crpx_rng_stream *stream,
                                          size_t *out);
```
### crpx_discrete_sampler_size
```c
size_t crpx_discrete_sampler_size (const struct crpx_discrete_sampler_struct *sampler);
```
### crpx_dlnorm
```c
double crpx_dlnorm (double x, double meanlog, double sdlog, bool log_p);
```
### crpx_dlogis
```c
double crpx_dlogis (double x, double location, double scale, bool log_p);
```
### crpx_dnorm
```c
double crpx_dnorm (double x, double mu, double sigma, bool log_p);
```
### crpx_dpois
```c
double crpx_dpois (double x, double lambda, bool log_p);
```
### crpx_dweibull
```c
double crpx_dweibull (double x, double shape, double scale, bool log_p);
```
### crpx_expm1
```c
double crpx_expm1 (double x);
```
### crpx_gammafn
```c
double crpx_gammafn (double x);
```
### crpx_lgammafn
\brief Evaluate log(abs(Gamma(x))) using portable C maths and a local sign. x may be any double. Optional sign receives +1/-1 for finite non-pole arguments. Poles return +infinity with sign +1, except negative zero has sign -1; either infinity returns +infinity and NaN returns NaN, with sign +1. The implementation uses tgamma on a bounded positive interval, recurrence, reflection and a Stirling expansion. It requires neither POSIX lgamma_r nor the process-global signgam used by some lgamma implementations.

```c
double crpx_lgammafn (double x, int *sign);
```
### crpx_log1p
```c
double crpx_log1p (double x);
```
### crpx_log1pmx
```c
double crpx_log1pmx (double x);
```
### crpx_logspace_add
```c
double crpx_logspace_add (double log_x, double log_y);
```
### crpx_logspace_sub
```c
double crpx_logspace_sub (double log_x, double log_y);
```
### crpx_pchisq
```c
double crpx_pchisq (double x, double degrees_freedom, bool log_p);
```
### crpx_pexp
```c
double crpx_pexp (double x, double rate, bool log_p);
```
### crpx_pexp_dt
```c
double crpx_pexp_dt (double x, double lambda, double maximum, bool log_p);
```
### crpx_pgamma
```c
double crpx_pgamma (double x, double alpha, double beta, bool log_p);
```
### crpx_pgamma_tail
```c
double crpx_pgamma_tail (double x, double alpha, double beta, bool upper, bool log_p);
```
### crpx_plnorm
```c
double crpx_plnorm (double x, double meanlog, double sdlog, bool log_p);
```
### crpx_plogis
```c
double crpx_plogis (double x, double location, double scale, bool log_p);
```
### crpx_pnorm
```c
double crpx_pnorm (double x, double mu, double sigma, bool log_p);
```
### crpx_pnorm_tail
Direct tails: upper=true evaluates P(X>x), false evaluates P(X<=x). Use these for small upper-tail probabilities instead of subtracting from one.

```c
double crpx_pnorm_tail (double x, double mu, double sigma, bool upper, bool log_p);
```
### crpx_ppois
```c
double crpx_ppois (double x, double lambda, bool log_p);
```
### crpx_pweibull
```c
double crpx_pweibull (double x, double shape, double scale, bool log_p);
```
### crpx_qchisq
```c
double crpx_qchisq (double p, double degrees_freedom, bool log_p);
```
### crpx_qexp
```c
double crpx_qexp (double p, double rate, bool log_p);
```
### crpx_qexp_dt
```c
double crpx_qexp_dt (double p, double lambda, double maximum, bool log_p);
```
### crpx_qgamma
```c
double crpx_qgamma (double p, double alpha, double beta, bool log_p);
```
### crpx_qlnorm
```c
double crpx_qlnorm (double p, double meanlog, double sdlog, bool log_p);
```
### crpx_qlogis
```c
double crpx_qlogis (double p, double location, double scale, bool log_p);
```
### crpx_qnorm
```c
double crpx_qnorm (double p, double mu, double sigma, bool log_p);
```
### crpx_qpois
Quantiles and sampling restrict lambda to <= 2^52 so integer search progresses.

```c
double crpx_qpois (double p, double lambda, bool log_p);
```
### crpx_qweibull
```c
double crpx_qweibull (double p, double shape, double scale, bool log_p);
```
### crpx_rng_gamma
```c
double crpx_rng_gamma (crpx_rng_stream *stream, double alpha, double beta);
```
### crpx_rng_lnorm
```c
double crpx_rng_lnorm (crpx_rng_stream *stream, double meanlog, double sdlog);
```
### crpx_rng_norm
Streams belong to one worker at a time. Sampling never accesses a global RNG.

```c
double crpx_rng_norm (crpx_rng_stream *stream, double mu, double sigma);
```
### crpx_rng_pois
```c
double crpx_rng_pois (crpx_rng_stream *stream, double lambda);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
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
   separate streams are safe. Construction takes O(n); each sample takes O(1). */
crpx_status crpx_discrete_sampler_new (const double *weights, size_t size, crpx_discrete_sampler_t *out);
void crpx_discrete_sampler_free (crpx_discrete_sampler_t sampler);
size_t crpx_discrete_sampler_size (const struct crpx_discrete_sampler_struct *sampler);
crpx_status crpx_discrete_sampler_sample (const struct crpx_discrete_sampler_struct *sampler, crpx_rng_stream *stream,
                                          size_t *out);
crpx_status crpx_discrete_sampler_pdf (const struct crpx_discrete_sampler_struct *sampler, size_t index, double *out);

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
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
