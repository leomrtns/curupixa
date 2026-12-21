# `<curupixa/empirical_statistics.h>`
Optional tail extrapolation and empirical-Bayes shrinkage for supplied numerical estimates.

Include `<curupixa/empirical_statistics.h>` and link `curupixa::core`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_statistics.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [foundation](../foundation.md), [probability numerics](../probability-numerics.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_normal_shrinkage()`](#crpx_normal_shrinkage), [`crpx_pareto_tail_fit()`](#crpx_pareto_tail_fit), [`crpx_pareto_tail_probability()`](#crpx_pareto_tail_probability), [`crpx_shrinkage_free()`](#crpx_shrinkage_free).
### crpx_normal_shrinkage
Normal observation likelihood: estimate[i] ~ N(effect[i], standard_error[i]^2). Fit mixture weights by EM over caller-supplied centred normal prior scales; scales[0]=0 is a point mass at zero and subsequent scales are strictly increasing and positive. Independent features are the working likelihood. Every standard error must be finite and >0. The result owns every array. Non-convergence returns a usable result with converged=0. No automatic hyperparameter uncertainty or dependence correction is made. Stephens (2017), doi:10.1093/biostatistics/kxw041. null_weight>=1 is the Dirichlet prior count for the point mass (1 gives unpenalised ML; 10 gives the SimPhyNI/ashr null-biased penalty). Other components have count 1. Scale-grid choice remains explicit, making analyses reproducible across applications.

```c
crpx_status crpx_normal_shrinkage (const double *estimates, const double *standard_errors, size_t count,
                                   const double *scales, size_t components, size_t maximum_iterations, double tolerance,
                                   double null_weight, crpx_shrinkage_result **out);
```
### crpx_pareto_tail_fit
Fit strictly positive excesses above an explicit threshold by probability-weighted moments. Require at least minimum>=20 excesses, including distinct values. Output commits only on success. Shape>=1 has no finite mean and is rejected. This is a fitted tail model, not a distribution-free bound or a guarantee of conservative p-values. Hosking and Wallis (1987), doi:10.2307/1269343.

```c
crpx_status crpx_pareto_tail_fit (const double *samples, size_t count, double threshold, size_t minimum,
                                  crpx_pareto_tail *out);
```
### crpx_pareto_tail_probability
Upper-tail probability for value>=threshold, including the fitted tail mass. Always return log probability as well: probability may underflow to zero. Beyond a finite fitted endpoint the model assigns zero probability (-INFINITY log probability); this is not an empirical observation.

```c
crpx_status crpx_pareto_tail_probability (const crpx_pareto_tail *fit, double value, double *probability,
                                          double *log_probability);
```
### crpx_shrinkage_free
```c
void crpx_shrinkage_free (crpx_shrinkage_result *result);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_EMPIRICAL_STATISTICS_H
#define CURUPIXA_EMPIRICAL_STATISTICS_H
#include "status.h"
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
  size_t observations, exceedances;
  double threshold, shape, scale, tail_mass;
} crpx_pareto_tail;
/* Fit strictly positive excesses above an explicit threshold by probability-weighted moments. Require at least minimum>=20 excesses,
   including distinct values. Output commits only on success. Shape>=1 has no finite mean and is rejected. This is a fitted tail model, not
   a distribution-free bound or a guarantee of conservative p-values. Hosking and Wallis (1987), doi:10.2307/1269343. */
crpx_status crpx_pareto_tail_fit (const double *samples, size_t count, double threshold, size_t minimum,
                                  crpx_pareto_tail *out);
/* Upper-tail probability for value>=threshold, including the fitted tail mass. Always return log probability as well: probability may
   underflow to zero. Beyond a finite fitted endpoint the model assigns zero probability (-INFINITY log probability); this is not an
   empirical observation. */
crpx_status crpx_pareto_tail_probability (const crpx_pareto_tail *fit, double value, double *probability,
                                          double *log_probability);

typedef struct {
  size_t count, components, iterations;
  double log_likelihood;
  double *scales, *weights, *mean, *standard_deviation, *local_false_sign_rate, *local_false_discovery_rate;
  unsigned converged;
} crpx_shrinkage_result;
/* Normal observation likelihood: estimate[i] ~ N(effect[i], standard_error[i]^2). Fit mixture weights by EM over caller-supplied centred
   normal prior scales; scales[0]=0 is a point mass at zero and subsequent scales are strictly increasing and positive. Independent features
   are the working likelihood. Every standard error must be finite and >0. The result owns every array. Non-convergence returns a usable
   result with converged=0. No automatic hyperparameter uncertainty or dependence correction is made. Stephens (2017),
   doi:10.1093/biostatistics/kxw041. null_weight>=1 is the Dirichlet prior count for the point mass (1 gives unpenalised ML; 10 gives the
   SimPhyNI/ashr null-biased penalty). Other components have count 1. Scale-grid choice remains explicit, making analyses reproducible
   across applications. */
crpx_status crpx_normal_shrinkage (const double *estimates, const double *standard_errors, size_t count,
                                   const double *scales, size_t components, size_t maximum_iterations, double tolerance,
                                   double null_weight, crpx_shrinkage_result **out);
void crpx_shrinkage_free (crpx_shrinkage_result *result);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
