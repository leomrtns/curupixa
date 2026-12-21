# `<curupixa/substitution_model.h>`
Construct finite-state substitution models used by likelihood and ancestral reconstruction.

Include `<curupixa/substitution_model.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_substitution_model_apply()`](#crpx_substitution_model_apply), [`crpx_substitution_model_binary_pair()`](#crpx_substitution_model_binary_pair), [`crpx_substitution_model_f81()`](#crpx_substitution_model_f81), [`crpx_substitution_model_free()`](#crpx_substitution_model_free), [`crpx_substitution_model_frequencies()`](#crpx_substitution_model_frequencies), [`crpx_substitution_model_generator()`](#crpx_substitution_model_generator), [`crpx_substitution_model_gtr()`](#crpx_substitution_model_gtr), [`crpx_substitution_model_hky()`](#crpx_substitution_model_hky), [`crpx_substitution_model_is_reversible()`](#crpx_substitution_model_is_reversible), [`crpx_substitution_model_poisson()`](#crpx_substitution_model_poisson), [`crpx_substitution_model_rates4()`](#crpx_substitution_model_rates4), [`crpx_substitution_model_states()`](#crpx_substitution_model_states), [`crpx_substitution_model_transition()`](#crpx_substitution_model_transition).
### crpx_substitution_model_apply
Apply P to a nonnegative finite child vector. Input/output must not overlap. Equal-rates/F81 use O(states) work and do not allocate a dense matrix. HKY uses a four-state analytic matrix.

```c
crpx_status crpx_substitution_model_apply (const crpx_substitution_model *model, double parameter,
                                           crpx_branch_mode mode, const double *child, double *parent, size_t capacity);
```
### crpx_substitution_model_binary_pair
Joint states 00,01,10,11; only one trait changes in an infinitesimal event. rates order: 00->01,00->10,01->00,01->11,10->00,10->11,11->01,11->10. Equal paired rates encode independence; unconstrained rates encode dependence. Evaluate both through ordinary likelihood/ASR; model fitting is separate.

```c
crpx_status crpx_substitution_model_binary_pair (const double rates[8], const double root_weights[4],
                                                 crpx_substitution_model **out);
```
### crpx_substitution_model_f81
```c
crpx_status crpx_substitution_model_f81 (size_t states, const double *frequencies, crpx_substitution_model **out);
```
### crpx_substitution_model_free
```c
void crpx_substitution_model_free (crpx_substitution_model *model);
```
### crpx_substitution_model_frequencies
```c
const double *crpx_substitution_model_frequencies (const crpx_substitution_model *model);
```
### crpx_substitution_model_generator
Generator Q for inspection/testing; row-major, negative diagonal.

```c
crpx_status crpx_substitution_model_generator (const crpx_substitution_model *model, double *matrix, size_t capacity);
```
### crpx_substitution_model_gtr
GTR, exchangeabilities ordered AC,AG,AT,CG,CT,GT. Positive weights and frequencies are normalised; stationary mean exit rate is one.

```c
crpx_status crpx_substitution_model_gtr (const double frequencies[4], const double exchangeabilities[6],
                                         crpx_substitution_model **out);
```
### crpx_substitution_model_hky
```c
crpx_status crpx_substitution_model_hky (const double frequencies[4], double kappa, crpx_substitution_model **out);
```
### crpx_substitution_model_is_reversible
True when the supplied root frequencies satisfy detailed balance with Q. This is the pulley-principle condition for root-independent marginal likelihood (Felsenstein, 1981). Numerical tolerance is 64*DBL_EPSILON.

```c
bool crpx_substitution_model_is_reversible (const crpx_substitution_model *model);
```
### crpx_substitution_model_poisson
Poisson/F81/HKY are immutable reversible models. Lengths are expected substitutions per site: stationary mean exit rate is one (the one- state model is constant). Frequencies are positive finite weights, normalised on construction. Poisson/equal-rates supports any positive state count; binary is states=2. HKY uses A,C,G,T order, and positive transition/transversion multiplier kappa. No eigensystem, matrix exponential or mutable global cache is used.

```c
crpx_status crpx_substitution_model_poisson (size_t states, crpx_substitution_model **out);
```
### crpx_substitution_model_rates4
General four-state generator, including nonreversible processes. Q is row-major, off-diagonals>=0 and rows sum to zero. Root weights are positive and normalised; they need not be stationary. Rates are preserved (not rescaled to mean one). Fixed transitions use uniformisation with scaling/squaring; exponential-edge integration uses (I-mean*Q)^-1. Existing Poisson/F81/HKY paths are unchanged.

```c
crpx_status crpx_substitution_model_rates4 (const double generator[16], const double root_weights[4],
                                            crpx_substitution_model **out);
```
### crpx_substitution_model_states
```c
size_t crpx_substitution_model_states (const crpx_substitution_model *model);
```
### crpx_substitution_model_transition
Row-major P[parent_state][child_state]. parameter is a fixed length or the mean of an independent exponential prior; zero is the identity in both modes. In exponential mode this averages a transition for one site, not a complete alignment with one shared random edge length. Output is committed on success.

```c
crpx_status crpx_substitution_model_transition (const crpx_substitution_model *model, double parameter,
                                                crpx_branch_mode mode, double *matrix, size_t capacity);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_SUBSTITUTION_MODEL_H
#define CURUPIXA_SUBSTITUTION_MODEL_H
#include <stddef.h>
#include <stdbool.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_substitution_model crpx_substitution_model;
typedef enum { CRPX_BRANCH_FIXED, CRPX_BRANCH_SITEWISE_EXPONENTIAL } crpx_branch_mode;
/* Poisson/F81/HKY are immutable reversible models. Lengths are expected substitutions per site: stationary mean exit rate is one (the one-
   state model is constant). Frequencies are positive finite weights, normalised on construction. Poisson/equal-rates supports any positive
   state count; binary is states=2. HKY uses A,C,G,T order, and positive transition/transversion multiplier kappa. No eigensystem, matrix
   exponential or mutable global cache is used. */
crpx_status crpx_substitution_model_poisson (size_t states, crpx_substitution_model **out);
crpx_status crpx_substitution_model_f81 (size_t states, const double *frequencies, crpx_substitution_model **out);
crpx_status crpx_substitution_model_hky (const double frequencies[4], double kappa, crpx_substitution_model **out);
/* General four-state generator, including nonreversible processes. Q is row-major, off-diagonals>=0 and rows sum to zero. Root weights are
   positive and normalised; they need not be stationary. Rates are preserved (not rescaled to mean one). Fixed transitions use
   uniformisation with scaling/squaring; exponential-edge integration uses (I-mean*Q)^-1. Existing Poisson/F81/HKY paths are unchanged. */
crpx_status crpx_substitution_model_rates4 (const double generator[16], const double root_weights[4],
                                            crpx_substitution_model **out);
/* Joint states 00,01,10,11; only one trait changes in an infinitesimal event. rates order:
   00->01,00->10,01->00,01->11,10->00,10->11,11->01,11->10. Equal paired rates encode independence; unconstrained rates encode dependence.
   Evaluate both through ordinary likelihood/ASR; model fitting is separate. */
crpx_status crpx_substitution_model_binary_pair (const double rates[8], const double root_weights[4],
                                                 crpx_substitution_model **out);
/* GTR, exchangeabilities ordered AC,AG,AT,CG,CT,GT. Positive weights and frequencies are normalised; stationary mean exit rate is one. */
crpx_status crpx_substitution_model_gtr (const double frequencies[4], const double exchangeabilities[6],
                                         crpx_substitution_model **out);
void crpx_substitution_model_free (crpx_substitution_model *model);
size_t crpx_substitution_model_states (const crpx_substitution_model *model);
/* True when the supplied root frequencies satisfy detailed balance with Q. This is the pulley-principle condition for root-independent
   marginal likelihood (Felsenstein, 1981). Numerical tolerance is 64*DBL_EPSILON. */
bool crpx_substitution_model_is_reversible (const crpx_substitution_model *model);
const double *crpx_substitution_model_frequencies (const crpx_substitution_model *model);
/* Row-major P[parent_state][child_state]. parameter is a fixed length or the mean of an independent exponential prior; zero is the identity
   in both modes. In exponential mode this averages a transition for one site, not a complete alignment with one shared random edge length.
   Output is committed on success. */
crpx_status crpx_substitution_model_transition (const crpx_substitution_model *model, double parameter,
                                                crpx_branch_mode mode, double *matrix, size_t capacity);
/* Apply P to a nonnegative finite child vector. Input/output must not overlap. Equal-rates/F81 use O(states) work and do not allocate a
   dense matrix. HKY uses a four-state analytic matrix. */
crpx_status crpx_substitution_model_apply (const crpx_substitution_model *model, double parameter,
                                           crpx_branch_mode mode, const double *child, double *parent, size_t capacity);
/* Generator Q for inspection/testing; row-major, negative diagonal. */
crpx_status crpx_substitution_model_generator (const crpx_substitution_model *model, double *matrix, size_t capacity);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
