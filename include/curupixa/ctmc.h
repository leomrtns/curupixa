/* SPDX-License-Identifier: MIT */
/*! \file ctmc.h
   \brief Finite continuous-time Markov chains. Include <curupixa/core.h> and link curupixa::core. */
#ifndef CURUPIXA_CTMC_H
#define CURUPIXA_CTMC_H
#include "status.h"
#include <stdbool.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#define CRPX_CTMC_MAX_STATES 512u
/* A prepared chain owns a copy of the instantaneous rate matrix Q. */
typedef struct crpx_ctmc crpx_markov;
typedef crpx_markov crpx_ctmc; /* Original spelling. */

/*! Fit transition probabilities P at one observation interval. pair_counts[i*states+j]
   counts paired endpoints i and j, including unchanged pairs. Fractional weights are allowed.
   Add pseudocount >= 0 to each cell and normalise each row. Zero gives the maximum
   likelihood estimate. Each row needs positive support after smoothing. The row-major
   output may overwrite pair_counts. On failure some rows may already have been written.
   Both fits allow 1..512 states and take O(states^2) time and constant scratch space. */
crpx_status crpx_markov_fit_probabilities_from_pair_counts (size_t states, const double *pair_counts,
                                                            double pseudocount, double *probabilities);

/*! Fit the instantaneous rate matrix Q by maximum likelihood from observed paths.
   jump_counts[i*states+j] counts changes from i to j, with zero diagonal. dwell_times[i]
   gives total time in i and must be positive. Rates use the reciprocal of that time unit.
   Pass NULL for unrestricted rates, or positive stationary_weights to impose detailed balance.
   Supply a separate row-major output of states^2 doubles. Use it only on success. */
crpx_status crpx_markov_fit_rates_from_jump_counts_and_times (size_t states, const double *jump_counts,
                                                              const double *dwell_times,
                                                              const double *stationary_weights, double *rate_matrix);

/*! Copy a row-major states-by-states rate matrix Q (also called the generator) with 1..CRPX_CTMC_MAX_STATES states. Entries
   must be finite. Off-diagonals are nonnegative rates, each diagonal the negative row exit rate
   within 1e-12 times the row's absolute sum. The copy recomputes the diagonal. Absorbing states
   are allowed. Preparation takes O(states^2) work and storage. Share the result read-only.
   Excess states return OUT_OF_RANGE, invalid rates INVALID_ARGUMENT and an unrepresentable
   embedded chain NUMERIC. On failure *out is NULL. */
crpx_status crpx_markov_new (size_t states, const double *rate_matrix, crpx_markov **out);
void crpx_markov_free (crpx_markov *model);                     /**< Release after all readers finish. Accepts NULL. */
size_t crpx_markov_state_count (const crpx_markov *model);           /**< Number of states or zero for NULL. */
size_t crpx_markov_positive_rate_count (const crpx_markov *model); /**< Positive off-diagonal entries, zero for NULL. */
const double *
crpx_markov_get_rate_matrix (const crpx_markov *model); /**< Borrow Q until the chain is freed. NULL for NULL. */

/*! Compute Q times a signed vector. Both arrays hold states doubles and may overlap.
   O(states + positive rates) work and O(states) stack scratch. Nonfinite input
   or overflow leaves output untouched. */
crpx_status crpx_markov_apply_rate_matrix (const crpx_markov *model, const double *in, double *out);

/*! Compute a row-stochastic matrix P. exponential=false gives exp(t Q) at fixed time t.
   exponential=true integrates over an exponential waiting time of mean t, giving (I-t Q)^-1.
   Both use the identity at zero. Supply finite nonnegative t and capacity >= states^2 doubles.
   Dense work is cubic per matrix product with quadratic scratch. An unrepresentable time-rate
   product returns OVERFLOW. Use output only on success. */
crpx_status crpx_markov_compute_transition_matrix (const crpx_markov *model, double parameter, bool exponential,
                                                   double *out, size_t capacity);

/*! Average exp(t Q) for a gamma duration with finite mean >= 0 and finite shape > 0.
   Scale = mean/shape. Zero mean gives the identity and shape one an exponential duration.
   Supply capacity >= states^2 doubles for the row-major result. Use output only on success.
   Integer powers and negative-binomial uniformisation require O(states^2) scratch
   and at most cubic work per matrix product. Unrepresentable time-rate products or
   scales required for broad gamma laws return OVERFLOW. */
crpx_status crpx_markov_compute_transition_matrix_gamma (const crpx_markov *model, double mean, double shape,
                                                         double *out, size_t capacity);

/*! Evaluate P times the vector in, or P^T times in when transpose=true, with the same time conventions. Input and output
   each hold states doubles and may coincide. Finite signed vectors are accepted. Ordinary fixed
   times use O(states + positive rates) work per Poisson term and O(states) scratch. Tridiagonal
   resolvents take linear work and space. Very long intervals and other resolvents may construct
   a dense matrix. The output vector remains unchanged on error. */
crpx_status crpx_markov_apply_transition (const crpx_markov *model, double parameter, bool exponential, bool transpose,
                                          const double *in, double *out);
/*! Fixed time only. Return log(exp(t Q) x) componentwise from log(x), or use
   the transposed transition with transpose=true. Supply two arrays of states
   doubles, possibly overlapping. Finite natural logarithms and -INFINITY (zero)
   are valid. This slower log-sum-exp series preserves extremely rare events.
   For finite nonnegative t, t times the maximum exit rate must be <= 2048
   (OUT_OF_RANGE above that, OVERFLOW for unrepresentable products). Up to 32
   intervals, each O((states + 256)*(states + positive rates)) worst-case work.
   O(states) stack scratch. Output remains unchanged on error. */
crpx_status crpx_markov_apply_transition_log (const crpx_markov *model, double parameter, bool transpose,
                                              const double *log_input, double *log_out);
/*! Opt-in fixed-time approximation for t times the maximal exit rate <= 64, otherwise OUT_OF_RANGE.
   Supply DBL_EPSILON <= tolerance < 1. On success *tail_bound <= tolerance bounds omitted Poisson probability
   in exact arithmetic. Multiply by the input infinity norm for a bound in infinity norm (one-norm
   for both norms when transposed). Relative accuracy of rare events can be poor. Supply a separate
   tail_bound slot. Retain the original Poisson weights. */
crpx_status crpx_markov_apply_transition_truncated (const crpx_markov *model, double parameter, bool transpose,
                                                    const double *in, double tolerance, double *out,
                                                    double *tail_bound);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_transition_estimate (size_t states, const double *pair_counts, double pseudocount,
                                      double *probabilities);
crpx_status crpx_ctmc_estimate_generator (size_t states, const double *jump_counts, const double *dwell_times,
                                          const double *stationary_weights, double *rate_matrix);
crpx_status crpx_ctmc_new (size_t states, const double *rate_matrix, crpx_ctmc **out);
void crpx_ctmc_free (crpx_ctmc *model);
size_t crpx_ctmc_states (const crpx_ctmc *model);
size_t crpx_ctmc_nonzeros (const crpx_ctmc *model);
const double *crpx_ctmc_generator (const crpx_ctmc *model);
crpx_status crpx_ctmc_generator_apply (const crpx_ctmc *model, const double *in, double *out);
crpx_status crpx_ctmc_transition (const crpx_ctmc *model, double parameter, bool exponential, double *out,
                                  size_t capacity);
crpx_status crpx_ctmc_transition_gamma (const crpx_ctmc *model, double mean, double shape, double *out,
                                        size_t capacity);
crpx_status crpx_ctmc_apply (const crpx_ctmc *model, double parameter, bool exponential, bool transpose,
                             const double *in, double *out);
crpx_status crpx_ctmc_apply_log (const crpx_ctmc *model, double parameter, bool transpose, const double *log_input,
                                 double *log_out);
crpx_status crpx_ctmc_apply_truncated (const crpx_ctmc *model, double parameter, bool transpose, const double *in,
                                       double tolerance, double *out, double *tail_bound);

#ifdef __cplusplus
}
#endif
#endif
