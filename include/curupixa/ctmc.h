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
typedef struct crpx_ctmc crpx_ctmc;

/* Row-major n*n endpoint counts at one lag. Normalise each row after adding pseudocount
   to every cell. Zero gives the multinomial ML estimate. Each row needs positive support.
   Counts can be fractional. Supply a separate output or overwrite counts in place.
   On failure the output can contain a prefix of normalised rows. */
crpx_status crpx_transition_estimate (size_t n, const double *counts, double pseudocount, double *transition);

/* ML generator from fully observed paths. jumps[i*n+j] counts actual changes, diagonal zero.
   dwell[i] is positive time in state i. NULL stationary fits unrestricted rates. Otherwise
   fix the stationary distribution (n positive weights) and impose detailed balance.
   Both estimators take O(n*n) time, O(1) scratch, n=1..512. Supply a separate n*n generator.
   Use the output only on success. This retains the input time unit. */
crpx_status crpx_ctmc_estimate_generator (size_t n, const double *jumps, const double *dwell, const double *stationary,
                                          double *generator);

/*! Copy a row-major states-by-states generator Q with 1..CRPX_CTMC_MAX_STATES states. Entries
   must be finite. Off-diagonals are nonnegative rates, each diagonal the negative row exit rate
   within 1e-12 times the row's absolute sum. The copy recomputes the diagonal. Absorbing states
   are allowed. Preparation takes O(states^2) work and storage. Share the result read-only.
   Excess states return OUT_OF_RANGE, invalid rates INVALID_ARGUMENT and an unrepresentable
   embedded chain NUMERIC. On failure *out is NULL. */
crpx_status crpx_ctmc_new (size_t states, const double *generator, crpx_ctmc **out);
void crpx_ctmc_free (crpx_ctmc *model);                     /**< Release after all readers finish. Accepts NULL. */
size_t crpx_ctmc_states (const crpx_ctmc *model);           /**< Number of states or zero for NULL. */
size_t crpx_ctmc_nonzeros (const crpx_ctmc *model);         /**< Positive off-diagonal entries, zero for NULL. */
const double *crpx_ctmc_generator (const crpx_ctmc *model); /**< Borrowed Q, valid until free, NULL for NULL. */

/*! Compute Q times a signed vector. Both arrays hold states doubles and may overlap.
   O(states + positive rates) work and O(states) stack scratch. Nonfinite input
   or overflow leaves output untouched. */
crpx_status crpx_ctmc_generator_apply (const crpx_ctmc *model, const double *in, double *out);

/*! Compute a row-stochastic matrix P. exponential=false gives exp(t Q) at fixed time t.
   exponential=true integrates over an exponential waiting time of mean t, giving (I-t Q)^-1.
   Both use the identity at zero. Supply finite nonnegative t and capacity >= states^2 doubles.
   Dense work is cubic per matrix product with quadratic scratch. An unrepresentable time-rate
   product returns OVERFLOW. Use output only on success. */
crpx_status crpx_ctmc_transition (const crpx_ctmc *model, double parameter, bool exponential, double *out,
                                  size_t capacity);

/*! Average exp(t Q) for a gamma duration with finite mean >= 0 and finite shape > 0.
   Scale = mean/shape. Zero mean gives the identity and shape one an exponential duration.
   Supply capacity >= states^2 doubles for the row-major result. Use output only on success.
   Integer powers and negative-binomial uniformisation require O(states^2) scratch
   and at most cubic work per matrix product. Unrepresentable time-rate products or
   scales required for broad gamma laws return OVERFLOW. */
crpx_status crpx_ctmc_transition_gamma (const crpx_ctmc *model, double mean, double shape, double *out,
                                        size_t capacity);

/*! Evaluate P times the vector in, or P^T times in when transpose=true, with the same time conventions. Input and output
   each hold states doubles and may coincide. Finite signed vectors are accepted. Ordinary fixed
   times use O(states + positive rates) work per Poisson term and O(states) scratch. Tridiagonal
   resolvents take linear work and space. Very long intervals and other resolvents may construct
   a dense matrix. The output vector remains unchanged on error. */
crpx_status crpx_ctmc_apply (const crpx_ctmc *model, double parameter, bool exponential, bool transpose,
                             const double *in, double *out);
/*! Fixed time only. Return log(exp(t Q) x) componentwise from log(x), or use
   the transposed transition with transpose=true. Supply two arrays of states
   doubles, possibly overlapping. Finite natural logarithms and -INFINITY (zero)
   are valid. This slower log-sum-exp series preserves extremely rare events.
   For finite nonnegative t, t times the maximum exit rate must be <= 2048
   (OUT_OF_RANGE above that, OVERFLOW for unrepresentable products). Up to 32
   intervals, each O((states + 256)*(states + positive rates)) worst-case work.
   O(states) stack scratch. Output remains unchanged on error. */
crpx_status crpx_ctmc_apply_log (const crpx_ctmc *model, double parameter, bool transpose, const double *log_input,
                                 double *log_out);
/*! Opt-in fixed-time approximation for t times the maximal exit rate <= 64, otherwise OUT_OF_RANGE.
   Supply DBL_EPSILON <= tolerance < 1. On success *tail_bound <= tolerance bounds omitted Poisson mass
   in exact arithmetic. Multiply by the input infinity norm for a bound in infinity norm (one-norm
   for both norms when transposed). Relative accuracy of rare events can be poor. Supply a separate
   tail_bound slot. No rescaling of the retained mass. */
crpx_status crpx_ctmc_apply_truncated (const crpx_ctmc *model, double parameter, bool transpose, const double *in,
                                       double tolerance, double *out, double *tail_bound);
#ifdef __cplusplus
}
#endif
#endif
