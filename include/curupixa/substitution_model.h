/* Copyright (C) 2006-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Analytic HKY formulas follow biomcmc-recomb and guenomu, with explicit state/ownership. */
/*! \file substitution_model.h
   \brief Construct finite-state substitution models used by likelihood and ancestral reconstruction. */
#ifndef CURUPIXA_SUBSTITUTION_MODEL_H
#define CURUPIXA_SUBSTITUTION_MODEL_H
#include <stddef.h>
#include <stdbool.h>
#include "status.h"
#include "ctmc.h"
#include "length_grid.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_substitution_model crpx_substitution_model;
/* FIXED_LOG requests log-domain transitions for explicit rate matrices during likelihood
   pruning, including reconstruction. It preserves the FIXED time convention. Ordinary
   matrix/vector outputs remain probabilities in both fixed modes. A table accepts only FIXED. */
typedef enum { CRPX_BRANCH_FIXED, CRPX_BRANCH_SITEWISE_EXPONENTIAL, CRPX_BRANCH_FIXED_LOG } crpx_branch_mode;
/* Each new_* call constructs an immutable model from supplied parameters. For a
   fitted rate matrix use crpx_substitution_model_new_from_rate_matrix() with the same state order.
   Poisson/F81/HKY are reversible models. Lengths are expected substitutions per site: stationary mean exit rate is one (the one-
   state model is constant). Frequencies are positive finite weights, normalised on construction. Poisson/equal-rates supports any positive
   state count; binary is states=2. HKY uses A,C,G,T order, and positive transition/transversion multiplier kappa. No eigensystem, matrix
   exponential or mutable global cache is used. */
crpx_status crpx_substitution_model_new_poisson (size_t states, crpx_substitution_model **out);
crpx_status crpx_substitution_model_new_f81 (size_t states, const double *frequencies, crpx_substitution_model **out);
crpx_status crpx_substitution_model_new_hky (const double frequencies[4], double kappa, crpx_substitution_model **out);
/* Finite CTMC on 1..CRPX_CTMC_MAX_STATES labelled states. Q is row-major with nonnegative off-diagonals
   and zero row sums. Preserve rate units. Root weights may include zeros but need positive total.
   All constructors copy inputs, return owned immutable models and set *out=NULL on error. */
crpx_status crpx_substitution_model_new_from_rate_matrix (size_t states, const double *rate_matrix,
                                                          const double *root_weights, crpx_substitution_model **out);
/* General time-reversible model. Positive frequencies and nonnegative exchangeabilities in packed
   upper triangle order (01,02,...,12,...), at least one positive. Mean stationary rate is one. */
crpx_status crpx_substitution_model_new_from_exchangeabilities (size_t states, const double *frequencies,
                                                                const double *exchangeabilities,
                                                                crpx_substitution_model **out);
/* PAML lower triangle followed by positive stationary weights. Supply 2..512 states and agree
   on their order externally. Optional positive weights override the file frequencies. Read returns
   an owned reversible model with mean exit rate one. Write requires a reversible rate matrix with
   positive frequencies and nonzero stationary rate. The absolute rate scale is lost on reloading.
   O(states^2) time and memory. An existing file is replaced on write. */
crpx_status crpx_substitution_model_read_paml (const char *path, size_t states, const double *frequencies,
                                               crpx_substitution_model **out);
crpx_status crpx_substitution_model_write_paml (const char *path, const crpx_substitution_model *model);

/* Ordered states 0..states-1. upward[i] is i -> i+1 and downward[i] is i+1 -> i.
   Both arrays have states-1 entries. Zero rates permit irreversible transitions. */
crpx_status crpx_substitution_model_new_ordered (size_t states, const double *upward, const double *downward,
                                                 const double *root_weights, crpx_substitution_model **out);
/* Copy counts 0..states-1. Birth rate i*duplication+acquisition, death rate i*loss.
   The top state blocks further gains. The state count includes zero. Rates retain supplied units. */
crpx_status crpx_substitution_model_new_copy_number (size_t states, double duplication, double loss, double acquisition,
                                                     const double *root_weights, crpx_substitution_model **out);
/* Hidden rate classes crossed with any finite-state model. Joint ID = class*states+visible.
   The class rate matrix changes only the class, class multipliers scale visible rates. The root law is a
   product of class weights and visible root weights. The joint dimension obeys the same ceiling. */
crpx_status crpx_substitution_model_new_with_hidden_classes (const crpx_substitution_model *visible, size_t classes,
                                                             const double *class_rates, const double *multipliers,
                                                             const double *class_weights,
                                                             crpx_substitution_model **out);

/* General four-state rate matrix, including nonreversible processes. Q is row-major, off-diagonals>=0 and rows sum to zero. Root weights are
   positive and normalised; they need not be stationary. Rates are preserved (not rescaled to mean one). Fixed transitions use
   uniformisation with scaling/squaring; exponential-edge integration uses (I-mean*Q)^-1. Existing Poisson/F81/HKY paths are unchanged. */
crpx_status crpx_substitution_model_new_from_four_state_rates (const double rate_matrix[16],
                                                               const double root_weights[4],
                                                               crpx_substitution_model **out);
/* Joint states 00,01,10,11; only one trait changes in an infinitesimal event. rates order:
   00->01,00->10,01->00,01->11,10->00,10->11,11->01,11->10. Equal paired rates encode independence; unconstrained rates encode dependence.
   Evaluate both through ordinary likelihood/ASR; model fitting is separate. */
crpx_status crpx_substitution_model_new_binary_pair (const double rates[8], const double root_weights[4],
                                                     crpx_substitution_model **out);
/* GTR, exchangeabilities ordered AC,AG,AT,CG,CT,GT. Positive weights and frequencies are normalised; stationary mean exit rate is one. */
crpx_status crpx_substitution_model_new_gtr (const double frequencies[4], const double exchangeabilities[6],
                                             crpx_substitution_model **out);
/* Average exp(TQ) for a gamma duration with supplied mean >= 0 and shape > 0.
   Zero mean is the mathematical identity here. Returns an ordinary row-major
   matrix of states^2 doubles. Use a model with a rate matrix, including HKY and F81. */
crpx_status crpx_substitution_model_compute_transition_matrix_gamma (const crpx_substitution_model *model, double mean,
                                                                     double shape, double *matrix, size_t capacity);

/* Immutable, reusable transition tables. Use the returned model with the ordinary
   likelihood, reconstruction, branch override and session APIs in CRPX_BRANCH_FIXED
   mode. Each constructor copies inputs and sets *out=NULL on error. The base must
   define instantaneous rates. Release the base and result independently with
   crpx_substitution_model_free(). The table stores one K-by-K probability matrix
   per point (K <= CRPX_CTMC_MAX_STATES), shared across edges and evaluations.
   Stochastic bridges and derivatives require the original instantaneous rates. */
typedef enum { CRPX_LENGTH_EXACT, CRPX_LENGTH_NEAREST, CRPX_LENGTH_INTERPOLATE } crpx_length_lookup;
/* Points must increase strictly after mapping zero to the supplied positive proxy
   (chosen from the observed scale; CRPX_LENGTH_FLOOR is the representable fallback). Apply the same replacement to input lengths. EXACT
   requires a match. NEAREST selects the closer endpoint in length units (ties go
   down, outside lengths use the closest end). INTERPOLATE mixes adjacent matrices
   linearly and rejects extrapolation. Lookup costs O(log count). */
crpx_status crpx_substitution_model_new_length_grid (const crpx_substitution_model *base, const double *points,
                                                     size_t count, crpx_length_lookup lookup, double zero,
                                                     crpx_substitution_model **out);
/* Each length is the mean of a gamma law. Draws are independent across branches
   AND characters. Use this for edge-specific means, including means from tree lengths. */
crpx_status crpx_substitution_model_new_gamma_grid (const crpx_substitution_model *base, const double *means,
                                                    size_t count, double shape, crpx_length_lookup lookup, double zero,
                                                    crpx_substitution_model **out);
/* One common gamma law on every edge, independent per edge and character.
   The supplied mean (zero maps to CRPX_LENGTH_FLOOR) replaces tree lengths.
   As for length_mixture, no edge lengths are needed. */
crpx_status crpx_substitution_model_new_gamma_lengths (const crpx_substitution_model *base, double mean, double shape,
                                                       crpx_substitution_model **out);
/* Average a grid's matrices with count finite nonnegative weights of positive total.
   Every edge and character independently draws from this common distribution.
   No table is retained by the result beyond the single averaged matrix. */
crpx_status crpx_substitution_model_new_length_mixture (const crpx_substitution_model *grid, const double *weights,
                                                        size_t count, crpx_substitution_model **out);
/* Borrow the sorted grid until model destruction. Returns NULL and count zero for a
   common law or a model without a grid. Storage includes all owned arrays and the
   model itself, excluding allocator overhead. Returns zero bytes for a non-table. */
const double *crpx_substitution_model_grid_points (const crpx_substitution_model *model, size_t *count);
size_t crpx_substitution_model_grid_storage_size (const crpx_substitution_model *model);
/* Borrow a single row-major matrix in grid order. Index zero selects the sole
   transition for a common law. Returns NULL for invalid inputs. */
const double *crpx_substitution_model_grid_matrix (const crpx_substitution_model *model, size_t index);

void crpx_substitution_model_free (crpx_substitution_model *model);
size_t crpx_substitution_model_states (const crpx_substitution_model *model);
/* True when the supplied root frequencies satisfy detailed balance with Q (the base Q for tables). This is the pulley-principle condition for root-independent
   marginal likelihood (Felsenstein, 1981). Numerical tolerance is 64*DBL_EPSILON. */
bool crpx_substitution_model_is_reversible (const crpx_substitution_model *model);
const double *crpx_substitution_model_frequencies (const crpx_substitution_model *model);
/* Row-major P[parent_state][child_state]. For models with instantaneous rates the parameter is a fixed length
   or the mean of an independent exponential prior. Zero gives the identity. For tables pass FIXED
   and a grid lookup length (any finite nonnegative placeholder for a common law). In exponential mode this averages a transition for one site, not a complete alignment with one shared random edge length.
   Output is committed on success. */
crpx_status crpx_substitution_model_compute_transition_matrix (const crpx_substitution_model *model, double parameter,
                                                               crpx_branch_mode mode, double *matrix, size_t capacity);
/* Apply P to a nonnegative finite child vector. Input/output must not overlap. Equal-rates/F81 use O(states) work and do not allocate a
   dense matrix. HKY uses a four-state analytic matrix. */
crpx_status crpx_substitution_model_apply_transition (const crpx_substitution_model *model, double parameter,
                                                      crpx_branch_mode mode, const double *child, double *parent,
                                                      size_t capacity);
/* Largest exit rate for adaptive grid construction. Returns NAN for NULL
   or a table. Time O(states), no allocations. */
double crpx_substitution_model_max_exit_rate (const crpx_substitution_model *model);
/* Copy the instantaneous rate matrix Q into caller storage of at least states^2 doubles.
   The diagonal contains negative exit rates. Transition tables return UNSUPPORTED. */
crpx_status crpx_substitution_model_copy_rate_matrix (const crpx_substitution_model *model, double *matrix,
                                                      size_t capacity);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_substitution_model_rates (size_t states, const double *rate_matrix, const double *root_weights,
                                           crpx_substitution_model **out);
crpx_status crpx_substitution_model_rates4 (const double rate_matrix[16], const double root_weights[4],
                                            crpx_substitution_model **out);
crpx_status crpx_substitution_model_generator (const crpx_substitution_model *model, double *matrix, size_t capacity);
crpx_status crpx_substitution_model_transition (const crpx_substitution_model *model, double parameter,
                                                crpx_branch_mode mode, double *matrix, size_t capacity);
crpx_status crpx_substitution_model_transition_gamma (const crpx_substitution_model *model, double mean, double shape,
                                                      double *matrix, size_t capacity);
crpx_status crpx_substitution_model_apply (const crpx_substitution_model *model, double parameter,
                                           crpx_branch_mode mode, const double *child, double *parent, size_t capacity);
crpx_status crpx_substitution_model_hidden (const crpx_substitution_model *visible, size_t classes,
                                            const double *class_rates, const double *multipliers,
                                            const double *class_weights, crpx_substitution_model **out);
crpx_status crpx_substitution_model_grid (const crpx_substitution_model *base, const double *points, size_t count,
                                          crpx_length_lookup lookup, double zero, crpx_substitution_model **out);
crpx_status crpx_substitution_model_gamma_grid (const crpx_substitution_model *base, const double *means, size_t count,
                                                double shape, crpx_length_lookup lookup, double zero,
                                                crpx_substitution_model **out);
crpx_status crpx_substitution_model_gamma (const crpx_substitution_model *base, double mean, double shape,
                                           crpx_substitution_model **out);
crpx_status crpx_substitution_model_poisson (size_t states, crpx_substitution_model **out);
crpx_status crpx_substitution_model_f81 (size_t states, const double *frequencies, crpx_substitution_model **out);
crpx_status crpx_substitution_model_hky (const double frequencies[4], double kappa, crpx_substitution_model **out);
crpx_status crpx_substitution_model_gtr (const double frequencies[4], const double exchangeabilities[6],
                                         crpx_substitution_model **out);
crpx_status crpx_substitution_model_reversible (size_t states, const double *frequencies,
                                                const double *exchangeabilities, crpx_substitution_model **out);
crpx_status crpx_substitution_model_ordered (size_t states, const double *upward, const double *downward,
                                             const double *root_weights, crpx_substitution_model **out);
crpx_status crpx_substitution_model_copy_number (size_t states, double duplication, double loss, double acquisition,
                                                 const double *root_weights, crpx_substitution_model **out);
crpx_status crpx_substitution_model_binary_pair (const double rates[8], const double root_weights[4],
                                                 crpx_substitution_model **out);
crpx_status crpx_substitution_model_length_mixture (const crpx_substitution_model *grid, const double *weights,
                                                    size_t count, crpx_substitution_model **out);

#ifdef __cplusplus
}
#endif
#endif
