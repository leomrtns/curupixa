/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file diversity.h
   \brief Select diverse or representative observations. Link curupixa::core.
   IDs are zero-based. Inputs are borrowed. For 1 <= k <= n provide k distinct IDs for scoring or k writable
   slots for selection. Arrays must not overlap. Use outputs only on success. Concurrent workers need separate
   outputs, mutable callback state and random streams. See the Choosing subsets chapter for definitions. */
#ifndef CURUPIXA_DIVERSITY_H
#define CURUPIXA_DIVERSITY_H
#include "neighbours.h"
#include "execution.h"
#include "distance_matrix.h"
#include "numerics.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CRPX_MAXIMIN, CRPX_MAX_SUM } crpx_distance_objective;
typedef struct {
  double minimum, sum, radius; /**< Pair minimum (zero for one), unordered pair sum and maximum nearest distance. */
} crpx_distance_scores;
/*! Adapter for a crpx_distance_matrix_t supplied as data. A missing queried distance returns NOT_FOUND. */
crpx_status crpx_matrix_distance (void *data, size_t i, size_t j, double bound, double *distance);
/*! Greedy farthest-first or largest sum of distances to selected observations. Start at first. Ties prefer
   the lowest ID. Optional curve[k] scores each prefix. Symmetric finite nonnegative distances, zero diagonal.
   O(nk) calls, O(n) scratch. For metric input farthest-first gives a 2-approximation to k-centre. */
crpx_status crpx_distance_select_subset (size_t n, size_t k, size_t first, crpx_distance_objective objective,
                                         crpx_bounded_distance distance, void *data, size_t *ids,
                                         crpx_distance_scores *curve);
/*! Score a fixed selection. Ignore up to outliers farthest observations only in radius, outliers <= n-k.
   Supply one scores object for the full set. Optional nearest[n] receives all untrimmed distances to
   the closest selected point, indexed by original row ID. */
crpx_status crpx_distance_subset_score (size_t n, size_t k, const size_t *ids, size_t outliers,
                                        crpx_bounded_distance distance, void *data, crpx_distance_scores *scores,
                                        double *nearest);
/*! Robust k-centre on a complete packed metric. Select k centres covering at least n-outliers points within
   *radius, returning the achieved trimmed radius. Optional nearest[n] as above. Charikar et al. (2001)
   3-approximation under the triangle inequality (assumed). O(n^2 log n) time, O(n^2) scratch. */
crpx_status crpx_robust_kcenter_select (const struct crpx_distance_matrix_struct *distances, size_t k, size_t outliers,
                                        size_t *ids, double *radius, double *nearest);

typedef struct {
  double gain, objective; /**< Increment and cumulative objective in the units of the selected method. */
} crpx_selection_step;
typedef enum { CRPX_GREEDY_LAZY, CRPX_GREEDY_FULL, CRPX_GREEDY_STOCHASTIC } crpx_greedy_method;
typedef struct {
  crpx_greedy_method method;
  double epsilon;       /**< STOCHASTIC only. 0 < epsilon < 1. */
  crpx_rng_stream *rng; /**< Required for STOCHASTIC. */
} crpx_greedy_options;
/*! For a normalised monotone submodular objective, gain reads the state and returns a finite nonnegative
   marginal. accept updates the caller's state once per chosen ID. Start with the empty set. Failures stop
   immediately, leaving previous updates in place. NULL options select lazy greedy. Optional curve[k].
   FULL and LAZY break ties by increasing ID. STOCHASTIC samples without replacement per step. */
typedef crpx_status (*crpx_selection_gain) (void *state, size_t id, double *gain);
typedef crpx_status (*crpx_selection_accept) (void *state, size_t id);
crpx_status crpx_submodular_select (size_t n, size_t k, crpx_selection_gain gain, crpx_selection_accept accept,
                                    void *state, const crpx_greedy_options *options, size_t *ids,
                                    crpx_selection_step *curve);
/*! Maximise the weight of the union. n rows of ceil(features/64) uint64_t words, low bit first.
   Padding is ignored. Both objectives here accept NULL for unit weights or finite nonnegative column weights.
   Selection uses crpx_submodular_select. Fixed scoring needs no optimiser. */
crpx_status crpx_coverage_select (const uint64_t *sets, size_t n, size_t features, const double *weights, size_t k,
                                  const crpx_greedy_options *options, size_t *ids, crpx_selection_step *curve);
crpx_status crpx_coverage_score (const uint64_t *sets, size_t n, size_t features, const double *weights, size_t k,
                                 const size_t *ids, double *objective);
/*! Maximise the weighted sum of column maxima over selected rows. Similarities are a finite nonnegative
   n by clients row-major matrix. The candidates and clients may differ. */
crpx_status crpx_facility_select (const double *similarities, size_t n, size_t clients, const double *weights, size_t k,
                                  const crpx_greedy_options *options, size_t *ids, crpx_selection_step *curve);
crpx_status crpx_facility_score (const double *similarities, size_t n, size_t clients, const double *weights, size_t k,
                                 const size_t *ids, double *objective);

/*! Use one representation. FEATURES supplies finite n by columns row-major points. KERNEL supplies a symmetric
   positive semidefinite n by n Gram matrix (columns=n). SQUARED_DISTANCES supplies a packed n-point squared
   Euclidean distance matrix for simplex volumes only. Set unused pointers to NULL. Geometry is assumed valid,
   with numerical checks on visited pivots. Rank deficiency at the requested size returns RANK. */
typedef enum { CRPX_FEATURES, CRPX_KERNEL, CRPX_SQUARED_DISTANCES } crpx_geometry_type;
typedef struct {
  crpx_geometry_type type;
  size_t n, columns;
  const double *values;
  const struct crpx_distance_matrix_struct *squared_distances;
} crpx_geometry;
/*! Pixel purity index (PPI) on feature rows. Count both extremes across independent Gaussian
   projections, with ties going to the first ID. counts[n] sums to twice directions. The caller's stream
   supplies one seed for a local SplitMix64 stream. O(n * columns * directions) time and O(columns) scratch. */
crpx_status crpx_projection_extreme_counts (const crpx_geometry *input, size_t directions, crpx_rng_stream *rng,
                                            size_t *counts);
/*! For a fixed set of k distinct IDs return the natural log determinant of its principal Gram matrix. */
crpx_status crpx_logdet_score (const crpx_geometry *input, size_t k, const size_t *ids, double *logdet);
/*! Choose k IDs greedily by pivoted Cholesky. Optional curve[k] records log pivots and prefix log
   determinants. Gains can be negative. O(nk) scratch. */
crpx_status crpx_logdet_select (const crpx_geometry *input, size_t k, size_t *ids, crpx_selection_step *curve);
/*! Natural log of (k-1)-dimensional simplex volume, k >= 2, including the factorial divisor.
   Selection starts from initial[k] or greedily extends point zero. Each pass takes the best improving vertex
   exchange. max_swaps=0 returns the initial simplex. report (required) contains log volume, accepted swaps
   and STOP_LIMIT or STOP_RELATIVE (local convergence). O(nk+k^2) scratch. */
crpx_status crpx_simplex_log_volume (const crpx_geometry *input, size_t k, const size_t *ids, double *log_volume);
crpx_status crpx_simplex_volume_select (const crpx_geometry *input, size_t k, const size_t *initial, size_t max_swaps,
                                        size_t *ids, crpx_report *report);

/*! Fixed-size determinantal point process. Prepare the spectrum and log elementary symmetric sums once.
   FEATURES gives L=XX', KERNEL gives L directly. Probability is det(L_S) / exp(log_normaliser) for |S|=k.
   The immutable preparation owns its data. Release with crpx_kdpp_free. *out=NULL on failure.
   Samples use worker-local O(nk) scratch and return k distinct IDs in draw order. */
typedef struct crpx_kdpp crpx_kdpp;
crpx_status crpx_kdpp_new (const crpx_geometry *input, size_t k, crpx_kdpp **out);
void crpx_kdpp_free (crpx_kdpp *model);
double crpx_kdpp_log_normaliser (const crpx_kdpp *model); /**< NAN for NULL. */
crpx_status crpx_kdpp_sample (const crpx_kdpp *model, crpx_rng_stream *rng, size_t *ids);

/*! Sample count subsets into ids[count*k] in row order, using stream IDs first_id+i and a
   shared seed. Allocate scratch once per batch, O(workers*n*k). Use only successful rows.
   See execution.h for thread budgets and optional per-item statuses. */
crpx_status crpx_kdpp_sample_batch (const crpx_kdpp *model, uint64_t seed, uint64_t first_id,
                                    size_t count, size_t *ids, const crpx_execution_options *options, crpx_status *statuses);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_distance_select (size_t n, size_t k, size_t first, crpx_distance_objective objective,
                                  crpx_bounded_distance distance, void *data, size_t *ids, crpx_distance_scores *curve);
crpx_status crpx_subset_logdet (const crpx_geometry *input, size_t k, const size_t *ids, double *logdet);

#ifdef __cplusplus
}
#endif
#endif
