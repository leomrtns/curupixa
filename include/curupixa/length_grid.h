/* SPDX-License-Identifier: MIT */
/*! \file length_grid.h
   \brief Choose reusable branch lengths for transition tables.

   Supply finite nonnegative lengths. The positive finite parameter zero replaces each
   exact zero. Use a replacement derived from the observed scale. CRPX_LENGTH_FLOOR is only the smallest positive representable fallback when no scale is available. Positive lengths keep their
   original values even below that threshold. Pass only real edges, excluding the root stem
   and any identity that represents a collapsed half-edge. Outputs are caller-owned,
   strictly increasing and usable only on success. No function retains input or output.
   Invalid inputs give INVALID_ARGUMENT. Unrepresentable sizes give OVERFLOW and rounding
   that prevents the requested spacing gives NUMERIC. */

#ifndef CURUPIXA_LENGTH_GRID_H
#define CURUPIXA_LENGTH_GRID_H
#include <stddef.h>
#include <float.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

#define CRPX_LENGTH_FLOOR DBL_TRUE_MIN

/*! Write count points including the two endpoints, equally spaced in time or log time.
   After zero replacement require minimum < maximum for count >= 2, equality for count = 1.
   O(count) time and constant scratch. */
crpx_status crpx_length_grid_init_linear (double minimum, double maximum, double zero, size_t count, double *points);
crpx_status crpx_length_grid_init_logarithmic (double minimum, double maximum, double zero, size_t count,
                                               double *points);

/*! Write count conditional means of equiprobable gamma quantile bins (Yang 1994).
   Each has weight 1/count for quadrature. The prior has the supplied mean and positive
   finite shape. A zero mean takes the replacement value. Costs O(count) gamma
   quantiles and O(count) scratch. An unrepresentable bin gives a numerical error. */
crpx_status crpx_length_grid_init_gamma (double mean, double shape, double zero, size_t count, double *points);

/*! Sort n > 0 lengths and write each distinct value once. Supply points[n], which may
   coincide with values. On success *used gives the number of unique lengths, with exact
   equality after zero replacement. O(n log n) sorting, no extra copy beyond points. */
crpx_status crpx_length_grid_init_distinct (const double *values, size_t n, double zero, double *points, size_t *used);

/*! Select up to count observed lengths from n > 0 observations including both extrema.
   Choose the nearest order statistic at equally spaced empirical quantiles, rounding
   half-ranks upwards. For count = 1 use the upper median. Use all observations if count >= n. Repetitions
   affect ranks, then ties merge. Supply points[count] and read *used on success. O(n log n) sorting
   with O(n) temporary storage. */
crpx_status crpx_length_grid_init_empirical (const double *values, size_t n, double zero, size_t count, double *points,
                                             size_t *used);

/*! Choose lengths for linear interpolation of exp(tQ). Supply an upper bound on the
   largest exit rate max_i(-Qii), and 0 < tolerance < 1. In exact arithmetic each entry
   has absolute interpolation error <= tolerance over the effective interval. This
   excludes floating-point errors and applies to fixed lengths. See the tree appendix
   for the curvature bound. Use points = NULL, capacity = 0 to query *used first.
   A short buffer gives OUT_OF_RANGE and *used reports the required size. Query costs
   O(1), generation O(*used) with constant scratch. Generation returns NUMERIC if
   the spacing required for this tolerance exceeds double precision. */
crpx_status crpx_length_grid_init_adaptive (double minimum, double maximum, double zero, double max_exit_rate,
                                            double tolerance, double *points, size_t capacity, size_t *used);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_length_grid_log (double minimum, double maximum, double zero, size_t count, double *points);
crpx_status crpx_length_grid_adaptive (double minimum, double maximum, double zero, double max_exit_rate,
                                       double tolerance, double *points, size_t capacity, size_t *used);
crpx_status crpx_length_grid_linear (double minimum, double maximum, double zero, size_t count, double *points);
crpx_status crpx_length_grid_gamma (double mean, double shape, double zero, size_t count, double *points);
crpx_status crpx_length_grid_distinct (const double *values, size_t n, double zero, double *points, size_t *used);
crpx_status crpx_length_grid_empirical (const double *values, size_t n, double zero, size_t count, double *points,
                                        size_t *used);

#ifdef __cplusplus
}
#endif
#endif
