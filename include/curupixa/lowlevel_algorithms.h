/* Reimplementation of biomcmc-lib lowlevel algorithms (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file lowlevel_algorithms.h
   \brief Assignment, subsequence and edit-distance algorithms for tree and sequence comparisons. */
#ifndef CURUPIXA_LOWLEVEL_ALGORITHMS_H
#define CURUPIXA_LOWLEVEL_ALGORITHMS_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/*! Recover one longest strictly increasing subsequence in O(n log n). Supply n slots for its original zero-based indices,
   and two separate scratch arrays of n slots (tails and previous). All arrays may be NULL at n=0. Equal keys keep the
   earlier tail. The input is unchanged. */
crpx_status crpx_longest_increasing_subsequence (const size_t *keys, size_t n, size_t *indices, size_t *length,
                                                 size_t *tails, size_t *previous);

/*! Longest subsequence of intervals in input order with upper[i] <= lower[j] between successive selected
   indices i,j. Each lower bound must be <= its upper bound. Same scratch and complexity as the strict LIS. */
crpx_status crpx_longest_ordered_intervals (const size_t *lower, const size_t *upper, size_t n, size_t *indices,
                                           size_t *length, size_t *tails, size_t *previous);

/* Hungarian minimum-cost assignment for rows <= columns. Supply finite non-negative costs in row-major
   order. On success read one distinct zero-based column per row in row_to_column[rows] and the sum of
   matched costs in *total. Failure leaves outputs unchanged. O(rows+columns) scratch, O(rows^2*columns)
   time. For repeated problems see the Jonker–Volgenant workspace in assignment.h. */
crpx_status crpx_assignment_solve_hungarian (const double *costs, size_t rows, size_t columns, size_t *row_to_column,
                                             double *total);
/* Global edit distance, optionally allowing free trailing sequence ends. Bytes are compared literally. Storage O(min(n,m)); arithmetic is
   checked. */
crpx_status crpx_levenshtein_distance (const void *a, size_t n, const void *b, size_t m, uint64_t substitution_cost,
                                       uint64_t indel_cost, bool free_ends, uint64_t *distance);
/* Exact global unit-cost byte distance up to limit. A larger distance returns NOT_FOUND without
   reporting a failure or changing *distance. Optional scratch has 2*limit+3 ptrdiff_t entries,
   private to this call. NULL requests temporary storage. Wavefront search, O((n+m+1)(limit+1)) time. */
crpx_status crpx_levenshtein_bounded (const void *a, size_t n, const void *b, size_t m, size_t limit,
                                      ptrdiff_t *scratch, size_t *distance);
/* Strings must be non-NULL. Invalid inputs report INVALID_ARGUMENT and return NULL/zero. An absent substring or empty common prefix is a
   normal result without an error diagnostic. */
const char *crpx_string_last_substring (const char *text, const char *needle);
size_t crpx_string_common_prefix (const char *a, const char *b);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_assignment_solve (const double *costs, size_t rows, size_t columns, size_t *row_to_column,
                                   double *total);

#ifdef __cplusplus
}
#endif
#endif
