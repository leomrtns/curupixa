/* SPDX-License-Identifier: MIT */
/*! \file partition.h
    \brief Partition numeric observations by centroid or dissimilarities by exemplar. */
#ifndef CURUPIXA_PARTITION_H
#define CURUPIXA_PARTITION_H
#include "execution.h"
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "random_stream.h"
#include "distance_matrix.h"
/* Owned labels[n] index sizes[k] and centres[k*dimensions] or exemplars[k].
   cost is within-cluster SSE for centroids or summed assigned distances for exemplars.
   At an iteration limit inspect converged. Failures leave *out NULL. */
typedef struct {
  size_t n, k, dimensions, iterations;
  size_t *labels, *sizes, *exemplars;
  double *centres;
  double cost;
  bool converged;
} crpx_partition;
void crpx_partition_free (crpx_partition *result);
/* Lloyd iterations on n by dimensions row-major finite observations, k<=n. Supply distinct initial row
   indices or NULL for k-means++ with a private rng. Empty clusters take the largest residual
   from a non-singleton cluster. O(iterations*n*k*dimensions) time. */
crpx_status crpx_kmeans_run (const double *x, size_t n, size_t dimensions, size_t k, const size_t *initial,
                             crpx_rng_stream *rng, size_t max_iterations, crpx_partition **out);
/* Split largest eligible group first. Stop when k_limit groups are reached or every group is
   at/below max_size, at depth_limit, or fails min_gain (absolute SSE reduction). Each child needs
   at least min_size rows. SIZE_MAX disables depth limit. max_size=1 attempts all splits up to k_limit. */
typedef struct {
  size_t k_limit, max_size, min_size, depth_limit, max_iterations;
  double min_gain;
} crpx_bisection;
crpx_status crpx_kmeans_bisect (const double *x, size_t n, size_t dimensions, const crpx_bisection *options,
                                crpx_rng_stream *rng, crpx_partition **out);
/* Similarity = negative distance, diagonal = preference[i]. 0<=damping<1. Require stable>0
   unchanged nonempty exemplar sets for convergence. Dense input borrows the packed matrix.
   If offsets[n+1] and indices are supplied, each sorted distinct row lists permitted exemplar IDs
   including self and at least one other. Restricted search needs two doubles per allowed pair.
   No exemplars or uncovered rows at limit return CONVERGENCE. */
crpx_status crpx_affinity_propagation (const struct crpx_distance_matrix_struct *matrix, const double *preference,
                                       const size_t *offsets, const size_t *indices, double damping, size_t stable,
                                       size_t max_iterations, crpx_partition **out);

/*! Independent k-means++ starts on the same rows. Use seed and stream IDs first_id through
   first_id+count-1, independent of scheduling. Supply count output slots. Free each successful
   partition with crpx_partition_free, even on partial failure. Failed items leave NULL.
   Top-level argument errors before dispatch leave the output array untouched. */
crpx_status crpx_kmeans_run_batch (const double *x, size_t n, size_t dimensions, size_t k, size_t max_iterations,
                                   uint64_t seed, uint64_t first_id, size_t count, crpx_partition **results,
                                   const crpx_execution_options *options, crpx_status *statuses);

#ifdef __cplusplus
}
#endif
#endif
