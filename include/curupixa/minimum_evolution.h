/* SPDX-License-Identifier: MIT */
/*! \file minimum_evolution.h
    \brief Score balanced minimum evolution and search unrooted NNI neighbours. */
#ifndef CURUPIXA_MINIMUM_EVOLUTION_H
#define CURUPIXA_MINIMUM_EVOLUTION_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "tree.h"
#include "distance_matrix.h"
/* Pauplin length from a complete matrix in explicit tip node order. tips lists each leaf once.
   Both logical rootings accepted as unrooted topology. Internal degree three, except a degree-two
   storage root is suppressed. Ignores supplied lengths. At least two tips. O(n^2) time and storage. */
crpx_status crpx_bme_score (const crpx_tree *tree, const crpx_node_id *tips,
                            const struct crpx_distance_matrix_struct *distances, double *score);
typedef struct {
  double score;
  size_t moves;
  bool local_optimum;
} crpx_bme_result;
/* Repeated steepest improving NNI. O((moves+1)*n^2) time, O(n^2) space.
   Return an owned unrooted topology with stable IDs, labels and no lengths (including stem).
   Caller should reassess internal annotations and fit lengths separately.
   A local optimum is relative to floating point tolerance. Zero moves allowed. */
crpx_status crpx_bme_optimise_nni (const crpx_tree *start, const crpx_node_id *tips,
                                   const struct crpx_distance_matrix_struct *distances, size_t max_moves,
                                   crpx_tree **out, crpx_bme_result *result);
#ifdef __cplusplus
}
#endif
#endif
