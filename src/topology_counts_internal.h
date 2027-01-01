/* SPDX-License-Identifier: MIT */
/*! \file topology_counts_internal.h
   \brief Shared resolved/unresolved counting conventions for triplet and quartet comparisons. */
#ifndef CURUPIXA_TOPOLOGY_COUNTS_INTERNAL_H
#define CURUPIXA_TOPOLOGY_COUNTS_INTERNAL_H
#include "quartet_distance.h"
#include <math.h>
#include <float.h>
static inline crpx_status
crpx_private_topology_counts_add (crpx_quartet_counts *counts, unsigned first, unsigned second)
{
  if (counts->total == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  counts->total++;
  if (!first && !second) counts->both_unresolved++;
  else if (!first) counts->second_resolved_only++;
  else if (!second) counts->first_resolved_only++;
  else if (first == second) counts->resolved_agreement++;
  else counts->resolved_conflict++;
  return CRPX_OK;
}
/* Each observation has four coordinates, with all its weight on the observed resolution. */
typedef struct {
  uint64_t comparisons;
  long double squared, bound;
} crpx_quartet_accumulator;
static inline crpx_status
crpx_private_add_quartet_weights (crpx_quartet_accumulator *sum, unsigned x, long double u, unsigned y, long double v)
{
  if (sum->comparisons == UINT64_MAX) return CRPX_ERROR_OVERFLOW;
  ++sum->comparisons;
  long double bound = u * u + v * v;
  sum->squared += x == y ? (u - v) * (u - v) : bound;
  sum->bound += bound;
  return CRPX_OK;
}
static inline crpx_status
crpx_private_finish_quartet_weights (const crpx_quartet_accumulator *sum, crpx_quartet_weight_distance *result)
{
  if (!isfinite (sum->squared) || sum->squared > DBL_MAX)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!isfinite (sum->bound) || sum->bound > DBL_MAX)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "The quartet distance is finite but its upper bound exceeds double precision and is reported as infinity");
  *result = (crpx_quartet_weight_distance){sum->comparisons, (double)sum->squared, (double)sum->bound};
  return CRPX_OK;
}
#endif
