/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file quartet_distance.h
   \brief Compare induced quartet topologies using explicitly corresponding tips, including unresolved quartets. */
#ifndef CURUPIXA_QUARTET_DISTANCE_H
#define CURUPIXA_QUARTET_DISTANCE_H
#include "tree.h"
/* Quartet topology depends on unrooted splits and ignores biological rootedness. The ancestry index is used solely as a computational path index. */
#ifdef __cplusplus
extern "C" {
#endif

/* Immutable topological path lengths between explicitly ordered tips. The same taxon must occupy the same position in indices compared with
   one another. Each tree may contain additional tips; selected tips must be distinct leaves. Branch lengths and the location of the storage
   root do not affect the score. Public storage is owned by the index; treat it as read-only after construction. */
typedef struct {
  size_t taxa;
  uint64_t *distances;
} crpx_quartet_index;
typedef struct {
  uint64_t total, resolved_agreement, resolved_conflict;
  uint64_t first_resolved_only, second_resolved_only, both_unresolved;
} crpx_quartet_counts;
/* Preparation O(nodes log nodes + taxa^2 log nodes), storage O(taxa^2). Multifurcations and unary vertices are supported. No inputs are
   retained. */
crpx_status crpx_quartet_index_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa,
                                    crpx_quartet_index **out);
void crpx_quartet_index_free (crpx_quartet_index *index);
/* Four distinct positions: 0 unresolved, 1 ab|cd, 2 ac|bd, 3 ad|bc. */
crpx_status crpx_quartet_index_get_topology (const crpx_quartet_index *index, size_t a, size_t b, size_t c, size_t d,
                                             unsigned *topology);
/* Exact enumeration of the taxa-choose-four induced topologies: O(taxa^4), allocation-free. Both unresolved counts as agreement; a
   resolved/unresolved pair counts as disagreement. Counts remain unchanged on error. This reference implementation is intended for modest
   taxon sets, not genome-scale searches. */
crpx_status crpx_quartet_index_compare (const crpx_quartet_index *first, const crpx_quartet_index *second,
                                        crpx_quartet_counts *counts);
uint64_t crpx_quartet_disagreements (const crpx_quartet_counts *counts);
/* Supply two arrays of distinct tip IDs with the same taxon at each position. This one-off
   comparison builds and releases both indices and returns the counts over the selected tips. */
crpx_status crpx_tree_quartet_distance (const crpx_tree *first, const crpx_node_id *first_tips, const crpx_tree *second,
                                        const crpx_node_id *second_tips, size_t taxa, crpx_quartet_counts *counts);

/*! An immutable index of selected tips and the junctions of their paths. Supply at least four distinct tips
   in correspondence order. Either biological rooting and multifurcations are supported. Length mode preserves finite nonnegative edges and uses one for each missing edge,
   halved at an unrooted degree-two storage root. Quartets always use unrooted paths and exclude the stem.
   Preparation warns on imputation. The smallest positive biological edge is retained for ratio regularisation.
   Preparing topology alone makes only UNIT available. */
typedef struct crpx_quartet_weight_index crpx_quartet_weight_index;
typedef enum {
  CRPX_QUARTET_UNIT,
  CRPX_QUARTET_INTERNAL_LENGTH,
  CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT,
  CRPX_QUARTET_INTERNAL_OVER_TOTAL,
  CRPX_QUARTET_TOTAL_LENGTH,
  CRPX_QUARTET_INTERNAL_OVER_SHORTEST_PENDANT,
  CRPX_QUARTET_INTERNAL_OVER_MEAN_PENDANT,
  CRPX_QUARTET_INTERNAL_FRACTION_LONGEST_PENDANT,
  CRPX_QUARTET_INTERNAL_FRACTION_SHORTEST_PENDANT,
  CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT
} crpx_quartet_weight;
typedef struct {
  uint64_t comparisons;
  double squared_distance, squared_upper_bound;
} crpx_quartet_weight_distance;
crpx_status crpx_quartet_weight_index_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa,
                                           bool with_lengths, crpx_quartet_weight_index **out);
void crpx_quartet_weight_index_free (crpx_quartet_weight_index *index);
size_t crpx_quartet_weight_index_taxa (const crpx_quartet_weight_index *index);
/*! For four distinct positions return resolution (0=star, 1=ab|cd, 2=ac|bd, 3=ad|bc) and its weight.
   INTERNAL_OVER_{LONGEST,SHORTEST,MEAN}_PENDANT gives b/max(p,m-epsilon), where b is the internal path,
   p is the chosen summary of four pendant paths and m is the smallest positive biological edge of the
   entire prepared tree. epsilon is the gap to the representable predecessor of m, with m retained
   if that gap exceeds DBL_EPSILON*m or the predecessor is zero. Degree-two paths, including a binary storage root, count as one edge. A unary root prefix is excluded.
   No positive edges gives zero weight. Positive paths at or above m retain the original ratio.
   INTERNAL_FRACTION_* gives b/(b+p), a bounded alternative. All ratios give zero when b=0.
   The range is measured once in O(nodes) time. Raw lengths and squared sums must fit in a double. */
crpx_status crpx_quartet_get_resolution_weight (const crpx_quartet_weight_index *index, const size_t tips[4],
                                                crpx_quartet_weight method, unsigned *resolution, double *weight);
/*! Sum squared differences over four resolution coordinates per quartet, placing the weight in the observed
   coordinate only. The returned bound is the sum of squared weights of both inputs (disjoint resolutions).
   A finite distance is retained with a warning and infinite bound if only that bound overflows.
   Normalise only when the bound is finite and positive.
   Quadratic preparation storage, constant-time queries, O(taxa^4) comparison, no enumeration storage. */
crpx_status crpx_quartet_compare_resolution_weights (const crpx_quartet_weight_index *first,
                                                     const crpx_quartet_weight_index *second,
                                                     crpx_quartet_weight method, crpx_quartet_weight_distance *result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_quartet_topology (const crpx_quartet_index *index, size_t a, size_t b, size_t c, size_t d,
                                   unsigned *topology);
crpx_status crpx_quartet_compare (const crpx_quartet_index *first, const crpx_quartet_index *second,
                                  crpx_quartet_counts *counts);

#ifdef __cplusplus
}
#endif
#endif
