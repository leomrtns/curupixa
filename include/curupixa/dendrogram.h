/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file dendrogram.h
   \brief Binary merges on numbered observations. Link curupixa::core. */
#ifndef CURUPIXA_DENDROGRAM_H
#define CURUPIXA_DENDROGRAM_H
#include "distance_matrix.h"
#include "graph.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_dendrogram crpx_dendrogram;
typedef enum {
  CRPX_JOIN_INVALID = -1,
  CRPX_LINKAGE_SINGLE,
  CRPX_LINKAGE_COMPLETE,
  CRPX_LINKAGE_AVERAGE,
  CRPX_JOIN_NJ,
  CRPX_JOIN_BIONJ,
  CRPX_LINKAGE_WPGMA,
  CRPX_LINKAGE_WARD,
  CRPX_LINKAGE_CENTROID,
  CRPX_LINKAGE_MEDIAN
} crpx_join_method;

/* Leaves are 0..n-1. Row i joins two earlier IDs under parent n+i. Lengths
   follow the two children. The last parent is 2n-2. Independent subtrees
   may be emitted out of height order. Only linkage methods define heights. */
typedef struct {
  uint32_t first, second;
  double first_length, second_length;
} crpx_merge;

/* Complete finite nonnegative distances, n>=1. Average linkage is UPGMA.
   Single, complete, average, WPGMA and Ward use a nearest-neighbour chain in O(n^2) time and space.
   Centroid and median use O(n^3) global search, retaining signed limbs for inversions. Supply ordinary
   Euclidean distances for Ward, centroid and median. The caller guarantees Euclidean geometry. Merge
   height is half the linkage dissimilarity. NJ and BioNJ use O(n^3) time
   and O(n^2) space. Their final join bisects an edge of an unrooted tree.
   preserve_negative affects only NJ/BioNJ output limbs (see docs/graphs.md).
   All constructors borrow inputs, return an owned result or set *out=NULL
   on failure. Ties are deterministic. */
/* With preserve_negative=false, positive limbs within input-scale cancellation uncertainty become zero.
   The tolerance uses n times the floating-point spacing of the largest input distance and is capped
   below the smallest positive input distance. This reporting correction leaves joining reductions intact. */
crpx_status crpx_dendrogram_new (const struct crpx_distance_matrix_struct *distances, crpx_join_method method,
                                 bool preserve_negative, crpx_dendrogram **out);
/* Single linkage from a connected, nonnegative spanning tree (Prim or
   Kruskal). The caller guarantees minimality for the original graph.
   O(n log n) time, O(n) storage. Equal heights can have different binary ties. */
crpx_status crpx_dendrogram_new_from_mst (const crpx_spanning_forest *mst, crpx_dendrogram **out);
void crpx_dendrogram_free (crpx_dendrogram *result);
size_t crpx_dendrogram_size (const crpx_dendrogram *result); /* Number of leaves. */
/* NULL reports CRPX_JOIN_INVALID. */
crpx_join_method crpx_dendrogram_method (const crpx_dendrogram *result);
/* Borrow the n-1 rows until free. A singleton has no rows. */
const crpx_merge *crpx_dendrogram_merges (const crpx_dendrogram *result);
#ifdef __cplusplus
}
#endif
#endif
