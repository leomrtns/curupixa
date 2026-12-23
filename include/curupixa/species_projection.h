/* SPDX-License-Identifier: MIT */
/*! \file species_projection.h
    \brief Project unrooted gene splits and aggregate distances over multicopy families. */
#ifndef CURUPIXA_SPECIES_PROJECTION_H
#define CURUPIXA_SPECIES_PROJECTION_H
#include "status.h"
#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif

#include "splitset_distances.h"
#include "distance_matrix.h"
typedef enum { CRPX_SPLIT_OMIT_SHARED, CRPX_SPLIT_REJECT_SHARED } crpx_shared_species;
typedef struct {
  crpx_bipartition_t first, second;
  size_t multiplicity;
} crpx_species_split;
typedef struct {
  size_t count;
  crpx_species_split *rows;
} crpx_species_splits;
/* Map one species ID per gene bit to [0,species), SIZE_MAX skips that copy. Each row stores BOTH
   sides as disjoint species sets. Species on both sides are omitted or cause the row to be skipped.
   Missing species stay absent. Retain only 2|2 or larger. First side contains the lowest included ID.
   Empty results are successful. Batch projection coalesces equal rows and counts distinct input splits.
   Topology only, independent of logical root, lengths or resolution. Inputs are borrowed. */
crpx_status crpx_species_split_project (const struct crpx_bipartition_struct *gene, const size_t *map, size_t species,
                                        crpx_shared_species policy, crpx_species_splits **out);
crpx_status crpx_species_splits_project (const crpx_splitset *gene, const size_t *map, size_t species,
                                         crpx_shared_species policy, crpx_species_splits **out);
void crpx_species_splits_free (crpx_species_splits *splits);

typedef struct crpx_family_distances crpx_family_distances;
typedef enum { CRPX_FAMILY_MEAN, CRPX_FAMILY_MINIMUM, CRPX_FAMILY_POOLED } crpx_family_statistic;
typedef enum { CRPX_ACROSS_MEAN, CRPX_ACROSS_MINIMUM } crpx_across_statistic;
/* Stream one symmetric gene distance matrix per family. map is indexed by matrix row.
   NaN pairs, same-species pairs and SIZE_MAX entries are skipped. Finite nonnegative weights
   apply to family means/minima or every pooled copy pair. Zero excludes a family. Positive
   weights do not affect minima. The optional paralogs flag reports repeated mapped species.
   All six estimates share a single pass. One accumulator per worker. */
crpx_status crpx_family_distances_new (size_t species, crpx_family_distances **out);
void crpx_family_distances_free (crpx_family_distances *f);
crpx_status crpx_family_distances_add (crpx_family_distances *f, const struct crpx_distance_matrix_struct *genes,
                                       const size_t *map, double weight, bool *paralogs);
/* Write to an existing species matrix, NaN for unobserved pairs. Optional coverage[n(n-1)/2]
   counts contributing families per pair in strict lower-triangle order. */
crpx_status crpx_family_distances_export (const crpx_family_distances *f, crpx_family_statistic within,
                                          crpx_across_statistic across, crpx_distance_matrix_t result,
                                          size_t *coverage);

#ifdef __cplusplus
}
#endif
#endif
