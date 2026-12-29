/* SPDX-License-Identifier: MIT */
/*! \file species_projection.h
   \brief Species projection of unrooted gene splits and distances across multicopy families. */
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
typedef struct {
  crpx_bipartition_t side; /**< Canonical side within present. The other side is present AND NOT side. */
  size_t multiplicity;     /**< Number of distinct input edges yielding this row. */
} crpx_species_split;
typedef struct {
  crpx_bipartition_t present; /**< One bit per species in the common order, set for observed species. */
  size_t count;
  crpx_species_split *rows;
} crpx_species_projection;
/* Map each copy to a species in [0,species), or SIZE_MAX to skip it. Each side supplies a candidate against its complement among observed
   species. Keep both distinct nontrivial projections (at least two species per side), merging repeats within an edge before counting edges.
   Missing species are unconstrained. All vectors retain the full width. Pure topology, independent of root and lengths. Borrow inputs,
   return an owned result even when count is zero. Expected O(edges * (copies + species)). */
crpx_status crpx_species_projection_new_from_gene_split (const struct crpx_bipartition_struct *gene, const size_t *map,
                                                         size_t species, crpx_species_projection **out);
crpx_status crpx_species_projection_new_from_gene_splitset (const crpx_splitset *gene, const size_t *map,
                                                            size_t species, crpx_species_projection **out);
void crpx_species_projection_free (crpx_species_projection *projection);
/* Sum weights of families that display a full candidate restricted to their observed species. Each family counts at most once. NULL weights
   gives counts, otherwise supply finite nonnegative weights. O(total rows * ceil(species/64)). Divide by the total family weight for a
   support fraction. */
crpx_status crpx_species_projection_sum_family_support (const struct crpx_bipartition_struct *candidate,
                                                        const crpx_species_projection *const *families,
                                                        const double *weights, size_t count, double *support);

typedef struct crpx_family_distances crpx_family_distances;
typedef enum { CRPX_FAMILY_MEAN, CRPX_FAMILY_MINIMUM, CRPX_FAMILY_POOLED } crpx_family_statistic;
typedef enum { CRPX_ACROSS_MEAN, CRPX_ACROSS_MINIMUM } crpx_across_statistic;
/* Stream one symmetric gene distance matrix per family. map is indexed by matrix row. NaN pairs, same-species pairs and SIZE_MAX entries
   are skipped. Finite nonnegative weights apply to family means/minima or every pooled copy pair. Zero excludes a family. Positive weights
   do not affect minima. The optional paralogs flag reports repeated mapped species. All combinations share one pass. One accumulator
   per worker. */
crpx_status crpx_family_distances_new (size_t species, crpx_family_distances **out);
void crpx_family_distances_free (crpx_family_distances *accumulator);
crpx_status crpx_family_distances_add (crpx_family_distances *accumulator,
                                       const struct crpx_distance_matrix_struct *genes, const size_t *map,
                                       double weight, bool *paralogs);
/* First apply within to copy pairs in each family, then across to the resulting family distances.
   POOLED with MEAN weights each copy pair by its family's weight. POOLED with MINIMUM gives the
   same result as the minimum of family minima. Write NaN for unobserved species pairs. Optional
   coverage[n(n-1)/2] counts contributing families per pair in strict lower-triangle order. */
crpx_status crpx_family_distances_export (const crpx_family_distances *accumulator, crpx_family_statistic within,
                                          crpx_across_statistic across, crpx_distance_matrix_t result,
                                          size_t *coverage);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_species_edge_projection (const struct crpx_bipartition_struct *gene, const size_t *map, size_t species,
                                          crpx_species_projection **out);
crpx_status crpx_species_splitset_projection (const crpx_splitset *gene, const size_t *map, size_t species,
                                              crpx_species_projection **out);
crpx_status crpx_species_projection_support (const struct crpx_bipartition_struct *candidate,
                                             const crpx_species_projection *const *families, const double *weights,
                                             size_t count, double *support);

#ifdef __cplusplus
}
#endif
#endif
