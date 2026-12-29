/* SPDX-License-Identifier: MIT */
/* Species projection of unrooted gene splits and distances across multicopy families. */
#include "species_projection.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "global/hash_functions_generators.h"
void
crpx_species_projection_free (crpx_species_projection *projection)
{
  if (!projection) return;
  for (size_t i = 0; i < projection->count; i++) crpx_bipartition_free (projection->rows[i].side);
  crpx_bipartition_free (projection->present);
  free (projection->rows);
  free (projection);
}

/* Hash only after canonicalisation. All rows in a family share the same observed species. */
static crpx_status
record_species_split (crpx_species_projection *projection, crpx_bipartition_t side, size_t *slots, size_t capacity)
{
  size_t word_count;
  const uint64_t *words = crpx_bipartition_words (side, &word_count);
  uint64_t hash = 0;
  for (size_t j = 0; j < word_count; j++) hash = crpx_hashint_splitmix64 (hash ^ words[j]);
  size_t slot = hash % capacity;
  while (slots[slot]) {
    crpx_species_split *row = &projection->rows[slots[slot] - 1];
    if (crpx_bipartition_equal (side, row->side)) { row->multiplicity++; return CRPX_OK; }
    slot = (slot + 1) % capacity;
  }
  crpx_status status = crpx_bipartition_clone (side, &projection->rows[projection->count].side);
  if (status != CRPX_OK) return status;
  projection->rows[projection->count].multiplicity = 1;
  slots[slot] = ++projection->count;
  return CRPX_OK;
}

/* One gene edge yields at most two species splits. Reserve two result slots and four hash slots per edge
   so the hash table stays at most half full, even when paralogs give two distinct projections per edge. */
static crpx_status
build_species_projection (const struct crpx_bipartition_struct *single, const crpx_splitset *set, const size_t *map,
                          size_t species, crpx_species_projection **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if ((!single && !set) || !map || !species) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t gene_tips = single ? crpx_bipartition_size (single) : crpx_splitset_taxa (set);
  size_t edge_count = single ? 1 : crpx_splitset_count (set);
  if (edge_count > SIZE_MAX / 2 / sizeof (crpx_species_split) || edge_count > SIZE_MAX / 4 / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_species_projection *projection = calloc (1, sizeof *projection);
  crpx_bipartition_t sides[2] = {NULL, NULL};
  size_t *slots = edge_count ? calloc (4 * edge_count, sizeof (size_t)) : NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!projection ||
      (edge_count && (!slots || !(projection->rows = calloc (2 * edge_count, sizeof *projection->rows)))))
    goto done;
  status = crpx_bipartition_new (species, &projection->present);
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < gene_tips; i++) {
    if (map[i] == SIZE_MAX) continue;
    status = crpx_bipartition_set (projection->present, map[i], true);
    if (status != CRPX_OK) goto done;
  }
  for (size_t j = 0; j < 2; j++) {
    status = crpx_bipartition_new (species, &sides[j]);
    if (status != CRPX_OK) goto done;
  }
  for (size_t edge = 0; edge < edge_count; edge++) {
    const struct crpx_bipartition_struct *gene_split = single ? single : crpx_splitset_get (set, edge);
    const uint64_t *words = crpx_bipartition_words (gene_split, NULL);
    crpx_bipartition_clear (sides[0]);
    crpx_bipartition_clear (sides[1]);
    /* Copies on opposite sides contribute to both candidate species sets. */
    for (size_t i = 0; i < gene_tips; i++)
      if (map[i] != SIZE_MAX) crpx_bipartition_set (sides[(words[i / 64] >> (i % 64)) & 1], map[i], true);
    for (size_t j = 0; j < 2; j++) {
      crpx_bipartition_canonicalise_masked (sides[j], projection->present);
      if (crpx_bipartition_count (sides[j]) < 2) continue;
      if (j && crpx_bipartition_equal (sides[0], sides[1])) continue;
      status = record_species_split (projection, sides[j], slots, 4 * edge_count);
      if (status != CRPX_OK) goto done;
    }
  }
done:
  free (slots);
  for (size_t j = 0; j < 2; j++) crpx_bipartition_free (sides[j]);
  if (status) crpx_species_projection_free (projection);
  else *out = projection;
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_species_projection_new_from_gene_split (const struct crpx_bipartition_struct *gene, const size_t *map,
                                             size_t species, crpx_species_projection **out)
{ return build_species_projection (gene, NULL, map, species, out); }

crpx_status
crpx_species_projection_new_from_gene_splitset (const crpx_splitset *gene, const size_t *map, size_t species,
                                                crpx_species_projection **out)
{ return build_species_projection (NULL, gene, map, species, out); }

crpx_status
crpx_species_projection_sum_family_support (const struct crpx_bipartition_struct *candidate,
                                            const crpx_species_projection *const *families, const double *weights,
                                            size_t count, double *support)
{
  if (!candidate || !support || (count && !families)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double support_weight = 0;
  for (size_t i = 0; i < count; ++i) {
    const crpx_species_projection *family = families[i];
    double weight = weights ? weights[i] : 1;
    if (!family || !family->present || crpx_bipartition_size (candidate) != crpx_bipartition_size (family->present) ||
        !isfinite (weight) || weight < 0)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < family->count; ++j)
      if (crpx_bipartition_same_split_masked (candidate, family->rows[j].side, family->present)) {
        support_weight += weight;
        break;
      }
  }
  if (!isfinite (support_weight)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *support = support_weight;
  return CRPX_OK;
}

struct family_pair {
  double mean, minimum, weight, scale;
  size_t count;
};
/* In single-copy families each pair contributes one distance. Allocate the additional
   statistics below only when a species has multiple copies in a family. */
struct copy_statistics {
  double min_of_means, mean_of_minima, pooled_mean, pooled_weight;
};
struct local_pair {
  size_t count;
  double mean, min;
};
struct crpx_family_distances {
  size_t species;
  struct family_pair *pairs;
  struct local_pair *local;
  struct copy_statistics *copies;
  bool *seen;
};
static size_t
species_pair_index (size_t i, size_t j)
{ return i > j ? i * (i - 1) / 2 + j : j * (j - 1) / 2 + i; }
crpx_status
crpx_family_distances_new (size_t species, crpx_family_distances **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!species || species > SIZE_MAX / species || species * (species - 1) / 2 > SIZE_MAX / sizeof (struct family_pair))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_family_distances *accumulator = calloc (1, sizeof *accumulator);
  if (!accumulator || !(accumulator->seen = malloc (species * sizeof (bool))) ||
      (species > 1 && !(accumulator->pairs = calloc (species * (species - 1) / 2, sizeof *accumulator->pairs)))) {
    crpx_family_distances_free (accumulator);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  accumulator->species = species;
  *out = accumulator;
  return CRPX_OK;
}
void
crpx_family_distances_free (crpx_family_distances *accumulator)
{
  if (accumulator) {
    free (accumulator->pairs);
    free (accumulator->local);
    free (accumulator->copies);
    free (accumulator->seen);
    free (accumulator);
  }
}
static void
add_family_pair (crpx_family_distances *accumulator, size_t k, double mean, double minimum, size_t copy_pairs,
                 double weight)
{
  struct family_pair *pair = accumulator->pairs + k;
  struct copy_statistics *extra = accumulator->copies ? accumulator->copies + k : NULL;
  /* Scale weights before multiplying by copy counts. */
  if (weight > pair->scale) {
    double factor = pair->scale / weight;
    pair->weight *= factor;
    if (extra) extra->pooled_weight *= factor;
    pair->scale = weight;
  }
  double scaled_weight = weight / pair->scale;
  pair->weight += scaled_weight;
  double fraction = scaled_weight / pair->weight;
  if (extra) {
    double pair_weight = scaled_weight * copy_pairs;
    extra->pooled_weight += pair_weight;
    extra->pooled_mean += (mean - extra->pooled_mean) * (pair_weight / extra->pooled_weight);
    extra->mean_of_minima += (minimum - extra->mean_of_minima) * fraction;
    if (!pair->count || mean < extra->min_of_means) extra->min_of_means = mean;
  }
  pair->mean += (mean - pair->mean) * fraction;
  if (!pair->count || minimum < pair->minimum) pair->minimum = minimum;
  pair->count++;
}
crpx_status
crpx_family_distances_add (crpx_family_distances *accumulator, const struct crpx_distance_matrix_struct *genes,
                           const size_t *map, double weight, bool *paralogs)
{
  if (!accumulator || !genes || !map || !isfinite (weight) || weight < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t gene_tips = crpx_distance_matrix_size (genes), species = accumulator->species,
         count = species * (species - 1) / 2;
  memset (accumulator->seen, 0, species * sizeof (bool));
  bool has_paralogs = false;
  for (size_t i = 0; i < gene_tips; i++) if (map[i] != SIZE_MAX) {
    if (map[i] >= species) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
    has_paralogs |= accumulator->seen[map[i]];
    accumulator->seen[map[i]] = true;
  }
  if (paralogs) *paralogs = has_paralogs;
  if (!weight || !count) return CRPX_OK;
  if (has_paralogs && !accumulator->local) {
    accumulator->local = calloc (count, sizeof *accumulator->local);
    accumulator->copies = calloc (count, sizeof *accumulator->copies);
    if (!accumulator->local || !accumulator->copies) {
      free (accumulator->local);
      free (accumulator->copies);
      accumulator->local = NULL;
      accumulator->copies = NULL;
      return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    }
    /* Every earlier family had one distance per observed pair. Its minima and means therefore coincide. */
    for (size_t k = 0; k < count; ++k) {
      const struct family_pair *pair = accumulator->pairs + k;
      accumulator->copies[k] = (struct copy_statistics){pair->minimum, pair->mean, pair->mean, pair->weight};
    }
  }
  const double *distances = crpx_distance_matrix_data (genes, NULL);
  for (size_t i = 1, t = 0; i < gene_tips; i++)
    for (size_t j = 0; j < i; j++, t++) {
      if (map[i] == SIZE_MAX || map[j] == SIZE_MAX || map[i] == map[j] || isnan (distances[t])) continue;
      size_t k = species_pair_index (map[i], map[j]);
      /* A one-to-one map contributes directly without a local triangle or a second pass. */
      if (!has_paralogs) add_family_pair (accumulator, k, distances[t], distances[t], 1, weight);
      else {
        struct local_pair *pair = accumulator->local + k;
        if (!pair->count || distances[t] < pair->min) pair->min = distances[t];
        pair->mean += (distances[t] - pair->mean) / ++pair->count;
      }
    }
  if (has_paralogs)
    for (size_t k = 0; k < count; k++) {
      struct local_pair *pair = accumulator->local + k;
      if (pair->count) {
        add_family_pair (accumulator, k, pair->mean, pair->min, pair->count, weight);
        *pair = (struct local_pair){0};
      }
    }
  return CRPX_OK;
}
crpx_status
crpx_family_distances_export (const crpx_family_distances *accumulator, crpx_family_statistic within,
                              crpx_across_statistic across, crpx_distance_matrix_t result, size_t *coverage)
{
  if (!accumulator || !result || crpx_distance_matrix_size (result) != accumulator->species ||
      (unsigned)within > CRPX_FAMILY_POOLED || (unsigned)across > CRPX_ACROSS_MINIMUM)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 1, t = 0; i < accumulator->species; i++)
    for (size_t j = 0; j < i; j++, t++) {
      const struct family_pair *pair = accumulator->pairs + t;
      if (coverage) coverage[t] = pair->count;
      double value = across == CRPX_ACROSS_MINIMUM ? pair->minimum : pair->mean;
      if (accumulator->copies) {
        const struct copy_statistics *extra = accumulator->copies + t;
        if (across == CRPX_ACROSS_MINIMUM && within == CRPX_FAMILY_MEAN) value = extra->min_of_means;
        if (across == CRPX_ACROSS_MEAN && within == CRPX_FAMILY_MINIMUM) value = extra->mean_of_minima;
        if (across == CRPX_ACROSS_MEAN && within == CRPX_FAMILY_POOLED) value = extra->pooled_mean;
      }
      crpx_status status = crpx_distance_matrix_set (result, i, j, pair->count ? value : NAN);
      if (status) return status;
    }
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_species_edge_projection (const struct crpx_bipartition_struct *gene, const size_t *map, size_t species,
                              crpx_species_projection **out)
{ return crpx_species_projection_new_from_gene_split (gene, map, species, out); }

crpx_status
crpx_species_splitset_projection (const crpx_splitset *gene, const size_t *map, size_t species,
                                  crpx_species_projection **out)
{ return crpx_species_projection_new_from_gene_splitset (gene, map, species, out); }

crpx_status
crpx_species_projection_support (const struct crpx_bipartition_struct *candidate,
                                 const crpx_species_projection *const *families, const double *weights, size_t count,
                                 double *support)
{ return crpx_species_projection_sum_family_support (candidate, families, weights, count, support); }
