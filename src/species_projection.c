/* SPDX-License-Identifier: MIT */
/* Species projection of unrooted gene splits and distances across multicopy families. */
#include "species_projection.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "global/hash_functions_generators.h"
void
crpx_species_projection_free (crpx_species_projection *s)
{
  if (!s) return;
  for (size_t i = 0; i < s->count; i++) crpx_bipartition_free (s->rows[i].side);
  crpx_bipartition_free (s->present);
  free (s->rows);
  free (s);
}

/* Hash only after canonicalisation. All rows in a family share the same observed species. */
static crpx_status
record_side (crpx_species_projection *s, crpx_bipartition_t side, size_t *slots, size_t capacity)
{
  size_t n;
  const uint64_t *words = crpx_bipartition_words (side, &n);
  uint64_t hash = 0;
  for (size_t j = 0; j < n; j++) hash = crpx_hashint_splitmix64 (hash ^ words[j]);
  size_t h = hash % capacity;
  while (slots[h]) {
    crpx_species_split *row = &s->rows[slots[h] - 1];
    if (crpx_bipartition_equal (side, row->side)) { row->multiplicity++; return CRPX_OK; }
    h = (h + 1) % capacity;
  }
  crpx_status status = crpx_bipartition_clone (side, &s->rows[s->count].side);
  if (status != CRPX_OK) return status;
  s->rows[s->count].multiplicity = 1;
  slots[h] = ++s->count;
  return CRPX_OK;
}

static crpx_status
projection (const struct crpx_bipartition_struct *single, const crpx_splitset *set, const size_t *map, size_t species,
            crpx_species_projection **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if ((!single && !set) || !map || !species) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = single ? crpx_bipartition_size (single) : crpx_splitset_taxa (set);
  size_t m = single ? 1 : crpx_splitset_count (set);
  if (m > SIZE_MAX / 2 / sizeof (crpx_species_split) || m > SIZE_MAX / 4 / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_species_projection *s = calloc (1, sizeof *s);
  crpx_bipartition_t sides[2] = {NULL, NULL};
  size_t *slots = m ? calloc (4 * m, sizeof (size_t)) : NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!s || (m && (!slots || !(s->rows = calloc (2 * m, sizeof *s->rows))))) goto done;
  status = crpx_bipartition_new (species, &s->present);
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < n; i++) {
    if (map[i] == SIZE_MAX) continue;
    status = crpx_bipartition_set (s->present, map[i], true);
    if (status != CRPX_OK) goto done;
  }
  for (size_t j = 0; j < 2; j++) {
    status = crpx_bipartition_new (species, &sides[j]);
    if (status != CRPX_OK) goto done;
  }
  for (size_t r = 0; r < m; r++) {
    const struct crpx_bipartition_struct *bits = single ? single : crpx_splitset_get (set, r);
    const uint64_t *w = crpx_bipartition_words (bits, NULL);
    crpx_bipartition_clear (sides[0]);
    crpx_bipartition_clear (sides[1]);
    /* Copies on opposite sides contribute to both candidate species sets. */
    for (size_t i = 0; i < n; i++)
      if (map[i] != SIZE_MAX) crpx_bipartition_set (sides[(w[i / 64] >> (i % 64)) & 1], map[i], true);
    for (size_t j = 0; j < 2; j++) {
      crpx_bipartition_canonicalise_masked (sides[j], s->present);
      if (crpx_bipartition_count (sides[j]) < 2) continue;
      if (j && crpx_bipartition_equal (sides[0], sides[1])) continue;
      status = record_side (s, sides[j], slots, 4 * m);
      if (status != CRPX_OK) goto done;
    }
  }
done:
  free (slots);
  for (size_t j = 0; j < 2; j++) crpx_bipartition_free (sides[j]);
  if (status) crpx_species_projection_free (s);
  else *out = s;
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_species_edge_projection (const struct crpx_bipartition_struct *gene, const size_t *map, size_t species,
                              crpx_species_projection **out)
{ return projection (gene, NULL, map, species, out); }

crpx_status
crpx_species_splitset_projection (const crpx_splitset *gene, const size_t *map, size_t species,
                                  crpx_species_projection **out)
{ return projection (NULL, gene, map, species, out); }

crpx_status
crpx_species_projection_support (const struct crpx_bipartition_struct *candidate,
                                 const crpx_species_projection *const *families, const double *weights, size_t count,
                                 double *support)
{
  if (!candidate || !support || (count && !families)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double total = 0;
  for (size_t i = 0; i < count; ++i) {
    const crpx_species_projection *f = families[i];
    double weight = weights ? weights[i] : 1;
    if (!f || !f->present || crpx_bipartition_size (candidate) != crpx_bipartition_size (f->present) ||
        !isfinite (weight) || weight < 0)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < f->count; ++j)
      if (crpx_bipartition_same_split_masked (candidate, f->rows[j].side, f->present)) { total += weight; break; }
  }
  if (!isfinite (total)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *support = total;
  return CRPX_OK;
}

struct family_pair {
  double mean, minimum, weight, scale;
  size_t count;
};
/* The other estimators coincide until a family contains duplicated species. */
struct copy_statistics {
  double min_mean, mean_min, pooled, pool_weight;
};
struct local_pair {
  size_t count;
  double mean, min;
};
struct crpx_family_distances {
  size_t n;
  struct family_pair *pairs;
  struct local_pair *local;
  struct copy_statistics *copies;
  bool *seen;
};
static size_t
index_pair (size_t i, size_t j)
{ return i > j ? i * (i - 1) / 2 + j : j * (j - 1) / 2 + i; }
crpx_status
crpx_family_distances_new (size_t n, crpx_family_distances **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!n || n > SIZE_MAX / n || n * (n - 1) / 2 > SIZE_MAX / sizeof (struct family_pair))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_family_distances *f = calloc (1, sizeof *f);
  if (!f || !(f->seen = malloc (n * sizeof (bool))) ||
      (n > 1 && !(f->pairs = calloc (n * (n - 1) / 2, sizeof *f->pairs)))) {
    crpx_family_distances_free (f);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  f->n = n;
  *out = f;
  return CRPX_OK;
}
void
crpx_family_distances_free (crpx_family_distances *f)
{
  if (f) {
    free (f->pairs);
    free (f->local);
    free (f->copies);
    free (f->seen);
    free (f);
  }
}
static void
add_pair (crpx_family_distances *f, size_t k, double mean, double minimum, size_t copies, double weight)
{
  struct family_pair *p = f->pairs + k;
  struct copy_statistics *c = f->copies ? f->copies + k : NULL;
  /* Scale weights before multiplying by copy counts. */
  if (weight > p->scale) {
    double factor = p->scale / weight;
    p->weight *= factor;
    if (c) c->pool_weight *= factor;
    p->scale = weight;
  }
  double scaled_weight = weight / p->scale;
  p->weight += scaled_weight;
  double fraction = scaled_weight / p->weight;
  if (c) {
    double pooled = scaled_weight * copies;
    c->pool_weight += pooled;
    c->pooled += (mean - c->pooled) * (pooled / c->pool_weight);
    c->mean_min += (minimum - c->mean_min) * fraction;
    if (!p->count || mean < c->min_mean) c->min_mean = mean;
  }
  p->mean += (mean - p->mean) * fraction;
  if (!p->count || minimum < p->minimum) p->minimum = minimum;
  p->count++;
}
crpx_status
crpx_family_distances_add (crpx_family_distances *f, const struct crpx_distance_matrix_struct *genes, const size_t *map,
                           double weight, bool *paralogs)
{
  if (!f || !genes || !map || !isfinite (weight) || weight < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t g = crpx_distance_matrix_size (genes), n = f->n, count = n * (n - 1) / 2;
  memset (f->seen, 0, n * sizeof (bool));
  bool repeated = false;
  for (size_t i = 0; i < g; i++) if (map[i] != SIZE_MAX) {
    if (map[i] >= n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
    repeated |= f->seen[map[i]];
    f->seen[map[i]] = true;
  }
  if (paralogs) *paralogs = repeated;
  if (!weight || !count) return CRPX_OK;
  if (repeated && !f->local) {
    f->local = calloc (count, sizeof *f->local);
    f->copies = calloc (count, sizeof *f->copies);
    if (!f->local || !f->copies) {
      free (f->local);
      free (f->copies);
      f->local = NULL;
      f->copies = NULL;
      return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    }
    for (size_t k = 0; k < count; ++k) {
      const struct family_pair *p = f->pairs + k;
      f->copies[k] = (struct copy_statistics){p->minimum, p->mean, p->mean, p->weight};
    }
  }
  const double *d = crpx_distance_matrix_data (genes, NULL);
  for (size_t i = 1, t = 0; i < g; i++)
    for (size_t j = 0; j < i; j++, t++) {
      if (map[i] == SIZE_MAX || map[j] == SIZE_MAX || map[i] == map[j] || isnan (d[t])) continue;
      size_t k = index_pair (map[i], map[j]);
      /* A one-to-one map contributes directly without a local triangle or a second pass. */
      if (!repeated) add_pair (f, k, d[t], d[t], 1, weight);
      else {
        struct local_pair *p = f->local + k;
        if (!p->count || d[t] < p->min) p->min = d[t];
        p->mean += (d[t] - p->mean) / ++p->count;
      }
    }
  if (repeated)
    for (size_t k = 0; k < count; k++) {
      struct local_pair *p = f->local + k;
      if (p->count) {
        add_pair (f, k, p->mean, p->min, p->count, weight);
        *p = (struct local_pair){0};
      }
    }
  return CRPX_OK;
}
crpx_status
crpx_family_distances_export (const crpx_family_distances *f, crpx_family_statistic within,
                              crpx_across_statistic across, crpx_distance_matrix_t result, size_t *coverage)
{
  if (!f || !result || crpx_distance_matrix_size (result) != f->n || (unsigned)within > CRPX_FAMILY_POOLED ||
      (unsigned)across > CRPX_ACROSS_MINIMUM)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 1, t = 0; i < f->n; i++)
    for (size_t j = 0; j < i; j++, t++) {
      const struct family_pair *p = f->pairs + t;
      if (coverage) coverage[t] = p->count;
      double value = across == CRPX_ACROSS_MINIMUM ? p->minimum : p->mean;
      if (f->copies) {
        const struct copy_statistics *c = f->copies + t;
        if (across == CRPX_ACROSS_MINIMUM && within == CRPX_FAMILY_MEAN) value = c->min_mean;
        if (across == CRPX_ACROSS_MEAN && within == CRPX_FAMILY_MINIMUM) value = c->mean_min;
        if (across == CRPX_ACROSS_MEAN && within == CRPX_FAMILY_POOLED) value = c->pooled;
      }
      crpx_status s = crpx_distance_matrix_set (result, i, j, p->count ? value : NAN);
      if (s) return s;
    }
  return CRPX_OK;
}
