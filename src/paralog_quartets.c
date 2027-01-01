/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Zhang et al. (2020), ASTRAL-Pro, doi:10.1093/molbev/msaa139, Definitions 1–5. Rooting and event tags are supplied by the application. */
/* Prepare and score ASTRAL-Pro quartet classes from rooted, tagged multi-copy gene trees. */
#include "paralog_quartets.h"
#include "ancestry_index.h"
#include "hashtable.h"
#include "topology_counts_internal.h"
#include <string.h>
#include <stdlib.h>

void
crpx_paralog_quartets_free (crpx_paralog_quartets *quartets)
{
  if (!quartets) return;
  free (quartets->classes);
  free (quartets);
}

static int
compare_classes (const void *left, const void *right)
{
  const crpx_paralog_quartet_class *first = left, *second = right;
  for (size_t i = 0; i < 4; i++)
    if (first->species[i] != second->species[i]) return first->species[i] < second->species[i] ? -1 : 1;
  return first->anchor < second->anchor ? -1 : first->anchor != second->anchor;
}

typedef crpx_status (*copy_quartet_visitor) (void *, const crpx_paralog_quartet_class *, double);

/* Enumerate one copy from each of four distinct species. Optional event tags restrict the set
   to speciation-driven quartets. Both the original counts and weighted scores use this test. */
static crpx_status
visit_copy_quartets (const crpx_tree *gene, const size_t *species_of_node, size_t species_taxa,
                     const uint8_t *duplication_nodes, crpx_quartet_weight method, copy_quartet_visitor visit,
                     void *context)
{
  crpx_ancestry_index *ancestry = NULL;
  crpx_quartet_index *paths = NULL;
  crpx_quartet_weight_index *weighted = NULL;
  crpx_node_id *tips = NULL;
  crpx_status status;
  size_t nodes = crpx_tree_node_count (gene), tip_count = crpx_tree_leaf_count (gene);
  if (!gene || !species_of_node || !species_taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Duplication/speciation tags are directed ancestral events. */
  if (duplication_nodes && !crpx_tree_is_rooted (gene)) return crpx_tree_require_rooted (gene);
  if (tip_count > SIZE_MAX / sizeof (*tips)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = duplication_nodes ? crpx_ancestry_index_new (gene, &ancestry) : crpx_tree_validate (gene);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (duplication_nodes && !crpx_ancestry_index_is_binary (ancestry)) {
    status = CRPX_ERROR_UNSUPPORTED;
    goto done;
  }
  tips = malloc (tip_count * sizeof (*tips));
  if (!tips) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  size_t used = 0;
  for (size_t node = 0; node < nodes; node++) {
    if (crpx_tree_first_child (gene, (crpx_node_id)node) == CRPX_NODE_NONE) {
      if (species_of_node[node] >= species_taxa) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      tips[used++] = (crpx_node_id)node;
    } else if (duplication_nodes && duplication_nodes[node] > 1) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
  }
  /* A shared species below both children makes their LCA an invalid speciation. */
  if (duplication_nodes)
    for (size_t i = 0; i < tip_count; i++)
      for (size_t j = 0; j < i; j++)
        if (species_of_node[tips[i]] == species_of_node[tips[j]]) {
          crpx_node_id ancestor;
          status = crpx_ancestry_index_lca (ancestry, tips[i], tips[j], &ancestor);
          if (status != CRPX_OK) goto done;
          if (!duplication_nodes[ancestor]) {
            status = CRPX_ERROR_INVALID_ARGUMENT;
            goto done;
          }
        }
  if (tip_count < 4) goto done;
  if (method == CRPX_QUARTET_UNIT) status = crpx_quartet_index_new (gene, tips, tip_count, &paths);
  else status = crpx_quartet_weight_index_new (gene, tips, tip_count, true, &weighted);
  if (status != CRPX_OK) goto done;
  for (size_t a = 0; a < tip_count; a++)
    for (size_t b = a + 1; b < tip_count; b++)
      for (size_t c = b + 1; c < tip_count; c++)
        for (size_t d = c + 1; d < tip_count; d++) {
          size_t positions[4] = {a, b, c, d};
          /* Canonical species order also fixes the topology code's interpretation. */
          for (size_t i = 1; i < 4; i++) {
            size_t position = positions[i], j = i;
            while (j && species_of_node[tips[positions[j - 1]]] > species_of_node[tips[position]]) {
              positions[j] = positions[j - 1];
              j--;
            }
            positions[j] = position;
          }
          crpx_paralog_quartet_class record = {{0}, CRPX_NODE_NONE, 0};
          bool distinct = true;
          for (size_t i = 0; i < 4; i++) {
            record.species[i] = species_of_node[tips[positions[i]]];
            if (i && record.species[i] == record.species[i - 1]) distinct = false;
          }
          if (!distinct) continue;
          bool eligible = true;
          uint32_t deepest = 0;
          /* In the balanced case all triple LCAs coincide. In the unbalanced case the deepest triple excludes the outgroup and identifies
             anchor LCA. */
          for (size_t omitted = 0; duplication_nodes && omitted < 4; omitted++) {
            crpx_node_id ancestor = CRPX_NODE_NONE;
            for (size_t i = 0; i < 4; i++) if (i != omitted) {
              if (ancestor == CRPX_NODE_NONE) ancestor = tips[positions[i]];
              else {
                status = crpx_ancestry_index_lca (ancestry, ancestor, tips[positions[i]], &ancestor);
                if (status != CRPX_OK) goto done;
              }
            }
            if (duplication_nodes[ancestor]) { eligible = false; break; }
            uint32_t depth = crpx_ancestry_index_depth (ancestry, ancestor);
            if (record.anchor == CRPX_NODE_NONE || depth > deepest) { record.anchor = ancestor; deepest = depth; }
          }
          if (!eligible) continue;
          double weight = 1;
          if (weighted)
            status = crpx_quartet_get_resolution_weight (weighted, positions, method, &record.topology, &weight);
          else
            status = crpx_quartet_index_get_topology (paths, positions[0], positions[1], positions[2], positions[3],
                                                      &record.topology);
          if (status != CRPX_OK) goto done;
          status = visit (context, &record, weight);
          if (status) goto done;
        }
done:
  free (tips);
  crpx_quartet_weight_index_free (weighted);
  crpx_quartet_index_free (paths);
  crpx_ancestry_index_free (ancestry);
  return status;
}
typedef struct {
  crpx_paralog_quartets *quartets;
  size_t capacity;
} copy_records;
static crpx_status
save_copy_record (void *context, const crpx_paralog_quartet_class *record, double weight)
{
  (void)weight;
  copy_records *state = context;
  if (state->quartets->count == state->capacity) {
    size_t next = state->capacity ? state->capacity * 2 : 16;
    if (next < state->capacity || next > SIZE_MAX / sizeof (*state->quartets->classes)) { return CRPX_ERROR_OVERFLOW; }
    crpx_paralog_quartet_class *grown = realloc (state->quartets->classes, next * sizeof (*grown));
    if (!grown) return CRPX_ERROR_ALLOCATION;
    state->quartets->classes = grown;
    state->capacity = next;
  }
  state->quartets->classes[state->quartets->count++] = *record;
  return CRPX_OK;
}
crpx_status
crpx_paralog_quartets_new (const crpx_tree *gene, const size_t *species_of_node, size_t species_taxa,
                           const uint8_t *duplication_nodes, crpx_paralog_quartets **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!duplication_nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_paralog_quartets *quartets = calloc (1, sizeof (*quartets));
  if (!quartets) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  quartets->species_taxa = species_taxa;
  copy_records state = {quartets, 0};
  crpx_status status = visit_copy_quartets (gene, species_of_node, species_taxa, duplication_nodes, CRPX_QUARTET_UNIT,
                                            save_copy_record, &state);
  if (status) goto done;
  if (quartets->count > 1) qsort (quartets->classes, quartets->count, sizeof (*quartets->classes), compare_classes);
  size_t used = 0;
  for (size_t i = 0; i < quartets->count; i++) {
    if (used && !compare_classes (quartets->classes + used - 1, quartets->classes + i)) {
      if (quartets->classes[used - 1].topology != quartets->classes[i].topology) {
        status = CRPX_ERROR_TOPOLOGY;
        goto done;
      }
    } else quartets->classes[used++] = quartets->classes[i];
  }
  quartets->count = used;
  *out = quartets;
  quartets = NULL;
done:
  crpx_paralog_quartets_free (quartets);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_paralog_quartets_score (const crpx_paralog_quartets *quartets, const crpx_quartet_index *species,
                             crpx_paralog_quartet_score *score)
{ /* Score a candidate species topology against the classes prepared for this gene family. */
  crpx_paralog_quartet_score result = {0};
  if (!quartets || !species || !score || quartets->species_taxa != species->taxa)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < quartets->count; i++) {
    const crpx_paralog_quartet_class *record = quartets->classes + i;
    unsigned topology;
    crpx_status status = crpx_quartet_index_get_topology (species, record->species[0], record->species[1],
                                                          record->species[2], record->species[3], &topology);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    if (result.total == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    result.total++;
    if (!topology) result.unresolved_species++;
    else if (topology == record->topology) result.agreement++;
    else result.conflict++;
  }
  *score = result;
  return CRPX_OK;
}

typedef struct {
  uint64_t copies;
  long double mean, squared_deviations;
  double minimum, maximum;
} resolution_sample;
typedef struct {
  size_t tips[4];
  resolution_sample resolution[4];
} weighted_species_quartet;
struct crpx_gene_quartet_weights {
  size_t species, count;
  crpx_quartet_weight method;
  weighted_species_quartet *groups;
};
typedef struct {
  crpx_gene_quartet_weights *weights;
  crpx_hashtable_t table;
  size_t capacity;
} quartet_groups;

static crpx_status
collect_resolution_weights (void *context, const crpx_paralog_quartet_class *record, double weight)
{
  quartet_groups *builder = context;
  crpx_gene_quartet_weights *weights = builder->weights;
  size_t key[5];
  memcpy (key, record->species, sizeof (record->species));
  key[4] = record->anchor;
  bool found;
  uint64_t row;
  crpx_status s = crpx_hashtable_find (builder->table, key, sizeof (key), &found, &row);
  if (s) return s;
  if (!found) {
    if (weights->count == builder->capacity) {
      size_t next = builder->capacity ? builder->capacity * 2 : 8;
      if (next < builder->capacity || next > SIZE_MAX / sizeof (*weights->groups)) return CRPX_ERROR_OVERFLOW;
      weighted_species_quartet *groups = realloc (weights->groups, next * sizeof (*groups));
      if (!groups) return CRPX_ERROR_ALLOCATION;
      weights->groups = groups;
      builder->capacity = next;
    }
    row = weights->count++;
    weights->groups[row] = (weighted_species_quartet){0};
    memcpy (weights->groups[row].tips, key, sizeof (record->species));
    s = crpx_hashtable_put (builder->table, key, sizeof (key), row, NULL);
    if (s) return s;
  }
  resolution_sample *sample = weights->groups[row].resolution + record->topology;
  if (sample->copies == UINT64_MAX) return CRPX_ERROR_OVERFLOW;
  if (!sample->copies || weight < sample->minimum) sample->minimum = weight;
  if (weight > sample->maximum) sample->maximum = weight;
  /* Welford's recurrence preserves small within-class differences for the all-copies distance. */
  long double delta = weight - sample->mean;
  sample->mean += delta / ++sample->copies;
  sample->squared_deviations += delta * (weight - sample->mean);
  return CRPX_OK;
}

void
crpx_gene_quartet_weights_free (crpx_gene_quartet_weights *weights)
{
  if (weights) {
    free (weights->groups);
    free (weights);
  }
}

crpx_status
crpx_gene_quartet_weights_new (const crpx_tree *gene, const size_t *species_of_node, size_t species_taxa,
                               const uint8_t *tags, crpx_quartet_weight method, crpx_gene_quartet_weights **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (method < CRPX_QUARTET_UNIT || method > CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_gene_quartet_weights *weights = calloc (1, sizeof (*weights));
  if (!weights) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  weights->species = species_taxa;
  weights->method = method;
  quartet_groups builder = {weights, NULL, 0};
  crpx_status s = crpx_hashtable_new (8, 0, &builder.table);
  if (!s)
    s = visit_copy_quartets (gene, species_of_node, species_taxa, tags, method, collect_resolution_weights, &builder);
  crpx_hashtable_free (builder.table);
  if (s) crpx_gene_quartet_weights_free (weights);
  else *out = weights;
  return CRPX_REPORT_STATUS (s);
}

static crpx_status
score_copy_group (const resolution_sample samples[4], unsigned species_code, long double species_weight,
                  crpx_copy_quartet_policy policy, crpx_quartet_accumulator *sum)
{
  uint64_t copies = 0, most = 0;
  for (size_t i = 0; i < 4; ++i) {
    if (UINT64_MAX - copies < samples[i].copies) return CRPX_ERROR_OVERFLOW;
    copies += samples[i].copies;
    if (samples[i].copies > most) most = samples[i].copies;
  }
  if (policy == CRPX_COPY_QUARTETS_ALL) {
    if (UINT64_MAX - sum->comparisons < copies) return CRPX_ERROR_OVERFLOW;
    sum->comparisons += copies;
    for (size_t i = 0; i < 4; ++i) {
      const resolution_sample *sample = samples + i;
      long double norm = sample->mean * sample->mean + species_weight * species_weight;
      long double delta = sample->mean - species_weight;
      sum->bound += sample->squared_deviations + sample->copies * norm;
      sum->squared += sample->squared_deviations + sample->copies * (i == species_code ? delta * delta : norm);
    }
    return CRPX_OK;
  }
  bool plurality =
      policy == CRPX_COPY_QUARTETS_PLURALITY_SHARE_TIES || policy == CRPX_COPY_QUARTETS_PLURALITY_SKIP_TIES;
  unsigned winners = 0;
  for (size_t i = 0; i < 4; ++i) winners += samples[i].copies == most;
  if (policy == CRPX_COPY_QUARTETS_PLURALITY_SKIP_TIES && winners > 1) return CRPX_OK;
  if (sum->comparisons == UINT64_MAX) return CRPX_ERROR_OVERFLOW;
  ++sum->comparisons;
  for (size_t i = 0; i < 4; ++i) {
    const resolution_sample *sample = samples + i;
    long double value = sample->mean;
    if (policy == CRPX_COPY_QUARTETS_MINIMUM) value = sample->minimum;
    if (policy == CRPX_COPY_QUARTETS_MAXIMUM) value = sample->maximum;
    if (plurality) value = sample->copies == most ? value / winners : 0;
    else value *= (long double)sample->copies / copies;
    long double target = i == species_code ? species_weight : 0;
    sum->squared += (value - target) * (value - target);
    sum->bound += value * value + target * target;
  }
  return CRPX_OK;
}

crpx_status
crpx_gene_species_quartet_weight_distance (const crpx_gene_quartet_weights *gene,
                                           const crpx_quartet_weight_index *species, crpx_copy_quartet_policy policy,
                                           crpx_quartet_weight_distance *result)
{
  if (!gene || !species || !result || gene->species != crpx_quartet_weight_index_taxa (species) ||
      policy < CRPX_COPY_QUARTETS_ALL || policy > CRPX_COPY_QUARTETS_PLURALITY_SKIP_TIES)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_quartet_accumulator sum = {0};
  for (size_t i = 0; i < gene->count; ++i) {
    const weighted_species_quartet *group = gene->groups + i;
    unsigned resolution;
    double weight;
    crpx_status s = crpx_quartet_get_resolution_weight (species, group->tips, gene->method, &resolution, &weight);
    if (!s) s = score_copy_group (group->resolution, resolution, weight, policy, &sum);
    if (s) return CRPX_REPORT_STATUS (s);
  }
  return crpx_private_finish_quartet_weights (&sum, result);
}
