/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Conditional division probabilities, empirical frequencies and stochastic greedy reconstruction. Each mode reads the same immutable tree
   summary. */
#include "tree_distribution.h"
#include "quartet_distance.h"
#include "topology_distance.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct crpx_tree_ccp_workspace {
  uint64_t *masks;
  size_t *clades;
  size_t node_capacity, mask_capacity;
  crpx_tree_workspace *traversal;
};

void
crpx_tree_ccp_workspace_clear (crpx_tree_ccp_workspace *workspace)
{
  if (!workspace) return;
  free (workspace->masks);
  free (workspace->clades);
  crpx_tree_workspace_free (workspace->traversal);
  memset (workspace, 0, sizeof (*workspace));
}

void
crpx_tree_ccp_workspace_free (crpx_tree_ccp_workspace *workspace)
{
  if (!workspace) return;
  crpx_tree_ccp_workspace_clear (workspace);
  free (workspace);
}

crpx_status
crpx_tree_ccp_workspace_new (crpx_tree_ccp_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}

static crpx_status
prepare_tree (const crpx_tree_summary *model, const crpx_tree *tree, const crpx_node_id *tips,
              crpx_tree_ccp_workspace *workspace)
{
  size_t nodes = crpx_tree_node_count (tree), taxa = crpx_tree_summary_taxa (model), words = (taxa + 63) / 64;
  crpx_status status;
  if (tree && !crpx_tree_is_rooted (tree)) return crpx_tree_require_rooted (tree);
  if (!tree || !tips || crpx_tree_leaf_count (tree) != taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (nodes > SIZE_MAX / words / sizeof (uint64_t) || nodes > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (nodes > workspace->node_capacity) {
    size_t *clades = realloc (workspace->clades, nodes * sizeof (*clades));
    if (!clades) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->clades = clades;
    workspace->node_capacity = nodes;
  }
  size_t mask_words = nodes * words;
  if (mask_words > workspace->mask_capacity) {
    uint64_t *masks = realloc (workspace->masks, mask_words * sizeof (*masks));
    if (!masks) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->masks = masks;
    workspace->mask_capacity = mask_words;
  }
  if (!workspace->traversal) {
    status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace->traversal);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  status = crpx_tree_workspace_refresh (workspace->traversal, tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  memset (workspace->masks, 0, mask_words * sizeof (*workspace->masks));
  for (size_t i = 0; i < nodes; i++) workspace->clades[i] = SIZE_MAX;
  for (size_t taxon = 0; taxon < taxa; taxon++) {
    crpx_node_id node = tips[taxon];
    if (node >= nodes || crpx_tree_first_child (tree, node) != CRPX_NODE_NONE || workspace->clades[node] != SIZE_MAX)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    workspace->clades[node] = taxon;
    workspace->masks[(size_t)node * words + taxon / 64] |= UINT64_C (1) << (taxon % 64);
  }
  const crpx_node_id *order = crpx_tree_workspace_postorder (workspace->traversal);
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = order[i], left = crpx_tree_first_child (tree, node);
    if (left == CRPX_NODE_NONE) continue;
    crpx_node_id right = crpx_tree_next_sibling (tree, left);
    if (right == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, right) != CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    for (size_t word = 0; word < words; word++)
      workspace->masks[(size_t)node * words + word] =
          workspace->masks[(size_t)left * words + word] | workspace->masks[(size_t)right * words + word];
  }
  return CRPX_OK;
}

crpx_status
crpx_tree_ccp_log_probability_oriented (const crpx_tree_summary *model, const crpx_tree *tree, const crpx_node_id *tips,
                                        crpx_tree_ccp_workspace *workspace, double *log_probability)
{
  if (!model || !workspace || !log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_summary_has_ccp (model)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_status status = prepare_tree (model, tree, tips, workspace);
  double result = 0;
  if (status == CRPX_OK) {
    size_t words = (crpx_tree_summary_taxa (model) + 63) / 64;
    const crpx_node_id *order = crpx_tree_workspace_postorder (workspace->traversal);
    for (size_t i = 0; i < crpx_tree_node_count (tree); ++i) {
      crpx_node_id node = order[i], left = crpx_tree_first_child (tree, node);
      size_t id = crpx_tree_summary_find_component (model, workspace->masks + (size_t)node * words, words);
      workspace->clades[node] = id;
      if (id == SIZE_MAX) { result = -INFINITY; break; }
      if (left == CRPX_NODE_NONE) continue;
      crpx_node_id right = crpx_tree_next_sibling (tree, left);
      size_t left_id = workspace->clades[left], right_id = workspace->clades[right];
      crpx_tree_component parent;
      crpx_tree_summary_component (model, id, &parent);
      /* A conditional division is an unordered pair of child components.
         Both can occur separately without this division ever occurring. */
      size_t division_id = parent.first_division;
      while (division_id != SIZE_MAX) {
        crpx_tree_division division;
        crpx_tree_summary_division (model, division_id, &division);
        if ((division.left == left_id && division.right == right_id) ||
            (division.left == right_id && division.right == left_id)) {
          result += log (division.weight) - log (parent.weight);
          break;
        }
        division_id = division.next;
      }
      if (division_id == SIZE_MAX) { result = -INFINITY; break; }
    }
  }
  if (workspace->traversal) crpx_tree_workspace_reset (workspace->traversal);
  if (status == CRPX_OK) *log_probability = result;
  return CRPX_REPORT_STATUS (status);
}

typedef struct {
  size_t component;
  crpx_node_id parent;
} pending_component;

/* Descending through two disjoint children partitions the remaining taxa at every step. */
static crpx_status
sample_ccp (const crpx_tree_summary *model, crpx_uniform_function uniform, void *state, crpx_tree **out,
            double *log_probability)
{
  size_t taxa = crpx_tree_summary_taxa (model), used = 1;
  if (taxa > SIZE_MAX / sizeof (pending_component)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  pending_component *pending = malloc (taxa * sizeof (*pending));
  if (!pending) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  pending[0] = (pending_component){crpx_tree_summary_full_component (model), CRPX_NODE_NONE};
  double result = 0;
  crpx_status status = crpx_tree_new (out);
  if (status == CRPX_OK) status = crpx_tree_reserve (*out, 2 * taxa - 1);
  while (status == CRPX_OK && used) {
    pending_component current = pending[--used];
    crpx_tree_component parent;
    crpx_tree_summary_component (model, current.component, &parent);
    crpx_node_id node;
    status = crpx_tree_add_node (*out, current.parent, &node);
    if (status != CRPX_OK) break;
    if (parent.taxa == 1) {
      size_t word = 0, bit = 0;
      while (!parent.mask[word]) ++word;
      while (!((parent.mask[word] >> bit) & 1)) ++bit;
      status = crpx_tree_set_label (*out, node, crpx_tree_summary_label (model, 64 * word + bit));
      continue;
    }
    crpx_tree_division division;
    crpx_tree_summary_division (model, parent.first_division, &division);
    if (division.next != SIZE_MAX) {
      double draw;
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) break;
      long double remaining = (long double)draw * parent.weight;
      while (division.next != SIZE_MAX && remaining >= division.weight) {
        remaining -= division.weight;
        crpx_tree_summary_division (model, division.next, &division);
      }
    }
    if (log_probability) result += log (division.weight) - log (parent.weight);
    pending[used++] = (pending_component){division.right, node};
    pending[used++] = (pending_component){division.left, node};
  }
  free (pending);
  if (status == CRPX_OK) status = crpx_tree_set_rooted (*out, crpx_tree_summary_is_rooted (model));
  if (status == CRPX_OK && log_probability) *log_probability = result;
  return CRPX_REPORT_STATUS (status);
}

void
crpx_tree_sampling_options_init (crpx_tree_sampling_options *options)
{
  if (options) options->max_quartets = 100000;
}

static double
entry_probability (const crpx_tree_summary *model, size_t index)
{ return crpx_tree_summary_entry_weight (model, index) / crpx_tree_summary_total_weight (model); }

crpx_status
crpx_tree_distribution_entry_probability (const crpx_tree_summary *model, size_t entry, double *probability)
{
  if (!model || !probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (entry >= crpx_tree_summary_entries (model)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *probability = entry_probability (model, entry);
  return CRPX_OK;
}

/* Match named leaves to the prepared taxon order. Duplicate/missing tips fail even for a zero-probability candidate. */
static crpx_status
map_tips (const crpx_tree_summary *model, const crpx_tree *tree, crpx_node_id *tips)
{
  if (!tree || crpx_tree_leaf_count (tree) != crpx_tree_summary_taxa (model))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t taxon = 0; taxon < crpx_tree_summary_taxa (model); taxon++) tips[taxon] = CRPX_NODE_NONE;
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    if (crpx_tree_first_child (tree, (crpx_node_id)i) != CRPX_NODE_NONE) continue;
    const char *label = crpx_tree_get_label (tree, (crpx_node_id)i);
    if (!label || !*label) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    size_t taxon = crpx_tree_summary_find_label_index (model, label);
    if (taxon == SIZE_MAX || tips[taxon] != CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    tips[taxon] = (crpx_node_id)i;
  }
  return CRPX_OK;
}

crpx_status
crpx_tree_distribution_log_probability (const crpx_tree_summary *model, crpx_tree_sample_mode mode,
                                        const crpx_tree *tree, double *log_probability)
{
  if (!model || !tree || !log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_summary_entries (model)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (crpx_tree_is_rooted (tree) != crpx_tree_summary_is_rooted (model))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (mode != CRPX_TREE_SAMPLE_EMPIRICAL && mode != CRPX_TREE_SAMPLE_CCP)
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_node_id *tips = malloc (crpx_tree_summary_taxa (model) * sizeof (*tips));
  if (!tips) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = map_tips (model, tree, tips);
  double result = -INFINITY;
  if (status == CRPX_OK && mode == CRPX_TREE_SAMPLE_EMPIRICAL) {
    long double weight = 0;
    for (size_t i = 0; i < crpx_tree_summary_entries (model); i++) {
      size_t distance;
      status = crpx_tree_rf_distance (crpx_tree_summary_entry (model, i), tree, crpx_tree_summary_is_rooted (model),
                                      &distance);
      if (status != CRPX_OK) break;
      if (!distance) weight += crpx_tree_summary_entry_weight (model, i);
    }
    if (weight > 0) result = (double)logl (weight) - log (crpx_tree_summary_total_weight (model));
  } else if (status == CRPX_OK) {
    if (!crpx_tree_summary_has_ccp (model)) status = CRPX_ERROR_UNSUPPORTED;
    else {
      crpx_tree *copy = NULL;
      const crpx_tree *oriented = tree;
      crpx_tree_ccp_workspace *workspace = NULL;
      if (!crpx_tree_summary_is_rooted (model)) {
        status = crpx_tree_summary_orient (model, tree, &copy);
        oriented = copy;
        if (status == CRPX_OK) status = map_tips (model, oriented, tips);
      }
      if (status == CRPX_OK) status = crpx_tree_ccp_workspace_new (&workspace);
      if (status == CRPX_OK)
        status = crpx_tree_ccp_log_probability_oriented (model, oriented, tips, workspace, &result);
      crpx_tree_ccp_workspace_free (workspace);
      crpx_tree_free (copy);
    }
  }
  free (tips);
  if (status == CRPX_OK) *log_probability = result;
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
select_entry (const crpx_tree_summary *model, crpx_uniform_function uniform, void *state, size_t *entry,
              double *log_frequency)
{
  double draw;
  crpx_status status = crpx_sample_uniform (uniform, state, &draw);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  return crpx_tree_summary_find_entry_by_quantile (model, draw, entry, log_frequency);
}

static unsigned
feature_quartet (const uint64_t *words, size_t a, size_t b, size_t c, size_t d)
{
  unsigned sa = (unsigned)((words[a / 64] >> (a % 64)) & 1), sb = (unsigned)((words[b / 64] >> (b % 64)) & 1);
  unsigned sc = (unsigned)((words[c / 64] >> (c % 64)) & 1), sd = (unsigned)((words[d / 64] >> (d % 64)) & 1);
  if (sa + sb + sc + sd != 2) return 0;
  return sa == sb ? 1 : (sa == sc ? 2 : 3);
}

/* One weighted input resolution per quartet is an unbiased empirical draw. The subsequent compatible-feature assembly remains heuristic. */
static crpx_status
quartet_preferences (const crpx_tree_summary *model, size_t budget, crpx_uniform_function uniform, void *state,
                     double *bias)
{
  size_t total = 0, features = crpx_tree_summary_feature_count (model), taxa = crpx_tree_summary_taxa (model);
  for (size_t a = 0; a < taxa; a++)
    for (size_t b = a + 1; b < taxa; b++)
      for (size_t c = b + 1; c < taxa; c++)
        for (size_t d = c + 1; d < taxa; d++) if (++total > budget) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_quartet_index **indices = calloc (crpx_tree_summary_entries (model), sizeof (*indices));
  crpx_node_id *tips = malloc (taxa * sizeof (*tips));
  if (!indices || !tips) { free (indices); free (tips); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < crpx_tree_summary_entries (model); i++) {
    if (!crpx_tree_summary_entry_weight (model, i)) continue;
    status = map_tips (model, crpx_tree_summary_entry (model, i), tips);
    if (status == CRPX_OK)
      status = crpx_quartet_index_new (crpx_tree_summary_entry (model, i), tips, taxa, indices + i);
    if (status != CRPX_OK) goto done;
  }
  for (size_t a = 0; a < taxa; a++)
    for (size_t b = a + 1; b < taxa; b++)
      for (size_t c = b + 1; c < taxa; c++)
        for (size_t d = c + 1; d < taxa; d++) {
          size_t entry;
          unsigned topology;
          status = select_entry (model, uniform, state, &entry, NULL);
          if (status == CRPX_OK) status = crpx_quartet_index_get_topology (indices[entry], a, b, c, d, &topology);
          if (status != CRPX_OK) goto done;
          if (!topology) continue;
          for (size_t feature = 0; feature < features; feature++) {
            const uint64_t *mask = crpx_tree_summary_feature_words (model, feature, NULL);
            unsigned displayed = feature_quartet (mask, a, b, c, d);
            if (displayed) bias[feature] += displayed == topology ? 1 : -1;
          }
        }
  if (total)
    for (size_t feature = 0; feature < features; feature++) bias[feature] *= 4.0 / total;
done:
  for (size_t i = 0; i < crpx_tree_summary_entries (model); i++) crpx_quartet_index_free (indices[i]);
  free (indices);
  free (tips);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
sample_features (const crpx_tree_summary *model, bool quartets, size_t budget, crpx_uniform_function uniform,
                 void *state, crpx_tree **out)
{
  size_t count = crpx_tree_summary_feature_count (model);
  if (count > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *priorities = count ? calloc (count, sizeof (*priorities)) : NULL;
  if (count && !priorities) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = CRPX_OK;
  if (quartets) status = quartet_preferences (model, budget, uniform, state, priorities);
  for (size_t i = 0; i < count && status == CRPX_OK; i++) {
    double draw;
    status = crpx_sample_uniform (uniform, state, &draw);
    if (status != CRPX_OK) break;
    if (!draw) draw = DBL_MIN;
    /* Gumbel priorities give a weighted permutation without repeated renormalisation. */
    priorities[i] += crpx_tree_summary_feature_log_support (model, i) - log (-log (draw));
  }
  if (status == CRPX_OK) status = crpx_tree_summary_build_greedy_consensus (model, priorities, out, NULL);
  free (priorities);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_distribution_sample (const crpx_tree_summary *model, crpx_tree_sample_mode mode,
                               const crpx_tree_sampling_options *options, crpx_uniform_function uniform, void *state,
                               crpx_tree **out, double *log_probability)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || !uniform) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (mode < CRPX_TREE_SAMPLE_EMPIRICAL || mode > CRPX_TREE_SAMPLE_QUARTETS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_summary_entries (model) && mode != CRPX_TREE_SAMPLE_SPLITS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (mode >= CRPX_TREE_SAMPLE_SPLITS && log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_status status;
  if (mode == CRPX_TREE_SAMPLE_EMPIRICAL) {
    size_t selected;
    double frequency;
    status = select_entry (model, uniform, state, &selected, log_probability ? &frequency : NULL);
    if (status == CRPX_OK) status = crpx_tree_clone (crpx_tree_summary_entry (model, selected), out);
    if (status == CRPX_OK && log_probability) *log_probability = frequency;
  } else if (mode == CRPX_TREE_SAMPLE_CCP) {
    if (!crpx_tree_summary_has_ccp (model)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    status = sample_ccp (model, uniform, state, out, log_probability);
  } else {
    crpx_tree_sampling_options defaults;
    crpx_tree_sampling_options_init (&defaults);
    status = sample_features (model, mode == CRPX_TREE_SAMPLE_QUARTETS,
                              options ? options->max_quartets : defaults.max_quartets, uniform, state, out);
  }
  if (status != CRPX_OK) { crpx_tree_free (*out); *out = NULL; }
  return CRPX_REPORT_STATUS (status);
}
