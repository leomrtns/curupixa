/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Fit reusable tree distributions and draw either observed or compatible reconstructed topologies. */
#include "treespace_sampling.h"
#include "amalgamation.h"
#include "tree_summary.h"
#include "quartet_distance.h"
#include "topology_distance.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct crpx_treespace_distribution {
  size_t count, taxa;
  bool rooted;
  const crpx_tree **trees;
  double *probabilities;
  crpx_tree_summary *features;
  crpx_amalgamation *ccp;
};

void
crpx_treespace_sampling_options_init (crpx_treespace_sampling_options *options)
{
  if (options) options->max_quartets = 100000;
}

void
crpx_treespace_distribution_free (crpx_treespace_distribution *model)
{
  if (!model) return;
  free (model->trees);
  free (model->probabilities);
  crpx_amalgamation_free (model->ccp);
  crpx_tree_summary_free (model->features);
  free (model);
}

size_t
crpx_treespace_distribution_entries (const crpx_treespace_distribution *model)
{
  return model ? model->count : 0;
}

bool
crpx_treespace_distribution_is_rooted (const crpx_treespace_distribution *model)
{
  return model && model->rooted;
}

bool
crpx_treespace_distribution_has_ccp (const crpx_treespace_distribution *model)
{
  return model && model->ccp;
}

crpx_status
crpx_treespace_distribution_entry_probability (const crpx_treespace_distribution *model, size_t entry,
                                               double *probability)
{
  if (!model || !probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (entry >= model->count) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *probability = model->probabilities[entry];
  return CRPX_OK;
}

/* Match named leaves to the prepared alphabetical taxon order. Duplicate/missing tips fail even for a zero-probability candidate. */
static crpx_status
map_tips (const crpx_treespace_distribution *model, const crpx_tree *tree, crpx_node_id *tips)
{
  if (!tree || crpx_tree_leaf_count (tree) != model->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t taxon = 0; taxon < model->taxa; taxon++) tips[taxon] = CRPX_NODE_NONE;
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    if (crpx_tree_first_child (tree, (crpx_node_id)i) != CRPX_NODE_NONE) continue;
    const char *label = crpx_tree_label (tree, (crpx_node_id)i);
    if (!label || !*label) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    size_t low = 0, high = model->taxa;
    while (low < high) {
      size_t middle = low + (high - low) / 2;
      if (strcmp (crpx_tree_summary_label (model->features, middle), label) < 0) low = middle + 1;
      else high = middle;
    }
    size_t taxon = low;
    if (taxon == model->taxa || strcmp (label, crpx_tree_summary_label (model->features, taxon)) ||
        tips[taxon] != CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    tips[taxon] = (crpx_node_id)i;
  }
  return CRPX_OK;
}

/* CCP needs binary oriented components. Keep empirical and feature modes available when polytomies prevent CCP fitting. */
static bool
is_binary (const crpx_tree *tree)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    crpx_node_id left = crpx_tree_first_child (tree, (crpx_node_id)i);
    if (left == CRPX_NODE_NONE) continue;
    crpx_node_id right = crpx_tree_next_sibling (tree, left);
    if (right == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, right) != CRPX_NODE_NONE) return false;
  }
  return true;
}

crpx_status
crpx_treespace_distribution_new (const crpx_tree_space *space, const double *likelihoods, bool log_likelihoods,
                                 crpx_treespace_distribution **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  size_t count = crpx_tree_space_size (space);
  if (!space || !count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (crpx_tree *) || count > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_treespace_distribution *model = calloc (1, sizeof (*model));
  double *factors = malloc (count * sizeof (*factors));
  crpx_tree **oriented = calloc (count, sizeof (*oriented));
  crpx_node_id **tips = calloc (count, sizeof (*tips));
  const char **labels = NULL;
  crpx_status status = CRPX_OK;
  if (!model || !factors || !oriented || !tips) { status = CRPX_ERROR_ALLOCATION; goto done; }
  model->count = count;
  model->rooted = crpx_tree_space_is_rooted (space);
  model->trees = calloc (count, sizeof (*model->trees));
  model->probabilities = malloc (count * sizeof (*model->probabilities));
  if (!model->trees || !model->probabilities) { status = CRPX_ERROR_ALLOCATION; goto done; }
  double largest = -INFINITY;
  for (size_t i = 0; i < count; i++) {
    double value = likelihoods ? likelihoods[i] : (log_likelihoods ? 0 : 1);
    if (log_likelihoods) {
      if (isnan (value) || value == INFINITY) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      factors[i] = value;
    } else {
      if (!isfinite (value) || value < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      factors[i] = value ? log (value) : -INFINITY;
    }
    if (factors[i] > largest) largest = factors[i];
  }
  if (!isfinite (largest)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  long double total = 0;
  for (size_t i = 0; i < count; i++) {
    uint64_t multiplicity;
    status = crpx_tree_space_weight (space, i, &multiplicity);
    if (status != CRPX_OK) goto done;
    factors[i] = exp (factors[i] - largest);
    model->probabilities[i] = factors[i] * (double)multiplicity;
    total += model->probabilities[i];
    if (crpx_tree_is_rooted (crpx_tree_space_get (space, i)) != model->rooted) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
  }
  if (!(total > 0) || !isfinite (total)) { status = CRPX_ERROR_NUMERIC; goto done; }
  for (size_t i = 0; i < count; i++) model->probabilities[i] = (double)(model->probabilities[i] / total);
  status = crpx_tree_summary_new (space, factors, &model->features);
  if (status != CRPX_OK) goto done;
  model->taxa = crpx_tree_summary_taxa (model->features);
  /* The summary already owns immutable sample copies; borrow them instead of duplicating every topology a second time. */
  for (size_t i = 0; i < count; i++) model->trees[i] = crpx_tree_summary_entry (model->features, i);
  if (model->taxa > SIZE_MAX / sizeof (*labels) || model->taxa > SIZE_MAX / sizeof (**tips)) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  labels = malloc (model->taxa * sizeof (*labels));
  if (!labels) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t j = 0; j < model->taxa; j++) labels[j] = crpx_tree_summary_label (model->features, j);
  bool binary = true;
  for (size_t i = 0; i < count; i++) {
    if (!model->probabilities[i]) continue;
    status = crpx_tree_summary_orient (model->features, model->trees[i], oriented + i);
    if (status != CRPX_OK) goto done;
    tips[i] = malloc (model->taxa * sizeof (**tips));
    if (!tips[i]) { status = CRPX_ERROR_ALLOCATION; goto done; }
    status = map_tips (model, oriented[i], tips[i]);
    if (status != CRPX_OK) goto done;
    if (model->probabilities[i] > 0 && !is_binary (oriented[i])) binary = false;
  }
  if (binary) {
    if (!model->rooted)
      crpx_diagnostic_message (
          CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
          "Unrooted CCP uses a canonical reference-tip orientation; no biological root is inferred");
    status = crpx_amalgamation_new_weighted ((const crpx_tree *const *)oriented, (const crpx_node_id *const *)tips,
                                             count, model->taxa, labels, model->probabilities, &model->ccp);
    if (status != CRPX_OK) goto done;
  }
  *out = model;
  model = NULL;
done:
  if (oriented)
    for (size_t i = 0; i < count; i++) crpx_tree_free (oriented[i]);
  if (tips)
    for (size_t i = 0; i < count; i++) free (tips[i]);
  free (oriented);
  free (tips);
  free (labels);
  free (factors);
  crpx_treespace_distribution_free (model);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_treespace_distribution_log_probability (const crpx_treespace_distribution *model, crpx_treespace_sample_mode mode,
                                             const crpx_tree *tree, double *log_probability)
{
  if (!model || !tree || !log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (crpx_tree_is_rooted (tree) != model->rooted) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (mode != CRPX_TREESPACE_SAMPLE_EMPIRICAL && mode != CRPX_TREESPACE_SAMPLE_CCP)
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_node_id *tips = malloc (model->taxa * sizeof (*tips));
  if (!tips) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = map_tips (model, tree, tips);
  double result = -INFINITY;
  if (status == CRPX_OK && mode == CRPX_TREESPACE_SAMPLE_EMPIRICAL) {
    long double probability = 0;
    for (size_t i = 0; i < model->count; i++) {
      size_t distance;
      status = crpx_tree_rf_distance (model->trees[i], tree, model->rooted, &distance);
      if (status != CRPX_OK) break;
      if (!distance) probability += model->probabilities[i];
    }
    if (probability > 0) result = (double)logl (probability);
  } else if (status == CRPX_OK) {
    if (!model->ccp) status = CRPX_ERROR_UNSUPPORTED;
    else {
      crpx_tree *oriented = NULL;
      crpx_amalgamation_workspace *workspace = NULL;
      status = crpx_tree_summary_orient (model->features, tree, &oriented);
      if (status == CRPX_OK) status = map_tips (model, oriented, tips);
      if (status == CRPX_OK) status = crpx_amalgamation_workspace_new (&workspace);
      if (status == CRPX_OK)
        status = crpx_amalgamation_log_probability (model->ccp, oriented, tips, workspace, &result);
      crpx_amalgamation_workspace_free (workspace);
      crpx_tree_free (oriented);
    }
  }
  free (tips);
  if (status == CRPX_OK) *log_probability = result;
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
select_entry (const crpx_treespace_distribution *model, crpx_uniform_function uniform, void *state, size_t *entry)
{
  double draw;
  crpx_status status = crpx_sample_uniform (uniform, state, &draw);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  long double cumulative = 0;
  size_t last_positive = 0;
  for (size_t i = 0; i < model->count; i++) {
    if (model->probabilities[i] > 0) last_positive = i;
    cumulative += model->probabilities[i];
    if ((long double)draw < cumulative) { *entry = i; return CRPX_OK; }
  }
  *entry = last_positive; /* Absorb round-off only into an entry with positive mass. */
  return CRPX_OK;
}

typedef struct {
  size_t feature;
  double priority;
} feature_priority;
static int
compare_priority (const void *a, const void *b)
{
  const feature_priority *first = a, *second = b;
  if (first->priority != second->priority) return first->priority > second->priority ? -1 : 1;
  return (first->feature > second->feature) - (first->feature < second->feature);
}

/* Canonical unrooted sides exclude the reference tip, so nested-or-disjoint compatibility also applies to them. */
static bool
compatible (const uint64_t *a, const uint64_t *b, size_t words)
{
  bool disjoint = true, contains = true, contained = true;
  for (size_t j = 0; j < words; j++) {
    if (a[j] & b[j]) disjoint = false;
    if (b[j] & ~a[j]) contains = false;
    if (a[j] & ~b[j]) contained = false;
  }
  return disjoint || contains || contained;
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
quartet_preferences (const crpx_treespace_distribution *model, size_t budget, crpx_uniform_function uniform,
                     void *state, double *bias)
{
  size_t total = 0, features = crpx_tree_summary_feature_count (model->features);
  for (size_t a = 0; a < model->taxa; a++)
    for (size_t b = a + 1; b < model->taxa; b++)
      for (size_t c = b + 1; c < model->taxa; c++)
        for (size_t d = c + 1; d < model->taxa; d++)
          if (++total > budget) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_quartet_index **indices = calloc (model->count, sizeof (*indices));
  crpx_node_id *tips = malloc (model->taxa * sizeof (*tips));
  if (!indices || !tips) { free (indices); free (tips); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < model->count; i++) {
    if (!model->probabilities[i]) continue;
    status = map_tips (model, model->trees[i], tips);
    if (status == CRPX_OK) status = crpx_quartet_index_new (model->trees[i], tips, model->taxa, indices + i);
    if (status != CRPX_OK) goto done;
  }
  for (size_t a = 0; a < model->taxa; a++)
    for (size_t b = a + 1; b < model->taxa; b++)
      for (size_t c = b + 1; c < model->taxa; c++)
        for (size_t d = c + 1; d < model->taxa; d++) {
          size_t entry;
          unsigned topology;
          status = select_entry (model, uniform, state, &entry);
          if (status == CRPX_OK) status = crpx_quartet_topology (indices[entry], a, b, c, d, &topology);
          if (status != CRPX_OK) goto done;
          if (!topology) continue;
          for (size_t feature = 0; feature < features; feature++) {
            const uint64_t *mask = crpx_tree_summary_feature_words (model->features, feature, NULL);
            unsigned displayed = feature_quartet (mask, a, b, c, d);
            if (displayed) bias[feature] += displayed == topology ? 1 : -1;
          }
        }
  if (total)
    for (size_t feature = 0; feature < features; feature++) bias[feature] *= 4.0 / total;
done:
  for (size_t i = 0; i < model->count; i++) crpx_quartet_index_free (indices[i]);
  free (indices);
  free (tips);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
sample_features (const crpx_treespace_distribution *model, bool quartets, size_t budget, crpx_uniform_function uniform,
                 void *state, crpx_tree **out)
{
  size_t count = crpx_tree_summary_feature_count (model->features);
  if (count > SIZE_MAX / sizeof (feature_priority) || count > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  feature_priority *order = count ? malloc (count * sizeof (*order)) : NULL;
  size_t *selected = count ? malloc (count * sizeof (*selected)) : NULL;
  double *bias = count ? calloc (count, sizeof (*bias)) : NULL;
  if (count && (!order || !selected || !bias)) {
    free (order);
    free (selected);
    free (bias);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  crpx_status status = CRPX_OK;
  if (quartets) status = quartet_preferences (model, budget, uniform, state, bias);
  for (size_t i = 0; i < count && status == CRPX_OK; i++) {
    double draw;
    status = crpx_sample_uniform (uniform, state, &draw);
    if (status != CRPX_OK) break;
    if (!draw) draw = DBL_MIN;
    order[i] = (feature_priority){i, log (crpx_tree_summary_feature_support (model->features, i)) + bias[i] -
                                         log (-log (draw))};
  }
  size_t used = 0;
  if (status == CRPX_OK) {
    if (count) qsort (order, count, sizeof (*order), compare_priority);
    for (size_t i = 0; i < count; i++) {
      size_t words;
      const uint64_t *mask = crpx_tree_summary_feature_words (model->features, order[i].feature, &words);
      bool accept = true;
      for (size_t j = 0; j < used && accept; j++)
        accept = compatible (mask, crpx_tree_summary_feature_words (model->features, selected[j], NULL), words);
      if (accept) selected[used++] = order[i].feature;
    }
    status = crpx_tree_summary_from_features (model->features, selected, used, out);
  }
  free (order);
  free (selected);
  free (bias);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_treespace_distribution_sample (const crpx_treespace_distribution *model, crpx_treespace_sample_mode mode,
                                    const crpx_treespace_sampling_options *options, crpx_uniform_function uniform,
                                    void *state, crpx_tree **out, double *log_probability)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || !uniform) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (mode < CRPX_TREESPACE_SAMPLE_EMPIRICAL || mode > CRPX_TREESPACE_SAMPLE_QUARTETS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (mode >= CRPX_TREESPACE_SAMPLE_SPLITS && log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_status status;
  if (mode == CRPX_TREESPACE_SAMPLE_EMPIRICAL) {
    size_t selected;
    status = select_entry (model, uniform, state, &selected);
    if (status == CRPX_OK) status = crpx_tree_clone (model->trees[selected], out);
    if (status == CRPX_OK && log_probability)
      status = crpx_treespace_distribution_log_probability (model, mode, *out, log_probability);
  } else if (mode == CRPX_TREESPACE_SAMPLE_CCP) {
    if (!model->ccp) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    status = crpx_amalgamation_sample (model->ccp, uniform, state, out, log_probability);
    if (status == CRPX_OK) status = crpx_tree_set_rooted (*out, model->rooted);
  } else {
    crpx_treespace_sampling_options defaults;
    crpx_treespace_sampling_options_init (&defaults);
    status = sample_features (model, mode == CRPX_TREESPACE_SAMPLE_QUARTETS,
                              options ? options->max_quartets : defaults.max_quartets, uniform, state, out);
  }
  if (status != CRPX_OK) { crpx_tree_free (*out); *out = NULL; }
  return CRPX_REPORT_STATUS (status);
}
