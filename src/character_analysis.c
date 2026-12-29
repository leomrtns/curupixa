/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Calculate likelihood or Sankoff parsimony from the same discrete-character observations. */
#include "character_analysis.h"
#include "execution_internal.h"
#include "parsimony_internal.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>

struct crpx_character_analysis {
  crpx_likelihood_workspace *likelihood;
  crpx_tree_workspace *traversal;
  double *node_costs, *scores;
  crpx_node_id *tips;
  size_t cost_capacity, score_capacity, tip_capacity, valid_patterns;
};

crpx_status
crpx_character_analysis_new (crpx_character_analysis **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_character_analysis *analysis = calloc (1, sizeof (*analysis));
  if (!analysis) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_likelihood_workspace_new (&analysis->likelihood);
  if (status == CRPX_OK) status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &analysis->traversal);
  if (status != CRPX_OK) { crpx_character_analysis_free (analysis); return CRPX_REPORT_STATUS (status); }
  *out = analysis;
  return CRPX_OK;
}
void
crpx_character_analysis_free (crpx_character_analysis *analysis)
{
  if (!analysis) return;
  crpx_likelihood_workspace_free (analysis->likelihood);
  crpx_tree_workspace_free (analysis->traversal);
  free (analysis->node_costs);
  free (analysis->scores);
  free (analysis->tips);
  free (analysis);
}
crpx_status
crpx_character_analysis_evaluate_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                             const crpx_substitution_model *model,
                                             const crpx_likelihood_options *options, crpx_character_analysis *analysis,
                                             double *score)
{
  if (!analysis) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (crpx_likelihood_evaluate (tree, data, model, options, analysis->likelihood, score));
}

static crpx_status
reserve_parsimony_buffers (crpx_character_analysis *analysis, size_t nodes, size_t states, size_t patterns, size_t taxa)
{
  if (nodes >= SIZE_MAX / states || (nodes + 1) * states > SIZE_MAX / sizeof (double) ||
      patterns > SIZE_MAX / sizeof (double) || taxa > SIZE_MAX / sizeof (crpx_node_id))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  /* Reserve one extra row to hold the minimum costs contributed by a child. */
  size_t costs = nodes * states + states;
  if (costs > analysis->cost_capacity) {
    double *memory = realloc (analysis->node_costs, costs * sizeof (double));
    if (!memory) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    analysis->node_costs = memory;
    analysis->cost_capacity = costs;
  }
  if (patterns > analysis->score_capacity) {
    double *memory = realloc (analysis->scores, patterns * sizeof (double));
    if (!memory) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    analysis->scores = memory;
    analysis->score_capacity = patterns;
  }
  if (taxa > analysis->tip_capacity) {
    crpx_node_id *memory = realloc (analysis->tips, taxa * sizeof (crpx_node_id));
    if (!memory) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    analysis->tips = memory;
    analysis->tip_capacity = taxa;
  }
  return CRPX_OK;
}

crpx_status
crpx_character_analysis_score_parsimony (const crpx_tree *tree, const crpx_character_data *data, const double *costs,
                                         size_t cost_count, crpx_character_analysis *analysis, double *score)
{
  if (analysis) analysis->valid_patterns = 0;
  if (!tree || !data || !analysis || !score) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t nodes = crpx_tree_node_count (tree), states = crpx_character_data_states (data);
  size_t taxa = crpx_character_data_taxa (data), patterns = crpx_character_data_patterns (data);
  if (!nodes || !states || !taxa || (!costs && cost_count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (costs) {
    if (states > SIZE_MAX / states) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    if (cost_count != states * states) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t i = 0; i < cost_count; ++i)
      if (!isfinite (costs[i]) || costs[i] < 0 || (i / states == i % states && costs[i] != 0))
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  if (!crpx_tree_is_rooted (tree) && costs && !crpx_private_parsimony_metric (costs, states))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_status status = reserve_parsimony_buffers (analysis, nodes, states, patterns, taxa);
  if (status == CRPX_OK) status = crpx_character_data_map_tips (data, tree, analysis->tips, taxa);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (analysis->traversal, tree);
  if (status != CRPX_OK) { crpx_tree_workspace_reset (analysis->traversal); return CRPX_REPORT_STATUS (status); }
  const crpx_node_id *order = crpx_tree_workspace_postorder (analysis->traversal);
  const double *values = crpx_character_data_get_tip_likelihoods (data);
  const size_t *weights = crpx_character_data_pattern_weights (data);
  long double total = 0;
  uint64_t integer_total = 0;
  for (size_t pattern = 0; pattern < patterns; ++pattern) {
    for (size_t taxon = 0; taxon < taxa; ++taxon) {
      double *tip = analysis->node_costs + (size_t)analysis->tips[taxon] * states;
      for (size_t state = 0; state < states; ++state)
        tip[state] = values[(pattern * taxa + taxon) * states + state] > 0 ? 0 : INFINITY;
    }
    for (size_t i = 0; i < nodes; ++i) {
      crpx_node_id node = order[i], child = crpx_tree_first_child (tree, node);
      if (child == CRPX_NODE_NONE) continue;
      double *parent_costs = analysis->node_costs + (size_t)node * states;
      for (size_t state = 0; state < states; ++state) parent_costs[state] = 0;
      for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
        const double *child_costs = analysis->node_costs + (size_t)child * states;
        double *message = analysis->node_costs + nodes * states;
        crpx_private_parsimony_transform (child_costs, message, states, costs ? 2 : 0, costs, false);
        for (size_t state = 0; state < states; state++)
          parent_costs[state] = crpx_private_parsimony_add (parent_costs[state], message[state]);
      }
    }
    double minimum = INFINITY;
    const double *root = analysis->node_costs + (size_t)crpx_tree_root (tree) * states;
    for (size_t state = 0; state < states; ++state) if (root[state] < minimum) minimum = root[state];
    if (!isfinite (minimum)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    if (!costs) {
      /* Check the integer sum before conversion to double loses single changes. */
      const uint64_t limit = UINT64_C (9007199254740992);
      uint64_t unit_score = (uint64_t)minimum;
      if (unit_score &&
          (weights[pattern] > limit / unit_score || integer_total > limit - unit_score * weights[pattern])) {
        status = CRPX_ERROR_OVERFLOW;
        goto done;
      }
      integer_total += unit_score * weights[pattern];
      total = integer_total;
    } else {
      total += (long double)minimum * weights[pattern];
      if (total > DBL_MAX) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
    analysis->scores[pattern] = minimum;
  }
  *score = (double)total;
  analysis->valid_patterns = patterns;
done:
  crpx_tree_workspace_reset (analysis->traversal);
  return CRPX_REPORT_STATUS (status);
}

const double *
crpx_character_analysis_get_pattern_parsimony_scores (const crpx_character_analysis *analysis, size_t *count)
{
  if (count) *count = analysis ? analysis->valid_patterns : 0;
  return analysis && analysis->valid_patterns ? analysis->scores : NULL;
}
const double *
crpx_character_analysis_get_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count)
{
  if (!analysis) {
    if (count) *count = 0;
    return NULL;
  }
  return crpx_likelihood_workspace_pattern_log_likelihoods (analysis->likelihood, count);
}
crpx_likelihood_workspace *
crpx_character_analysis_likelihood_workspace (crpx_character_analysis *analysis)
{
  return analysis ? analysis->likelihood : NULL;
}

typedef struct {
  const crpx_tree *const *trees;
  const crpx_character_data *data;
  crpx_character_analysis *const *workspaces;
  double *scores;
  const crpx_substitution_model *model;
  const crpx_likelihood_options *likelihood;
  const double *costs;
  size_t cost_count;
} character_batch;

/* Parallelise over trees so each scalar kernel retains its original pattern accumulation order. */
static crpx_status
score_tree (void *data, size_t i, unsigned worker)
{
  const character_batch *batch = data;
  crpx_character_analysis *workspace = batch->workspaces[worker];
  if (batch->model)
    return crpx_character_analysis_evaluate_likelihood (batch->trees[i], batch->data, batch->model, batch->likelihood,
                                                        workspace, batch->scores + i);
  return crpx_character_analysis_score_parsimony (batch->trees[i], batch->data, batch->costs, batch->cost_count,
                                                  workspace, batch->scores + i);
}

static crpx_status
score_trees (character_batch *batch, size_t count, size_t slots, const crpx_execution_options *options,
             crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (count > SIZE_MAX / sizeof (*batch->trees) || count > SIZE_MAX / sizeof (*batch->scores))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  unsigned workers = crpx_batch_workers (count, options);
  if (!batch->trees || !batch->scores || !batch->data || !batch->workspaces || slots < workers)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (unsigned i = 0; i < workers; ++i) {
    if (!batch->workspaces[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (unsigned j = 0; j < i; ++j)
      if (batch->workspaces[i] == batch->workspaces[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  return crpx_batch_run (count, score_tree, batch, options, statuses);
}

crpx_status
crpx_character_analysis_evaluate_likelihood_batch (
    const crpx_tree *const *trees, size_t count, const crpx_character_data *data, const crpx_substitution_model *model,
    const crpx_likelihood_options *likelihood, crpx_character_analysis *const *workspaces, size_t slots,
    double *results, const crpx_execution_options *options, crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Only the per-tree totals survive scheduling. Reuse one pattern's partials per worker. */
  crpx_likelihood_options scoring;
  if (likelihood) scoring = *likelihood;
  else crpx_likelihood_options_init (&scoring);
  scoring.retain_partials = false;
  character_batch batch = {trees, data, workspaces, results, model, &scoring, NULL, 0};
  return score_trees (&batch, count, slots, options, statuses);
}

crpx_status
crpx_character_analysis_score_parsimony_batch (const crpx_tree *const *trees, size_t count,
                                               const crpx_character_data *data, const double *costs, size_t cost_count,
                                               crpx_character_analysis *const *workspaces, size_t slots,
                                               double *results, const crpx_execution_options *options,
                                               crpx_status *statuses)
{
  character_batch batch = {trees, data, workspaces, results, NULL, NULL, costs, cost_count};
  return score_trees (&batch, count, slots, options, statuses);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_character_analysis_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                    const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                    crpx_character_analysis *analysis, double *log_likelihood)
{ return crpx_character_analysis_evaluate_likelihood (tree, data, model, options, analysis, log_likelihood); }

crpx_status
crpx_character_analysis_likelihood_batch (const crpx_tree *const *trees, size_t count, const crpx_character_data *data,
                                          const crpx_substitution_model *model,
                                          const crpx_likelihood_options *likelihood,
                                          crpx_character_analysis *const *workspaces, size_t slots, double *results,
                                          const crpx_execution_options *options, crpx_status *statuses)
{
  return crpx_character_analysis_evaluate_likelihood_batch (trees, count, data, model, likelihood, workspaces, slots,
                                                            results, options, statuses);
}

crpx_status
crpx_character_analysis_parsimony (const crpx_tree *tree, const crpx_character_data *data, const double *costs,
                                   size_t cost_count, crpx_character_analysis *analysis, double *score)
{ return crpx_character_analysis_score_parsimony (tree, data, costs, cost_count, analysis, score); }

crpx_status
crpx_character_analysis_parsimony_batch (const crpx_tree *const *trees, size_t count, const crpx_character_data *data,
                                         const double *costs, size_t cost_count,
                                         crpx_character_analysis *const *workspaces, size_t slots, double *results,
                                         const crpx_execution_options *options, crpx_status *statuses)
{
  return crpx_character_analysis_score_parsimony_batch (trees, count, data, costs, cost_count, workspaces, slots,
                                                        results, options, statuses);
}

const double *
crpx_character_analysis_pattern_scores (const crpx_character_analysis *analysis, size_t *count)
{ return crpx_character_analysis_get_pattern_parsimony_scores (analysis, count); }

const double *
crpx_character_analysis_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count)
{ return crpx_character_analysis_get_pattern_log_likelihoods (analysis, count); }
