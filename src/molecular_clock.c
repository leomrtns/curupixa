/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "molecular_clock.h"
#include "prob_distribution.h"
#include <math.h>
static crpx_status prepare_clock_tree (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                                       crpx_tree_workspace *workspace, size_t count);
static double log_rate_variance (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                                 crpx_node_id node);
crpx_status
crpx_clock_sample_rates (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                         crpx_uniform_function uniform, void *state, crpx_tree_workspace *workspace, double *rates,
                         size_t count)
{ /* Traverse ancestors first so autocorrelated draws use the sampled parent rate. */
  if (!rates || rates == ages) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = prepare_clock_tree (model, tree, ages, workspace, count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  const crpx_node_id *order = crpx_tree_workspace_preorder (workspace);
  for (size_t i = 0; i < count; i++) {
    crpx_node_id node = order[i], parent = crpx_tree_parent (tree, node);
    double mean =
        parent == CRPX_NODE_NONE || model->kind != CRPX_CLOCK_AUTOCORRELATED ? model->mean_rate : rates[parent];
    double log_variance = parent == CRPX_NODE_NONE ? 0 : log_rate_variance (model, tree, ages, node);
    if (parent == CRPX_NODE_NONE || model->kind == CRPX_CLOCK_STRICT ||
        (model->kind == CRPX_CLOCK_AUTOCORRELATED && !log_variance))
      rates[node] = mean;
    else {
      double draw;
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) break;
      /* A zero quantile would produce a zero rate outside the model support. */
      if (!draw) draw = 0x1p-54;
      rates[node] = model->kind == CRPX_CLOCK_EXPONENTIAL
                        ? -mean * log1p (-draw)
                        : crpx_qlnorm (draw, log (mean) - log_variance / 2, sqrt (log_variance), false);
      if (!isfinite (rates[node]) || rates[node] <= 0) { status = CRPX_ERROR_OVERFLOW; break; }
    }
  }
  crpx_tree_workspace_reset (workspace);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_clock_evaluate_rate_log_density (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                                      const double *rates, crpx_tree_workspace *workspace, size_t count, double *value)
{ /* The same conditional factors define sampling and scoring. */
  if (!rates || !value) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = prepare_clock_tree (model, tree, ages, workspace, count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  double total = 0;
  for (size_t i = 0; i < count; i++) {
    crpx_node_id node = (crpx_node_id)i, parent = crpx_tree_parent (tree, node);
    if (!isfinite (rates[node]) || rates[node] <= 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    double mean =
        parent == CRPX_NODE_NONE || model->kind != CRPX_CLOCK_AUTOCORRELATED ? model->mean_rate : rates[parent];
    double log_variance = parent == CRPX_NODE_NONE ? 0 : log_rate_variance (model, tree, ages, node);
    if (parent == CRPX_NODE_NONE || model->kind == CRPX_CLOCK_STRICT ||
        (model->kind == CRPX_CLOCK_AUTOCORRELATED && !log_variance)) {
      if (rates[node] != mean) total = -INFINITY;
    } else if (model->kind == CRPX_CLOCK_EXPONENTIAL) total += -log (mean) - rates[node] / mean;
    else total += crpx_dlnorm (rates[node], log (mean) - log_variance / 2, sqrt (log_variance), true);
  }
  crpx_tree_workspace_reset (workspace);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (isnan (total) || total == INFINITY) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *value = total;
  return CRPX_OK;
}
static crpx_status
prepare_clock_tree (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                    crpx_tree_workspace *workspace, size_t count)
{
  if (!model || !tree || !ages || !workspace || !count || count != crpx_tree_node_count (tree) ||
      model->kind < CRPX_CLOCK_STRICT || model->kind > CRPX_CLOCK_AUTOCORRELATED || !isfinite (model->mean_rate) ||
      model->mean_rate <= 0 ||
      ((model->kind == CRPX_CLOCK_LOGNORMAL || model->kind == CRPX_CLOCK_AUTOCORRELATED) &&
       (!isfinite (model->dispersion) || model->dispersion <= 0)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Clock durations and autocorrelation use biological parentage. */
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (workspace, tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (!crpx_tree_workspace_preorder (workspace)) {
    crpx_tree_workspace_reset (workspace);
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  for (size_t node = 0; node < count; node++) {
    crpx_node_id parent = crpx_tree_parent (tree, (crpx_node_id)node);
    if (!isfinite (ages[node]) ||
        (parent != CRPX_NODE_NONE && (!isfinite (ages[parent] - ages[node]) || ages[parent] < ages[node]))) {
      crpx_tree_workspace_reset (workspace);
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
    if (parent != CRPX_NODE_NONE && !isfinite (log_rate_variance (model, tree, ages, (crpx_node_id)node))) {
      crpx_tree_workspace_reset (workspace);
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    }
  }
  return CRPX_OK;
}
static double
log_rate_variance (const crpx_clock_model *model, const crpx_tree *tree, const double *ages, crpx_node_id node)
{
  double log_variance = model->dispersion * model->dispersion;
  if (model->kind != CRPX_CLOCK_AUTOCORRELATED) return model->kind == CRPX_CLOCK_LOGNORMAL ? log_variance : 0;
  crpx_node_id parent = crpx_tree_parent (tree, node), ancestor = crpx_tree_parent (tree, parent);
  /* From the parent branch midpoint to the child branch midpoint. The root
     rate is specified at the root itself, so its contribution is zero. */
  double interval = (ages[parent] - ages[node]) / 2;
  if (ancestor != CRPX_NODE_NONE) interval += (ages[ancestor] - ages[parent]) / 2;
  return log_variance * interval;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_clock_sample (const crpx_clock_model *model, const crpx_tree *tree, const double *ages,
                   crpx_uniform_function uniform, void *state, crpx_tree_workspace *workspace, double *rates,
                   size_t count)
{ return crpx_clock_sample_rates (model, tree, ages, uniform, state, workspace, rates, count); }

crpx_status
crpx_clock_log_density (const crpx_clock_model *model, const crpx_tree *tree, const double *ages, const double *rates,
                        crpx_tree_workspace *workspace, size_t count, double *value)
{ return crpx_clock_evaluate_rate_log_density (model, tree, ages, rates, workspace, count, value); }
