/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "phylogenetic_regression.h"
#include "ancestry_index.h"
#include "tree_paths_internal.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>

typedef struct {
  const crpx_tree *tree;
  crpx_ancestry_index *ancestry;
  double *heights, *decay;
  crpx_tree_workspace *traversal;
  size_t nodes;
  double ou_variance, ou_log_variance;
  crpx_trait_covariance_options options;
} trait_context;
static crpx_status prepare_context (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                    const crpx_trait_covariance_options *options, trait_context *context);
static void clear_context (trait_context *context);
static crpx_status ou_columns (const trait_context *context, const crpx_node_id *tips, size_t count, double *matrix);
static double brownian_covariance_entry (const trait_context *context, crpx_node_id first, crpx_node_id second);
static crpx_status observed_covariance (const trait_context *context, const crpx_node_id *tips, size_t count,
                                        crpx_covariance **out);

void
crpx_trait_covariance_options_init (crpx_trait_covariance_options *options)
{
  if (options) *options = (crpx_trait_covariance_options){CRPX_TRAIT_BROWNIAN, 1, 1, NULL};
}

crpx_status
crpx_phylogenetic_covariance_new (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                  const crpx_trait_covariance_options *options, crpx_covariance **out)
{ /* Separate tree/model preparation from the general regression calculation. */
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  trait_context context = {0};
  crpx_status status = prepare_context (tree, tips, count, options, &context);
  if (status == CRPX_OK) status = observed_covariance (&context, tips, count, out);
  clear_context (&context);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_phylogenetic_prediction_new (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                                  const crpx_trait_covariance_options *options, crpx_gaussian_prediction **out)
{ /* The same covariance entries condition latent node values on noisy observations. */
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  trait_context context = {0};
  crpx_covariance *observed = NULL;
  double *cross = NULL, *variances = NULL;
  crpx_status status = prepare_context (tree, tips, count, options, &context);
  if (status != CRPX_OK) goto done;
  if (context.nodes > SIZE_MAX / count / sizeof (double)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  status = observed_covariance (&context, tips, count, &observed);
  if (status != CRPX_OK) goto done;
  cross = malloc (context.nodes * count * sizeof (double));
  variances = malloc (context.nodes * sizeof (double));
  if (!cross || !variances) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (context.options.kind == CRPX_TRAIT_OU_STATIONARY) {
    for (size_t node = 0; node < context.nodes; node++) variances[node] = context.ou_variance;
    status = ou_columns (&context, tips, count, cross);
    if (status != CRPX_OK) goto done;
  } else {
    for (size_t node = 0; node < context.nodes; node++) {
      variances[node] = brownian_covariance_entry (&context, (crpx_node_id)node, (crpx_node_id)node);
      for (size_t tip = 0; tip < count; tip++)
        cross[node * count + tip] = brownian_covariance_entry (&context, (crpx_node_id)node, tips[tip]);
    }
  }
  status = crpx_gaussian_prediction_new (observed, cross, variances, context.nodes, out);
done:
  crpx_covariance_free (observed);
  clear_context (&context);
  free (cross);
  free (variances);
  return CRPX_REPORT_STATUS (status);
}

static void
clear_context (trait_context *context)
{
  crpx_ancestry_index_free (context->ancestry);
  free (context->heights);
  free (context->decay);
  crpx_tree_workspace_free (context->traversal);
}

static crpx_status
prepare_context (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                 const crpx_trait_covariance_options *options, trait_context *context)
{
  crpx_trait_covariance_options_init (&context->options);
  if (options) context->options = *options;
  options = &context->options;
  if (!tree || !tips || !count || !isfinite (options->lambda) || options->lambda < 0 || options->lambda > 1 ||
      options->kind < CRPX_TRAIT_BROWNIAN || options->kind > CRPX_TRAIT_OU_STATIONARY ||
      (options->kind == CRPX_TRAIT_OU_STATIONARY && (!isfinite (options->alpha) || options->alpha <= 0)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Stationary OU depends only on patristic distance; Brownian covariance is measured from a biological root. */
  if (!crpx_tree_is_rooted (tree) && options->kind != CRPX_TRAIT_OU_STATIONARY)
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (count > SIZE_MAX / count / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  context->tree = tree;
  context->nodes = crpx_tree_node_count (tree);
  bool ou = options->kind == CRPX_TRAIT_OU_STATIONARY;
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &context->traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (context->traversal, tree);
  if (status != CRPX_OK) return status;
  if (ou) {
    context->ou_variance = 0.5 / options->alpha;
    context->ou_log_variance = -log (2.0) - log (options->alpha);
    if (!isfinite (context->ou_variance)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    context->decay = calloc (context->nodes, sizeof (double));
    if (!context->decay) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  } else {
    status = crpx_ancestry_index_new (tree, &context->ancestry);
    if (status != CRPX_OK) return status;
    context->heights = calloc (context->nodes, sizeof (double));
    if (!context->heights) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < count; i++) {
    if (tips[i] >= context->nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < i; j++) if (tips[i] == tips[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (options->tip_error_variances &&
        (!isfinite (options->tip_error_variances[i]) || options->tip_error_variances[i] < 0))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  const crpx_node_id *order = crpx_tree_workspace_preorder (context->traversal);
  crpx_metric_edges missing = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  for (size_t i = 0; i < context->nodes; i++) {
    crpx_node_id node = order[i], parent = crpx_tree_parent (tree, node);
    if (parent == CRPX_NODE_NONE) continue;
    double length;
    status = crpx_private_metric_length (tree, node, &missing, 1, &length);
    if (status != CRPX_OK) break;
    if (!isfinite (length) || length < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    if (ou) {
      /* Scale before summation: a huge raw path can still have a moderate alpha*distance. Saturation is beyond any representable exp. */
      context->decay[node] = fmin (DBL_MAX, options->alpha * length);
    } else {
      context->heights[node] = context->heights[parent] + length;
      if (!isfinite (context->heights[node])) { status = CRPX_ERROR_OVERFLOW; break; }
    }
  }
  return CRPX_REPORT_STATUS (status);
}

static double
brownian_covariance_entry (const trait_context *context, crpx_node_id first, crpx_node_id second)
{
  crpx_node_id ancestor;
  /* Indices were validated during preparation; every query addresses the snapshot. */
  (void)crpx_ancestry_index_lca (context->ancestry, first, second, &ancestor);
  double value = context->heights[ancestor];
  return first == second ? value : value * context->options.lambda;
}

/* Prediction needs observation-to-every-node distances, rather than only observed pairs. Seed the ancestor path first, then fill its
   remaining branches in preorder; every sum contains only the actual path, never a difference of shared root prefixes. */
static crpx_status
ou_columns (const trait_context *context, const crpx_node_id *tips, size_t count, double *matrix)
{
  double *distance = malloc (context->nodes * sizeof (*distance));
  if (!distance) return CRPX_ERROR_ALLOCATION;
  double variance = context->ou_variance, log_variance = context->ou_log_variance;
  const crpx_node_id *pre = crpx_tree_workspace_preorder (context->traversal);
  size_t rows = context->nodes;
  for (size_t col = 0; col < count; col++) {
    for (size_t v = 0; v < context->nodes; v++) distance[v] = NAN;
    crpx_node_id node = tips[col];
    distance[node] = 0;
    for (crpx_node_id parent = crpx_tree_parent (context->tree, node); parent != CRPX_NODE_NONE;
         node = parent, parent = crpx_tree_parent (context->tree, node))
      distance[parent] = fmin (DBL_MAX, distance[node] + context->decay[node]);
    for (size_t i = 0; i < context->nodes; i++) {
      node = pre[i];
      if (isnan (distance[node]))
        distance[node] = fmin (DBL_MAX, distance[crpx_tree_parent (context->tree, node)] + context->decay[node]);
    }
    for (size_t row = 0; row < rows; row++) {
      node = (crpx_node_id)row;
      /* Log variance prevents exp(-d) underflow from discarding a representable covariance when variance is large. */
      double value = distance[node] == 0 ? variance : exp (log_variance - distance[node]);
      matrix[row * count + col] = node == tips[col] ? variance : value * context->options.lambda;
    }
  }
  free (distance);
  return CRPX_OK;
}

typedef struct {
  const trait_context *context;
  double *matrix;
  size_t count;
} ou_observed;
static crpx_status
store_ou_covariance (void *state, size_t a, size_t b, crpx_node_id ancestor, double decay)
{
  (void)ancestor;
  ou_observed *output = state;
  const trait_context *context = output->context;
  double value = (decay == 0 ? context->ou_variance : exp (context->ou_log_variance - decay)) * context->options.lambda;
  output->matrix[a * output->count + b] = output->matrix[b * output->count + a] = value;
  return CRPX_OK;
}

static crpx_status
observed_covariance (const trait_context *context, const crpx_node_id *tips, size_t count, crpx_covariance **out)
{
  double *matrix = malloc (count * count * sizeof (double));
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = CRPX_OK;
  if (context->options.kind == CRPX_TRAIT_OU_STATIONARY) {
    for (size_t i = 0; i < count; i++) matrix[i * count + i] = context->ou_variance;
    ou_observed output = {context, matrix, count};
    status = crpx_private_tree_paths (context->tree, context->traversal, tips, count, context->decay, NAN,
                                      CRPX_PATH_LENGTHS | CRPX_PATH_SATURATE, store_ou_covariance, &output);
    if (status != CRPX_OK) { free (matrix); return CRPX_REPORT_STATUS (status); }
    if (context->options.tip_error_variances)
      for (size_t i = 0; i < count; i++) matrix[i * count + i] += context->options.tip_error_variances[i];
  } else {
    for (size_t i = 0; i < count; i++)
      for (size_t j = 0; j <= i; j++) {
        double value = brownian_covariance_entry (context, tips[i], tips[j]);
        if (i == j && context->options.tip_error_variances) value += context->options.tip_error_variances[i];
        matrix[i * count + j] = matrix[j * count + i] = value;
      }
  }
  status = crpx_covariance_new (matrix, count, out);
  free (matrix);
  return CRPX_REPORT_STATUS (status);
}

/* Convert the tree once to scalar Gaussian transitions in parent-before-child order.
   Repeating a tip reuses its latent value. Zero length branches are deterministic. */
crpx_status
crpx_phylogenetic_mixed_plan_new (const crpx_tree *tree, const crpx_node_id *tips, size_t observations,
                                  const crpx_trait_covariance_options *options, const crpx_random_term *terms,
                                  size_t term_count, crpx_node_id *node_order, crpx_mixed_plan **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_trait_covariance_options defaults;
  crpx_trait_covariance_options_init (&defaults);
  if (!options) options = &defaults;
  bool ou = options->kind == CRPX_TRAIT_OU_STATIONARY;
  double alpha = options->alpha, lambda = options->lambda;
  if (!tree || !tips || !observations || (!ou && options->kind != CRPX_TRAIT_BROWNIAN) ||
      (ou && (!(alpha > 0) || !isfinite (alpha))) || !(lambda >= 0 && lambda <= 1))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!ou && !crpx_tree_is_rooted (tree)) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "Brownian random effects require a logically rooted tree.");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  if (options->tip_error_variances) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "Leave tip_error_variances NULL. Gaussian weights specify relative residual precision.");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  size_t nodes = crpx_tree_node_count (tree);
  if (!nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (nodes > SIZE_MAX / sizeof (double) || observations > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree_workspace *work = NULL;
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &work);
  if (!status) status = crpx_tree_workspace_refresh (work, tree);
  if (status) { crpx_tree_workspace_free (work); return status; }
  const crpx_node_id *order = crpx_tree_workspace_preorder (work);
  size_t *parent = malloc (nodes * sizeof (*parent));
  size_t *preorder_index = malloc (nodes * sizeof (*preorder_index));
  size_t *tip_index = malloc (observations * sizeof (*tip_index));
  double *coefficient = malloc (nodes * sizeof (*coefficient));
  double *innovation = malloc (nodes * sizeof (*innovation));
  double *marginal = malloc (nodes * sizeof (*marginal));
  if (!parent || !preorder_index || !tip_index || !coefficient || !innovation || !marginal) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  crpx_metric_edges missing = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  for (size_t j = 0; j < nodes; j++) {
    crpx_node_id node = order[j], up = crpx_tree_parent (tree, node);
    preorder_index[node] = j;
    parent[j] = up == CRPX_NODE_NONE ? SIZE_MAX : preorder_index[up];
    double length = 0;
    if (up != CRPX_NODE_NONE) {
      status = crpx_private_metric_length (tree, node, &missing, 1, &length);
      if (status || !isfinite (length) || length < 0) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                 "Phylogenetic random effects require finite non-negative lengths on all edges.");
        if (!status) status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
    }
    /* coefficient multiplies the parent effect. innovation is the variance
       left after conditioning on that effect. marginal includes all ancestors.
       For a short OU branch expm1 preserves the small variance increment. */
    if (ou) {
      double decay = alpha * length;
      coefficient[j] = up == CRPX_NODE_NONE ? 0 : exp (-decay);
      marginal[j] = .5 / alpha;
      innovation[j] = up == CRPX_NODE_NONE ? marginal[j] : (decay == 0 ? length : -expm1 (-2 * decay) * marginal[j]);
    } else {
      coefficient[j] = up == CRPX_NODE_NONE ? 0 : 1;
      marginal[j] = up == CRPX_NODE_NONE ? 0 : marginal[parent[j]] + length;
      innovation[j] = length;
    }
    if (!isfinite (marginal[j])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    /* Restore the unscaled marginal variance once per tip, even for repeated observations. */
    innovation[j] *= lambda;
    if (crpx_tree_first_child (tree, node) == CRPX_NODE_NONE) innovation[j] += (1 - lambda) * marginal[j];
  }
  for (size_t i = 0; i < observations; i++) {
    if (tips[i] >= nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Each observation requires a valid leaf identifier from this tree.");
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    tip_index[i] = preorder_index[tips[i]];
  }
  crpx_random_process process = {nodes, parent, coefficient, innovation, tip_index};
  status = crpx_mixed_plan_new (observations, &process, terms, term_count, out);
  if (!status && node_order) for (size_t j = 0; j < nodes; j++) node_order[j] = order[j];
done:
  free (parent); free (preorder_index); free (tip_index);
  free (coefficient); free (innovation); free (marginal);
  crpx_tree_workspace_free (work);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_phylogenetic_covariance (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                              const crpx_trait_covariance_options *options, crpx_covariance **out)
{ return crpx_phylogenetic_covariance_new (tree, tips, count, options, out); }

crpx_status
crpx_phylogenetic_prediction (const crpx_tree *tree, const crpx_node_id *tips, size_t count,
                              const crpx_trait_covariance_options *options, crpx_gaussian_prediction **out)
{ return crpx_phylogenetic_prediction_new (tree, tips, count, options, out); }
