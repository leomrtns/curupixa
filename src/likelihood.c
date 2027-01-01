/* Copyright (C) 2006-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Pruning follows biomcmc-recomb/guenomu, using explicit worker state and log-space scaling. */
/* Felsenstein (1981), Evolutionary trees from DNA sequences: a maximum likelihood approach, doi:10.1007/BF01734359. */
/* Evaluate discrete-state tree likelihoods with reusable numerical storage and optional prepared tip mapping. */
#include "likelihood.h"
#include "tree_paths_internal.h"
#include "likelihood_session.h"
#include "substitution_model_internal.h"
#include "likelihood_kernel_internal.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

struct crpx_likelihood_workspace {
  double *partials, *scales, *pattern_logs, *scratch, *projected, *log_pi;
  crpx_log_kernel *kernels;
  double *matrices;
  size_t matrix_capacity;
  size_t kernel_capacity, pi_capacity;
  size_t partial_capacity, scale_capacity, pattern_capacity, state_capacity;
  size_t nodes, patterns, states;
  bool valid, retained;
};
void
crpx_likelihood_options_init (crpx_likelihood_options *o)
{
  if (o) *o = (crpx_likelihood_options){CRPX_BRANCH_FIXED, NULL, 0, 0.1, false, 0.1, true};
}
crpx_status
crpx_likelihood_workspace_new (crpx_likelihood_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_likelihood_workspace_clear (crpx_likelihood_workspace *w)
{
  if (!w) return;
  free (w->partials);
  free (w->scales);
  free (w->pattern_logs);
  free (w->scratch);
  free (w->projected);
  free (w->log_pi);
  free (w->kernels);
  free (w->matrices);
  memset (w, 0, sizeof (*w));
}
void
crpx_likelihood_workspace_free (crpx_likelihood_workspace *w)
{
  if (w) { crpx_likelihood_workspace_clear (w); free (w); }
}
size_t
crpx_likelihood_workspace_storage_size (const crpx_likelihood_workspace *w)
{
  return w ? sizeof (*w) +
                 (w->partial_capacity + w->scale_capacity + w->pattern_capacity + 2 * w->state_capacity +
                  w->pi_capacity + w->matrix_capacity) *
                     sizeof (double) +
                 w->kernel_capacity * sizeof (crpx_log_kernel)
           : 0;
}
struct crpx_likelihood_binding {
  crpx_tree *tree;
  const crpx_character_data *data;
  crpx_tree_workspace *traversal;
  size_t *tip_index;
};
void
crpx_likelihood_binding_free (crpx_likelihood_binding *b)
{
  if (!b) return;
  crpx_tree_workspace_free (b->traversal);
  crpx_tree_free (b->tree);
  crpx_character_data_free ((crpx_character_data *)b->data);
  free (b->tip_index);
  free (b);
}
crpx_status
crpx_likelihood_binding_new (const crpx_tree *tree, const crpx_character_data *data, crpx_likelihood_binding **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !data || !crpx_tree_node_count (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t nodes = crpx_tree_node_count (tree), taxa = crpx_character_data_taxa (data);
  if (nodes > SIZE_MAX / sizeof (size_t) || taxa > SIZE_MAX / sizeof (crpx_node_id))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_likelihood_binding *b = calloc (1, sizeof (*b));
  crpx_node_id *tips = malloc (taxa * sizeof (*tips));
  if (!b || !tips) { free (b); free (tips); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  crpx_status status = crpx_character_data_retain (data);
  if (status == CRPX_OK) { b->data = data; status = crpx_tree_clone (tree, &b->tree); }
  if (status == CRPX_OK) {
    b->tip_index = malloc (nodes * sizeof (*b->tip_index));
    if (!b->tip_index) status = CRPX_ERROR_ALLOCATION;
  }
  if (status == CRPX_OK) status = crpx_character_data_map_tips (data, b->tree, tips, taxa);
  if (status == CRPX_OK) {
    for (size_t i = 0; i < nodes; ++i) b->tip_index[i] = SIZE_MAX;
    for (size_t i = 0; i < taxa; ++i) b->tip_index[tips[i]] = i;
    status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &b->traversal);
  }
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (b->traversal, b->tree);
  free (tips);
  if (status != CRPX_OK) crpx_likelihood_binding_free (b);
  else *out = b;
  return CRPX_REPORT_STATUS (status);
}
static crpx_status
reserve_doubles (double **array, size_t *capacity, size_t count)
{
  if (count <= *capacity) return CRPX_OK;
  if (count > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *grown = realloc (*array, count * sizeof (double));
  if (!grown) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  *array = grown;
  *capacity = count;
  return CRPX_OK;
}
/* Numerical access is shared by full pruning and optional mixed-bank sessions. */
typedef struct {
  crpx_likelihood_workspace *bank[2];
  const unsigned char *selected, *dirty;
  size_t nodes, states, block;
  const double *log_pi;
  bool trial, joint;
  const crpx_branch_models *models;
  double tolerance;
  double *log_error;
  double log_maximum;
} likelihood_access;

static unsigned int
partial_bank_index (const likelihood_access *a, crpx_node_id node)
{
  /* Incremental trials write changed nodes into the other buffer. Unchanged
     nodes read the accepted partials. Full pruning only uses buffer zero. */
  return a->selected ? a->selected[node] ^ (a->trial && a->dirty[node]) : 0;
}

static double *
partial_values (const likelihood_access *a, crpx_node_id node)
{
  return a->bank[partial_bank_index (a, node)]->partials + (a->block * a->nodes + node) * a->states;
}

static double *
partial_scale (const likelihood_access *a, crpx_node_id node)
{
  return a->bank[partial_bank_index (a, node)]->scales + a->block * a->nodes + node;
}

/* Propagate an absolute error bound in the original scale of each subtree.
   A stochastic transition contracts the maximum norm. Dropping its tail adds
   at most tail times the largest retained child partial. For a product A*B
   the error is bounded by err(A)*(max(B)+err(B)) + max(A)*err(B). */
static crpx_status
project_truncated (likelihood_access *a, crpx_node_id node, crpx_node_id child, const crpx_substitution_model *model,
                   double time, double *projected)
{
  const double *input = partial_values (a, child);
  for (size_t j = 0; j < a->states; ++j) projected[j] = exp (input[j]);
  double tail;
  crpx_status status =
      crpx_markov_apply_transition_truncated (model->process, time, false, projected, a->tolerance, projected, &tail);
  if (status) return status;
  double maximum = -INFINITY;
  for (size_t j = 0; j < a->states; ++j) {
    projected[j] = log (projected[j]);
    if (projected[j] > maximum) maximum = projected[j];
  }
  double scale = *partial_scale (a, child);
  double error = crpx_private_likelihood_log_add (a->log_error[child], scale + log (tail));
  double high = crpx_private_likelihood_log_add (scale + maximum, error);
  a->log_error[node] = crpx_private_likelihood_log_add (a->log_error[node] + high, *partial_scale (a, node) + error);
  return CRPX_OK;
}

/* Felsenstein contraction, identical for full and dirty-node pruning. Log scales travel with each node's selected buffer, including
   impossible subtrees. */
static crpx_status
prune_node (const crpx_tree *tree, const crpx_character_data *data, const crpx_substitution_model *model,
            const size_t *tip_index, size_t pattern, likelihood_access *a, crpx_node_id node)
{
  double *v = partial_values (a, node), *scale = partial_scale (a, node);
  double *projected = a->bank[0]->projected;
  crpx_node_id child = crpx_tree_first_child (tree, node);
  *scale = 0;
  if (a->tolerance) a->log_error[node] = -INFINITY;
  if (child == CRPX_NODE_NONE) {
    size_t taxa = crpx_character_data_taxa (data);
    const double *input =
        crpx_character_data_get_tip_likelihoods (data) + (pattern * taxa + tip_index[node]) * a->states;
    double maximum = -INFINITY;
    for (size_t state = 0; state < a->states; state++) {
      v[state] = log (input[state]);
      if (v[state] > maximum) maximum = v[state];
    }
    for (size_t state = 0; state < a->states; state++) v[state] -= maximum;
    *scale = maximum;
    if (a->tolerance) a->log_maximum += maximum;
    return CRPX_OK;
  }
  for (size_t state = 0; state < a->states; state++) v[state] = 0;
  for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
    const crpx_log_kernel *kernel = a->bank[partial_bank_index (a, child)]->kernels + child;
    const crpx_substitution_model *edge = a->models ? crpx_branch_model_at (a->models, child) : model;
    if (a->joint) crpx_private_likelihood_project_max (edge, kernel, partial_values (a, child), projected);
    else if (a->tolerance) {
      crpx_status status = project_truncated (a, node, child, edge, kernel->time, projected);
      if (status) return status;
    } else {
      crpx_status status = crpx_private_likelihood_project (edge, kernel, partial_values (a, child),
                                                            edge == model ? a->log_pi : NULL, projected);
      if (status) return status;
    }
    double maximum = -INFINITY;
    for (size_t state = 0; state < a->states; state++) {
      v[state] += projected[state];
      if (v[state] > maximum) maximum = v[state];
    }
    if (maximum == -INFINITY) {
      *scale = a->tolerance ? -INFINITY : 0;
      continue;
    }
    *scale += *partial_scale (a, child) + maximum;
    if (!isfinite (*scale)) return CRPX_ERROR_OVERFLOW;
    for (size_t state = 0; state < a->states; state++) v[state] -= maximum;
  }
  return CRPX_OK;
}

static double
pattern_score (likelihood_access *a, crpx_node_id root)
{
  double score = -INFINITY;
  const double *values = partial_values (a, root);
  for (size_t state = 0; state < a->states; state++) {
    double value = a->log_pi[state] + values[state];
    if (a->joint) {
      if (value > score) score = value;
    } else score = crpx_private_likelihood_log_add (score, value);
  }
  return score == -INFINITY ? score : score + *partial_scale (a, root);
}

/* Only reversible stationary marginals obey the pulley principle here.
   Integration and grid approximation may change the transition when splitting
   an edge. Use one kernel for the whole biological edge. */
static crpx_status
check_root_interpretation (const crpx_tree *tree, const crpx_substitution_model *model,
                           const crpx_likelihood_options *options, bool joint)
{
  if (model->grid && options->branch_mode != CRPX_BRANCH_FIXED) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (crpx_tree_is_rooted (tree)) return CRPX_OK;
  if (joint || !crpx_substitution_model_is_reversible (model)) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "This directed or joint-state likelihood requires an explicitly rooted tree");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  if ((model->grid || options->branch_mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL) && !options->collapse_binary_root) {
    crpx_node_id first = crpx_tree_first_child (tree, crpx_tree_root (tree));
    crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, first);
    if (second != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  return CRPX_OK;
}

/* A reversible process can vary by branch on an unrooted tree only when every edge
   preserves the same marginal law. A degree-two storage root splits a single edge. */
static crpx_status
check_models (const crpx_tree *tree, const crpx_branch_models *models, bool collapse)
{
  if (!models->by_node) return models->count ? CRPX_ERROR_INVALID_ARGUMENT : CRPX_OK;
  if (models->count != crpx_tree_node_count (tree)) return CRPX_ERROR_INVALID_ARGUMENT;
  const crpx_substitution_model *base = models->baseline;
  crpx_node_id root = crpx_tree_root (tree);
  for (size_t i = 0; i < models->count; ++i)
    if (i != root) {
      const crpx_substitution_model *m = crpx_branch_model_at (models, i);
      if (m == base) continue;
      if (m->states != base->states) return CRPX_ERROR_INVALID_ARGUMENT;
      if (!crpx_tree_is_rooted (tree)) {
        if (!crpx_substitution_model_is_reversible (m)) return CRPX_ERROR_UNSUPPORTED;
        for (size_t j = 0; j < m->states; ++j)
          if (fabs (m->pi[j] - base->pi[j]) > 64 * DBL_EPSILON * fmax (m->pi[j], base->pi[j]))
            return CRPX_ERROR_UNSUPPORTED;
      }
    }
  if (collapse || !crpx_tree_is_rooted (tree)) {
    crpx_node_id a = crpx_tree_first_child (tree, root);
    crpx_node_id b = a == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, a);
    if (b != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, b) == CRPX_NODE_NONE &&
        (crpx_branch_model_at (models, a) != crpx_branch_model_at (models, b) ||
         (!collapse && crpx_branch_model_at (models, a)->grid)))
      return CRPX_ERROR_UNSUPPORTED;
  }
  return CRPX_OK;
}

/* Repeated dense products amortise a transition matrix. Short feature matrices
   and large sparse alphabets usually benefit from matrix-vector actions. */
static bool
cache_matrix (const crpx_substitution_model *m, size_t patterns, crpx_branch_mode mode, bool traceback)
{
  if (!m->process) return false;
  if (traceback) return true;
  if (mode == CRPX_BRANCH_FIXED_LOG) return false;
  if (crpx_markov_positive_rate_count (m->process) <= 2 * (m->states - 1)) return false;
  return (mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL && patterns > 1) || patterns > m->states;
}

/* Resolve edge parameters once for both ordinary and incremental pruning.
   A storage half-edge must stay an exact identity even when a table maps
   biological zero to a positive length or integrates out all edge lengths. */
static crpx_status
prepare_edge (const crpx_tree *tree, const crpx_substitution_model *model, const crpx_likelihood_options *o,
              crpx_node_id node, crpx_node_id first, crpx_node_id second, crpx_log_kernel *kernel, double *matrix,
              crpx_metric_edges *missing)
{
  if (node == second && model->grid) {
    memset (kernel, 0, sizeof (*kernel));
    return CRPX_OK;
  }
  double value;
  if (model->grid && crpx_private_grid_constant (model)) value = 0;
  else if (node == first) value = o->root_edge_value;
  else if (node == second) value = 0;
  else if (o->edge_values) value = o->edge_values[node];
  else if (o->branch_mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL) value = o->mean_branch_length;
  else {
    crpx_status status = crpx_private_metric_length (tree, node, missing, 1, &value);
    if (status != CRPX_OK) return status;
  }
  if (!isfinite (value) || value < 0) return CRPX_ERROR_INVALID_ARGUMENT;
  return crpx_private_likelihood_prepare_kernel (model, value, o->branch_mode, kernel, matrix);
}

static crpx_status
evaluate_core (const crpx_tree *tree, const crpx_character_data *data, const crpx_branch_models *models,
               const crpx_likelihood_options *options, crpx_likelihood_workspace *w, double *result,
               const crpx_likelihood_binding *binding, bool joint, double tolerance, double *upper)
{
  /* Prepared bindings skip tip remapping and traversal setup. */
  const crpx_substitution_model *m = models ? models->baseline : NULL;
  if (w) w->valid = false;
  if (!tree || !data || !m || !w || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_likelihood_options defaults;
  crpx_likelihood_options_init (&defaults);
  const crpx_likelihood_options *o = options ? options : &defaults;
  crpx_status root_status = check_root_interpretation (tree, m, o, joint);
  if (root_status != CRPX_OK) return root_status;
  size_t nodes = crpx_tree_node_count (tree), patterns = crpx_character_data_patterns (data);
  size_t states = m->states, taxa = crpx_character_data_taxa (data);
  if (!nodes || crpx_character_data_states (data) != states ||
      (o->branch_mode != CRPX_BRANCH_FIXED && o->branch_mode != CRPX_BRANCH_FIXED_LOG &&
       o->branch_mode != CRPX_BRANCH_SITEWISE_EXPONENTIAL) ||
      (o->edge_values ? o->edge_count != nodes : o->edge_count != 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status validation = check_models (tree, models, o->collapse_binary_root);
  if (validation) {
    if (validation == CRPX_ERROR_UNSUPPORTED)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Edge processes conflict with unrooted or collapsed-root interpretation");
    return CRPX_REPORT_STATUS (validation);
  }
  size_t blocks = o->retain_partials ? patterns : (patterns ? 1 : 0);
  if (nodes > SIZE_MAX / sizeof (crpx_log_kernel) || nodes > SIZE_MAX / sizeof (size_t) ||
      taxa > SIZE_MAX / sizeof (crpx_node_id) || states > SIZE_MAX / nodes ||
      (blocks && nodes * states > SIZE_MAX / blocks) || (blocks && nodes > SIZE_MAX / blocks))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = CRPX_OK;
  crpx_tree_workspace *traversal = binding ? binding->traversal : NULL;
  crpx_node_id *tips = binding ? NULL : malloc (taxa * sizeof (*tips));
  size_t *tip_index = binding ? binding->tip_index : malloc (nodes * sizeof (*tip_index));
  if (!tip_index || (!binding && !tips)) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (nodes > w->kernel_capacity) {
    crpx_log_kernel *grown = realloc (w->kernels, nodes * sizeof (*grown));
    if (!grown) { status = CRPX_ERROR_ALLOCATION; goto done; }
    w->kernels = grown;
    w->kernel_capacity = nodes;
  }
  status = reserve_doubles (&w->log_pi, &w->pi_capacity, states);
  if (status != CRPX_OK) goto done;
  crpx_log_kernel *kernels = w->kernels;
  double *log_pi = w->log_pi;
  if (!binding) {
    status = crpx_character_data_map_tips (data, tree, tips, taxa);
    if (status != CRPX_OK) goto done;
    for (size_t i = 0; i < nodes; ++i) tip_index[i] = SIZE_MAX;
    for (size_t i = 0; i < taxa; ++i) tip_index[tips[i]] = i;
    status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
    if (status == CRPX_OK) status = crpx_tree_workspace_refresh (traversal, tree);
    if (status != CRPX_OK) goto done;
  }
  for (size_t i = 0; i < states; ++i) log_pi[i] = log (m->pi[i]);
  crpx_node_id root = crpx_tree_root (tree), first = CRPX_NODE_NONE, second = CRPX_NODE_NONE;
  if (o->collapse_binary_root) {
    first = crpx_tree_first_child (tree, root);
    if (first != CRPX_NODE_NONE) second = crpx_tree_next_sibling (tree, first);
    if (second == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, second) != CRPX_NODE_NONE ||
        !isfinite (o->root_edge_value) || o->root_edge_value < 0) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
  }
  size_t cached = 0;
  if (models->by_node) {
    for (size_t node = 0; node < nodes; ++node)
      if (node != root) cached += cache_matrix (crpx_branch_model_at (models, node), patterns, o->branch_mode, joint);
  } else if (!tolerance && cache_matrix (m, patterns, o->branch_mode, joint)) cached = nodes - 1;
  if (cached) {
    if (cached > SIZE_MAX / states / states) {
      status = CRPX_ERROR_OVERFLOW;
      goto done;
    }
    status = reserve_doubles (&w->matrices, &w->matrix_capacity, cached * states * states);
    if (status) goto done;
  }
  /* Truncated pruning never materialises a matrix. Reuse that capacity for
     one error bound per node, independent of pattern count. */
  if (tolerance) {
    status = reserve_doubles (&w->matrices, &w->matrix_capacity, nodes);
    if (status) goto done;
  }
  double *next_matrix = w->matrices;
  crpx_metric_edges missing = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  for (size_t node = 0; node < nodes; ++node) if (node != root) {
    const crpx_substitution_model *edge = crpx_branch_model_at (models, node);
    double *matrix = NULL;
    if (cached && cache_matrix (edge, patterns, o->branch_mode, joint)) {
      matrix = next_matrix;
      next_matrix += states * states;
    }
    status = prepare_edge (tree, edge, o, (crpx_node_id)node, first, second, kernels + node, matrix, &missing);
    if (status) goto done;
  }
  status = reserve_doubles (&w->partials, &w->partial_capacity, blocks * nodes * states);
  if (status == CRPX_OK) status = reserve_doubles (&w->scales, &w->scale_capacity, blocks * nodes);
  if (status == CRPX_OK) status = reserve_doubles (&w->pattern_logs, &w->pattern_capacity, patterns);
  if (status == CRPX_OK && states > w->state_capacity) {
    double *scratch = malloc (states * sizeof (double)), *projected = malloc (states * sizeof (double));
    if (!scratch || !projected) {
      free (scratch);
      free (projected);
      status = CRPX_ERROR_ALLOCATION;
    } else {
      free (w->scratch);
      free (w->projected);
      w->scratch = scratch;
      w->projected = projected;
      w->state_capacity = states;
    }
  }
  if (status != CRPX_OK) goto done;
  const size_t *weights = crpx_character_data_pattern_weights (data);
  const crpx_node_id *order = crpx_tree_workspace_postorder (traversal);
  likelihood_access access = {.bank = {w, NULL},
                              .nodes = nodes,
                              .states = states,
                              .log_pi = log_pi,
                              .joint = joint,
                              .models = models->by_node ? models : NULL,
                              .tolerance = tolerance,
                              .log_error = tolerance ? w->matrices : NULL};
  long double total = 0, bound = 0;
  for (size_t p = 0; p < patterns; ++p) {
    access.log_maximum = 0;
    access.block = o->retain_partials ? p : 0;
    for (size_t k = 0; k < nodes; ++k) {
      status = prune_node (tree, data, m, tip_index, p, &access, order[k]);
      if (status != CRPX_OK) goto done;
    }
    double log_probability = pattern_score (&access, root);
    w->pattern_logs[p] = log_probability;
    if (weights[p]) {
      total += (long double)weights[p] * log_probability;
      if (tolerance) {
        double high = crpx_private_likelihood_log_add (log_probability, access.log_error[root]);
        high = fmax (log_probability, fmin (high, access.log_maximum));
        bound += (long double)weights[p] * high;
      }
    }
  }
  if (isnan (total) || total > DBL_MAX || (isfinite (total) && total < -DBL_MAX)) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  w->nodes = nodes;
  w->states = states;
  w->patterns = patterns;
  w->retained = o->retain_partials;
  w->valid = true;
  *result = (double)total;
  if (upper) *upper = (double)bound;
done:
  if (!binding) { free (tips); free (tip_index); crpx_tree_workspace_free (traversal); }
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_likelihood_evaluate (const crpx_tree *tree, const crpx_character_data *data, const crpx_substitution_model *model,
                          const crpx_likelihood_options *options, crpx_likelihood_workspace *workspace, double *score)
{
  crpx_branch_models models = {model, NULL, 0};
  return crpx_likelihood_evaluate_branch_models (tree, data, &models, options, workspace, score);
}

crpx_status
crpx_likelihood_evaluate_branch_models (const crpx_tree *tree, const crpx_character_data *data,
                                        const crpx_branch_models *models, const crpx_likelihood_options *options,
                                        crpx_likelihood_workspace *workspace, double *score)
{ return evaluate_core (tree, data, models, options, workspace, score, NULL, false, 0, NULL); }
crpx_status
crpx_likelihood_evaluate_prepared (const crpx_likelihood_binding *binding, const crpx_substitution_model *model,
                                   const crpx_likelihood_options *options, crpx_likelihood_workspace *workspace,
                                   double *score)
{
  if (!binding) {
    if (workspace) workspace->valid = false;
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  crpx_branch_models models = {model, NULL, 0};
  return evaluate_core (binding->tree, binding->data, &models, options, workspace, score, binding, false, 0, NULL);
}
crpx_status
crpx_likelihood_evaluate_truncated (const crpx_likelihood_binding *binding, const crpx_substitution_model *model,
                                    const crpx_likelihood_options *options, double tolerance,
                                    crpx_likelihood_workspace *w, crpx_log_likelihood_interval *interval)
{
  if (w) w->valid = false;
  if (!binding || !model || !interval || !w || !(tolerance >= DBL_EPSILON && tolerance < 1))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!model->process || (options && options->branch_mode != CRPX_BRANCH_FIXED))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_branch_models models = {model, NULL, 0};
  crpx_log_likelihood_interval result;
  crpx_status s = evaluate_core (binding->tree, binding->data, &models, options, w, &result.lower, binding, false,
                                 tolerance, &result.upper);
  if (!s) *interval = result;
  return s;
}

const double *
crpx_likelihood_workspace_pattern_log_likelihoods (const crpx_likelihood_workspace *w, size_t *count)
{
  if (count) *count = w && w->valid ? w->patterns : 0;
  return w && w->valid ? w->pattern_logs : NULL;
}
crpx_status
crpx_likelihood_workspace_log_partial (const crpx_likelihood_workspace *w, crpx_node_id node, size_t pattern,
                                       const double **values, double *scale)
{
  if (!w || !values || !scale) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!w->valid || !w->retained) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  if (node >= w->nodes || pattern >= w->patterns) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *values = w->partials + (pattern * w->nodes + node) * w->states;
  *scale = w->scales[pattern * w->nodes + node];
  return CRPX_OK;
}
crpx_status
crpx_likelihood_workspace_partial (crpx_likelihood_workspace *w, crpx_node_id node, size_t pattern,
                                   const double **values, double *scale)
{
  if (!values || !scale) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const double *logs;
  double offset;
  crpx_status status = crpx_likelihood_workspace_log_partial (w, node, pattern, &logs, &offset);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t s = 0; s < w->states; ++s) w->scratch[s] = exp (logs[s]);
  *values = w->scratch;
  *scale = offset;
  return CRPX_OK;
}

const crpx_log_kernel *
crpx_private_likelihood_kernels (const crpx_likelihood_workspace *workspace)
{
  return workspace && workspace->valid ? workspace->kernels : NULL;
}

crpx_status
crpx_private_likelihood_evaluate_joint (const crpx_tree *tree, const crpx_character_data *data,
                                        const crpx_branch_models *models, const crpx_likelihood_options *options,
                                        crpx_likelihood_workspace *workspace, bool sample, double *score)
{ return evaluate_core (tree, data, models, options, workspace, score, NULL, !sample, 0, NULL); }

/* Optional sessions keep numerical state separate from the canonical tree. Felsenstein's node contraction depends only on child partials,
   incoming child kernels and observations. Changed local dependencies therefore invalidate their upward closure; all other accepted
   partials remain mathematically valid. Each node selects one of two O(patterns*states) slots. A trial writes the other slot only for dirty
   nodes, and commit flips those selectors. Reject needs no partial copy. Compare generator kernels and root weights by value.
   For table kernels the session holds a reference, allowing direct grid entry comparison. Only incremental sessions allocate
   two banks and dependency metadata. */
struct crpx_likelihood_session {
  crpx_tree *tree;
  const crpx_character_data *data;
  crpx_tree_workspace *traversal;
  crpx_likelihood_workspace *bank[2];
  crpx_tree_edit *edit;
  size_t *tip_index;
  crpx_node_id *first, *next;
  unsigned char *selected, *dirty;
  size_t nodes, states, recomputed;
  uint64_t accepted_revision, trial_revision;
  bool incremental, accepted, pending, trial_valid;
  crpx_transition_grid *accepted_grid, *trial_grid;
  bool accepted_hky, accepted_rates, trial_hky, trial_rates, accepted_process, trial_process;
};

void
crpx_likelihood_session_options_init (crpx_likelihood_session_options *options)
{
  if (options) *options = (crpx_likelihood_session_options){false};
}

void
crpx_likelihood_session_free (crpx_likelihood_session *session)
{
  if (!session) return;
  if (session->pending) crpx_likelihood_session_reject (session);
  crpx_likelihood_workspace_free (session->bank[0]);
  crpx_likelihood_workspace_free (session->bank[1]);
  crpx_tree_workspace_free (session->traversal);
  crpx_character_data_free ((crpx_character_data *)session->data);
  free (session->tip_index);
  free (session->first);
  free (session->next);
  free (session->selected);
  free (session->dirty);
  crpx_private_grid_free (session->accepted_grid);
  crpx_private_grid_free (session->trial_grid);
  free (session);
}

crpx_status
crpx_likelihood_session_new (crpx_tree *tree, const crpx_character_data *data,
                             const crpx_likelihood_session_options *options, crpx_likelihood_session **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !data || !crpx_tree_node_count (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t nodes = crpx_tree_node_count (tree), taxa = crpx_character_data_taxa (data);
  if (nodes > SIZE_MAX / sizeof (size_t) || taxa > SIZE_MAX / sizeof (crpx_node_id))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_likelihood_session *s = calloc (1, sizeof *s);
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->tree = tree;
  s->nodes = nodes;
  s->states = crpx_character_data_states (data);
  s->incremental = options && options->enable_incremental;
  s->accepted_revision = crpx_tree_revision (tree);
  crpx_status status = crpx_character_data_retain (data);
  if (status == CRPX_OK) { s->data = data; status = crpx_likelihood_workspace_new (&s->bank[0]); }
  if (status == CRPX_OK && s->incremental) {
    status = crpx_likelihood_workspace_new (&s->bank[1]);
    s->tip_index = malloc (nodes * sizeof *s->tip_index);
    s->first = malloc (nodes * sizeof *s->first);
    s->next = malloc (nodes * sizeof *s->next);
    s->selected = calloc (nodes, 1);
    s->dirty = calloc (nodes, 1);
    crpx_node_id *tips = malloc (taxa * sizeof *tips);
    if (!s->tip_index || !s->first || !s->next || !s->selected || !s->dirty || !tips) status = CRPX_ERROR_ALLOCATION;
    if (status == CRPX_OK) status = crpx_character_data_map_tips (data, tree, tips, taxa);
    if (status == CRPX_OK) {
      for (size_t node = 0; node < nodes; node++) s->tip_index[node] = SIZE_MAX;
      for (size_t taxon = 0; taxon < taxa; taxon++) s->tip_index[tips[taxon]] = taxon;
      status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &s->traversal);
      if (status == CRPX_OK) status = crpx_tree_workspace_refresh (s->traversal, tree);
    }
    free (tips);
  }
  if (status != CRPX_OK) crpx_likelihood_session_free (s);
  else *out = s;
  return CRPX_REPORT_STATUS (status);
}

size_t
crpx_likelihood_session_storage_size (const crpx_likelihood_session *s)
{
  if (!s) return 0;
  return sizeof *s + crpx_likelihood_workspace_storage_size (s->bank[0]) +
         crpx_likelihood_workspace_storage_size (s->bank[1]) + crpx_tree_workspace_storage_size (s->traversal) +
         (s->incremental ? s->nodes * (sizeof (size_t) + 2 * sizeof (crpx_node_id) + 2) : 0);
}

bool
crpx_likelihood_session_has_pending_trial (const crpx_likelihood_session *s)
{
  return s && s->pending;
}

size_t
crpx_likelihood_session_recomputed_nodes (const crpx_likelihood_session *s)
{
  return s ? s->recomputed : 0;
}

/* The existing workspace capacity representation is shared with full pruning. */
static crpx_status
reserve_session_bank (crpx_likelihood_workspace *w, size_t nodes, size_t patterns, size_t states)
{
  if (nodes > SIZE_MAX / sizeof (crpx_log_kernel) || states > SIZE_MAX / nodes ||
      (patterns && nodes * states > SIZE_MAX / patterns) || (patterns && nodes > SIZE_MAX / patterns))
    return CRPX_ERROR_OVERFLOW;
  if (nodes > w->kernel_capacity) {
    crpx_log_kernel *kernels = realloc (w->kernels, nodes * sizeof *kernels);
    if (!kernels) return CRPX_ERROR_ALLOCATION;
    w->kernels = kernels;
    w->kernel_capacity = nodes;
  }
  crpx_status status = reserve_doubles (&w->partials, &w->partial_capacity, patterns * nodes * states);
  if (status == CRPX_OK) status = reserve_doubles (&w->scales, &w->scale_capacity, patterns * nodes);
  if (status == CRPX_OK) status = reserve_doubles (&w->pattern_logs, &w->pattern_capacity, patterns);
  if (status == CRPX_OK) status = reserve_doubles (&w->log_pi, &w->pi_capacity, states);
  if (status == CRPX_OK && states > w->state_capacity) {
    double *scratch = malloc (states * sizeof *scratch), *projected = malloc (states * sizeof *projected);
    if (!scratch || !projected) { free (scratch); free (projected); return CRPX_ERROR_ALLOCATION; }
    free (w->scratch);
    free (w->projected);
    w->scratch = scratch;
    w->projected = projected;
    w->state_capacity = states;
  }
  return status;
}

/* Promotion changes only selectors and small metadata, never copies partial arrays. */
static void
promote_session (crpx_likelihood_session *s)
{
  if (s->incremental) {
    for (size_t node = 0; node < s->nodes; node++) {
      if (s->dirty[node]) s->selected[node] ^= 1;
      s->first[node] = crpx_tree_first_child (s->tree, (crpx_node_id)node);
      s->next[node] = crpx_tree_next_sibling (s->tree, (crpx_node_id)node);
    }
    double *values = s->bank[0]->log_pi;
    s->bank[0]->log_pi = s->bank[1]->log_pi;
    s->bank[1]->log_pi = values;
    size_t capacity = s->bank[0]->pi_capacity;
    s->bank[0]->pi_capacity = s->bank[1]->pi_capacity;
    s->bank[1]->pi_capacity = capacity;
    values = s->bank[0]->pattern_logs;
    s->bank[0]->pattern_logs = s->bank[1]->pattern_logs;
    s->bank[1]->pattern_logs = values;
    capacity = s->bank[0]->pattern_capacity;
    s->bank[0]->pattern_capacity = s->bank[1]->pattern_capacity;
    s->bank[1]->pattern_capacity = capacity;
    /* Explicit generators use one snapshot per bank, independent of the number of edges. */
    if (s->trial_process) {
      values = s->bank[0]->matrices;
      s->bank[0]->matrices = s->bank[1]->matrices;
      s->bank[1]->matrices = values;
      capacity = s->bank[0]->matrix_capacity;
      s->bank[0]->matrix_capacity = s->bank[1]->matrix_capacity;
      s->bank[1]->matrix_capacity = capacity;
    }
    crpx_private_grid_free (s->accepted_grid);
    s->accepted_grid = s->trial_grid;
    s->trial_grid = NULL;
    s->accepted_process = s->trial_process;
    s->accepted_hky = s->trial_hky;
    s->accepted_rates = s->trial_rates;
  }
  s->accepted = true;
  s->accepted_revision = crpx_tree_revision (s->tree);
  s->pending = false;
  s->edit = NULL;
}

crpx_status
crpx_likelihood_session_commit (crpx_likelihood_session *s)
{
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!s->pending) return CRPX_OK;
  if (!s->trial_valid || crpx_tree_revision (s->tree) != s->trial_revision)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = s->edit ? crpx_tree_edit_commit (s->edit) : CRPX_OK;
  if (status == CRPX_OK) promote_session (s);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_likelihood_session_reject (crpx_likelihood_session *s)
{
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!s->pending) return CRPX_OK;
  crpx_status status = CRPX_OK;
  if (s->edit) {
    status = crpx_tree_edit_is_enabled (s->edit) ? crpx_tree_edit_rollback (s->edit) : crpx_tree_edit_commit (s->edit);
  } else if (s->incremental && crpx_tree_revision (s->tree) != s->accepted_revision)
    status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) {
    crpx_private_grid_free (s->trial_grid);
    s->trial_grid = NULL;
    s->accepted_revision = crpx_tree_revision (s->tree);
    s->pending = false;
    s->trial_valid = false;
    s->edit = NULL;
    if (!s->incremental) s->bank[0]->valid = false;
  }
  return CRPX_REPORT_STATUS (status);
}

/* Check revision provenance before touching the accepted numerical buffers. */
static crpx_status
begin_session_trial (crpx_likelihood_session *s, crpx_tree_edit *edit)
{
  if (s->pending) return CRPX_ERROR_INVALID_ARGUMENT;
  if (edit && (!crpx_tree_edit_is_active (edit) || crpx_tree_edit_get_tree (edit) != s->tree))
    return CRPX_ERROR_INVALID_ARGUMENT;
  uint64_t revision = crpx_tree_revision (s->tree);
  if (s->incremental) {
    if (edit) {
      if (!crpx_tree_edit_is_enabled (edit)) return CRPX_ERROR_UNSUPPORTED;
      crpx_tree_edit_record record;
      crpx_status status = crpx_tree_edit_get_changes (edit, &record);
      if (status != CRPX_OK) return status;
      if (record.tree != s->tree || record.old_revision != s->accepted_revision || record.new_revision != revision ||
          record.rolled_back)
        return CRPX_ERROR_INVALID_ARGUMENT;
      s->edit = edit;
      s->pending = true;
      s->trial_valid = false;
      s->trial_revision = revision;
      if (record.categories & (CRPX_TREE_CHANGE_LABEL | CRPX_TREE_CHANGE_NODE_COUNT)) return CRPX_ERROR_UNSUPPORTED;
    } else if (revision != s->accepted_revision) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  s->edit = edit;
  s->pending = s->accepted || edit;
  s->trial_valid = false;
  s->trial_revision = revision;
  return CRPX_OK;
}

/* Compare kernels by their numerical contents. Same-address model replacement and in-place edge-array updates cannot leave stale cached
   contractions behind. */
static crpx_status
prepare_session_kernels (crpx_likelihood_session *s, const crpx_substitution_model *model,
                         const crpx_likelihood_options *o)
{
  crpx_status root_status = check_root_interpretation (s->tree, model, o, false);
  if (root_status != CRPX_OK) return root_status;
  crpx_node_id root = crpx_tree_root (s->tree), first = CRPX_NODE_NONE, second = CRPX_NODE_NONE;
  if (o->collapse_binary_root) {
    first = crpx_tree_first_child (s->tree, root);
    if (first != CRPX_NODE_NONE) second = crpx_tree_next_sibling (s->tree, first);
    if (second == CRPX_NODE_NONE || crpx_tree_next_sibling (s->tree, second) != CRPX_NODE_NONE ||
        !isfinite (o->root_edge_value) || o->root_edge_value < 0)
      return CRPX_ERROR_INVALID_ARGUMENT;
  }
  for (size_t state = 0; state < s->states; state++) s->bank[1]->log_pi[state] = log (model->pi[state]);
  bool global = !s->accepted || s->accepted_hky != model->hky || s->accepted_rates != (model->rates != NULL) ||
                memcmp (s->bank[0]->log_pi, s->bank[1]->log_pi, s->states * sizeof (double));
  global |= s->accepted_process != (model->process != NULL);
  /* A retained immutable table rules out stale hits on allocator address reuse.
     Compare the particular selected matrices below when the table is unchanged. */
  global |= s->accepted_grid != model->grid;
  if (model->process) {
    size_t count = s->states * s->states;
    crpx_status status = reserve_doubles (&s->bank[1]->matrices, &s->bank[1]->matrix_capacity, count);
    if (status) return status;
    memcpy (s->bank[1]->matrices, crpx_markov_get_rate_matrix (model->process), count * sizeof (double));
    if (!global && memcmp (s->bank[0]->matrices, s->bank[1]->matrices, count * sizeof (double))) global = true;
  }
  memset (s->dirty, 0, s->nodes);
  crpx_metric_edges missing = crpx_private_metric_edges (s->tree, crpx_tree_is_rooted (s->tree));
  for (size_t node = 0; node < s->nodes; node++) {
    crpx_node_id child = crpx_tree_first_child (s->tree, (crpx_node_id)node);
    if ((child == CRPX_NODE_NONE) != (s->tip_index[node] != SIZE_MAX)) return CRPX_ERROR_INVALID_ARGUMENT;
    crpx_log_kernel kernel;
    if (node == root) memset (&kernel, 0, sizeof kernel);
    else {
      crpx_status status = prepare_edge (s->tree, model, o, (crpx_node_id)node, first, second, &kernel, NULL, &missing);
      if (status) return status;
    }
    unsigned int slot = s->selected[node];
    bool changed = global || memcmp (s->bank[slot]->kernels + node, &kernel, sizeof kernel) ||
                   s->first[node] != child || s->next[node] != crpx_tree_next_sibling (s->tree, (crpx_node_id)node);
    memcpy (s->bank[1 - slot]->kernels + node, &kernel, sizeof kernel);
    if (changed) s->dirty[node] = 1;
    /* A changed sibling link invalidates its parent's child-product as well. */
    if (s->accepted && s->next[node] != crpx_tree_next_sibling (s->tree, (crpx_node_id)node)) {
      crpx_node_id parent = crpx_tree_parent (s->tree, (crpx_node_id)node);
      if (parent != CRPX_NODE_NONE) s->dirty[parent] = 1;
    }
  }
  const crpx_node_id *order = crpx_tree_workspace_postorder (s->traversal);
  for (size_t index = 0; index < s->nodes; index++) {
    crpx_node_id node = order[index], parent = crpx_tree_parent (s->tree, node);
    if (s->dirty[node] && parent != CRPX_NODE_NONE) s->dirty[parent] = 1;
  }
  return CRPX_OK;
}

crpx_status
crpx_likelihood_session_evaluate (crpx_likelihood_session *s, const crpx_substitution_model *model,
                                  const crpx_likelihood_options *options, crpx_tree_edit *edit, double *score)
{
  if (!s || !model || !score) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = begin_session_trial (s, edit);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  double value;
  if (!s->incremental) {
    status = crpx_likelihood_evaluate (s->tree, s->data, model, options, s->bank[0], &value);
    if (status == CRPX_OK) s->recomputed = crpx_tree_node_count (s->tree);
  } else {
    crpx_likelihood_options defaults;
    crpx_likelihood_options_init (&defaults);
    const crpx_likelihood_options *o = options ? options : &defaults;
    size_t patterns = crpx_character_data_patterns (s->data);
    if (crpx_tree_node_count (s->tree) != s->nodes || model->states != s->states ||
        (o->branch_mode != CRPX_BRANCH_FIXED && o->branch_mode != CRPX_BRANCH_FIXED_LOG &&
         o->branch_mode != CRPX_BRANCH_SITEWISE_EXPONENTIAL) ||
        (o->edge_values ? o->edge_count != s->nodes : o->edge_count != 0))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    status = crpx_tree_workspace_refresh (s->traversal, s->tree);
    if (status == CRPX_OK) status = reserve_session_bank (s->bank[0], s->nodes, patterns, s->states);
    if (status == CRPX_OK) status = reserve_session_bank (s->bank[1], s->nodes, patterns, s->states);
    if (status == CRPX_OK) status = prepare_session_kernels (s, model, o);
    if (status == CRPX_OK) {
      likelihood_access access = {.bank = {s->bank[0], s->bank[1]},
                                  .selected = s->selected,
                                  .dirty = s->dirty,
                                  .nodes = s->nodes,
                                  .states = s->states,
                                  .log_pi = s->bank[1]->log_pi,
                                  .trial = true};
      const crpx_node_id *order = crpx_tree_workspace_postorder (s->traversal);
      const size_t *weights = crpx_character_data_pattern_weights (s->data);
      crpx_node_id root = crpx_tree_root (s->tree);
      long double total = 0;
      for (size_t pattern = 0; pattern < patterns && status == CRPX_OK; pattern++) {
        access.block = pattern;
        for (size_t index = 0; index < s->nodes; index++) if (s->dirty[order[index]]) {
          status = prune_node (s->tree, s->data, model, s->tip_index, pattern, &access, order[index]);
          if (status != CRPX_OK) break;
        }
        if (status != CRPX_OK) break;
        double probability = pattern_score (&access, root);
        s->bank[1]->pattern_logs[pattern] = probability;
        if (weights[pattern]) total += (long double)weights[pattern] * probability;
      }
      if (status == CRPX_OK && (isnan (total) || total > DBL_MAX || (isfinite (total) && total < -DBL_MAX)))
        status = CRPX_ERROR_OVERFLOW;
      if (status == CRPX_OK) status = crpx_private_grid_retain (model->grid);
      if (status == CRPX_OK) {
        s->trial_grid = model->grid;
        value = (double)total;
        s->recomputed = 0;
        for (size_t node = 0; node < s->nodes; node++) s->recomputed += s->dirty[node] != 0;
        s->trial_process = model->process != NULL;
        s->trial_hky = model->hky;
        s->trial_rates = model->rates != NULL;
      }
    }
  }
  if (status == CRPX_OK) {
    s->trial_valid = true;
    if (!s->pending) promote_session (s);
    *score = value;
  }
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
bool
crpx_likelihood_session_pending (const crpx_likelihood_session *session)
{ return crpx_likelihood_session_has_pending_trial (session); }

crpx_status
crpx_likelihood_evaluate_branches (const crpx_tree *tree, const crpx_character_data *data,
                                   const crpx_branch_models *models, const crpx_likelihood_options *options,
                                   crpx_likelihood_workspace *workspace, double *log_likelihood)
{ return crpx_likelihood_evaluate_branch_models (tree, data, models, options, workspace, log_likelihood); }
