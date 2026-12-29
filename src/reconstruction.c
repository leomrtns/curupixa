/* Full-data messages inspired by branchtraits/src/discrete.c, generalised to
 * curupixa model/data contracts. Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Reconstruct marginal ancestral probabilities or optimal parsimony states from discrete observations. */
#include "reconstruction.h"
#include "parsimony_internal.h"
#include "likelihood_kernel_internal.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct crpx_reconstruction_workspace {
  crpx_likelihood_workspace *likelihood;
  crpx_tree_workspace *traversal;
  double *buffers;
  size_t *zeros;
  crpx_node_id *tips;
  size_t buffer_capacity, zero_capacity, tip_capacity;
};
struct crpx_likelihood_reconstruction {
  size_t nodes, patterns, states;
  double score, *probabilities;
};
struct crpx_likelihood_directions {
  size_t nodes, patterns, states;
  crpx_node_id root, identity, split_first, split_second;
  bool rooted;
  const crpx_substitution_model **models;
  size_t *weights;
  double *parent, *child, *scale;
  double **log_vectors; /* Only cuts whose normalised probabilities lose precision. */
};

struct crpx_parsimony_reconstruction {
  size_t nodes, patterns, states;
  double score, *pattern_scores;
  size_t *assignment;
  unsigned char *optimal;
};
crpx_status
crpx_reconstruction_workspace_new (crpx_reconstruction_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_reconstruction_workspace_clear (crpx_reconstruction_workspace *w)
{
  if (!w) return;
  crpx_likelihood_workspace_free (w->likelihood);
  crpx_tree_workspace_free (w->traversal);
  free (w->buffers);
  free (w->zeros);
  free (w->tips);
  memset (w, 0, sizeof (*w));
}
void
crpx_reconstruction_workspace_free (crpx_reconstruction_workspace *w)
{
  if (w) { crpx_reconstruction_workspace_clear (w); free (w); }
}
static void *
grow (void *array, size_t *capacity, size_t count, size_t unit, crpx_status *status)
{
  if (*status != CRPX_OK || count <= *capacity) return array;
  if (count > SIZE_MAX / unit) { *status = CRPX_ERROR_OVERFLOW; return array; }
  void *p = realloc (array, count * unit);
  if (!p) { *status = CRPX_ERROR_ALLOCATION; return array; }
  *capacity = count;
  return p;
}
static crpx_status
prepare_reconstruction (const crpx_tree *tree, const crpx_character_data *data, crpx_reconstruction_workspace *w,
                        bool tips_already_mapped)
{
  size_t n = crpx_tree_node_count (tree), k = crpx_character_data_states (data), t = crpx_character_data_taxa (data);
  if (!n || !k || !t) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (k > SIZE_MAX / 5 || n > SIZE_MAX / k || n * k > (SIZE_MAX - 5 * k) / 3)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = CRPX_OK;
  w->buffers = grow (w->buffers, &w->buffer_capacity, 3 * n * k + 5 * k, sizeof (double), &status);
  w->zeros = grow (w->zeros, &w->zero_capacity, k, sizeof (size_t), &status);
  if (!tips_already_mapped) w->tips = grow (w->tips, &w->tip_capacity, t, sizeof (crpx_node_id), &status);
  if (status == CRPX_OK && !w->traversal)
    status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w->traversal);
  /* Likelihood evaluation already validates/maps observations. Parsimony owns that setup here; avoid a redundant map in the likelihood
     reconstruction. */
  if (status == CRPX_OK && !tips_already_mapped) status = crpx_character_data_map_tips (data, tree, w->tips, t);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w->traversal, tree);
  return CRPX_REPORT_STATUS (status);
}
static double
subtract_log_maximum (double *v, size_t k)
{
  double maximum = -INFINITY;
  for (size_t s = 0; s < k; ++s) if (v[s] > maximum) maximum = v[s];
  if (isfinite (maximum))
    for (size_t s = 0; s < k; ++s) v[s] -= maximum;
  return maximum;
}
static double
log_sum_exp (const double *v, size_t k)
{
  double value = -INFINITY;
  for (size_t s = 0; s < k; ++s) value = crpx_private_likelihood_log_add (value, v[s]);
  return value;
}
void
crpx_likelihood_reconstruction_free (crpx_likelihood_reconstruction *r)
{
  if (r) { free (r->probabilities); free (r); }
}
size_t
crpx_likelihood_reconstruction_nodes (const crpx_likelihood_reconstruction *r)
{
  return r ? r->nodes : 0;
}
size_t
crpx_likelihood_reconstruction_patterns (const crpx_likelihood_reconstruction *r)
{
  return r ? r->patterns : 0;
}
size_t
crpx_likelihood_reconstruction_states (const crpx_likelihood_reconstruction *r)
{
  return r ? r->states : 0;
}
double
crpx_likelihood_reconstruction_get_log_likelihood (const crpx_likelihood_reconstruction *r)
{
  return r ? r->score : NAN;
}
const double *
crpx_likelihood_reconstruction_probabilities (const crpx_likelihood_reconstruction *r, crpx_node_id node,
                                              size_t pattern)
{
  return r && node < r->nodes && pattern < r->patterns ? r->probabilities + (pattern * r->nodes + node) * r->states
                                                       : NULL;
}
static crpx_status
prepare_directions (crpx_likelihood_directions *d, const crpx_tree *tree, const crpx_character_data *data,
                    const crpx_branch_models *models, size_t n, size_t p, size_t k)
{
  d->root = crpx_tree_root (tree);
  d->nodes = n;
  d->patterns = p;
  d->states = k;
  if (n > SIZE_MAX / sizeof (*d->models) || p > SIZE_MAX / sizeof (*d->weights)) return CRPX_ERROR_OVERFLOW;
  d->models = malloc (n * sizeof (*d->models));
  if (!d->models) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) d->models[i] = i == d->root ? NULL : crpx_branch_model_at (models, i);
  if (!p) return CRPX_OK;
  /* The caller has checked the full product before allocating partials. */
  d->weights = malloc (p * sizeof (*d->weights));
  d->parent = malloc (p * n * k * sizeof (double));
  d->child = malloc (p * n * k * sizeof (double));
  d->scale = malloc (p * n * sizeof (double));
  if (!d->weights || !d->parent || !d->child || !d->scale) return CRPX_ERROR_ALLOCATION;
  memcpy (d->weights, crpx_character_data_pattern_weights (data), p * sizeof (*d->weights));
  return CRPX_OK;
}

/* A tiny state may be the only one reachable across a candidate branch.
   Retain its original log weights without enlarging ordinary snapshots. */
static crpx_status
retain_log_vectors (crpx_likelihood_directions *d, size_t index, const double *parent, const double *child)
{
  if (!d->log_vectors) {
    d->log_vectors = calloc (d->nodes * d->patterns, sizeof (*d->log_vectors));
    if (!d->log_vectors) return CRPX_ERROR_ALLOCATION;
  }
  size_t k = d->states;
  double *pair = malloc (2 * k * sizeof (*pair));
  if (!pair) return CRPX_ERROR_ALLOCATION;
  memcpy (pair, parent, k * sizeof (*pair));
  memcpy (pair + k, child, k * sizeof (*pair));
  d->log_vectors[index] = pair;
  return CRPX_OK;
}

static crpx_status
reconstruct (const crpx_tree *tree, const crpx_character_data *data, const crpx_branch_models *models,
             const crpx_likelihood_options *options, crpx_reconstruction_workspace *w,
             crpx_likelihood_reconstruction **out, double *component_logs, crpx_likelihood_directions *d)
{
  const crpx_substitution_model *m = models ? models->baseline : NULL;
  if (!out && !d) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (out) *out = NULL;
  if (!tree || !data || !m || !w) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_tree_node_count (tree), k = crpx_substitution_model_states (m),
         p = crpx_character_data_patterns (data);
  if (!n || !k || k != crpx_character_data_states (data)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / k || (p && n * k > SIZE_MAX / p / sizeof (double)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = prepare_reconstruction (tree, data, w, true);
  crpx_likelihood_reconstruction *r = NULL;
  if (status != CRPX_OK) goto done;
  if (!w->likelihood) status = crpx_likelihood_workspace_new (&w->likelihood);
  if (status != CRPX_OK) goto done;
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  if (options) o = *options;
  o.retain_partials = true;
  double score;
  status = crpx_likelihood_evaluate_branch_models (tree, data, models, &o, w->likelihood, &score);
  if (status != CRPX_OK) goto done;
  if (d) {
    d->rooted = crpx_tree_is_rooted (tree);
    d->identity = d->split_first = d->split_second = CRPX_NODE_NONE;
    crpx_node_id first = crpx_tree_first_child (tree, crpx_tree_root (tree));
    crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, first);
    if (o.collapse_binary_root) d->identity = second;
    else if (!d->rooted && second != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE) {
      d->split_first = first;
      d->split_second = second;
    }
    status = prepare_directions (d, tree, data, models, n, p, k);
    if (status) goto done;
  } else {
    r = calloc (1, sizeof (*r));
    if (!r) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
    r->nodes = n;
    r->states = k;
    r->patterns = p;
    r->score = score;
    r->probabilities = p ? malloc (p * n * k * sizeof (double)) : NULL;
    if (p && !r->probabilities) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
  }
  double *down = w->buffers, *up = down + n * k, *message = up + n * k, *scratch = message + n * k;
  double *total = scratch + k, *exclude = total + k, *temp = exclude + k, *log_pi = temp + k;
  const double *pi = crpx_substitution_model_frequencies (m);
  for (size_t s = 0; s < k; ++s) log_pi[s] = log (pi[s]);
  crpx_node_id root = crpx_tree_root (tree);
  const crpx_log_kernel *kernels = crpx_private_likelihood_kernels (w->likelihood);
  const crpx_node_id *pre = crpx_tree_workspace_preorder (w->traversal);
  const double *pattern_logs = crpx_likelihood_workspace_pattern_log_likelihoods (w->likelihood, NULL);
  for (size_t pattern = 0; pattern < p; ++pattern) {
    /* A mixture can assign zero posterior weight to an impossible component. */
    if (component_logs) {
      component_logs[pattern] = pattern_logs[pattern];
      if (pattern_logs[pattern] == -INFINITY) {
        memset (r->probabilities + pattern * n * k, 0, n * k * sizeof (double));
        continue;
      }
    }

    if (!isfinite (pattern_logs[pattern])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    for (size_t node = 0; node < n; ++node) {
      const double *partial;
      double scale;
      status = crpx_likelihood_workspace_log_partial (w->likelihood, (crpx_node_id)node, pattern, &partial, &scale);
      if (status != CRPX_OK) goto done;
      memcpy (down + node * k, partial, k * sizeof (double));
      if (node != root) {
        const crpx_substitution_model *edge = crpx_branch_model_at (models, node);
        status = crpx_private_likelihood_project (edge, kernels + node, partial, edge == m ? log_pi : NULL,
                                                  message + node * k);
        if (status != CRPX_OK) goto done;
        double maximum = subtract_log_maximum (message + node * k, k);
        if (d) d->scale[node * p + pattern] = maximum;
      }
    }
    memcpy (up + (size_t)root * k, log_pi, k * sizeof (double));
    for (size_t pos = 0; pos < n; ++pos) {
      crpx_node_id node = pre[pos];
      for (size_t s = 0; s < k; ++s) { total[s] = 0; w->zeros[s] = 0; }
      for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling (tree, child))
        for (size_t s = 0; s < k; ++s) {
          double value = message[(size_t)child * k + s];
          if (value == -INFINITY) ++w->zeros[s];
          else total[s] += value;
        }
      for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling (tree, child)) {
        for (size_t s = 0; s < k; ++s) {
          double own = message[(size_t)child * k + s];
          size_t zeros = w->zeros[s] - (own == -INFINITY);
          exclude[s] = zeros ? -INFINITY : up[(size_t)node * k + s] + total[s] - (isfinite (own) ? own : 0);
        }
        if (d) {
          size_t index = (size_t)child * p + pattern;
          double *left = d->parent + index * k, *right = d->child + index * k;
          /* The down pass normalises each partial separately. Recover the constant
             for this cut from the full likelihood at its original branch length. */
          subtract_log_maximum (exclude, k);
          const double *subtree = down + (size_t)child * k;
          bool wide = false;
          for (size_t s = 0; s < k; ++s) {
            left[s] = exp (exclude[s]);
            right[s] = exp (subtree[s]);
            if ((left[s] < DBL_MIN && isfinite (exclude[s])) || (right[s] < DBL_MIN && isfinite (subtree[s])))
              wide = true;
            scratch[s] = exclude[s] + message[(size_t)child * k + s];
          }
          if (wide) {
            status = retain_log_vectors (d, index, exclude, subtree);
            if (status) goto done;
          }
          d->scale[index] = pattern_logs[pattern] - (d->scale[index] + log_sum_exp (scratch, k));
          if (!isfinite (d->scale[index])) {
            status = CRPX_ERROR_NUMERIC;
            goto done;
          }
        }
        const crpx_substitution_model *edge = crpx_branch_model_at (models, child);
        status = crpx_private_likelihood_project_transpose (edge, kernels + child, exclude, edge == m ? log_pi : NULL,
                                                            temp, up + (size_t)child * k);
        if (status != CRPX_OK) goto done;
        subtract_log_maximum (up + (size_t)child * k, k);
      }
      if (d) continue;
      for (size_t s = 0; s < k; ++s) scratch[s] = down[(size_t)node * k + s] + up[(size_t)node * k + s];
      double norm = log_sum_exp (scratch, k);
      if (!isfinite (norm)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      double *prob = r->probabilities + (pattern * n + node) * k;
      for (size_t s = 0; s < k; ++s) prob[s] = exp (scratch[s] - norm);
    }
  }
  if (out) *out = r;
  r = NULL;
done:
  crpx_likelihood_reconstruction_free (r);
  crpx_tree_workspace_reset (w->traversal);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_likelihood_reconstruct_marginals_branch_models (const crpx_tree *tree, const crpx_character_data *data,
                                                     const crpx_branch_models *models,
                                                     const crpx_likelihood_options *options,
                                                     crpx_reconstruction_workspace *w,
                                                     crpx_likelihood_reconstruction **out)
{ return reconstruct (tree, data, models, options, w, out, NULL, NULL); }

crpx_status
crpx_private_reconstruct_component (const crpx_tree *tree, const crpx_character_data *data,
                                    const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                    crpx_reconstruction_workspace *w, crpx_likelihood_reconstruction **out,
                                    double *component_logs)
{
  const crpx_branch_models models = {model, NULL, 0};
  return reconstruct (tree, data, &models, options, w, out, component_logs, NULL);
}

crpx_status
crpx_likelihood_reconstruct_marginals (const crpx_tree *tree, const crpx_character_data *data,
                                       const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                       crpx_reconstruction_workspace *w, crpx_likelihood_reconstruction **out)
{ return crpx_private_reconstruct_component (tree, data, model, options, w, out, NULL); }

void
crpx_parsimony_reconstruction_free (crpx_parsimony_reconstruction *r)
{
  if (r) { free (r->assignment); free (r->optimal); free (r->pattern_scores); free (r); }
}
size_t
crpx_parsimony_reconstruction_nodes (const crpx_parsimony_reconstruction *r)
{
  return r ? r->nodes : 0;
}
size_t
crpx_parsimony_reconstruction_patterns (const crpx_parsimony_reconstruction *r)
{
  return r ? r->patterns : 0;
}
size_t
crpx_parsimony_reconstruction_states (const crpx_parsimony_reconstruction *r)
{
  return r ? r->states : 0;
}
double
crpx_parsimony_reconstruction_score (const crpx_parsimony_reconstruction *r)
{
  return r ? r->score : NAN;
}
const double *
crpx_parsimony_reconstruction_pattern_scores (const crpx_parsimony_reconstruction *r)
{
  return r ? r->pattern_scores : NULL;
}
size_t
crpx_parsimony_reconstruction_get_assigned_state (const crpx_parsimony_reconstruction *r, crpx_node_id node, size_t p)
{
  return r && node < r->nodes && p < r->patterns ? r->assignment[p * r->nodes + node] : SIZE_MAX;
}
const unsigned char *
crpx_parsimony_reconstruction_optimal_states (const crpx_parsimony_reconstruction *r, crpx_node_id node, size_t pattern)
{
  return r && node < r->nodes && pattern < r->patterns ? r->optimal + (pattern * r->nodes + node) * r->states : NULL;
}
static double
state_change_cost (size_t parent, size_t child, crpx_parsimony_cost_mode mode, const double *costs, size_t states)
{
  if (mode == CRPX_PARSIMONY_CUSTOM) return costs[parent * states + child];
  if (mode == CRPX_PARSIMONY_ORDERED) return (double)(parent > child ? parent - child : child - parent);
  return parent != child;
}
crpx_status
crpx_parsimony_reconstruct (const crpx_tree *tree, const crpx_character_data *data, crpx_parsimony_cost_mode mode,
                            const double *costs, size_t cost_count, double tolerance, crpx_reconstruction_workspace *w,
                            crpx_parsimony_reconstruction **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !data || !w || !isfinite (tolerance) || tolerance < 0 ||
      (mode != CRPX_PARSIMONY_UNORDERED && mode != CRPX_PARSIMONY_ORDERED && mode != CRPX_PARSIMONY_CUSTOM))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = crpx_tree_node_count (tree), k = crpx_character_data_states (data),
         p = crpx_character_data_patterns (data);
  size_t taxa = crpx_character_data_taxa (data);
  if (!n || !k) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / k || (p && (n > SIZE_MAX / p / sizeof (size_t) || n * k > SIZE_MAX / p)) ||
      p > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (mode == CRPX_PARSIMONY_CUSTOM) {
    if (k > SIZE_MAX / k) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    if (!costs || cost_count != k * k) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t i = 0; i < cost_count; ++i)
      if (!isfinite (costs[i]) || costs[i] < 0 || (i / k == i % k && costs[i] != 0))
        return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  } else if (costs || cost_count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_is_rooted (tree) && mode == CRPX_PARSIMONY_CUSTOM && !crpx_private_parsimony_metric (costs, k))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_status status = prepare_reconstruction (tree, data, w, false);
  crpx_parsimony_reconstruction *r = NULL;
  if (status != CRPX_OK) goto done;
  r = calloc (1, sizeof (*r));
  if (!r) { status = CRPX_ERROR_ALLOCATION; goto done; }
  r->nodes = n;
  r->states = k;
  r->patterns = p;
  r->assignment = p ? malloc (p * n * sizeof (size_t)) : NULL;
  r->optimal = p ? malloc (p * n * k) : NULL;
  r->pattern_scores = p ? malloc (p * sizeof (double)) : NULL;
  if (p && (!r->assignment || !r->optimal || !r->pattern_scores)) { status = CRPX_ERROR_ALLOCATION; goto done; }
  double *down = w->buffers, *up = down + n * k, *message = up + n * k, *scratch = message + n * k,
         *total = scratch + k;
  const double *values = crpx_character_data_get_tip_likelihoods (data);
  const size_t *weights = crpx_character_data_pattern_weights (data);
  const crpx_node_id *post = crpx_tree_workspace_postorder (w->traversal),
                     *pre = crpx_tree_workspace_preorder (w->traversal);
  crpx_node_id root = crpx_tree_root (tree);
  long double weighted = 0;
  for (size_t pattern = 0; pattern < p; ++pattern) {
    memset (down, 0, n * k * sizeof (double));
    memset (up, 0, n * k * sizeof (double));
    for (size_t t = 0; t < taxa; ++t)
      for (size_t s = 0; s < k; ++s)
        down[(size_t)w->tips[t] * k + s] = values[(pattern * taxa + t) * k + s] > 0 ? 0 : INFINITY;
    for (size_t pos = 0; pos < n; ++pos) {
      crpx_node_id node = post[pos];
      for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling (tree, child))
        for (size_t s = 0; s < k; ++s)
          down[(size_t)node * k + s] =
              crpx_private_parsimony_add (down[(size_t)node * k + s], message[(size_t)child * k + s]);
      crpx_private_parsimony_transform (down + (size_t)node * k, message + (size_t)node * k, k, mode, costs, false);
    }
    double optimum = INFINITY;
    for (size_t s = 0; s < k; ++s) if (down[(size_t)root * k + s] < optimum) {
      optimum = down[(size_t)root * k + s];
      r->assignment[pattern * n + root] = s;
    }
    if (!isfinite (optimum)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    r->pattern_scores[pattern] = optimum;
    weighted += (long double)weights[pattern] * optimum;
    if (weighted > DBL_MAX || (mode != CRPX_PARSIMONY_CUSTOM && weighted > 9007199254740992.0L)) {
      status = CRPX_ERROR_OVERFLOW;
      goto done;
    }
    for (size_t pos = 0; pos < n; ++pos) {
      crpx_node_id node = pre[pos];
      for (size_t s = 0; s < k; ++s) {
        double candidate = crpx_private_parsimony_add (down[(size_t)node * k + s], up[(size_t)node * k + s]);
        double scale = fmax (1, fmax (fabs (candidate), fabs (optimum)));
        r->optimal[(pattern * n + node) * k + s] =
            isfinite (candidate) && fabs (candidate - optimum) <= tolerance * scale;
        total[s] = 0;
        w->zeros[s] = 0;
      }
      for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling (tree, child))
        for (size_t s = 0; s < k; ++s) {
          double v = message[(size_t)child * k + s];
          if (!isfinite (v)) ++w->zeros[s];
          else total[s] = crpx_private_parsimony_add (total[s], v);
        }
      for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling (tree, child)) {
        for (size_t s = 0; s < k; ++s) {
          double own = message[(size_t)child * k + s];
          size_t zeros = w->zeros[s] - (!isfinite (own));
          scratch[s] =
              zeros ? INFINITY
                    : crpx_private_parsimony_add (up[(size_t)node * k + s], total[s] - (isfinite (own) ? own : 0));
        }
        crpx_private_parsimony_transform (scratch, up + (size_t)child * k, k, mode, costs, true);
        size_t assigned = r->assignment[pattern * n + node], selected = 0;
        double best = INFINITY;
        for (size_t s = 0; s < k; ++s) {
          double candidate =
              crpx_private_parsimony_add (down[(size_t)child * k + s], state_change_cost (assigned, s, mode, costs, k));
          if (candidate < best) { best = candidate; selected = s; }
        }
        r->assignment[pattern * n + child] = selected;
      }
    }
  }
  r->score = (double)weighted;
  *out = r;
  r = NULL;
done:
  crpx_parsimony_reconstruction_free (r);
  crpx_tree_workspace_reset (w->traversal);
  return CRPX_REPORT_STATUS (status);
}

void
crpx_joint_reconstruction_free (crpx_joint_reconstruction *result)
{
  if (result) { free (result->assignment); free (result->pattern_log_joint); free (result); }
}
crpx_status
crpx_likelihood_reconstruct_joint_states_branch_models (const crpx_tree *tree, const crpx_character_data *data,
                                                        const crpx_branch_models *models,
                                                        const crpx_likelihood_options *options, bool sample,
                                                        crpx_uniform_function uniform, void *state,
                                                        crpx_reconstruction_workspace *workspace,
                                                        crpx_joint_reconstruction **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  const crpx_substitution_model *model = models ? models->baseline : NULL;
  if (!tree || !data || !model || !workspace || (sample && !uniform))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t nodes = crpx_tree_node_count (tree), patterns = crpx_character_data_patterns (data);
  size_t states = crpx_substitution_model_states (model);
  if (!nodes || (patterns && nodes > SIZE_MAX / patterns / sizeof (size_t)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = prepare_reconstruction (tree, data, workspace, true);
  crpx_joint_reconstruction *result = NULL;
  if (status != CRPX_OK) goto done;
  if (!workspace->likelihood) status = crpx_likelihood_workspace_new (&workspace->likelihood);
  if (status != CRPX_OK) goto done;
  crpx_likelihood_options settings;
  crpx_likelihood_options_init (&settings);
  if (options) settings = *options;
  settings.retain_partials = true;
  double score;
  status =
      crpx_private_likelihood_evaluate_joint (tree, data, models, &settings, workspace->likelihood, sample, &score);
  if (status != CRPX_OK) goto done;
  result = calloc (1, sizeof (*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->nodes = nodes;
  result->patterns = patterns;
  result->assignment = patterns ? malloc (patterns * nodes * sizeof (size_t)) : NULL;
  result->pattern_log_joint = patterns ? malloc (patterns * sizeof (double)) : NULL;
  if (patterns && (!result->assignment || !result->pattern_log_joint)) { status = CRPX_ERROR_ALLOCATION; goto done; }
  const crpx_log_kernel *kernels = crpx_private_likelihood_kernels (workspace->likelihood);
  const double *frequencies = crpx_substitution_model_frequencies (model);
  const crpx_node_id *order = crpx_tree_workspace_preorder (workspace->traversal);
  double *weights = workspace->buffers;
  for (size_t pattern = 0; pattern < patterns; pattern++) {
    double joint = 0;
    for (size_t position = 0; position < nodes; position++) {
      crpx_node_id node = order[position], parent = crpx_tree_parent (tree, node);
      const double *partial;
      double scale;
      status = crpx_likelihood_workspace_log_partial (workspace->likelihood, node, pattern, &partial, &scale);
      if (status != CRPX_OK) goto done;
      const crpx_substitution_model *edge = parent == CRPX_NODE_NONE ? NULL : crpx_branch_model_at (models, node);
      size_t parent_state = edge ? result->assignment[pattern * nodes + parent] : 0;
      double *row = weights + states;
      if (!edge) {
        for (size_t j = 0; j < states; ++j) row[j] = log (frequencies[j]);
      } else if (edge->process && !kernels[node].dense) {
        /* A conditional draw uses just one row, obtained as P^T times a point mass. */
        for (size_t j = 0; j < states; ++j) weights[j] = j == parent_state ? 0 : -INFINITY;
        status = crpx_private_likelihood_project_transpose (edge, kernels + node, weights, NULL, row + states, row);
        if (status) goto done;
      } else {
        for (size_t j = 0; j < states; ++j)
          row[j] = crpx_private_likelihood_log_transition (edge, kernels + node, parent_state, j);
      }
      for (size_t j = 0; j < states; ++j) weights[j] = partial[j] + row[j];
      size_t selected = 0;
      if (sample) status = crpx_sample_index_from_log_weights (weights, states, uniform, state, &selected);
      else {
        for (size_t candidate = 1; candidate < states; candidate++)
          if (weights[candidate] > weights[selected]) selected = candidate;
        if (!isfinite (weights[selected])) status = CRPX_ERROR_INVALID_ARGUMENT;
      }
      if (status != CRPX_OK) goto done;
      result->assignment[pattern * nodes + node] = selected;
      joint += row[selected];
      /* Leaf partials retain the observation weights, including soft observations. */
      if (crpx_tree_first_child (tree, node) == CRPX_NODE_NONE) joint += partial[selected] + scale;
    }
    result->pattern_log_joint[pattern] = joint;
  }
  *out = result;
  result = NULL;
done:
  crpx_joint_reconstruction_free (result);
  crpx_tree_workspace_reset (workspace->traversal);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_likelihood_reconstruct_joint_states (const crpx_tree *tree, const crpx_character_data *data,
                                          const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                          bool sample, crpx_uniform_function uniform, void *state,
                                          crpx_reconstruction_workspace *workspace, crpx_joint_reconstruction **out)
{
  const crpx_branch_models models = {model, NULL, 0};
  return crpx_likelihood_reconstruct_joint_states_branch_models (tree, data, &models, options, sample, uniform, state,
                                                                 workspace, out);
}

void
crpx_likelihood_directions_free (crpx_likelihood_directions *d)
{
  if (!d) return;
  if (d->log_vectors) {
    for (size_t i = 0; i < d->nodes * d->patterns; ++i) free (d->log_vectors[i]);
    free (d->log_vectors);
  }
  free (d->models);
  free (d->parent);
  free (d->child);
  free (d->scale);
  free (d->weights);
  free (d);
}

crpx_status
crpx_likelihood_directions_new (const crpx_tree *tree, const crpx_character_data *data,
                                const crpx_branch_models *models, const crpx_likelihood_options *options,
                                crpx_reconstruction_workspace *w, crpx_likelihood_directions **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (options && options->branch_mode != CRPX_BRANCH_FIXED) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_likelihood_directions *d = calloc (1, sizeof (*d));
  if (!d) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = reconstruct (tree, data, models, options, w, NULL, NULL, d);
  if (status) crpx_likelihood_directions_free (d);
  else *out = d;
  return status;
}

crpx_status
crpx_likelihood_directions_vectors (const crpx_likelihood_directions *d, crpx_node_id child, size_t pattern,
                                    const double **parent_side, const double **child_side, double *log_scale)
{
  if (!d || !parent_side || !child_side || !log_scale || child >= d->nodes || child == d->root ||
      pattern >= d->patterns)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t index = (size_t)child * d->patterns + pattern;
  *parent_side = d->parent + index * d->states;
  *child_side = d->child + index * d->states;
  *log_scale = d->scale[index];
  return CRPX_OK;
}

/* Apply Q without materialising a square array for sparse or equal-input models. */
static crpx_status
apply_rate_matrix (const crpx_substitution_model *m, const double *input, double *out)
{
  if (m->process) return crpx_markov_apply_rate_matrix (m->process, input, out);
  size_t k = m->states;
  if (m->rates || m->hky) {
    double q[16];
    crpx_status status = crpx_substitution_model_copy_rate_matrix (m, q, 16);
    if (status) return status;
    for (size_t i = 0; i < 4; ++i) {
      long double value = 0;
      for (size_t j = 0; j < 4; ++j)
        if (i != j) value += q[4 * i + j] * ((long double)input[j] - input[i]);
      out[i] = (double)value;
    }
  } else {
    /* Centre at the most probable state before applying a potentially large decay rate. */
    size_t mode = 0;
    for (size_t i = 1; i < k; ++i)
      if (m->pi[i] > m->pi[mode]) mode = i;
    long double centre = input[mode], mean = 0, total = 0;
    for (size_t i = 0; i < k; ++i) {
      mean += m->pi[i] * (input[i] - centre);
      total += m->pi[i];
    }
    for (size_t i = 0; i < k; ++i) out[i] = (double)(m->base_decay * (mean - total * (input[i] - centre)));
  }
  return CRPX_OK;
}

crpx_status
crpx_likelihood_evaluate_branch_length (const crpx_likelihood_directions *d, crpx_node_id child, double length,
                                        crpx_branch_score *out)
{
  if (!d || !out || child >= d->nodes || child == d->root || child == d->identity || !isfinite (length) || length < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const crpx_substitution_model *m = d->models[child];
  if (m->grid) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  size_t k = d->states;
  if (k > SIZE_MAX / 3 / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double local[3 * CRPX_CTMC_MAX_STATES];
  double *v = k <= CRPX_CTMC_MAX_STATES ? local : malloc (3 * k * sizeof (double));
  if (!v) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  double *first = v + k, *second = first + k;
  long double log_likelihood = 0, gradient = 0, curvature = 0;
  crpx_status status = CRPX_OK;
  for (size_t p = 0; p < d->patterns; ++p) {
    if (!d->weights[p]) continue;
    size_t index = (size_t)child * d->patterns + p;
    const double *a = d->parent + index * k, *b = d->child + index * k;
    /* dP/dt = QP. Contract each derivative before differentiating log(z). */
    status = crpx_substitution_model_apply_transition (m, length, CRPX_BRANCH_FIXED, b, v, k);
    if (!status) status = apply_rate_matrix (m, v, first);
    if (!status) status = apply_rate_matrix (m, first, second);
    if (status) break;
    long double z = 0, dz = 0, ddz = 0;
    for (size_t i = 0; i < k; ++i) {
      z += (long double)a[i] * v[i];
      dz += (long double)a[i] * first[i];
      ddz += (long double)a[i] * second[i];
    }
    if (!(z > 0)) {
      status = CRPX_ERROR_NUMERIC;
      break;
    }
    long double slope = dz / z;
    log_likelihood += d->weights[p] * (d->scale[index] + logl (z));
    gradient += d->weights[p] * slope;
    curvature += d->weights[p] * (ddz / z - slope * slope);
  }
  if (v != local) free (v);
  if (!status && (!isfinite ((double)log_likelihood) || !isfinite ((double)gradient) || !isfinite ((double)curvature)))
    status = CRPX_ERROR_NUMERIC;
  if (!status) *out = (crpx_branch_score){(double)log_likelihood, (double)gradient, (double)curvature};
  return CRPX_REPORT_STATUS (status);
}

/* A single matrix contracts the two messages at the cut. Both sides of the
   edge retain their original log scale through d->scale, including tip weights. */
static double
grid_pattern_log (const crpx_likelihood_directions *d, size_t index, const double *matrix)
{
  size_t k = d->states;
  const double *a = d->parent + index * k, *b = d->child + index * k;
  long double z = 0;
  for (size_t i = 0; i < k; ++i)
    if (a[i]) {
      double sum = 0;
      for (size_t j = 0; j < k; ++j) sum += matrix[i * k + j] * b[j];
      z += (long double)a[i] * sum;
    }
  /* Individual products can underflow even when both vectors fit. Revisit
     the sum in log space if subnormal terms could affect its precision. */
  if (z >= DBL_MIN / DBL_EPSILON) return d->scale[index] + (double)logl (z);
  const double *logs = d->log_vectors ? d->log_vectors[index] : NULL;
  double log_z = -INFINITY;
  for (size_t i = 0; i < k; ++i) {
    if (logs ? logs[i] == -INFINITY : !a[i]) continue;
    double left = logs ? logs[i] : log (a[i]);
    for (size_t j = 0; j < k; ++j) {
      if (!matrix[i * k + j] || (logs ? logs[k + j] == -INFINITY : !b[j])) continue;
      double right = logs ? logs[k + j] : log (b[j]);
      log_z = crpx_private_likelihood_log_add (log_z, left + log (matrix[i * k + j]) + right);
    }
  }
  return d->scale[index] + log_z;
}

crpx_status
crpx_likelihood_evaluate_branch_grid (const crpx_likelihood_directions *d, crpx_node_id child,
                                      const crpx_substitution_model *grid, size_t pattern, const double *prior,
                                      size_t count, double *scores, double *posterior, double *integral)
{
  size_t n;
  if (!d || child >= d->nodes || child == d->root || child == d->identity || !scores ||
      (pattern != SIZE_MAX && pattern >= d->patterns) || !crpx_substitution_model_grid_points (grid, &n) ||
      n != count || grid->states != d->states)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!d->rooted) {
    if (child == d->split_first || child == d->split_second || !crpx_substitution_model_is_reversible (grid))
      return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    const double *pi = d->models[child]->pi;
    for (size_t i = 0; i < d->states; ++i)
      if (fabs (pi[i] - grid->pi[i]) > 64 * DBL_EPSILON * fmax (pi[i], grid->pi[i]))
        return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  double log_weight = -INFINITY, sum = -INFINITY;
  for (size_t i = 0; i < n; ++i) {
    double w = prior ? prior[i] : 1;
    if (w < 0 || !isfinite (w)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    double log_w = w ? log (w) : -INFINITY;
    log_weight = crpx_private_likelihood_log_add (log_weight, log_w);
    const double *matrix = crpx_substitution_model_grid_matrix (grid, i);
    size_t start = (size_t)child * d->patterns;
    if (pattern != SIZE_MAX) scores[i] = grid_pattern_log (d, start + pattern, matrix);
    else {
      long double total = 0;
      for (size_t p = 0; p < d->patterns; ++p)
        if (d->weights[p]) total += (long double)d->weights[p] * grid_pattern_log (d, start + p, matrix);
      scores[i] = (double)total;
    }
    if (posterior) posterior[i] = log_w + scores[i];
    sum = crpx_private_likelihood_log_add (sum, log_w + scores[i]);
  }
  if (log_weight == -INFINITY) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (posterior) {
    if (!isfinite (sum)) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
    for (size_t i = 0; i < n; ++i) posterior[i] -= sum;
  }
  if (integral) *integral = sum - log_weight;
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_likelihood_reconstruct (const crpx_tree *tree, const crpx_character_data *data,
                             const crpx_substitution_model *model, const crpx_likelihood_options *options,
                             crpx_reconstruction_workspace *workspace, crpx_likelihood_reconstruction **out)
{ return crpx_likelihood_reconstruct_marginals (tree, data, model, options, workspace, out); }

crpx_status
crpx_likelihood_reconstruct_branches (const crpx_tree *tree, const crpx_character_data *data,
                                      const crpx_branch_models *models, const crpx_likelihood_options *options,
                                      crpx_reconstruction_workspace *workspace, crpx_likelihood_reconstruction **out)
{ return crpx_likelihood_reconstruct_marginals_branch_models (tree, data, models, options, workspace, out); }

crpx_status
crpx_likelihood_joint_states (const crpx_tree *tree, const crpx_character_data *data,
                              const crpx_substitution_model *model, const crpx_likelihood_options *options, bool sample,
                              crpx_uniform_function uniform, void *state, crpx_reconstruction_workspace *workspace,
                              crpx_joint_reconstruction **out)
{
  return crpx_likelihood_reconstruct_joint_states (tree, data, model, options, sample, uniform, state, workspace, out);
}

crpx_status
crpx_likelihood_joint_states_branches (const crpx_tree *tree, const crpx_character_data *data,
                                       const crpx_branch_models *models, const crpx_likelihood_options *options,
                                       bool sample, crpx_uniform_function uniform, void *state,
                                       crpx_reconstruction_workspace *workspace, crpx_joint_reconstruction **out)
{
  return crpx_likelihood_reconstruct_joint_states_branch_models (tree, data, models, options, sample, uniform, state,
                                                                 workspace, out);
}

double
crpx_likelihood_reconstruction_score (const crpx_likelihood_reconstruction *result)
{ return crpx_likelihood_reconstruction_get_log_likelihood (result); }

size_t
crpx_parsimony_reconstruction_assignment (const crpx_parsimony_reconstruction *result, crpx_node_id node,
                                          size_t pattern)
{ return crpx_parsimony_reconstruction_get_assigned_state (result, node, pattern); }
