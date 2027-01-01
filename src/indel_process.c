/* SPDX-License-Identifier: MIT */
/* Poisson indel process on an observed alignment (Bouchard-Côté & Jordan, 2013).
   Integrate over insertion positions including the stationary root population.
   Each observed column descends from one insertion. A deletion is absorbing. */
#include "tree_paths_internal.h"
#include "sequence_models.h"
#include "likelihood_kernel_internal.h"
#include "prob_distribution.h"
#include <math.h>
#include <stdlib.h>

typedef struct {
  crpx_log_kernel kernel;
  double log_survival, log_deletion, visibility;
  size_t row, required_tips;
  double log_gap; /* Log product over tips which permit absence, excluding compulsory presences. */
} indel_node;

struct crpx_poisson_indel_workspace {
  crpx_tree_workspace *traversal;
  crpx_node_id *tips;
  indel_node *node;
  double *values;
  size_t node_capacity, value_capacity;
};

crpx_status
crpx_poisson_indel_workspace_new (crpx_poisson_indel_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof **out);
  if (!*out) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &(*out)->traversal);
  if (status) {
    free (*out);
    *out = NULL;
  }
  return status;
}

void
crpx_poisson_indel_workspace_free (crpx_poisson_indel_workspace *w)
{
  if (!w) return;
  crpx_tree_workspace_free (w->traversal);
  free (w->tips);
  free (w->node);
  free (w->values);
  free (w);
}

static crpx_status
prepare_workspace (crpx_poisson_indel_workspace *w, const crpx_tree *tree, const crpx_character_data *data,
                   size_t states)
{
  size_t nodes = crpx_tree_node_count (tree), taxa = crpx_character_data_taxa (data);
  if (!nodes || taxa != crpx_tree_leaf_count (tree)) return CRPX_ERROR_INVALID_ARGUMENT;
  if (nodes > SIZE_MAX / sizeof (indel_node) || nodes + 2 > SIZE_MAX / sizeof (double) / states)
    return CRPX_ERROR_OVERFLOW;
  if (nodes > w->node_capacity) {
    indel_node *node = malloc (nodes * sizeof *node);
    crpx_node_id *tips = malloc (nodes * sizeof *tips);
    if (!node || !tips) {
      free (node);
      free (tips);
      return CRPX_ERROR_ALLOCATION;
    }
    free (w->node);
    free (w->tips);
    w->node = node;
    w->tips = tips;
    w->node_capacity = nodes;
  }
  /* One partial vector per node, one projection and the log stationary frequencies. */
  size_t values = (nodes + 2) * states;
  if (values > w->value_capacity) {
    double *p = realloc (w->values, values * sizeof *p);
    if (!p) return CRPX_ERROR_ALLOCATION;
    w->values = p;
    w->value_capacity = values;
  }
  crpx_status status = crpx_character_data_map_tips (data, tree, w->tips, taxa);
  if (status) return status;
  for (size_t i = 0; i < taxa; ++i) w->node[w->tips[i]].row = i;
  return crpx_tree_workspace_refresh (w->traversal, tree);
}

/* The probability that one present character leaves any descendants is independent of
   its state. Compute it once, accumulating the expected alignment length in units of lambda/mu. */
static crpx_status
prepare_indel_edges (crpx_poisson_indel_workspace *w, const crpx_tree *tree, const crpx_substitution_model *model,
                     double mu, double *visible)
{
  const crpx_node_id *order = crpx_tree_workspace_postorder (w->traversal);
  crpx_node_id root = crpx_tree_root (tree);
  *visible = 0;
  crpx_metric_edges missing = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  for (size_t i = 0; i < crpx_tree_node_count (tree); ++i) {
    crpx_node_id v = order[i], child = crpx_tree_first_child (tree, v);
    indel_node *node = w->node + v;
    node->visibility = child == CRPX_NODE_NONE ? 1 : 0;
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
      const indel_node *child_info = w->node + child;
      node->visibility += (1 - node->visibility) * exp (child_info->log_survival) * child_info->visibility;
    }
    /* At the root the stationary population replaces arrivals on an incoming edge. */
    node->log_deletion = 0;
    if (v != root) {
      double t;
      crpx_status status = crpx_private_metric_length (tree, v, &missing, 1, &t);
      if (status) return status;
      if (!isfinite (t) || t < 0) return CRPX_ERROR_INVALID_ARGUMENT;
      status = crpx_private_likelihood_prepare_kernel (model, t, CRPX_BRANCH_FIXED, &node->kernel, NULL);
      if (status) return status;
      node->log_survival = -mu * t;
      /* For very small positive mu*t, retain its logarithm even if the product underflows. */
      if (t == 0) node->log_deletion = -HUGE_VAL;
      else if (node->log_survival != 0) node->log_deletion = log (-expm1 (node->log_survival));
      else node->log_deletion = log (mu) + log (t);
    }
    /* An insertion survives from its position to this node with an exponential
       probability. Integrating along the edge gives (1 - exp(-mu*t))/mu.
       Apply the common factor lambda/mu after summing over origins. */
    *visible += exp (node->log_deletion) * node->visibility;
  }
  return CRPX_OK;
}

/* Conditional on a present character at v, propagate surviving lineages with the
   ordinary substitution kernel. A deletion forces absence at every descendant tip. */
static crpx_status
prune_column (crpx_poisson_indel_workspace *w, const crpx_tree *tree, const crpx_substitution_model *model,
              const double *column)
{
  const crpx_node_id *order = crpx_tree_workspace_postorder (w->traversal);
  size_t n = crpx_tree_node_count (tree), k = model->states;
  double *projected = w->values + n * k, *log_pi = projected + k;
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id v = order[i], child = crpx_tree_first_child (tree, v);
    indel_node *node = w->node + v;
    double *partial = w->values + v * k;
    if (child == CRPX_NODE_NONE) {
      const double *row = column + node->row * (k + 1);
      for (size_t j = 0; j < k; ++j) partial[j] = row[j] > 0 ? log (row[j]) : -HUGE_VAL;
      node->required_tips = row[k] == 0;
      node->log_gap = node->required_tips ? 0 : log (row[k]);
      continue;
    }
    node->required_tips = 0;
    node->log_gap = 0;
    for (size_t j = 0; j < k; ++j) partial[j] = 0;
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
      const indel_node *child_info = w->node + child;
      node->required_tips += child_info->required_tips;
      node->log_gap += child_info->log_gap;
      const double *input = w->values + child * k;
      crpx_status status = crpx_private_likelihood_project (model, &child_info->kernel, input, log_pi, projected);
      if (status) return status;
      double deleted = child_info->required_tips ? -HUGE_VAL : child_info->log_deletion + child_info->log_gap;
      for (size_t j = 0; j < k; ++j)
        partial[j] += crpx_private_likelihood_log_add (deleted, child_info->log_survival + projected[j]);
    }
  }
  return CRPX_OK;
}

/* Sum over origins whose descendants contain every compulsory presence.
   Optional observations outside that subtree contribute their absence weights. */
static double
column_intensity (const crpx_poisson_indel_workspace *w, const crpx_tree *tree, size_t k)
{
  size_t n = crpx_tree_node_count (tree);
  const double *log_pi = w->values + (n + 1) * k;
  const indel_node *root = w->node + crpx_tree_root (tree);
  double sum = -HUGE_VAL;
  for (size_t v = 0; v < n; ++v) {
    const indel_node *node = w->node + v;
    if (node->required_tips != root->required_tips) continue;
    double term = -HUGE_VAL;
    for (size_t j = 0; j < k; ++j) term = crpx_private_likelihood_log_add (term, log_pi[j] + w->values[v * k + j]);
    double outside = root->log_gap - node->log_gap;
    sum = crpx_private_likelihood_log_add (sum, term + node->log_deletion + outside);
  }
  return sum;
}

static crpx_status
evaluate_alignment (const crpx_tree *tree, const crpx_character_data *data, const crpx_substitution_model *model,
                    double insertion_rate, double deletion_rate, crpx_poisson_indel_workspace *w,
                    crpx_poisson_indel_result *result)
{
  if (!tree || !data || !model || !w || !result || !isfinite (insertion_rate) || insertion_rate <= 0 ||
      !isfinite (deletion_rate) || deletion_rate <= 0 ||
      model->states + 1 != crpx_character_data_states (data))
    return CRPX_ERROR_INVALID_ARGUMENT;
  /* Detailed balance makes the stationary process invariant to the storage root
     on unrooted trees. The same stationary model applies to declared rooted trees. */
  if (model->grid || !crpx_substitution_model_is_reversible (model)) return CRPX_ERROR_UNSUPPORTED;
  crpx_status status = prepare_workspace (w, tree, data, model->states);
  if (status) return status;
  double visible;
  status = prepare_indel_edges (w, tree, model, deletion_rate, &visible);
  if (status) return status;
  double mean_length = insertion_rate / deletion_rate, expected_columns = mean_length * visible;
  if (!isfinite (expected_columns) || expected_columns <= 0) return CRPX_ERROR_OVERFLOW;

  size_t k = model->states, columns = crpx_character_data_total_weight (data);
  double *log_pi = w->values + (crpx_tree_node_count (tree) + 1) * k;
  for (size_t i = 0; i < k; ++i) log_pi[i] = log (model->pi[i]);
  /* The ordered alignment has the Poisson length factor 1/L! even after compaction. */
  double score = -expected_columns - crpx_lgammafn ((double)columns + 1, NULL);
  double log_population = log (mean_length);
  const size_t *counts = crpx_character_data_pattern_weights (data);
  size_t stride = crpx_character_data_taxa (data) * (k + 1);
  for (size_t p = 0; p < crpx_character_data_patterns (data); ++p) {
    if (!counts[p]) continue;
    status = prune_column (w, tree, model, crpx_character_data_get_tip_likelihoods (data) + p * stride);
    if (status) return status;
    if (!w->node[crpx_tree_root (tree)].required_tips) return CRPX_ERROR_INVALID_ARGUMENT;
    score += (double)counts[p] * (log_population + column_intensity (w, tree, k));
  }
  if (isnan (score) || score == HUGE_VAL) return CRPX_ERROR_OVERFLOW;
  *result = (crpx_poisson_indel_result){score, expected_columns};
  return CRPX_OK;
}

crpx_status
crpx_poisson_indel_evaluate_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                        const crpx_substitution_model *model, double insertion_rate,
                                        double deletion_rate, crpx_poisson_indel_workspace *w,
                                        crpx_poisson_indel_result *result)
{
  crpx_status status = evaluate_alignment (tree, data, model, insertion_rate, deletion_rate, w, result);
  /* Keep storage across calls, releasing the borrowed tree even after numerical errors. */
  if (w) crpx_tree_workspace_reset (w->traversal);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_poisson_indel_evaluate (const crpx_tree *tree, const crpx_character_data *alignment,
                             const crpx_substitution_model *model, double insertion_rate, double deletion_rate,
                             crpx_poisson_indel_workspace *workspace, crpx_poisson_indel_result *result)
{
  return crpx_poisson_indel_evaluate_likelihood (tree, alignment, model, insertion_rate, deletion_rate, workspace,
                                                 result);
}
