/* SPDX-License-Identifier: MIT */
/* Yang (1994) rate categories and Lewis (2001) variable-character conditioning.
   Mix likelihoods over categories before conditioning on inclusion. See docs/site-models.md. */
#include "tree_paths_internal.h"
#include "site_models.h"
#include "likelihood_kernel_internal.h"
#include "reconstruction.h"
#include "prob_distribution.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

crpx_status
crpx_site_categories_init_gamma (const crpx_substitution_model *model, double shape, size_t count,
                                 crpx_site_category *categories)
{
  if (!model || !categories || !count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*categories)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double *rates = malloc (count * sizeof (double));
  if (!rates) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status s = crpx_discrete_gamma (shape, shape, rates, count);
  if (s == CRPX_OK)
    for (size_t i = 0; i < count; ++i)
      if (!(rates[i] > 0) || !isfinite (rates[i])) s = CRPX_ERROR_OUT_OF_RANGE;
  if (s == CRPX_OK)
    for (size_t i = 0; i < count; ++i) categories[i] = (crpx_site_category){model, rates[i], 1.0 / (double)count};
  free (rates);
  return CRPX_REPORT_STATUS (s);
}

struct crpx_site_likelihood_workspace {
  crpx_likelihood_workspace *score;
  crpx_reconstruction_workspace *asr;
  size_t nodes, states, patterns, categories, capacity;
  bool valid, reconstruct, filtered;
  double log_retention, log_exclusion;
  long double retained_joint;
  double *storage, *edges, *logs, *posterior, *marginals;
  /* Per-component scratch. Scores and marginals are combined as each model finishes. */
  double *observed, *omitted, *partial, *constants;
};

crpx_status
crpx_site_likelihood_workspace_new (crpx_site_likelihood_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  if (!*out) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status s = crpx_likelihood_workspace_new (&(*out)->score);
  if (s != CRPX_OK) {
    free (*out);
    *out = NULL;
  }
  return CRPX_REPORT_STATUS (s);
}

void
crpx_site_likelihood_workspace_free (crpx_site_likelihood_workspace *w)
{
  if (!w) return;
  crpx_likelihood_workspace_free (w->score);
  crpx_reconstruction_workspace_free (w->asr);
  free (w->storage);
  free (w);
}

double
crpx_site_likelihood_log_retention (const crpx_site_likelihood_workspace *w)
{ return w && w->valid ? w->log_retention : NAN; }

/* Felsenstein correction. The original retained pattern weights have already been
   included. An unknown constant state is summed out independently per omitted site. */
crpx_status
crpx_site_likelihood_evaluate_with_omitted_count (const crpx_site_likelihood_workspace *w, size_t omitted_count,
                                                  double *out)
{
  if (!w || !w->valid || !out || (omitted_count && !w->filtered))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  long double total = w->retained_joint;
  if (omitted_count) total += (long double)omitted_count * w->log_exclusion;
  if (isnan (total) || total > DBL_MAX || (isfinite (total) && total < -DBL_MAX))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *out = (double)total;
  return CRPX_OK;
}

const double *
crpx_site_likelihood_get_pattern_log_likelihoods (const crpx_site_likelihood_workspace *w, size_t *patterns)
{
  if (patterns) *patterns = w && w->valid ? w->patterns : 0;
  return w && w->valid && w->patterns ? w->logs : NULL;
}

const double *
crpx_site_likelihood_category_probabilities (const crpx_site_likelihood_workspace *w, size_t p)
{ return w && w->valid && p < w->patterns && isfinite (w->logs[p]) ? w->posterior + p * w->categories : NULL; }

const double *
crpx_site_likelihood_node_probabilities (const crpx_site_likelihood_workspace *w, crpx_node_id node, size_t p)
{
  return w && w->valid && w->reconstruct && node < w->nodes && p < w->patterns
             ? w->marginals + (p * w->nodes + node) * w->states
             : NULL;
}

static crpx_status
reserve_site_buffers (crpx_site_likelihood_workspace *w, bool reconstruct, size_t nodes, size_t states, size_t patterns,
                      size_t count)
{
  size_t max = SIZE_MAX / sizeof (double);
  if (nodes > max / states || count > SIZE_MAX / sizeof (crpx_site_category) || states > max - nodes || count > max - 3)
    return CRPX_ERROR_OVERFLOW;
  size_t width = reconstruct ? nodes * states : 0;
  if (width > (max - count - 3) / 2 || patterns > (max - nodes - states) / (count + 3 + 2 * width))
    return CRPX_ERROR_OVERFLOW;
  if (reconstruct && !w->asr) {
    crpx_status s = crpx_reconstruction_workspace_new (&w->asr);
    if (s != CRPX_OK) return s;
  }
  size_t needed = nodes + states + patterns * (count + 3 + 2 * width);
  if (needed > w->capacity) {
    double *storage = realloc (w->storage, needed * sizeof (double));
    if (!storage) return CRPX_ERROR_ALLOCATION;
    w->storage = storage;
    w->capacity = needed;
  }
  w->nodes = nodes;
  w->states = states;
  w->patterns = patterns;
  w->categories = count;
  w->reconstruct = reconstruct;
  w->edges = w->storage;
  w->constants = w->edges + nodes;
  w->logs = w->constants + states;
  w->observed = w->logs + patterns;
  w->omitted = w->observed + patterns;
  w->posterior = w->omitted + patterns;
  w->marginals = w->posterior + patterns * count;
  w->partial = w->marginals + patterns * width;
  return CRPX_OK;
}

/* Temporary references valid only for the duration of a call. */
typedef struct {
  crpx_site_likelihood_workspace *w;
  const crpx_tree *tree;
  const crpx_character_data *data;
  const crpx_substitution_model *model;
  const unsigned char *exclude;
  const char **names;
  size_t taxa;
  crpx_likelihood_options options;
} calculation;

/* Underflow to zero would force an identity transition on a positive edge. */
static crpx_status
scale_parameter (double value, double rate, double zero, double *out)
{
  if (!isfinite (value) || value < 0) return CRPX_ERROR_INVALID_ARGUMENT;
  if (value == 0) value = zero;
  *out = value * rate;
  return !isfinite (*out) || (value > 0 && *out == 0) ? CRPX_ERROR_OUT_OF_RANGE : CRPX_OK;
}

/* Multiplying an exponential draw by r multiplies its mean by r. Leave the ignored
   stem and collapsed half-edges unread, just as in ordinary pruning. */
static crpx_status
scale_edges (calculation *a, const crpx_likelihood_options *base, double rate)
{
  crpx_site_likelihood_workspace *w = a->w;
  crpx_node_id root = crpx_tree_root (a->tree);
  a->options = *base;
  a->options.retain_partials = false;
  if (rate == 1) return CRPX_OK;
  /* Scale the effective biological length, including a table's zero proxy. */
  double zero = crpx_private_grid_zero (a->model);
  if (base->collapse_binary_root) {
    crpx_status s = scale_parameter (base->root_edge_value, rate, zero, &a->options.root_edge_value);
    if (s != CRPX_OK) return s;
  }
  if (base->branch_mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL && !base->edge_values) {
    if (w->nodes <= (base->collapse_binary_root ? 3u : 1u)) return CRPX_OK;
    return scale_parameter (base->mean_branch_length, rate, zero, &a->options.mean_branch_length);
  }
  crpx_metric_edges missing = crpx_private_metric_edges (a->tree, crpx_tree_is_rooted (a->tree));
  for (size_t i = 0; i < w->nodes; ++i) {
    w->edges[i] = 0;
    if (i == root || (base->collapse_binary_root && crpx_tree_parent (a->tree, (crpx_node_id)i) == root)) continue;
    double v;
    if (base->edge_values) v = base->edge_values[i];
    else {
      crpx_status s = crpx_private_metric_length (a->tree, (crpx_node_id)i, &missing, 1, &v);
      if (s != CRPX_OK) return s;
    }
    crpx_status s = scale_parameter (v, rate, zero, &w->edges[i]);
    if (s != CRPX_OK) return s;
  }
  a->options.edge_values = w->edges;
  a->options.edge_count = w->nodes;
  return CRPX_OK;
}

static crpx_status
evaluate_patterns (const calculation *a, const crpx_character_data *data, double *logs,
                   crpx_likelihood_reconstruction **r)
{
  if (r) return crpx_private_reconstruct_component (a->tree, data, a->model, &a->options, a->w->asr, r, logs);
  double total;
  crpx_status s = crpx_likelihood_evaluate (a->tree, data, a->model, &a->options, a->w->score, &total);
  if (s != CRPX_OK) return s;
  size_t n;
  const double *values = crpx_likelihood_workspace_pattern_log_likelihoods (a->w->score, &n);
  if (n) memcpy (logs, values, n * sizeof (*logs));
  return CRPX_OK;
}

/* Add a disjoint outcome to a running log probability and conditional mean.
   No posterior is read for impossible outcomes, including impossible components. */
static void
add_weighted_outcome (double *total, double *mean, double term, const double *values, size_t width)
{
  if (term == -INFINITY) return;
  if (*total == -INFINITY) {
    *total = term;
    if (width) memcpy (mean, values, width * sizeof (*mean));
    return;
  }
  double sum = crpx_private_likelihood_log_add (*total, term);
  double old = exp (*total - sum), add = exp (term - sum);
  for (size_t i = 0; i < width; ++i) mean[i] = old * mean[i] + add * values[i];
  *total = sum;
}

static crpx_status
add_outcome (const calculation *a, const double *observations, double *total, double *marginals)
{
  crpx_character_data *one = NULL;
  crpx_likelihood_reconstruction *r = NULL;
  size_t k = a->w->states;
  crpx_status s =
      crpx_character_data_new_from_tip_likelihoods (a->names, a->taxa, 1, k, observations, NULL, false, &one);
  double term;
  if (s == CRPX_OK) s = evaluate_patterns (a, one, &term, marginals ? &r : NULL);
  if (s == CRPX_OK && term != -INFINITY) {
    const double *values = r ? crpx_likelihood_reconstruction_probabilities (r, 0, 0) : NULL;
    add_weighted_outcome (total, marginals, term, values, r ? a->w->nodes * k : 0);
  }
  crpx_likelihood_reconstruction_free (r);
  crpx_character_data_free (one);
  return s;
}

/* Rare retention can make L(data) - L(excluded) unreliable. Partition the retained
   configurations by the first tip state and the earliest tip that differs from it.
   Each term is a single column with modified evidence and contributes positively. */
static crpx_status
sum_retained (const calculation *a, const double *input, double *total, double *marginals)
{
  size_t k = a->w->states, width = a->taxa * k;
  double *v = malloc (width * sizeof (*v));
  if (!v) return CRPX_ERROR_ALLOCATION;
  *total = -INFINITY;
  crpx_status s = CRPX_OK;
  for (size_t i = 0; i < width; ++i) v[i] = input ? input[i] : 1;
  bool possible = false;
  for (size_t x = 0; x < k; ++x) {
    if (a->exclude[x]) v[x] = 0;
    else if (v[x] > 0) possible = true;
  }
  if (possible) s = add_outcome (a, v, total, marginals);
  for (size_t x = 0; x < k && s == CRPX_OK; ++x) {
    if (!a->exclude[x] || (input && !input[x])) continue;
    memset (v, 0, k * sizeof (*v));
    v[x] = input ? input[x] : 1;
    for (size_t i = k; i < width; ++i) v[i] = input ? input[i] : 1;
    for (size_t i = k; i < width; i += k) {
      double same = v[i + x];
      v[i + x] = 0;
      for (size_t j = i; j < i + k; ++j)
        if (v[j] > 0) {
          s = add_outcome (a, v, total, marginals);
          break;
        }
      if (!same || s != CRPX_OK) break;
      memset (v + i, 0, k * sizeof (*v));
      v[i + x] = same;
    }
  }
  free (v);
  return s;
}

/* Multiply the excluded assignment's probability by the likelihood of the evidence
   given that every true tip has state x. With hard calls the first mismatch suffices. */
static void
subtract_constant (const calculation *a, size_t x, double log_probability, const double *marginal)
{
  crpx_site_likelihood_workspace *w = a->w;
  size_t k = w->states, width = a->taxa * k;
  const double *input = crpx_character_data_get_tip_likelihoods (a->data);
  for (size_t p = 0; p < w->patterns; ++p) {
    if (w->observed[p] == -INFINITY) continue;
    const double *column = input + p * width;
    double term = log_probability;
    for (size_t i = x; i < width; i += k) {
      if (!column[i]) {
        term = -INFINITY;
        break;
      }
      if (column[i] != 1) term += log (column[i]);
    }
    if (term == -INFINITY) continue;
    w->omitted[p] = crpx_private_likelihood_log_add (w->omitted[p], term);
    if (marginal && term < w->observed[p]) {
      double fraction = exp (term - w->observed[p]);
      double *r = w->partial + p * w->nodes * k;
      for (size_t i = 0; i < w->nodes * k; ++i) r[i] -= fraction * marginal[i];
    }
  }
}

/* Generate only the excluded columns. Limit a synthetic pattern bank to about
   one million node-state entries (at least one column) for large alphabets. */
static crpx_status
excluded_columns (const calculation *a, double *excluded)
{
  crpx_site_likelihood_workspace *w = a->w;
  size_t k = w->states;
  size_t block = 1048576 / (w->nodes * k);
  if (!block) block = 1;
  if (block > k) block = k;
  if (a->taxa > SIZE_MAX / block / sizeof (size_t)) return CRPX_ERROR_OVERFLOW;
  size_t *codes = malloc (block * a->taxa * sizeof (*codes));
  if (!codes) return CRPX_ERROR_ALLOCATION;
  crpx_status s = CRPX_OK;
  for (size_t x = 0; x < k && s == CRPX_OK;) {
    size_t n = 0;
    for (; x < k && n < block; ++x)
      if (a->exclude[x]) {
        for (size_t i = 0; i < a->taxa; ++i) codes[n * a->taxa + i] = x;
        ++n;
      }
    if (!n) break;
    crpx_character_data *constants = NULL;
    crpx_likelihood_reconstruction *r = NULL;
    s = crpx_character_data_new_from_states (a->names, a->taxa, n, k, codes, NULL, false, &constants);
    if (s == CRPX_OK) s = evaluate_patterns (a, constants, w->constants, w->reconstruct ? &r : NULL);
    for (size_t i = 0; s == CRPX_OK && i < n; ++i) {
      double term = w->constants[i];
      if (term == -INFINITY) continue;
      *excluded = crpx_private_likelihood_log_add (*excluded, term);
      const double *prob = r ? crpx_likelihood_reconstruction_probabilities (r, 0, i) : NULL;
      subtract_constant (a, codes[i * a->taxa], term, prob);
    }
    crpx_likelihood_reconstruction_free (r);
    crpx_character_data_free (constants);
  }
  free (codes);
  return s;
}

/* Re-evaluate disjoint outcomes if subtraction would lose about half the
   significant digits. The threshold controls arithmetic only, never inclusion. */
static crpx_status
subtract_excluded_probability (const calculation *a, double log_excluded, const double *input, double *log_value,
                               double *marginals)
{
  if (log_excluded == -INFINITY) return CRPX_OK;
  if (log_excluded - *log_value > -64 * sqrt (DBL_EPSILON)) return sum_retained (a, input, log_value, marginals);
  if (marginals) {
    /* Subtractions left joint probabilities relative to the unfiltered likelihood.
       Remove round-off at zero and restore a unit sum separately for each node. */
    size_t k = a->w->states;
    for (size_t i = 0; i < a->w->nodes; ++i) {
      double *row = marginals + i * k, sum = 0;
      for (size_t j = 0; j < k; ++j) {
        if (row[j] < 0) row[j] = 0;
        sum += row[j];
      }
      if (!(sum > 0)) return CRPX_ERROR_NUMERIC;
      for (size_t j = 0; j < k; ++j) row[j] /= sum;
    }
  }
  double log_ratio = log_excluded - *log_value;
  *log_value += log_ratio < -log (2.0) ? log1p (-exp (log_ratio)) : log (-expm1 (log_ratio));
  return CRPX_OK;
}

static crpx_status
accumulate_category (calculation *a, size_t c, double log_weight)
{
  crpx_site_likelihood_workspace *w = a->w;
  size_t width = w->reconstruct ? w->nodes * w->states : 0;
  crpx_likelihood_reconstruction *r = NULL;
  crpx_status s = evaluate_patterns (a, a->data, w->observed, w->reconstruct ? &r : NULL);
  if (s != CRPX_OK) return s;
  /* The internal reconstruction stores a contiguous [pattern][node][state] bank. */
  if (r && w->patterns)
    memcpy (w->partial, crpx_likelihood_reconstruction_probabilities (r, 0, 0), w->patterns * width * sizeof (double));
  crpx_likelihood_reconstruction_free (r);

  if (a->exclude) {
    for (size_t p = 0; p < w->patterns; ++p) w->omitted[p] = -INFINITY;
    double log_excluded = -INFINITY, log_retained = 0;
    s = excluded_columns (a, &log_excluded);
    if (s == CRPX_OK) s = subtract_excluded_probability (a, log_excluded, NULL, &log_retained, NULL);
    if (s != CRPX_OK) return s;
    w->log_retention = crpx_private_likelihood_log_add (w->log_retention, log_weight + log_retained);
    w->log_exclusion = crpx_private_likelihood_log_add (w->log_exclusion, log_weight + log_excluded);
    const double *input = crpx_character_data_get_tip_likelihoods (a->data);
    for (size_t p = 0; p < w->patterns; ++p) {
      if (log_retained == -INFINITY) w->observed[p] = -INFINITY;
      else {
        s = subtract_excluded_probability (a, w->omitted[p], input + p * a->taxa * w->states, w->observed + p,
                       width ? w->partial + p * width : NULL);
        if (s != CRPX_OK) return s;
      }
    }
  }
  /* Numerators and inclusion probabilities must use the same pre-selection weights.
     Conditioning each class separately would favour rarely retained categories. */
  for (size_t p = 0; p < w->patterns; ++p) {
    double term = log_weight + w->observed[p];
    w->posterior[p * w->categories + c] = term;
    add_weighted_outcome (&w->logs[p], w->marginals + p * width, term, w->partial + p * width, width);
  }
  return CRPX_OK;
}

static crpx_status
normalise_mixture (crpx_site_likelihood_workspace *w, const size_t *weights, double *out)
{
  if (w->log_retention == -INFINITY) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "The model assigns zero probability to retaining a site under this filter");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  /* Calculate the larger probability by complementing the smaller one. Keeping both
     logs preserves very rare exclusions even when the retention rounds to one. */
  if (w->log_retention > w->log_exclusion) w->log_retention = log1p (-exp (w->log_exclusion));
  else w->log_exclusion = log1p (-exp (w->log_retention));
  long double total = 0;
  w->retained_joint = 0;
  for (size_t p = 0; p < w->patterns; ++p) {
    if (weights[p]) w->retained_joint += (long double)weights[p] * w->logs[p];
    if (w->logs[p] == -INFINITY) {
      if (w->reconstruct) return CRPX_ERROR_INVALID_ARGUMENT;
    } else {
      double *prob = w->posterior + p * w->categories;
      for (size_t c = 0; c < w->categories; ++c) prob[c] = exp (prob[c] - w->logs[p]);
      w->logs[p] -= w->log_retention;
    }
    if (weights[p]) total += (long double)weights[p] * w->logs[p];
  }
  if (isnan (total) || total > DBL_MAX || (isfinite (total) && total < -DBL_MAX)) return CRPX_ERROR_OVERFLOW;
  w->valid = true;
  *out = (double)total;
  return CRPX_OK;
}

static crpx_status
evaluate_site_mixture (const crpx_tree *tree, const crpx_character_data *data, const crpx_site_category *categories,
                       size_t count, const unsigned char *exclude, const crpx_likelihood_options *options,
                       crpx_site_likelihood_workspace *w, bool reconstruct, double *out)
{
  if (w) w->valid = false;
  size_t nodes = crpx_tree_node_count (tree), k = crpx_character_data_states (data);
  if (!w || !out || !nodes || !k || !categories || !count) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_likelihood_options defaults;
  crpx_likelihood_options_init (&defaults);
  if (!options) options = &defaults;
  if (options->edge_count != (options->edge_values ? nodes : 0) ||
      (options->branch_mode != CRPX_BRANCH_FIXED && options->branch_mode != CRPX_BRANCH_FIXED_LOG &&
       options->branch_mode != CRPX_BRANCH_SITEWISE_EXPONENTIAL))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (count > SIZE_MAX / sizeof (*categories)) return CRPX_ERROR_OVERFLOW;
  double log_weight_sum = -INFINITY;
  for (size_t c = 0; c < count; ++c) {
    const crpx_site_category *category = categories + c;
    /* A common law already determines every edge, so scaling the tree
       would silently discard the requested category rate. */
    if (category->model && crpx_private_grid_constant (category->model) && category->rate != 1)
      return CRPX_ERROR_UNSUPPORTED;
    if (!category->model || crpx_substitution_model_states (category->model) != k || !(category->rate > 0) ||
        !isfinite (category->rate) || !(category->weight > 0) || !isfinite (category->weight))
      return CRPX_ERROR_INVALID_ARGUMENT;
    log_weight_sum = crpx_private_likelihood_log_add (log_weight_sum, log (category->weight));
  }
  bool filtered = false;
  if (exclude)
    for (size_t i = 0; i < k; ++i) {
      if (exclude[i] > 1) return CRPX_ERROR_INVALID_ARGUMENT;
      if (exclude[i]) filtered = true;
    }
  crpx_status s = reserve_site_buffers (w, reconstruct, nodes, k, crpx_character_data_patterns (data), count);
  if (s != CRPX_OK) return s;
  calculation a = {.w = w, .tree = tree, .data = data, .taxa = crpx_character_data_taxa (data)};
  if (filtered) {
    a.exclude = exclude;
    if (a.taxa > SIZE_MAX / sizeof (*a.names)) return CRPX_ERROR_OVERFLOW;
    a.names = malloc (a.taxa * sizeof (*a.names));
    if (!a.names) return CRPX_ERROR_ALLOCATION;
    for (size_t i = 0; i < a.taxa; ++i) a.names[i] = crpx_character_data_get_taxon_name (data, i);
  }
  w->filtered = filtered;
  w->log_retention = filtered ? -INFINITY : 0;
  w->log_exclusion = -INFINITY;
  for (size_t p = 0; p < w->patterns; ++p) w->logs[p] = -INFINITY;
  for (size_t c = 0; c < count && s == CRPX_OK; ++c) {
    a.model = categories[c].model;
    s = scale_edges (&a, options, categories[c].rate);
    if (s == CRPX_OK) s = accumulate_category (&a, c, log (categories[c].weight) - log_weight_sum);
  }
  free (a.names);
  if (s == CRPX_OK) s = normalise_mixture (w, crpx_character_data_pattern_weights (data), out);
  return s;
}

crpx_status
crpx_site_likelihood_evaluate (const crpx_tree *tree, const crpx_character_data *data,
                               const crpx_site_category *categories, size_t count, const unsigned char *exclude,
                               const crpx_likelihood_options *options, crpx_site_likelihood_workspace *w, double *out)
{ return CRPX_REPORT_STATUS (evaluate_site_mixture (tree, data, categories, count, exclude, options, w, false, out)); }

crpx_status
crpx_site_likelihood_reconstruct_marginals (const crpx_tree *tree, const crpx_character_data *data,
                                            const crpx_site_category *categories, size_t count,
                                            const unsigned char *exclude, const crpx_likelihood_options *options,
                                            crpx_site_likelihood_workspace *w, double *out)
{ return CRPX_REPORT_STATUS (evaluate_site_mixture (tree, data, categories, count, exclude, options, w, true, out)); }

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_site_categories_gamma (const crpx_substitution_model *model, double shape, size_t count,
                            crpx_site_category *categories)
{ return crpx_site_categories_init_gamma (model, shape, count, categories); }

crpx_status
crpx_site_likelihood_reconstruct (const crpx_tree *tree, const crpx_character_data *data,
                                  const crpx_site_category *categories, size_t count,
                                  const unsigned char *exclude_constant, const crpx_likelihood_options *options,
                                  crpx_site_likelihood_workspace *workspace, double *log_likelihood)
{
  return crpx_site_likelihood_reconstruct_marginals (tree, data, categories, count, exclude_constant, options,
                                                     workspace, log_likelihood);
}

const double *
crpx_site_likelihood_pattern_logs (const crpx_site_likelihood_workspace *workspace, size_t *patterns)
{ return crpx_site_likelihood_get_pattern_log_likelihoods (workspace, patterns); }

crpx_status
crpx_site_likelihood_with_omitted_count (const crpx_site_likelihood_workspace *workspace, size_t omitted_count,
                                         double *log_likelihood)
{ return crpx_site_likelihood_evaluate_with_omitted_count (workspace, omitted_count, log_likelihood); }
