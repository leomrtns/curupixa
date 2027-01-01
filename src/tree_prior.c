/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "tree_prior.h"
#include "tree_comparison.h"
#include "clock.h"
#include "prob_distribution.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <stdio.h>

static crpx_status validate_prior (const crpx_tree_prior *prior);
static double bd_cdf (double age, double birth, double death);
static double bd_log_density (double age, double birth, double death);
static int compare_double (const void *a, const void *b);
static crpx_status draw_index (size_t count, crpx_uniform_function uniform, void *state, size_t *out);

crpx_status
crpx_tree_prior_sample (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                        crpx_uniform_function uniform, void *state, crpx_tree **out)
{ /* Construct a topology independently of biological waiting-time parameters. */
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_status status = validate_prior (prior);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (!leaves || !uniform) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT && leaves > CRPX_COALESCENT_MAX_LINEAGES) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "The bounded coalescent prior supports at most 512 tips");
    return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  }
  if (leaves > UINT32_MAX / 2 || leaves > SIZE_MAX / 4 / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t nodes = 2 * leaves - 1, root = 0;
  size_t *children = calloc (2 * leaves, sizeof (*children));
  size_t *active = malloc (nodes * sizeof (*active)), *parent = malloc (nodes * sizeof (*parent));
  double *ages = calloc (nodes, sizeof (*ages)), *times = calloc (leaves, sizeof (*times));
  if (!children || !active || !parent || !ages || !times) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (prior->kind == CRPX_TREE_PRIOR_UNIFORM && leaves > 1) {
    root = leaves;
    children[0] = 0;
    children[1] = 1;
    active[0] = 0;
    active[1] = 1;
    active[2] = root;
    parent[0] = parent[1] = root;
    parent[root] = SIZE_MAX;
    size_t used = 3;
    for (size_t tip = 2; tip < leaves; tip++) {
      size_t selected;
      status = draw_index (used, uniform, state, &selected);
      if (status != CRPX_OK) goto done;
      size_t edge = active[selected], old_parent = parent[edge], inserted = leaves + tip - 1;
      children[2 * (inserted - leaves)] = edge;
      children[2 * (inserted - leaves) + 1] = tip;
      parent[inserted] = old_parent;
      parent[edge] = parent[tip] = inserted;
      if (old_parent == SIZE_MAX) root = inserted;
      else children[2 * (old_parent - leaves) + (children[2 * (old_parent - leaves)] != edge)] = inserted;
      active[used++] = inserted;
      active[used++] = tip;
    }
  } else {
    double age = 0;
    double birth = prior->birth_rate, death = prior->kind == CRPX_TREE_PRIOR_YULE ? 0 : prior->death_rate;
    if (prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT) {
      status = crpx_coalescent_sample_branch_merger_times_given_final_count (
          leaves, 1, prior->origin_age, prior->coalescent_scale, uniform, state, times, leaves - 1);
      if (status != CRPX_OK) goto done;
    }
    for (size_t i = 0; prior->kind != CRPX_TREE_PRIOR_BOUNDED_COALESCENT && i + 1 < leaves; i++) {
      double draw;
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) goto done;
      /* A midpoint convention avoids infinite waiting times for a valid zero draw. */
      if (draw == 0) draw = 0x1p-54;
      if (prior->kind == CRPX_TREE_PRIOR_COALESCENT) {
        double lineages = (double)(leaves - i);
        age += -log1p (-draw) * prior->coalescent_scale / (lineages * (lineages - 1) / 2);
        times[i] = age;
      } else {
        double probability = draw * bd_cdf (prior->origin_age, birth, death), difference = birth - death;
        times[i] = difference == 0 ? probability / (birth * (1 - probability))
                                   : -log1p (-(difference * probability) / (birth - death * probability)) / difference;
      }
      if (!isfinite (times[i]) || times[i] <= 0) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
    if (prior->kind != CRPX_TREE_PRIOR_COALESCENT && prior->kind != CRPX_TREE_PRIOR_BOUNDED_COALESCENT)
      qsort (times, leaves - 1, sizeof (*times), compare_double);
    for (size_t i = 0; i < leaves; i++) active[i] = i;
    for (size_t remaining = leaves; remaining > 1; remaining--) {
      size_t first, second, node = leaves + (leaves - remaining);
      status = draw_index (remaining, uniform, state, &first);
      if (status != CRPX_OK) goto done;
      size_t left = active[first];
      active[first] = active[remaining - 1];
      status = draw_index (remaining - 1, uniform, state, &second);
      if (status != CRPX_OK) goto done;
      children[2 * (node - leaves)] = left;
      children[2 * (node - leaves) + 1] = active[second];
      active[second] = node;
      ages[node] = times[leaves - remaining];
      root = node;
    }
  }
  status = crpx_tree_new_from_binary_history (leaves, children, root,
                                              prior->kind == CRPX_TREE_PRIOR_UNIFORM ? NULL : ages, labels, out);
done:
  if (status == CRPX_OK && out && *out) status = crpx_tree_set_rooted (*out, true);
  free (children);
  free (active);
  free (parent);
  free (ages);
  free (times);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_prior_log_density (const crpx_tree_prior *prior, const crpx_tree *tree, double *value)
{
  crpx_status status = validate_prior (prior);
  if (status != CRPX_OK || !tree || !value) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_BINARY | CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t leaves = crpx_tree_leaf_count (tree), nodes = crpx_tree_node_count (tree);
  if (!leaves) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT && leaves > CRPX_COALESCENT_MAX_LINEAGES) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "The bounded coalescent prior supports at most 512 tips");
    return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  }
  double score = 0;
  if (prior->kind == CRPX_TREE_PRIOR_UNIFORM) {
    for (size_t i = 2; i <= leaves; i++) score -= log (2 * (double)i - 3);
    *value = score;
    return CRPX_OK;
  }
  crpx_tree_workspace *traversal = NULL;
  double *ages = calloc (nodes, sizeof (*ages)), *times = malloc (leaves * sizeof (*times));
  if (!ages || !times) { free (ages); free (times); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (traversal, tree);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *order = crpx_tree_workspace_postorder (traversal);
  size_t count = 0;
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = order[i], child = crpx_tree_first_child (tree, node);
    if (child == CRPX_NODE_NONE) continue;
    bool first = true;
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
      double length;
      status = crpx_tree_get_branch_length (tree, child, &length);
      if (status != CRPX_OK) goto done;
      if (length <= 0 || !isfinite (length)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      double candidate = ages[child] + length;
      if (!isfinite (candidate)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      if (!first && fabs (candidate - ages[node]) > (double)(nodes * DBL_EPSILON) * fmax (fabs (candidate), fabs (ages[node]))) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                 "A time-tree prior requires equal tip-to-root ages within rounding uncertainty at the observed scale");
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
      ages[node] = candidate;
      first = false;
    }
    times[count++] = ages[node];
  }
  qsort (times, count, sizeof (*times), compare_double);
  if (prior->kind == CRPX_TREE_PRIOR_COALESCENT || prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT) {
    double previous = 0;
    for (size_t i = 0; i < count; i++) {
      double remaining = (double)(leaves - i), rate = remaining * (remaining - 1) / (2 * prior->coalescent_scale);
      score -= log (prior->coalescent_scale) + rate * (times[i] - previous);
      previous = times[i];
    }
    if (prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT) {
      if (count && times[count - 1] >= prior->origin_age) score = -INFINITY;
      else {
        double probabilities[CRPX_COALESCENT_MAX_LINEAGES + 1];
        /* Ordinary output avoids irrelevant tail-log overflow when completion is well represented. */
        bool logarithms = prior->origin_age < prior->coalescent_scale;
        status = crpx_coalescent_compute_lineage_count_probabilities (
            leaves, prior->origin_age, prior->coalescent_scale, logarithms,
            probabilities, CRPX_COALESCENT_MAX_LINEAGES + 1);
        if (status != CRPX_OK) goto done;
        score -= logarithms ? probabilities[1] : log (probabilities[1]);
      }
    }
  } else {
    double birth = prior->birth_rate, death = prior->kind == CRPX_TREE_PRIOR_YULE ? 0 : prior->death_rate;
    double normaliser = log (bd_cdf (prior->origin_age, birth, death));
    score = crpx_lgammafn ((double)leaves, NULL);
    for (size_t i = 0; i < count; i++) {
      if (times[i] >= prior->origin_age) { score = -INFINITY; break; }
      double remaining = (double)(leaves - i);
      score += bd_log_density (times[i], birth, death) - normaliser - log (remaining * (remaining - 1) / 2);
    }
  }
  if (isnan (score)) status = CRPX_ERROR_OVERFLOW;
  else *value = score;
done:
  free (ages);
  free (times);
  crpx_tree_workspace_free (traversal);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_resolution_sample (const crpx_tree *constraint, crpx_uniform_function uniform, void *state, crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!constraint) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t node = 0; node < crpx_tree_node_count (constraint); node++) {
    crpx_node_id child = crpx_tree_first_child (constraint, (crpx_node_id)node);
    if (child != CRPX_NODE_NONE && crpx_tree_next_sibling (constraint, child) == CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  return CRPX_REPORT_STATUS (crpx_tree_resolve_random (constraint, uniform, state, out));
}

crpx_status
crpx_tree_resolution_log_probability (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                      const crpx_tree *candidate, const crpx_node_id *candidate_tips, size_t taxa,
                                      double *value)
{
  if (!constraint || !candidate || !constraint_tips || !candidate_tips || !value ||
      taxa != crpx_tree_leaf_count (constraint) || taxa != crpx_tree_leaf_count (candidate))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (crpx_tree_is_rooted (constraint) != crpx_tree_is_rooted (candidate))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate (candidate);
  /* Rootless binary trees may be stored at a degree-three vertex. */
  for (size_t node = 0; status == CRPX_OK && node < crpx_tree_node_count (candidate); node++) {
    size_t children = 0;
    for (crpx_node_id child = crpx_tree_first_child (candidate, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (candidate, child))
      children++;
    if (children && children != 2 &&
        !(!crpx_tree_is_rooted (candidate) && node == crpx_tree_root (candidate) && children == 3))
      status = CRPX_ERROR_UNSUPPORTED;
  }
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  crpx_tree_comparison *first = NULL, *second = NULL;
  status =
      crpx_tree_comparison_new (constraint, constraint_tips, taxa, crpx_tree_is_rooted (constraint), false, &first);
  if (status == CRPX_OK)
    status =
        crpx_tree_comparison_new (candidate, candidate_tips, taxa, crpx_tree_is_rooted (candidate), false, &second);
  crpx_tree_distance_result comparison;
  if (status == CRPX_OK) status = crpx_tree_comparison_compute_split_distances (first, second, &comparison);
  crpx_tree_comparison_free (first);
  crpx_tree_comparison_free (second);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  /* RF=a+b-2*common: every constraint clade must occur in the candidate. */
  if (comparison.second_splits < comparison.first_splits ||
      comparison.rf != comparison.second_splits - comparison.first_splits) {
    *value = -INFINITY;
    return CRPX_OK;
  }
  double score = 0;
  for (size_t node = 0; node < crpx_tree_node_count (constraint); node++) {
    size_t children = 0;
    for (crpx_node_id child = crpx_tree_first_child (constraint, (crpx_node_id)node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (constraint, child))
      children++;
    if (children == 1) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    /* At an unrooted storage root, rooting each binary resolution on any of its 2d-3 edges has the same multiplicity. Divide out those
       artificial roots. */
    size_t resolved = !crpx_tree_is_rooted (constraint) && node == crpx_tree_root (constraint) && children > 2
                          ? children - 1
                          : children;
    for (size_t i = 2; i <= resolved; i++) score -= log (2 * (double)i - 3);
  }
  *value = score;
  return CRPX_OK;
}

static crpx_status
validate_prior (const crpx_tree_prior *prior)
{
  if (!prior || prior->kind < CRPX_TREE_PRIOR_UNIFORM || prior->kind > CRPX_TREE_PRIOR_BOUNDED_COALESCENT)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (prior->kind == CRPX_TREE_PRIOR_UNIFORM) return CRPX_OK;
  if (prior->kind == CRPX_TREE_PRIOR_COALESCENT || prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT) {
    if (!isfinite (prior->coalescent_scale) || prior->coalescent_scale <= 0 ||
        (prior->kind == CRPX_TREE_PRIOR_BOUNDED_COALESCENT && (!isfinite (prior->origin_age) || prior->origin_age <= 0))) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Coalescent priors need a positive pairwise time scale; the bounded prior also needs a positive origin age");
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
    return CRPX_OK;
  }
  if (!isfinite (prior->birth_rate) || prior->birth_rate <= 0 || !isfinite (prior->origin_age) ||
      prior->origin_age <= 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (prior->kind == CRPX_TREE_PRIOR_BIRTH_DEATH && (!isfinite (prior->death_rate) || prior->death_rate < 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_OK;
}
static double
bd_cdf (double age, double birth, double death)
{
  double difference = birth - death;
  if (!difference) { double product = birth * age; return isinf (product) ? 1 : product / (1 + product); }
  if (difference < 0) { double loss = -expm1 (difference * age); return birth * loss / (-difference + birth * loss); }
  double z = -expm1 (-difference * age);
  return birth * z / (difference + death * z);
}
static double
bd_log_density (double age, double birth, double death)
{
  double difference = birth - death;
  if (!difference) return log (birth) - 2 * log1p (birth * age);
  if (difference < 0) {
    double denominator = -difference + birth * (-expm1 (difference * age));
    return log (birth) + 2 * log (-difference) + difference * age - 2 * log (denominator);
  }
  double denominator = difference + death * (-expm1 (-difference * age));
  return log (birth) + 2 * log (difference) - difference * age - 2 * log (denominator);
}
static int
compare_double (const void *a, const void *b)
{
  double first = *(const double *)a, second = *(const double *)b;
  return (first > second) - (first < second);
}
static crpx_status
draw_index (size_t count, crpx_uniform_function uniform, void *state, size_t *out)
{
  double draw;
  crpx_status status = crpx_sample_uniform (uniform, state, &draw);
  if (status == CRPX_OK) *out = (size_t)((long double)draw * count);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_prior_split_log_probability (const crpx_tree_prior *prior, size_t leaves, size_t first_side, double *out)
{ /* PDA split counts, or the Kingman/Yule ranked-topology root-split probability. */
  if (!out || !first_side || first_side >= leaves || validate_prior (prior) != CRPX_OK)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double value = 0;
  if (prior->kind == CRPX_TREE_PRIOR_UNIFORM) {
    for (size_t i = 2; i <= leaves; i++) value -= log (2 * (double)i - 3);
    for (size_t i = 2; i <= first_side; i++) value += log (2 * (double)i - 3);
    for (size_t i = 2; i <= leaves - first_side; i++) value += log (2 * (double)i - 3);
  } else {
    value = log (2.0 / (leaves - 1)) - crpx_lgammafn ((double)leaves + 1, NULL) +
            crpx_lgammafn ((double)first_side + 1, NULL) + crpx_lgammafn ((double)(leaves - first_side) + 1, NULL);
  }
  *out = value;
  return CRPX_OK;
}

crpx_status
crpx_tree_prior_sample_given_root_split (const crpx_tree_prior *prior, size_t leaves, const char *const *labels,
                                         const bool *side, crpx_uniform_function uniform, void *state, crpx_tree **out)
{ /* Sample the conditional topology directly. For ranked histories the Doob transition chooses a side in proportion
     to its number of remaining within-side mergers. Times are independent of the ranked labelled topology. */
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!side || !uniform || leaves < 2) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (leaves > UINT32_MAX / 2 || leaves > SIZE_MAX / 4 / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t counts[2] = {0, 0};
  for (size_t i = 0; i < leaves; i++) counts[side[i]]++;
  double log_split_probability;
  crpx_status status = crpx_tree_prior_split_log_probability (prior, leaves, counts[0], &log_split_probability);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  crpx_tree *tree = NULL;
  if (prior->kind == CRPX_TREE_PRIOR_UNIFORM) {
    crpx_node_id root, groups[2];
    status = crpx_tree_new (&tree);
    if (status == CRPX_OK) status = crpx_tree_add_node (tree, CRPX_NODE_NONE, &root);
    for (size_t group = 0; group < 2 && status == CRPX_OK; group++) {
      status = crpx_tree_add_node (tree, root, groups + group);
      for (size_t i = 0; i < leaves && status == CRPX_OK; i++) if ((size_t)side[i] == group) {
        crpx_node_id tip = groups[group];
        if (counts[group] > 1) status = crpx_tree_add_node (tree, groups[group], &tip);
        if (status == CRPX_OK && labels) status = crpx_tree_set_label (tree, tip, labels[i]);
        if (status == CRPX_OK && !labels) {
          char name[32];
          snprintf (name, sizeof (name), "%zu", i);
          status = crpx_tree_set_label (tree, tip, name);
        }
      }
    }
    if (status == CRPX_OK) status = crpx_tree_set_rooted (tree, true);
    if (status == CRPX_OK) status = crpx_tree_resolution_sample (tree, uniform, state, out);
    crpx_tree_free (tree);
    return CRPX_REPORT_STATUS (status);
  }
  /* For the dated priors, conditioning on the root split changes only the
     ranked topology. Keep the ordered merger times from an unconditional draw. */
  status = crpx_tree_prior_sample (prior, leaves, labels, uniform, state, &tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t nodes = 2 * leaves - 1;
  double *original_ages = malloc (nodes * sizeof (*original_ages)), *ages = calloc (nodes, sizeof (*ages));
  double *times = malloc ((leaves - 1) * sizeof (*times));
  size_t *active = malloc (leaves * sizeof (*active)), *children = malloc (2 * (leaves - 1) * sizeof (*children));
  if (!original_ages || !ages || !times || !active || !children) status = CRPX_ERROR_ALLOCATION;
  crpx_tree_workspace *traversal = NULL;
  if (status == CRPX_OK) status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  if (status == CRPX_OK)
    status = crpx_clock_compute_ages_from_lengths (tree, NULL, 1e-9, traversal, original_ages, nodes);
  crpx_tree_workspace_free (traversal);
  size_t used = 0;
  if (status == CRPX_OK) {
    for (size_t v = 0; v < nodes; v++)
      if (crpx_tree_first_child (tree, v) != CRPX_NODE_NONE) times[used++] = original_ages[v];
    qsort (times, used, sizeof (*times), compare_double);
    size_t offset[2] = {0, counts[0]}, next[2] = {0, counts[0]};
    for (size_t i = 0; i < leaves; i++) active[next[side[i]]++] = i;
    for (size_t remaining = leaves; remaining > 1 && status == CRPX_OK; remaining--) {
      size_t node = leaves + leaves - remaining;
      if (remaining == 2) {
        children[2 * (node - leaves)] = active[offset[0]];
        children[2 * (node - leaves) + 1] = active[offset[1]];
      } else {
        double draw;
        status = crpx_sample_uniform (uniform, state, &draw);
        if (status != CRPX_OK) break;
        size_t group = draw * (remaining - 2) < counts[0] - 1 ? 0 : 1, first_index, second_index;
        if (status == CRPX_OK) status = draw_index (counts[group], uniform, state, &first_index);
        if (status != CRPX_OK) break;
        size_t left = active[offset[group] + first_index];
        active[offset[group] + first_index] = active[offset[group] + --counts[group]];
        status = draw_index (counts[group], uniform, state, &second_index);
        if (status != CRPX_OK) break;
        children[2 * (node - leaves)] = left;
        children[2 * (node - leaves) + 1] = active[offset[group] + second_index];
        active[offset[group] + second_index] = node;
      }
      ages[node] = times[leaves - remaining];
    }
    if (status == CRPX_OK) status = crpx_tree_new_from_binary_history (leaves, children, nodes - 1, ages, labels, out);
    if (status == CRPX_OK) status = crpx_tree_set_rooted (*out, true);
  }
  free (original_ages);
  free (ages);
  free (times);
  free (active);
  free (children);
  crpx_tree_free (tree);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_prior_sample_split (const crpx_tree_prior *prior, size_t leaves, const char *const *labels, const bool *side,
                              crpx_uniform_function uniform, void *state, crpx_tree **out)
{ return crpx_tree_prior_sample_given_root_split (prior, leaves, labels, side, uniform, state, out); }

crpx_status
crpx_tree_resolution_log_density (const crpx_tree *constraint, const crpx_node_id *constraint_tips,
                                  const crpx_tree *candidate, const crpx_node_id *candidate_tips, size_t taxa,
                                  double *value)
{ return crpx_tree_resolution_log_probability (constraint, constraint_tips, candidate, candidate_tips, taxa, value); }
