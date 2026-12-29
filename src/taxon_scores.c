/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include "taxon_scores.h"
#include "tree_comparison.h"
#include "tip_correspondence.h"
#include "empirical_frequency.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

crpx_status
crpx_taxon_ranks (const double *scores, size_t count, size_t *ranks)
{
  if (!count || !scores || !ranks) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*ranks)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < count; ++i)
    if (!isfinite (scores[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t *order = malloc (count * sizeof (*order));
  if (!order) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = crpx_argsort_double (scores, count, true, order);
  if (status == CRPX_OK) {
    size_t rank = 1;
    for (size_t i = 0; i < count; ++i) {
      if (i && scores[order[i]] != scores[order[i - 1]]) rank = i + 1;
      ranks[order[i]] = rank;
    }
  }
  free (order);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_mast_exclusion_scores (const crpx_tree_representatives *result, double *scores, size_t capacity, bool *complete)
{
  if (!result || result->method != CRPX_REPRESENTATIVE_MAST || !result->count || !result->retained || !scores ||
      !complete)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = result->taxa;
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (n > SIZE_MAX / sizeof (*scores) || n > SIZE_MAX / result->count) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  memset (scores, 0, n * sizeof (*scores));
  for (size_t i = 0; i < result->count; ++i)
    for (size_t j = 0; j < n; ++j) scores[j] += !result->retained[i * n + j];
  for (size_t j = 0; j < n; ++j) scores[j] /= result->count;
  *complete = result->exact && !result->truncated;
  return CRPX_OK;
}

crpx_status
crpx_splitset_spr_pruning_scores (const crpx_splitset *a, const crpx_splitset *b, crpx_spr_workspace *w, double *scores,
                                  size_t capacity)
{
  size_t n = crpx_splitset_taxa (a);
  if (!n || n != crpx_splitset_taxa (b) || !scores || !w) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (n > SIZE_MAX / sizeof (*scores)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_spr_workspace_set_record_pruned_taxa (w, true);
  memset (scores, 0, n * sizeof (*scores));
  for (size_t direction = 0; direction < 2; ++direction) {
    crpx_spr_result result;
    crpx_status s = crpx_splitset_spr_distance (direction ? b : a, direction ? a : b, w, &result);
    if (s != CRPX_OK) return CRPX_REPORT_STATUS (s);
    for (size_t r = 0; r < crpx_spr_workspace_prune_count (w); ++r) {
      size_t count;
      const size_t *tips = crpx_spr_workspace_pruned_taxa (w, r, &count);
      for (size_t j = 0; j < count; ++j) scores[tips[j]] += 0.5;
    }
  }
  return CRPX_OK;
}

typedef struct {
  uint64_t weight;
  crpx_splitset *splits;
  crpx_cophenetic_index *paths;
} observation;

static void
release (observation *tree)
{
  crpx_splitset_free (tree->splits);
  crpx_cophenetic_index_free (tree->paths);
  *tree = (observation){0};
}

static crpx_status
prepare (const crpx_tree *base, const crpx_tree *tree, crpx_rogue_method method, observation *out, crpx_node_id *tips)
{
  crpx_tip_correspondence *map = NULL;
  crpx_status s = crpx_tip_correspondence_new (base, tree, &map);
  if (s != CRPX_OK) return s;
  if (tips) memcpy (tips, map->first, map->taxa * sizeof (*tips));
  if (method == CRPX_ROGUE_PATH_EDGES || method == CRPX_ROGUE_PATRISTIC)
    s = crpx_cophenetic_index_new (tree, map->second, map->taxa, false, method == CRPX_ROGUE_PATRISTIC, &out->paths);
  else s = crpx_splitset_new_from_tree (tree, map->second, map->taxa, &out->splits);
  crpx_tip_correspondence_free (map);
  return s;
}

static crpx_status
score_pair (const observation *a, const observation *b, crpx_rogue_method method, crpx_spr_workspace *w, double *scores,
            size_t n)
{
  size_t rf;
  uint64_t cost;
  double norm;
  switch (method) {
  case CRPX_ROGUE_RF:
    return crpx_splitset_rf_removal_scores (a->splits, b->splits, scores, n, &rf);
  case CRPX_ROGUE_ASSIGNMENT:
    return crpx_splitset_assignment_scores (a->splits, b->splits, scores, n, &cost);
  case CRPX_ROGUE_DSPR:
    return crpx_splitset_spr_pruning_scores (a->splits, b->splits, w, scores, n);
  default:
    return crpx_cophenetic_path_removal_scores (a->paths, b->paths, scores, n, &norm);
  }
}

crpx_status
crpx_tree_space_rogue_scores (const crpx_tree_space *space, const crpx_tree *reference, crpx_rogue_method method,
                              double *scores, crpx_node_id *tips, size_t capacity)
{
  size_t entries = crpx_tree_space_size (space);
  uint64_t draws = crpx_tree_space_total_weight (space);
  if (!entries || (unsigned)method > CRPX_ROGUE_PATRISTIC || !scores || draws < (reference ? 1u : 2u))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const crpx_tree *base = reference ? reference : crpx_tree_space_get (space, 0);
  size_t n = crpx_tree_leaf_count (base), slots = reference ? 2 : entries;
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (n > SIZE_MAX / sizeof (long double) || slots > SIZE_MAX / sizeof (observation))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  /* Even 50-tip dSPR traces took much longer than all RF deletions in the benchmark.
     Warn once per large batch, never inside the per-pair loop. */
  if (method == CRPX_ROGUE_DSPR && n >= 500)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Each dSPR score needs two pruning traces with repeated assignment solves");
  if ((method == CRPX_ROGUE_ASSIGNMENT || method == CRPX_ROGUE_DSPR) && n >= 4096)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "The split assignment matrix can require 128 MiB or more for this taxon count");
  observation *obs = calloc (slots, sizeof (*obs));
  long double *sum = calloc (n, sizeof (*sum));
  double *pair = calloc (n, sizeof (*pair));
  crpx_spr_workspace *w = NULL;
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!obs || !sum || !pair) goto done;
  s = method == CRPX_ROGUE_DSPR ? crpx_spr_workspace_new (&w) : CRPX_OK;
  if (reference && s == CRPX_OK) {
    s = prepare (base, base, method, obs, tips);
    obs->weight = 1;
  }
  /* Identical draws within one entry contribute zero, but still count in the denominator. */
  long double denominator = reference ? (long double)draws : (long double)draws * (draws - 1) / 2;
  for (size_t i = 0; i < entries && s == CRPX_OK; ++i) {
    size_t k = reference ? 1 : i;
    s = prepare (base, crpx_tree_space_get (space, i), method, obs + k, k ? NULL : tips);
    if (s == CRPX_OK) s = crpx_tree_space_get_entry_weight (space, i, &obs[k].weight);
    for (size_t j = 0; j < k && s == CRPX_OK; ++j) {
      s = score_pair (obs + j, obs + k, method, w, pair, n);
      if (s != CRPX_OK) break;
      long double weight = (long double)obs[j].weight * obs[k].weight / denominator;
      for (size_t t = 0; t < n; ++t) sum[t] += weight * pair[t];
    }
    if (reference) release (obs + k);
  }
  if (s == CRPX_OK)
    for (size_t i = 0; i < n; ++i) scores[i] = (double)sum[i];
done:
  if (obs)
    for (size_t i = 0; i < slots; ++i) release (obs + i);
  free (obs);
  free (sum);
  free (pair);
  crpx_spr_workspace_free (w);
  return CRPX_REPORT_STATUS (s);
}
