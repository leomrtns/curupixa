/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Aggregate linked-tip diagnostics over a sample of trees. Match names to stable
   taxon positions before any searches, so node numbers can differ in every tree. */
#include "tanglegram.h"
#include "tip_correspondence.h"
#include <math.h>
#include <stdlib.h>

typedef struct {
  crpx_tanglegram_tree *snapshot;
  crpx_tip_correspondence *map;
  uint64_t weight;
} observation;

typedef struct {
  long double crossings, squares, excluded, improvement;
} totals;

typedef struct {
  size_t n;
  crpx_tanglegram_workspace *workspace;
  crpx_tanglegram_link *links;
  crpx_tanglegram_tip *tips;
  crpx_tanglegram_removal *removed;
  bool *keep;
  size_t *position;
  totals *sum;
  bool exact;
} ranking;

static crpx_status
prepare_observation (const crpx_tree *reference, const crpx_tree *tree, observation *entry)
{
  crpx_status status = crpx_tip_correspondence_new (reference, tree, &entry->map);
  if (status == CRPX_OK) status = crpx_tanglegram_tree_new (tree, &entry->snapshot);
  return status;
}

static void
release_observation (observation *entry)
{
  crpx_tanglegram_tree_free (entry->snapshot);
  crpx_tip_correspondence_free (entry->map);
  entry->snapshot = NULL;
  entry->map = NULL;
}

/* Multiplicity weights the comparison, independently of the number of links.
   A taxon contributes at most n-1 crossings in a complete one-to-one layout. */
static crpx_status
accumulate (ranking *r, const observation *a, const observation *b, const crpx_tanglegram_options *options)
{
  for (size_t k = 0; k < r->n; ++k) {
    r->links[k] = (crpx_tanglegram_link){a->map->second[k], b->map->second[k]};
    r->position[a->map->second[k]] = k;
  }

  crpx_tanglegram_result result;
  crpx_status status = crpx_tanglegram_workspace_bind (&r->workspace, a->snapshot, b->snapshot, r->links, r->n);
  crpx_tanglegram_workspace *w = r->workspace;
  if (status == CRPX_OK) status = crpx_tanglegram_search (w, options, &result);
  if (status == CRPX_OK && result.crossings) {
    bool exact;
    size_t retained;
    status = crpx_tanglegram_tip_scores (w, CRPX_TANGLEGRAM_FIRST, r->tips, r->n);
    if (status == CRPX_OK)
      status = crpx_tanglegram_noncrossing_subset (w, CRPX_TANGLEGRAM_FIRST, 1, r->keep, r->n, &retained, &exact);
    if (status == CRPX_OK && r->removed)
      status = crpx_tanglegram_removal_scores (w, CRPX_TANGLEGRAM_FIRST, r->removed, r->n);
    if (status == CRPX_OK) {
      long double weight = (long double)a->weight * b->weight;
      r->exact = r->exact && result.exact;
      for (size_t i = 0; i < r->n; ++i) {
        totals *sum = r->sum + r->position[r->tips[i].tip];
        long double value = r->tips[i].crossings;
        sum->crossings += weight * value;
        sum->squares += weight * value * value;
        if (!r->keep[i]) sum->excluded += weight;
        if (r->removed) {
          sum->improvement += weight * r->removed[i].improvement;
          r->exact = r->exact && r->removed[i].exact;
        }
      }
    }
  }

  return status;
}

static int
compare_score (const void *a, const void *b)
{
  double x = ((const crpx_tanglegram_rogue *)a)->mean_fraction;
  double y = ((const crpx_tanglegram_rogue *)b)->mean_fraction;
  return (x < y) - (x > y);
}

static int
compare_id (const void *a, const void *b)
{
  crpx_node_id x = ((const crpx_tanglegram_rogue *)a)->tip;
  crpx_node_id y = ((const crpx_tanglegram_rogue *)b)->tip;
  return (x > y) - (x < y);
}

static void
finish (const ranking *r, const crpx_node_id *ids, long double weight, crpx_tanglegram_rogue *out)
{
  long double partners = r->n > 1 ? r->n - 1 : 1;
  for (size_t i = 0; i < r->n; ++i) {
    totals sum = r->sum[i];
    long double mean = sum.crossings / (weight * partners);
    long double variance = sum.squares / (weight * partners * partners) - mean * mean;
    out[i] = (crpx_tanglegram_rogue){ids[i],
                                     0,
                                     (double)mean,
                                     (double)fmaxl (0, variance),
                                     (double)(sum.excluded / weight),
                                     r->removed ? (double)(sum.improvement / weight) : NAN};
  }
  qsort (out, r->n, sizeof (*out), compare_score);
  for (size_t i = 0; i < r->n; ++i)
    out[i].rank = i && out[i - 1].mean_fraction == out[i].mean_fraction ? out[i - 1].rank : i + 1;
  qsort (out, r->n, sizeof (*out), compare_id);
}

crpx_status
crpx_tree_space_tanglegram_rogues (const crpx_tree_space *space, const crpx_tree *reference,
                                   const crpx_tanglegram_options *options, bool reoptimise,
                                   crpx_tanglegram_rogue *scores, size_t capacity, bool *exact)
{
  size_t entries = crpx_tree_space_size (space);
  uint64_t count = crpx_tree_space_total_weight (space);
  if (!entries || !options || ((unsigned)options->method > CRPX_TANGLEGRAM_MEAN_RANK &&
                               options->method != CRPX_TANGLEGRAM_CERTIFY) || !scores || !exact ||
      (!reference && count < 2))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const crpx_tree *base = reference ? reference : crpx_tree_space_get (space, 0);
  size_t n = crpx_tree_leaf_count (base), nodes = crpx_tree_node_count (base);
  if (!n) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  /* With a fixed reference retain the last partner until rebinding to the next. */
  size_t slots = reference ? 3 : entries;
  if (!reference)
    for (size_t i = 1; i < entries; ++i) {
      size_t size = crpx_tree_node_count (crpx_tree_space_get (space, i));
      if (nodes < size) nodes = size;
    }
  if (slots > SIZE_MAX / sizeof (observation) || n > SIZE_MAX / sizeof (totals) ||
      n > SIZE_MAX / sizeof (crpx_tanglegram_tip) || n > SIZE_MAX / sizeof (crpx_tanglegram_removal) ||
      nodes > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  observation *obs = calloc (slots, sizeof (*obs));
  ranking r = {.n = n, .exact = true};
  r.links = malloc (n * sizeof (*r.links));
  r.tips = malloc (n * sizeof (*r.tips));
  r.keep = malloc (n * sizeof (*r.keep));
  r.position = malloc (nodes * sizeof (*r.position));
  r.sum = calloc (n, sizeof (*r.sum));
  if (reoptimise) r.removed = malloc (n * sizeof (*r.removed));
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!obs || !r.links || !r.tips || !r.keep || !r.position || !r.sum || (reoptimise && !r.removed)) goto done;
  status = CRPX_OK;
  if (reference) {
    status = prepare_observation (base, base, obs);
    obs->weight = 1;
  }
  for (size_t i = 0; i < entries && status == CRPX_OK; ++i) {
    size_t k = reference ? 1 + i % 2 : i;
    status = prepare_observation (base, crpx_tree_space_get (space, i), obs + k);
    if (status == CRPX_OK) status = crpx_tree_space_get_entry_weight (space, i, &obs[k].weight);
    for (size_t j = 0; j < (reference ? 1 : k) && status == CRPX_OK; ++j)
      status = accumulate (&r, obs + j, obs + k, options);
    if (reference && status == CRPX_OK) release_observation (obs + (3 - k));
  }
  if (status == CRPX_OK) {
    /* Unordered pairs from the same entry have zero crossings but still enter the denominator. */
    long double weight = reference ? (long double)count : (long double)count * (count - 1) / 2;
    finish (&r, obs[0].map->first, weight, scores);
    *exact = r.exact;
  }
done:
  crpx_tanglegram_workspace_free (r.workspace);
  if (obs)
    for (size_t j = 0; j < slots; ++j) release_observation (obs + j);
  free (obs);
  free (r.links);
  free (r.tips);
  free (r.keep);
  free (r.position);
  free (r.sum);
  free (r.removed);
  return CRPX_REPORT_STATUS (status);
}
