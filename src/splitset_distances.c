/* Reimplementation of biomcmc-lib splitset distances (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Extract comparable unrooted splits and calculate RF or split-assignment costs. */
/* Robinson and Foulds (1981), Comparison of phylogenetic trees, doi:10.1016/0025-5564(81)90043-2. Assignment costs are defined separately
   in this interface. */
#include "splitset_distances.h"
#include "hashtable.h"
#include "assignment.h"
#include <string.h>
#include <stdlib.h>

struct crpx_splitset {
  size_t taxa, count;
  crpx_bipartition_t *splits, *sorted;
};

void
crpx_splitset_free (crpx_splitset *s)
{
  if (!s) return;
  for (size_t i = 0; i < s->count; ++i) crpx_bipartition_free (s->splits[i]);
  free (s->splits);
  free (s->sorted);
  free (s);
}
size_t
crpx_splitset_taxa (const crpx_splitset *s)
{ return s ? s->taxa : 0; }
size_t
crpx_splitset_count (const crpx_splitset *s)
{ return s ? s->count : 0; }
const struct crpx_bipartition_struct *
crpx_splitset_get (const crpx_splitset *s, size_t i)
{ return s && i < s->count ? s->splits[i] : NULL; }

/* A separate array of pointers preserves the historical row order used to break dSPR ties. */
static int
split_order (const void *left, const void *right)
{
  size_t words;
  const uint64_t *x = crpx_bipartition_words (*(const crpx_bipartition_t *)left, &words);
  const uint64_t *y = crpx_bipartition_words (*(const crpx_bipartition_t *)right, NULL);
  return memcmp (x, y, words * sizeof (*x));
}

crpx_status
crpx_splitset_new_from_tree (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, crpx_splitset **out)
{ /* Extract comparable splits once, so later comparisons can reuse their taxon coordinates. */
  crpx_tree_workspace *w = NULL;
  crpx_hashtable_t unique = NULL;
  crpx_splitset *s = NULL;
  crpx_bipartition_t *descendants = NULL;
  crpx_status status;
  size_t nodes = crpx_tree_node_count (tree);
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !nodes || !tips || !taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (nodes > SIZE_MAX / sizeof (*descendants)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < taxa; ++i)
    if (tips[i] >= nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w, tree);
  if (status == CRPX_OK) status = crpx_hashtable_new (nodes, 0, &unique);
  if (status != CRPX_OK) goto done;
  s = calloc (1, sizeof (*s));
  descendants = calloc (nodes, sizeof (*descendants));
  if (!s || !descendants) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  s->taxa = taxa;
  s->splits = calloc (nodes, sizeof (*s->splits));
  if (!s->splits) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  for (size_t node = 0; node < nodes; ++node) {
    status = crpx_bipartition_new (taxa, descendants + node);
    if (status != CRPX_OK) goto done;
  }
  for (size_t i = 0; i < taxa; ++i) (void)crpx_bipartition_set (descendants[tips[i]], i, true);
  const crpx_node_id *order = crpx_tree_workspace_postorder (w);
  for (size_t i = 0; i < nodes; ++i) {
    crpx_node_id node = order[i];
    for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (tree, child))
      (void)crpx_bipartition_combine (descendants[node], descendants[node], descendants[child], CRPX_BITS_OR);
  }
  for (size_t node = 0; node < nodes; ++node) {
    size_t ones = crpx_bipartition_count (descendants[node]);
    if (ones < 2 || taxa - ones < 2) continue;
    crpx_bipartition_canonicalise (descendants[node]);
    size_t nwords;
    const uint64_t *words = crpx_bipartition_words (descendants[node], &nwords);
    uint64_t index;
    bool found;
    status = crpx_hashtable_find (unique, words, nwords * sizeof (uint64_t), &found, &index);
    if (status != CRPX_OK) goto done;
    if (found) continue;
    status = crpx_hashtable_put (unique, words, nwords * sizeof (uint64_t), s->count, NULL);
    if (status != CRPX_OK) goto done;
    s->splits[s->count++] = descendants[node];
    descendants[node] = NULL;
  }
  if (s->count) {
    s->sorted = malloc (s->count * sizeof (*s->sorted));
    if (!s->sorted) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
    memcpy (s->sorted, s->splits, s->count * sizeof (*s->sorted));
    qsort (s->sorted, s->count, sizeof (*s->sorted), split_order);
  }
done:
  if (descendants)
    for (size_t node = 0; node < nodes; ++node) crpx_bipartition_free (descendants[node]);
  free (descendants);
  crpx_hashtable_free (unique);
  crpx_tree_workspace_free (w);
  if (status != CRPX_OK) crpx_splitset_free (s);
  else *out = s;
  return CRPX_REPORT_STATUS (status);
}

/* Assign each unit to the discordant tip. Equally short orientations contribute half each. */
static void
attribute_match (crpx_bipartition_t a, crpx_bipartition_t b, size_t n, double *scores)
{
  const uint64_t *x = crpx_bipartition_words (a, NULL), *y = crpx_bipartition_words (b, NULL);
  size_t cost = 0;
  if (a && b) crpx_bipartition_xor_count (a, b, &cost);
  else cost = crpx_bipartition_count (a ? a : b);
  for (size_t i = 0; i < n; ++i) {
    uint64_t difference = (x ? x[i / 64] : 0) ^ (y ? y[i / 64] : 0);
    bool discordant = (difference >> (i % 64)) & 1;
    scores[i] += cost == n - cost ? 0.5 : (discordant != (cost > n - cost));
  }
}

typedef struct {
  const uint64_t *bits;
  size_t size;
  unsigned origin;
} rf_row;

/* One deletion can merge at most two distinct splits. Check both orientations, including odd balanced splits. */
static size_t
one_difference (const rf_row *a, const rf_row *b, size_t n, bool reverse)
{
  size_t position = n;
  for (size_t w = 0; w * 64 < n; ++w) {
    uint64_t diff = a->bits[w] ^ b->bits[w];
    if (reverse) {
      diff = ~diff;
      if (n - w * 64 < 64) diff &= (UINT64_C (1) << (n - w * 64)) - 1;
    }
    if (!diff) continue;
    if (position != n || (diff & (diff - 1))) return n;
    position = w * 64;
    while (diff >>= 1) ++position;
  }
  return position;
}

static rf_row
make_row (crpx_bipartition_t split, unsigned origin)
{ return (rf_row){crpx_bipartition_words (split, NULL), crpx_bipartition_count (split), origin}; }

/* Comparing adjacent splits beat rebuilding every induced pair at both benchmark sizes. */
static crpx_status
rf_gains (const crpx_splitset *a, const crpx_splitset *b, const size_t *left, size_t nl, const bool *matched,
          double *scores)
{
  size_t n = a->taxa, count = nl + b->count;
  memset (scores, 0, n * sizeof (*scores));
  if (!count) return CRPX_OK;
  rf_row *rows = calloc (count, sizeof (*rows));
  if (!rows) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < nl; ++i) rows[i] = make_row (a->sorted[left[i]], 1);
  for (size_t i = 0; i < b->count; ++i) rows[nl + i] = make_row (b->sorted[i], matched[i] ? 3 : 2);
  for (size_t i = 0; i < count; ++i) {
    const rf_row *x = rows + i;
    if (x->origin == 3) continue;
    /* A two-tip side vanishes after either member is dropped. At four tips both sides qualify. */
    if (x->size == 2)
      for (size_t t = 0; t < n; ++t) scores[t] += n == 4 || ((x->bits[t / 64] >> (t % 64)) & 1);
    for (size_t j = 0; j < count; ++j) {
      const rf_row *y = rows + j;
      if (j <= i && y->origin != 3) continue;
      bool reverse = x->size + y->size == n - 1;
      if (!reverse && x->size + 1 != y->size && y->size + 1 != x->size) continue;
      size_t t = one_difference (x, y, n, false);
      if (t == n && reverse) t = one_difference (x, y, n, true);
      /* Opposite unique rows become shared (gain two). A duplicate or a shared match removes one. */
      if (t < n) scores[t] += (x->origin ^ y->origin) == 3 ? 2 : 1;
    }
  }
  free (rows);
  return CRPX_OK;
}

static crpx_status
compare (const crpx_splitset *a, const crpx_splitset *b, size_t *rf, uint64_t *assignment_cost, double *removal,
         double *contributions)
{ /* Match common splits first; build the assignment problem only when its cost is requested. */
  if (!a || !b || a->taxa != b->taxa || (!rf && !assignment_cost))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t *left = NULL, *right = NULL, *assignment = NULL;
  double *costs = NULL;
  bool *matched = NULL;
  crpx_status status = CRPX_OK;
  if (a->count > SIZE_MAX - b->count) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (a->count > SIZE_MAX / sizeof (size_t) || b->count > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if ((removal || contributions) && a->taxa > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (assignment_cost || removal) {
    left = a->count ? malloc (a->count * sizeof (size_t)) : NULL;
    right = b->count ? malloc (b->count * sizeof (size_t)) : NULL;
    if ((a->count && !left) || (b->count && !right)) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
  }
  if (removal && b->count) {
    matched = calloc (b->count, sizeof (*matched));
    if (!matched) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
  }
  /* Repeated RF uses a linear merge with no per-comparison allocations. */
  size_t nl = 0, nr = 0, i = 0, j = 0;
  while (i < a->count || j < b->count) {
    int order = i == a->count ? 1 : j == b->count ? -1 : split_order (a->sorted + i, b->sorted + j);
    if (order < 0) {
      if (left) left[nl] = i;
      ++nl;
      ++i;
    } else if (order > 0) {
      if (right) right[nr] = j;
      ++nr;
      ++j;
    } else {
      if (matched) matched[j] = true;
      ++i;
      ++j;
    }
  }
  if (removal) {
    status = rf_gains (a, b, left, nl, matched, removal);
    if (status != CRPX_OK) goto done;
  }
  uint64_t hdist = 0;
  size_t n = nl > nr ? nl : nr;
  if (assignment_cost && n) {
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof (double) ||
        (long double)n * (a->taxa / 2) > 9007199254740992.0L) {
      status = CRPX_ERROR_OVERFLOW;
      goto done;
    }
    costs = calloc (n * n, sizeof (double));
    assignment = malloc (n * sizeof (size_t));
    if (!costs || !assignment) {
      status = CRPX_ERROR_ALLOCATION;
      goto done;
    }
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < n; ++j) {
        size_t cost = 0;
        if (i < nl && j < nr) {
          crpx_bipartition_xor_count (a->sorted[left[i]], b->sorted[right[j]], &cost);
          if (a->taxa - cost < cost) cost = a->taxa - cost;
        } else if (i < nl) cost = crpx_bipartition_count (a->sorted[left[i]]);
        else if (j < nr) cost = crpx_bipartition_count (b->sorted[right[j]]);
        costs[i * n + j] = (double)cost;
      }
    double total;
    /* Jonker–Volgenant was faster on both benchmark sizes. */
    status = crpx_assignment_solve_jv (costs, n, n, assignment, &total);
    if (status != CRPX_OK) goto done;
    hdist = (uint64_t)total;
  }
  if (contributions) {
    memset (contributions, 0, a->taxa * sizeof (*contributions));
    for (size_t i = 0; i < n; ++i) {
      size_t j = assignment[i];
      attribute_match (i < nl ? a->sorted[left[i]] : NULL, j < nr ? b->sorted[right[j]] : NULL, a->taxa, contributions);
    }
  }
  if (rf) *rf = nl + nr;
  if (assignment_cost) *assignment_cost = hdist;
done:
  free (left);
  free (right);
  free (assignment);
  free (costs);
  free (matched);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_splitset_compare (const crpx_splitset *a, const crpx_splitset *b, size_t *rf, uint64_t *assignment_cost)
{ return compare (a, b, rf, assignment_cost, NULL, NULL); }

crpx_status
crpx_splitset_rf_removal_scores (const crpx_splitset *a, const crpx_splitset *b, double *scores, size_t capacity,
                                 size_t *rf)
{
  if (!scores || !rf || !a) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < a->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  return compare (a, b, rf, NULL, scores, NULL);
}

crpx_status
crpx_splitset_assignment_scores (const crpx_splitset *a, const crpx_splitset *b, double *scores, size_t capacity,
                                 uint64_t *cost)
{
  if (!scores || !cost || !a) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < a->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  return compare (a, b, NULL, cost, NULL, scores);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_splitset_from_tree (const crpx_tree *tree, const crpx_node_id *tip_nodes, size_t taxa, crpx_splitset **out)
{ return crpx_splitset_new_from_tree (tree, tip_nodes, taxa, out); }
