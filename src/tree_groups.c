/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include "topology_distance.h"
#include <math.h>
#include <stdlib.h>

/* A single edge adds one value to every tip below it and another to every tip outside. Distances and shares differ only in these two edge
   contributions. */
typedef struct {
  crpx_node_id parent;
  size_t count;
  double length, up, down;
} vertex;

typedef struct {
  crpx_tree_workspace *traversal;
  vertex *vertices;
  crpx_node_id *tips;
  size_t nodes, n;
  bool rooted;
} walk;

static void
release_walk (walk *w)
{
  crpx_tree_workspace_free (w->traversal);
  free (w->vertices);
  free (w->tips);
}

static crpx_status
prepare_walk (walk *w, const crpx_tree *tree, bool with_lengths, size_t n)
{
  if (!tree || !n || n != crpx_tree_leaf_count (tree)) return CRPX_ERROR_INVALID_ARGUMENT;
  w->n = n;
  w->nodes = crpx_tree_node_count (tree);
  w->rooted = crpx_tree_is_rooted (tree);
  if (w->nodes > SIZE_MAX / sizeof (vertex)) return CRPX_ERROR_OVERFLOW;
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w->traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w->traversal, tree);
  if (status != CRPX_OK) return status;
  w->vertices = malloc (w->nodes * sizeof (vertex));
  w->tips = malloc (n * sizeof (*w->tips));
  if (!w->vertices || !w->tips) return CRPX_ERROR_ALLOCATION;
  crpx_node_id root = crpx_tree_root (tree);
  size_t degree = 0;
  for (crpx_node_id c = crpx_tree_first_child (tree, root); c != CRPX_NODE_NONE; c = crpx_tree_next_sibling (tree, c))
    ++degree;
  for (size_t i = 0, tip = 0; i < w->nodes; ++i) {
    crpx_node_id id = (crpx_node_id)i;
    vertex *v = w->vertices + id;
    if (crpx_tree_first_child (tree, id) == CRPX_NODE_NONE) w->tips[tip++] = id;
    v->parent = crpx_tree_parent (tree, id);
    if (id == root) continue;
    if (!with_lengths) { v->length = !w->rooted && degree == 2 && v->parent == root ? 0.5 : 1; continue; }
    status = crpx_tree_get_branch_length_or (tree, id, NAN, &v->length);
    if (status != CRPX_OK) return status;
    if (!isfinite (v->length) || v->length < 0) {
      crpx_diagnostic_message (
          CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
          "Tip scores with branch lengths require every non-stem length to be present and non-negative");
      return isnan (v->length) ? CRPX_ERROR_NOT_FOUND : CRPX_ERROR_INVALID_ARGUMENT;
    }
  }
  return CRPX_OK;
}

/* Return the sum at a tip on the side with 'here' observations. Distances add one edge per observation opposite the tip. For unrooted
   diversity, an edge is added when the tip arrives first on its side but not first overall. */
static double
edge_contribution (double length, size_t here, size_t opposite, bool diversity, bool rooted, bool below)
{
  if (!diversity) return length * opposite;
  if (rooted) return below ? length / here : 0;
  if (!here) return 0;
  return length * ((double)opposite / (here + opposite)) / here;
}

/* With labels, mark one group. Without labels, allocate diversity to all tips. 'up' passes contributions out of each subtree, 'down' passes
   them into it. Use sums from both ends of a sibling list instead of subtracting large totals. A long edge outside two close tips then
   cannot erase their distance. */
static size_t
accumulate (walk *w, const size_t *labels, size_t group)
{
  const crpx_node_id *order = crpx_tree_workspace_postorder (w->traversal);
  size_t total = 0;
  for (size_t i = 0; i < w->nodes; ++i) { w->vertices[i].count = 0; w->vertices[i].up = w->vertices[i].down = 0; }
  for (size_t i = 0; i < w->n; ++i) if (!labels || labels[i] == group) { w->vertices[w->tips[i]].count = 1; ++total; }
  if (!total) return 0;
  for (size_t i = 0; i + 1 < w->nodes; ++i) {
    vertex *v = w->vertices + order[i], *parent = w->vertices + v->parent;
    parent->count += v->count;
    v->up += edge_contribution (v->length, total - v->count, v->count, !labels, w->rooted, false);
    v->down = parent->up; /* Contributions of earlier siblings only. */
    parent->up += v->up;
  }
  for (size_t i = w->nodes - 1; i > 0; --i) {
    vertex *v = w->vertices + order[i - 1], *parent = w->vertices + v->parent;
    v->down += parent->down + edge_contribution (v->length, v->count, total - v->count, !labels, w->rooted, true);
    parent->down += v->up; /* Include this sibling for those visited next. */
  }
  return total;
}

static crpx_status
score_groups (const crpx_tree *tree, bool with_lengths, const size_t *labels, size_t n, size_t k, double *sums,
              crpx_silhouette *items, double *mean)
{
  if (!labels || !k || (items && k < 2) || k > n) return CRPX_ERROR_INVALID_ARGUMENT;
  if (sums && n > SIZE_MAX / sizeof (*sums) / k) return CRPX_ERROR_OVERFLOW;
  walk w = {0};
  crpx_status status = prepare_walk (&w, tree, with_lengths, n);
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < n; ++i) {
    if (labels[i] >= k) { status = CRPX_ERROR_OUT_OF_RANGE; goto done; }
    if (items) items[i].between = INFINITY;
  }
  for (size_t g = 0; g < k; ++g) {
    size_t count = accumulate (&w, labels, g);
    if (!count) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Every group label from zero to k minus one must occur among the tips");
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    for (size_t i = 0; i < n; ++i) {
      double sum = w.vertices[w.tips[i]].down;
      if (!isfinite (sum)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      if (sums) sums[i * k + g] = sum;
      else if (labels[i] == g) {
        items[i].within = count > 1 ? sum / (count - 1) : 0;
        items[i].width = count > 1; /* Singletons keep zero width. */
      } else if (sum / count < items[i].between) {
        items[i].between = sum / count;
        items[i].neighbour = g;
      }
    }
  }
  if (items) {
    double total = 0;
    for (size_t i = 0; i < n; ++i) {
      double a = items[i].within, b = items[i].between;
      if (items[i].width) items[i].width = a || b ? (b - a) / fmax (a, b) : 0;
      total += items[i].width;
    }
    if (mean) *mean = total / n;
  }
done:
  release_walk (&w);
  return status;
}

crpx_status
crpx_tree_group_distance_sums (const crpx_tree *tree, bool with_lengths, const size_t *labels, size_t n, size_t k,
                               double *sums)
{
  if (!sums) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (score_groups (tree, with_lengths, labels, n, k, sums, NULL, NULL));
}

crpx_status
crpx_tree_silhouette (const crpx_tree *tree, bool with_lengths, const size_t *labels, size_t n, size_t k,
                      crpx_silhouette *items, double *mean)
{
  if (!items) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (score_groups (tree, with_lengths, labels, n, k, NULL, items, mean));
}

crpx_status
crpx_tree_tip_diversity_shares (const crpx_tree *tree, bool with_lengths, size_t n, double *shares)
{
  if (!shares) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  walk w = {0};
  crpx_status status = prepare_walk (&w, tree, with_lengths, n);
  if (status == CRPX_OK) {
    accumulate (&w, NULL, 0);
    for (size_t i = 0; i < n; ++i) {
      shares[i] = w.vertices[w.tips[i]].down;
      if (!isfinite (shares[i])) { status = CRPX_ERROR_OVERFLOW; break; }
    }
  }
  release_walk (&w);
  return CRPX_REPORT_STATUS (status);
}
