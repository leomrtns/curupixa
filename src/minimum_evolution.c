/* SPDX-License-Identifier: MIT */
/* Score balanced minimum evolution and search unrooted NNI neighbours. */
#include "minimum_evolution.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include <float.h>
/* A vertex below the storage root represents a distribution on its descendants:
   choose either child with probability 1/2 until reaching a tip. */
typedef struct {
  crpx_node_id left, right, third;
} children;
typedef struct {
  size_t n;
  double *mean;
  children *child;
  crpx_tree_workspace *order;
  double gain;
  crpx_node_id x, y;
} bme;
static double
between (const bme *w, crpx_node_id a, crpx_node_id b)
{ return w->mean[(size_t)a * w->n + b]; }
static crpx_node_id
sibling (children p, crpx_node_id v)
{ return p.left == v ? p.right : p.left; }
/* Average to the component above v. Each step halves the remaining mass.
   A binary storage root contributes no factor to the path. */
static double
outside (const bme *w, const crpx_tree *tree, crpx_node_id x, crpx_node_id v)
{
  double sum = 0, weight = 1;
  for (;;) {
    crpx_node_id p = crpx_tree_parent (tree, v);
    children c = w->child[p];
    if (p == crpx_tree_root (tree)) {
      if (c.third == CRPX_NODE_NONE) return sum + weight * between (w, x, sibling (c, v));
      crpx_node_id a = c.left == v ? c.right : c.left, b = c.third == v ? c.right : c.third;
      return sum + weight * 0.5 * between (w, x, a) + weight * 0.5 * between (w, x, b);
    }
    weight *= 0.5;
    sum += weight * between (w, x, sibling (c, v));
    v = p;
  }
}
static void
consider (bme *w, double gain, crpx_node_id x, crpx_node_id y)
{
  if (gain > w->gain) {
    w->gain = gain;
    w->x = x;
    w->y = y;
  }
}
static void
evaluate_edge (bme *w, const crpx_tree *tree, crpx_node_id v)
{
  crpx_node_id root = crpx_tree_root (tree), p = crpx_tree_parent (tree, v);
  crpx_node_id a = w->child[v].left, b = w->child[v].right;
  children parent = w->child[p];
  crpx_node_id c = sibling (parent, v), d = CRPX_NODE_NONE;
  if (p == root) {
    if (parent.third == CRPX_NODE_NONE) {
      /* The single edge through the storage root has two internal endpoints or is pendant. */
      if (v > c || w->child[c].left == CRPX_NODE_NONE) return;
      d = w->child[c].right;
      c = w->child[c].left;
    } else d = v == parent.third ? parent.right : parent.third;
  }
  double ad = d == CRPX_NODE_NONE ? outside (w, tree, a, p) : between (w, a, d);
  double bd = d == CRPX_NODE_NONE ? outside (w, tree, b, p) : between (w, b, d);
  double cd = d == CRPX_NODE_NONE ? outside (w, tree, c, p) : between (w, c, d);
  /* Within-side pairs have weight 1/2 and cross-edge pairs 1/4.
   Internal scores of A,B,C,D cancel for both rearrangements. */
  double old = 0.25 * between (w, a, b) + 0.25 * cd;
  consider (w, old - 0.25 * between (w, b, c) - 0.25 * ad, a, c);
  consider (w, old - 0.25 * between (w, a, c) - 0.25 * bd, b, c);
}
static crpx_status
evaluate (bme *w, const crpx_tree *t, bool search, double *out)
{
  crpx_status s = crpx_tree_workspace_refresh (w->order, t);
  if (s) return s;
  const crpx_node_id *post = crpx_tree_workspace_postorder (w->order);
  crpx_node_id root = crpx_tree_root (t);
  double score = 0;
  w->gain = 0;
  for (size_t i = 0; i < w->n; i++) {
    crpx_node_id v = post[i], a = crpx_tree_first_child (t, v);
    w->child[v] = (children){a, CRPX_NODE_NONE, CRPX_NODE_NONE};
    if (a == CRPX_NODE_NONE) continue;
    crpx_node_id b = crpx_tree_next_sibling (t, a);
    if (b == CRPX_NODE_NONE) return CRPX_ERROR_UNSUPPORTED;
    crpx_node_id c = crpx_tree_next_sibling (t, b);
    if (c != CRPX_NODE_NONE && (v != root || crpx_tree_next_sibling (t, c) != CRPX_NODE_NONE))
      return CRPX_ERROR_UNSUPPORTED;
    w->child[v] = (children){a, b, c};
    if (v == root) {
      if (c == CRPX_NODE_NONE) score += between (w, a, b);
      else score += 0.5 * between (w, a, b) + 0.5 * between (w, a, c) + 0.5 * between (w, b, c);
      break;
    }
    score += 0.5 * between (w, a, b);
    /* Earlier internal vertices and all tips have complete rows to both children. */
    for (size_t j = 0; j < w->n; j++) {
      crpx_node_id x = post[j];
      if (j >= i && crpx_tree_first_child (t, x) != CRPX_NODE_NONE) continue;
      double mean = 0.5 * between (w, x, a) + 0.5 * between (w, x, b);
      w->mean[(size_t)v * w->n + x] = w->mean[(size_t)x * w->n + v] = mean;
    }
  }
  if (!isfinite (score)) return CRPX_ERROR_NUMERIC;
  if (search)
    for (size_t i = 0; i + 1 < w->n; i++)
      if (w->child[post[i]].left != CRPX_NODE_NONE) evaluate_edge (w, t, post[i]);
  *out = score;
  return CRPX_OK;
}
static crpx_status
run (const crpx_tree *t, const crpx_node_id *tips, const struct crpx_distance_matrix_struct *matrix, size_t limit,
     crpx_tree **out, crpx_bme_result *result)
{
  if (!tips || !matrix || !t || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status s = crpx_tree_validate (t);
  if (s) return s;
  size_t n = crpx_tree_node_count (t), m = crpx_distance_matrix_size (matrix);
  if (m < 2 || crpx_tree_leaf_count (t) != m) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / n / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  bme w = {0};
  w.n = n;
  w.child = calloc (n, sizeof (children));
  w.mean = calloc (n * n, sizeof (double));
  crpx_tree *copy = NULL;
  if (!w.child || !w.mean) {
    s = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  const double *data = crpx_distance_matrix_data (matrix, NULL);
  for (size_t i = 0, k = 0; i < m; i++) {
    crpx_node_id a = tips[i];
    if (a >= n || crpx_tree_first_child (t, a) != CRPX_NODE_NONE || w.child[a].left) {
      s = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    w.child[a].left = 1;
    for (size_t j = 0; j < i; j++, k++) {
      if (!isfinite (data[k])) {
        s = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
      w.mean[(size_t)a * n + tips[j]] = w.mean[(size_t)tips[j] * n + a] = data[k];
    }
  }
  s = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &w.order);
  if (s) goto done;
  if (out) {
    s = crpx_tree_clone (t, &copy);
    if (s) goto done;
    s = crpx_tree_unroot (copy);
    if (s) goto done;
    if (crpx_tree_has_branch_lengths (copy)) {
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
                               "Balanced minimum evolution returns an unweighted topology");
      for (crpx_node_id i = 0; i < n; i++) {
        s = crpx_tree_clear_branch_length (copy, i);
        if (s) goto done;
      }
    }
    t = copy;
  }
  crpx_bme_result r = {0};
  for (;;) {
    s = evaluate (&w, t, out != NULL, &r.score);
    if (s) goto done;
    r.local_optimum = w.gain <= 32 * DBL_EPSILON * r.score;
    if (r.local_optimum || r.moves == limit) break;
    s = crpx_tree_swap_subtrees (copy, w.x, w.y);
    if (s) goto done;
    r.moves++;
  }
  *result = r;
  if (out) {
    *out = copy;
    copy = NULL;
  }
done:
  crpx_tree_workspace_free (w.order);
  free (w.child);
  free (w.mean);
  crpx_tree_free (copy);
  return CRPX_REPORT_STATUS (s);
}
crpx_status
crpx_bme_score (const crpx_tree *t, const crpx_node_id *tips, const struct crpx_distance_matrix_struct *matrix,
                double *score)
{
  if (!score) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_bme_result r = {0};
  crpx_status s = run (t, tips, matrix, 0, NULL, &r);
  if (!s) *score = r.score;
  return s;
}
crpx_status
crpx_bme_optimise_nni (const crpx_tree *t, const crpx_node_id *tips, const struct crpx_distance_matrix_struct *matrix,
                       size_t limit, crpx_tree **out, crpx_bme_result *result)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  return run (t, tips, matrix, limit, out, result);
}
