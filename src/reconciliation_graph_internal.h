/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Optional worker-owned binary connectivity snapshot shared by the new DLI and DTL evaluators. No pointers into a tree survive preparation. */
#ifndef CRPX_RECONCILIATION_GRAPH_INTERNAL_H
#define CRPX_RECONCILIATION_GRAPH_INTERNAL_H
#include "tree.h"
#include <stdlib.h>
#include <string.h>
typedef struct {
  crpx_node_id adjacent[3], parent;
  size_t offset;
  uint8_t reverse[3], degree;
} reconcile_vertex;
typedef struct {
  reconcile_vertex *v;
  crpx_node_id *order;
  size_t capacity, nodes, visited, directions;
  crpx_node_id root, suppressed;
  bool rooted;
} reconcile_graph;
static void
reconcile_graph_clear (reconcile_graph *g)
{
  free (g->v);
  free (g->order);
  memset (g, 0, sizeof (*g));
}
static crpx_status
reconcile_graph_link (reconcile_graph *g, crpx_node_id a, crpx_node_id b)
{
  reconcile_vertex *x = g->v + a, *y = g->v + b;
  if (x->degree == 3 || y->degree == 3) return CRPX_ERROR_UNSUPPORTED;
  size_t i = x->degree++, j = y->degree++;
  x->adjacent[i] = b;
  x->reverse[i] = j;
  y->adjacent[j] = a;
  y->reverse[j] = i;
  return CRPX_OK;
}
/* Rooted input retains its root; unrooted degree-two storage roots are suppressed, and degree-three roots remain ordinary vertices. */
static crpx_status
reconcile_graph_prepare (reconcile_graph *g, const crpx_tree *tree)
{
  if (!tree || !crpx_tree_node_count (tree)) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count (tree);
  if (n > SIZE_MAX / sizeof (reconcile_vertex) || n > SIZE_MAX / 3) return CRPX_ERROR_OVERFLOW;
  if (n > g->capacity) {
    reconcile_vertex *v = malloc (n * sizeof (*v));
    crpx_node_id *o = malloc (n * sizeof (*o));
    if (!v || !o) { free (v); free (o); return CRPX_ERROR_ALLOCATION; }
    free (g->v);
    free (g->order);
    g->v = v;
    g->order = o;
    g->capacity = n;
  }
  memset (g->v, 0, n * sizeof (*g->v));
  g->nodes = n;
  g->root = crpx_tree_root (tree);
  g->rooted = crpx_tree_is_rooted (tree);
  g->suppressed = CRPX_NODE_NONE;
  size_t root_children = 0;
  for (size_t i = 0; i < n; i++) {
    size_t children = 0;
    for (crpx_node_id c = crpx_tree_first_child (tree, (crpx_node_id)i); c != CRPX_NODE_NONE;
         c = crpx_tree_next_sibling (tree, c))
      children++;
    if (i == g->root) root_children = children;
    if (children && children != 2 && !(i == g->root && !g->rooted && children == 3)) return CRPX_ERROR_UNSUPPORTED;
    g->v[i].parent = CRPX_NODE_NONE;
  }
  if (!g->rooted && root_children == 2) g->suppressed = g->root;
  for (size_t i = 0; i < n; i++) if (i != g->root) {
    crpx_node_id p = crpx_tree_parent (tree, (crpx_node_id)i);
    if (p != g->suppressed) {
      status = reconcile_graph_link (g, (crpx_node_id)i, p);
      if (status != CRPX_OK) return status;
    }
  }
  crpx_node_id start = g->root;
  if (g->suppressed != CRPX_NODE_NONE) {
    start = crpx_tree_first_child (tree, g->root);
    status = reconcile_graph_link (g, start, crpx_tree_next_sibling (tree, start));
    if (status != CRPX_OK) return status;
  }
  g->directions = 0;
  for (size_t i = 0; i < n; i++) { g->v[i].offset = g->directions; g->directions += g->v[i].degree; }
  g->order[0] = start;
  g->visited = 1;
  for (size_t i = 0; i < g->visited; i++) {
    crpx_node_id x = g->order[i];
    reconcile_vertex *v = g->v + x;
    for (size_t k = 0; k < v->degree; k++) if (v->adjacent[k] != v->parent) {
      crpx_node_id y = v->adjacent[k];
      g->v[y].parent = x;
      g->order[g->visited++] = y;
    }
  }
  return CRPX_OK;
}
static size_t
reconcile_graph_slot (const reconcile_graph *g, crpx_node_id node, crpx_node_id neighbour)
{
  for (size_t k = 0; k < g->v[node].degree; k++) if (g->v[node].adjacent[k] == neighbour) return k;
  return SIZE_MAX;
}
/* Incoming component row IDs for the two sides other than the excluded edge. */
static size_t
reconcile_graph_inputs (const reconcile_graph *g, crpx_node_id node, size_t excluded, size_t rows[2])
{
  const reconcile_vertex *v = g->v + node;
  size_t count = 0;
  for (size_t k = 0; k < v->degree; k++) if (k != excluded) {
    const reconcile_vertex *other = g->v + v->adjacent[k];
    rows[count++] = g->rooted ? v->adjacent[k] : other->offset + v->reverse[k];
  }
  return count;
}
#endif
