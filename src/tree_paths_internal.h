/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Private positive-path accumulator. Callers own validation/preparation and provide a current traversal workspace. Selected nodes must be
   distinct, but may be tips or internal vertices. Each off-diagonal pair is visited once with its storage LCA and direct path length. Edge
   values, when present, are node-indexed nonnegative weights. Otherwise read stored values with the explicit missing-length default.
   CRPX_PATH_LENGTHS enables metric arithmetic. The unscaled path pass checks every stored edge including any unary prefix. Callback errors stop
   the walk; caller decides whether partly written output is publishable. All scratch is local, inputs are borrowed only during this call.
   O(nodes*count + count^2) work, O(nodes+count) scratch. */
#ifndef CURUPIXA_TREE_PATHS_INTERNAL_H
#define CURUPIXA_TREE_PATHS_INTERNAL_H
#include "tree.h"
enum { CRPX_PATH_LENGTHS = 1u, CRPX_PATH_SATURATE = 2u };
typedef crpx_status (*crpx_tree_path_visitor) (void *state, size_t a, size_t b, crpx_node_id ancestor, double length);
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
/* Pack only off-diagonal coordinates: scoring never uses duplicated upper triangles or diagonal MRCA entries. */
static inline size_t
crpx_private_path_pair_index (size_t a, size_t b)
{
  if (a < b) {
    size_t swap = a;
    a = b;
    b = swap;
  }
  return a % 2 ? a * ((a - 1) / 2) + b : (a / 2) * (a - 1) + b;
}

/* In an unrooted comparison a binary storage root divides one biological edge.
   Its two records each receive half the fallback. Observed values, including zero, take precedence. */
typedef struct {
  crpx_node_id first_half, second_half;
  bool warned;
} crpx_metric_edges;
static inline crpx_metric_edges
crpx_private_metric_edges (const crpx_tree *tree, bool rooted)
{
  crpx_metric_edges edges = {CRPX_NODE_NONE, CRPX_NODE_NONE, false};
  if (!rooted) {
    crpx_node_id a = crpx_tree_first_child (tree, crpx_tree_root (tree));
    crpx_node_id b = a == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, a);
    if (b != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, b) == CRPX_NODE_NONE) {
      edges.first_half = a;
      edges.second_half = b;
    }
  }
  return edges;
}
static inline double
crpx_private_unit_edge (const crpx_metric_edges *edges, crpx_node_id v)
{ return v == edges->first_half || v == edges->second_half ? 0.5 : 1; }

static inline crpx_status
crpx_private_read_path_edge (const crpx_tree *tree, crpx_node_id v, crpx_metric_edges *edges, double fallback,
                            double *length)
{
  crpx_status status = crpx_tree_get_branch_length_or (tree, v, NAN, length);
  if (status != CRPX_OK) return status;
  if (isnan (*length)) {
    if (isnan (fallback)) return CRPX_ERROR_NOT_FOUND;
    if (!edges->warned) {
      char message[160];
      snprintf (message, sizeof message,
                "Using %.17g for missing branch lengths, halved at an unrooted binary storage root", fallback);
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__, message);
    }
    edges->warned = true;
    *length = fallback * crpx_private_unit_edge (edges, v);
  }
  return CRPX_OK;
}
static inline crpx_status
crpx_private_metric_length (const crpx_tree *tree, crpx_node_id v, crpx_metric_edges *edges, double fallback,
                            double *length)
{
  crpx_status status = crpx_private_read_path_edge (tree, v, edges, fallback, length);
  if (status != CRPX_OK) return status;
  if (!isfinite (*length) || *length < 0) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "A branch used as a distance must have a finite nonnegative length");
    return CRPX_ERROR_INVALID_ARGUMENT;
  }
  return CRPX_OK;
}

/* Header-local specialization lets each caller inline its pair visitor; one algorithm is maintained without a callback in the hot loop.
   Saturation is used only for OU decay or for short paths paired with a second, rescaled quartet table. */
/* Join descendant lists in postorder. Local paths are formed before adding shared ancestral edges, avoiding cancellation in
   h(a)+h(b)-2h(LCA). List tails bound each child even after lists are concatenated. Internal selected nodes start with their own
   zero-distance entry. */
static inline crpx_status
crpx_private_tree_paths (const crpx_tree *tree, const crpx_tree_workspace *traversal, const crpx_node_id *selected,
                         size_t count, const double *edge_values, double missing_length, unsigned flags,
                         crpx_tree_path_visitor visitor, void *state)
{
  bool with_lengths = (flags & CRPX_PATH_LENGTHS) != 0, saturate = (flags & CRPX_PATH_SATURATE) != 0;
  size_t nodes = crpx_tree_node_count (tree);
  if (!tree || !selected || !count || !visitor || !crpx_tree_workspace_postorder (traversal))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (nodes > SIZE_MAX / sizeof (crpx_node_id) || count > SIZE_MAX / sizeof (double) || count > nodes ||
      count > SIZE_MAX / count)
    return CRPX_ERROR_OVERFLOW;
  /* Stored annotations are validated even above the selected MRCA, where they do not contribute to any pair. */
  crpx_metric_edges edges = crpx_private_metric_edges (tree, crpx_tree_is_rooted (tree));
  if (with_lengths && !edge_values)
    for (size_t v = 0; v < nodes; v++) if (v != crpx_tree_root (tree)) {
      double edge;
      crpx_status checked = crpx_private_metric_length (tree, (crpx_node_id)v, &edges, missing_length, &edge);
      if (checked != CRPX_OK) return checked;
      if (!isfinite (edge) || edge < 0) return CRPX_ERROR_INVALID_ARGUMENT;
    }
  size_t pairs = count % 2 ? count * ((count - 1) / 2) : (count / 2) * (count - 1), joined = 0;
  crpx_node_id *head = malloc (nodes * sizeof (*head)), *tail = malloc (nodes * sizeof (*tail)),
               *next = malloc (count * sizeof (*next));
  double *distance = with_lengths ? calloc (count, sizeof (*distance)) : NULL;
  crpx_status status = CRPX_OK;
  if (!head || !tail || !next || (with_lengths && !distance)) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t v = 0; v < nodes; v++) head[v] = tail[v] = CRPX_NODE_NONE;
  for (size_t i = 0; i < count; i++) {
    if (selected[i] >= nodes || head[selected[i]] != CRPX_NODE_NONE) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    head[selected[i]] = tail[selected[i]] = (crpx_node_id)i;
    next[i] = CRPX_NODE_NONE;
  }
  if (!pairs) goto done;
  const crpx_node_id *order = crpx_tree_workspace_postorder (traversal);
  for (size_t position = 0; position < nodes; position++) {
    crpx_node_id node = order[position];
    for (crpx_node_id child = crpx_tree_first_child (tree, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (tree, child)) {
      if (head[child] == CRPX_NODE_NONE) continue;
      if (with_lengths) {
        double edge;
        if (edge_values) edge = edge_values[child];
        else {
          status = crpx_private_metric_length (tree, child, &edges, missing_length, &edge);
          if (status != CRPX_OK) goto done;
        }
        if (!isfinite (edge) || edge < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        for (crpx_node_id i = head[child];; i = next[i]) {
          distance[i] = saturate ? fmin (DBL_MAX, distance[i] + edge) : distance[i] + edge;
          if (!isfinite (distance[i])) { status = CRPX_ERROR_OVERFLOW; goto done; }
          if (i == tail[child]) break;
        }
      }
      if (head[node] == CRPX_NODE_NONE) head[node] = head[child];
      else {
        for (crpx_node_id a = head[node];; a = next[a]) {
          for (crpx_node_id b = head[child];; b = next[b]) {
            double length =
                with_lengths ? (saturate ? fmin (DBL_MAX, distance[a] + distance[b]) : distance[a] + distance[b]) : 0;
            if (!isfinite (length)) { status = CRPX_ERROR_OVERFLOW; goto done; }
            status = visitor (state, a, b, node, length);
            if (status != CRPX_OK) goto done;
            joined++;
            if (b == tail[child]) break;
          }
          if (a == tail[node]) break;
        }
        next[tail[node]] = head[child];
      }
      tail[node] = tail[child];
      /* Edges above the common ancestor of all selected vertices cannot affect an output pair. */
      if (joined == pairs) goto done;
    }
  }
done:
  free (head);
  free (tail);
  free (next);
  free (distance);
  return status;
}

#endif
