/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Measure the five paths of the induced quartet directly, retaining short internal edges even
   when a terminal path is many orders of magnitude longer. */
#include "quartet_distance.h"
#include "tree_paths_internal.h"
#include "topology_counts_internal.h"

struct crpx_quartet_weight_index {
  size_t taxa, vertices;
  crpx_node_id *pair_ancestor;
  uint32_t *depth;
  double *paths;
};
void
crpx_quartet_weight_index_free (crpx_quartet_weight_index *index)
{
  if (!index) return;
  free (index->pair_ancestor);
  free (index->depth);
  free (index->paths);
  free (index);
}
size_t
crpx_quartet_weight_index_taxa (const crpx_quartet_weight_index *index)
{ return index ? index->taxa : 0; }

typedef struct {
  crpx_quartet_weight_index *index;
  const crpx_node_id *positions;
} quartet_preparation;
static crpx_status
store_quartet_path (void *data, size_t a, size_t b, crpx_node_id ancestor, double length)
{
  quartet_preparation *prep = data;
  crpx_quartet_weight_index *index = prep->index;
  size_t n = index->taxa;
  size_t pair = crpx_private_path_pair_index (a, b);
  if (a < n && b < n) index->pair_ancestor[pair] = prep->positions[ancestor];
  if (index->paths) index->paths[pair] = length;
  return CRPX_OK;
}

crpx_status
crpx_quartet_weight_index_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, bool with_lengths,
                               crpx_quartet_weight_index **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  size_t nodes = crpx_tree_node_count (tree);
  if (!tree || !tips || taxa < 4 || taxa > nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (nodes > SIZE_MAX / sizeof (crpx_node_id) || taxa > SIZE_MAX / taxa / sizeof (crpx_node_id))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree_workspace *walk = NULL;
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL | CRPX_TREE_WORKSPACE_DEPTH, &walk);
  if (!status) status = crpx_tree_workspace_refresh (walk, tree);
  crpx_quartet_weight_index *index = calloc (1, sizeof (*index));
  crpx_node_id *positions = malloc (nodes * sizeof (*positions)), *selected = malloc (nodes * sizeof (*selected));
  uint8_t *occupied = calloc (nodes, 1);
  if (!index || !positions || !selected || !occupied) status = CRPX_ERROR_ALLOCATION;
  if (status) goto done;
  index->taxa = index->vertices = taxa;
  for (size_t i = 0; i < taxa; ++i) {
    crpx_node_id tip = tips[i];
    if (tip >= nodes || occupied[tip] || crpx_tree_first_child (tree, tip) != CRPX_NODE_NONE) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    occupied[tip] = 1;
    positions[tip] = (crpx_node_id)i;
    selected[i] = tip;
  }
  /* Every meeting point of selected paths has selected leaves in at least two child subtrees. */
  const crpx_node_id *order = crpx_tree_workspace_postorder (walk);
  for (size_t i = 0; i < nodes; ++i) {
    crpx_node_id node = order[i], parent = crpx_tree_parent (tree, node);
    if (occupied[node] >= 2) {
      positions[node] = (crpx_node_id)index->vertices;
      selected[index->vertices++] = node;
    }
    if (occupied[node] && parent != CRPX_NODE_NONE && occupied[parent] < 2) ++occupied[parent];
  }
  size_t v = index->vertices;
  if (with_lengths && v > SIZE_MAX / v / sizeof (double)) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  index->paths = with_lengths ? malloc (crpx_private_path_pair_index (v, 0) * sizeof (double)) : NULL;
  index->pair_ancestor = malloc (crpx_private_path_pair_index (taxa, 0) * sizeof (*index->pair_ancestor));
  index->depth = malloc (v * sizeof (*index->depth));
  if (!index->pair_ancestor || !index->depth || (with_lengths && !index->paths)) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  const uint32_t *depth = crpx_tree_workspace_depth (walk);
  for (size_t i = 0; i < v; ++i) index->depth[i] = depth[selected[i]];
  quartet_preparation prep = {index, positions};
  status = crpx_private_tree_paths (tree, walk, selected, v, NULL, NAN, with_lengths ? CRPX_PATH_LENGTHS : 0,
                                    store_quartet_path, &prep);
done:
  free (selected);
  free (positions);
  free (occupied);
  crpx_tree_workspace_free (walk);
  if (status) crpx_quartet_weight_index_free (index);
  else *out = index;
  return CRPX_REPORT_STATUS (status);
}

/* The junction of three paths is the deepest of the three pairwise common ancestors.
   Omitting each tip in turn gives two copies of each junction, or four of the same one for a star. */
static crpx_node_id
triple_junction (const crpx_quartet_weight_index *index, size_t a, size_t b, size_t c)
{
  crpx_node_id x = index->pair_ancestor[crpx_private_path_pair_index (a, b)],
               y = index->pair_ancestor[crpx_private_path_pair_index (a, c)],
               z = index->pair_ancestor[crpx_private_path_pair_index (b, c)];
  if (index->depth[y] > index->depth[x]) x = y;
  return index->depth[z] > index->depth[x] ? z : x;
}

crpx_status
crpx_quartet_get_resolution_weight (const crpx_quartet_weight_index *index, const size_t tips[4],
                                    crpx_quartet_weight method, unsigned *resolution, double *weight)
{
  if (!index || !tips || !resolution || !weight || method < CRPX_QUARTET_UNIT || method > CRPX_QUARTET_TOTAL_LENGTH)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (method != CRPX_QUARTET_UNIT && !index->paths) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  for (size_t i = 0; i < 4; ++i) {
    if (tips[i] >= index->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
    for (size_t j = 0; j < i; ++j)
      if (tips[i] == tips[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  crpx_node_id junction[4];
  for (size_t i = 0; i < 4; ++i)
    junction[i] = triple_junction (index, tips[(i + 1) % 4], tips[(i + 2) % 4], tips[(i + 3) % 4]);
  unsigned code = 0;
  crpx_node_id left = junction[0], right = left;
  for (unsigned i = 1; i < 4; ++i) {
    if (junction[i] == left) code = i;
    else right = junction[i];
  }
  if (right == left) code = 0;
  long double value = 1;
  if (method != CRPX_QUARTET_UNIT) {
    long double internal = left == right ? 0 : index->paths[crpx_private_path_pair_index (left, right)];
    value = internal;
    if (method != CRPX_QUARTET_INTERNAL_LENGTH) {
      long double total = internal, longest = 0;
      for (size_t i = 0; i < 4; ++i) {
        crpx_node_id end = junction[i] == left ? right : left;
        double pendant = index->paths[crpx_private_path_pair_index (tips[i], end)];
        total += pendant;
        if (pendant > longest) longest = pendant;
      }
      if (method == CRPX_QUARTET_TOTAL_LENGTH) value = total;
      else {
        long double denominator = method == CRPX_QUARTET_INTERNAL_OVER_TOTAL ? total : longest;
        if (!denominator && internal > 0) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
        value = denominator ? internal / denominator : 0;
      }
    }
  }
  if (!isfinite ((double)value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *resolution = code;
  *weight = (double)value;
  return CRPX_OK;
}

crpx_status
crpx_quartet_compare_resolution_weights (const crpx_quartet_weight_index *first,
                                         const crpx_quartet_weight_index *second, crpx_quartet_weight method,
                                         crpx_quartet_weight_distance *result)
{
  if (!first || !second || !result || first->taxa != second->taxa)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = first->taxa;
  crpx_quartet_accumulator sum = {0};
  for (size_t a = 0; a < n; ++a)
    for (size_t b = a + 1; b < n; ++b)
      for (size_t c = b + 1; c < n; ++c)
        for (size_t d = c + 1; d < n; ++d) {
          size_t tips[] = {a, b, c, d};
          unsigned x, y;
          double u, v;
          crpx_status s = crpx_quartet_get_resolution_weight (first, tips, method, &x, &u);
          if (!s) s = crpx_quartet_get_resolution_weight (second, tips, method, &y, &v);
          if (!s) s = crpx_private_add_quartet_weights (&sum, x, u, y, v);
          if (s) return CRPX_REPORT_STATUS (s);
        }
  return crpx_private_finish_quartet_weights (&sum, result);
}
