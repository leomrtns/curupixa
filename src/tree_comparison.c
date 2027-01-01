/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "tree_comparison.h"
#include "execution_internal.h"
#include "assignment.h"
#include "tip_correspondence.h"
#include "tree_paths_internal.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
struct crpx_tree_comparison {
  size_t taxa, tree_tips, words, count, nodes;
  bool rooted, lengths;
  uint64_t *splits;
  uint8_t *nontrivial;
  uint32_t *mrca_depth, *path_depth;
  uint64_t *row_depth;
  double *edge_lengths, *mrca_length, *path_length, *pendants;
};
typedef struct {
  const uint64_t *bits;
  size_t words;
  double length;
  bool nontrivial;
} split_record;
static int compare_record (const void *first, const void *second);
static crpx_status prepare_pair (const crpx_tree *first, const crpx_tree *second, bool rooted, bool lengths,
                                 crpx_tree_comparison **left, crpx_tree_comparison **right);
static size_t bit_count (const uint64_t *bits, size_t words);


typedef struct {
  crpx_tree_comparison *index;
  const crpx_node_id *tips;
  const uint32_t *depth;
  const double *heights;
  crpx_node_id root;
  bool bridge;
} comparison_paths;
/* Coordinate storage is separate from the shared path traversal. No ancestry snapshot or per-pair ancestor query is needed. */
static crpx_status
store_coordinates (void *state, size_t a, size_t b, crpx_node_id ancestor, double length)
{
  comparison_paths *paths = state;
  crpx_tree_comparison *index = paths->index;
  size_t pair = crpx_private_path_pair_index (a, b);
  index->path_depth[pair] = (double)paths->depth[paths->tips[a]] + paths->depth[paths->tips[b]] -
                            2 * (double)paths->depth[ancestor] - (paths->bridge && ancestor == paths->root);
  if (index->row_depth) {
    index->row_depth[a] += index->path_depth[pair];
    index->row_depth[b] += index->path_depth[pair];
  }
  if (index->mrca_depth) index->mrca_depth[pair] = paths->depth[ancestor];
  if (index->mrca_length) index->mrca_length[pair] = paths->heights[ancestor];
  if (index->path_length) index->path_length[pair] = length;
  return CRPX_OK;
}
static crpx_status
prepare_paths (const crpx_tree *tree, const crpx_node_id *tips, const double *lengths, const double *heights,
               const crpx_tree_workspace *traversal, crpx_tree_comparison *index)
{
  crpx_node_id root = crpx_tree_root (tree), first = crpx_tree_first_child (tree, root);
  crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, first);
  comparison_paths paths = {
      index,
      tips,
      crpx_tree_workspace_depth (traversal),
      heights,
      root,
      !index->rooted && second != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE};
  return crpx_private_tree_paths (tree, traversal, tips, index->taxa, lengths, NAN,
                                  index->lengths ? CRPX_PATH_LENGTHS : 0, store_coordinates, &paths);
}

void
crpx_tree_comparison_free (crpx_tree_comparison *index)
{
  if (!index) return;
  free (index->splits);
  free (index->nontrivial);
  free (index->edge_lengths);
  free (index->mrca_depth);
  free (index->mrca_length);
  free (index->path_depth);
  free (index->row_depth);
  free (index->path_length);
  free (index->pendants);
  free (index);
}
crpx_status
crpx_tree_comparison_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, bool rooted, bool with_lengths,
                          crpx_tree_comparison **out)
{ /* Prepare coordinates once; scalar comparisons on the packed index need no scratch allocation. */
  crpx_tree_comparison *index = NULL;
  crpx_tree_workspace *traversal = NULL;
  uint64_t *descendants = NULL;
  split_record *records = NULL;
  double *heights = NULL, *lengths = NULL;
  crpx_status status;
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !tips || !taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (rooted && !crpx_tree_is_rooted (tree)) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                             "Rooted comparison requires an explicitly rooted tree");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  size_t nodes = crpx_tree_node_count (tree), words = taxa / 64 + (taxa % 64 != 0);
  if (!nodes || nodes > SIZE_MAX / sizeof (split_record) || nodes > SIZE_MAX / words / sizeof (uint64_t) ||
      taxa > SIZE_MAX / taxa / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL | CRPX_TREE_WORKSPACE_DEPTH, &traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (traversal, tree);
  if (status != CRPX_OK) goto done;
  if (taxa > nodes) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  size_t pairs = taxa % 2 ? taxa * ((taxa - 1) / 2) : (taxa / 2) * (taxa - 1);
  index = calloc (1, sizeof (*index));
  if (!index) { status = CRPX_ERROR_ALLOCATION; goto done; }
  index->taxa = taxa;
  index->nodes = nodes;
  index->tree_tips = crpx_tree_leaf_count (tree);
  index->words = words;
  index->rooted = rooted;
  index->lengths = with_lengths;
  index->splits = calloc (nodes * words, sizeof (uint64_t));
  index->edge_lengths = calloc (nodes, sizeof (double));
  index->nontrivial = calloc (nodes, 1);
  if (rooted) index->mrca_depth = calloc (pairs ? pairs : 1, sizeof (uint32_t));
  else index->row_depth = calloc (taxa, sizeof (uint64_t));
  if (rooted && with_lengths) {
    index->mrca_length = calloc (pairs ? pairs : 1, sizeof (double));
    index->pendants = calloc (taxa, sizeof (double));
  }
  index->path_depth = calloc (pairs ? pairs : 1, sizeof (uint32_t));
  if (with_lengths) index->path_length = calloc (pairs ? pairs : 1, sizeof (double));
  descendants = calloc (nodes * words, sizeof (uint64_t));
  records = calloc (nodes, sizeof (*records));
  if (rooted && with_lengths) heights = calloc (nodes, sizeof (double));
  lengths = calloc (nodes, sizeof (double));
  if (!index->splits || !index->nontrivial || !index->edge_lengths || !index->path_depth || !descendants || !records ||
      !lengths || (rooted ? !index->mrca_depth : !index->row_depth) || (with_lengths && !index->path_length) ||
      (rooted && with_lengths && (!index->mrca_length || !index->pendants || !heights))) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  const crpx_node_id *preorder = crpx_tree_workspace_preorder (traversal);
  const crpx_node_id *postorder = crpx_tree_workspace_postorder (traversal);
  crpx_metric_edges edges = crpx_private_metric_edges (tree, rooted);
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = preorder[i], parent = crpx_tree_parent (tree, node);
    if (parent == CRPX_NODE_NONE) continue;
    if (with_lengths) {
      status = crpx_private_metric_length (tree, node, &edges, 1, lengths + node);
      if (status != CRPX_OK) goto done;
    }
    if (heights) {
      heights[node] = heights[parent] + lengths[node];
      if (!isfinite (heights[node])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
  }
  /* Borrow the first word of each empty descendant row as a duplicate marker. */
  for (size_t i = 0; i < taxa; i++) {
    if (tips[i] >= nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE ||
        descendants[(size_t)tips[i] * words]) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    descendants[(size_t)tips[i] * words] = 1;
  }
  for (size_t i = 0; i < taxa; ++i) {
    descendants[(size_t)tips[i] * words] = 0;
    descendants[(size_t)tips[i] * words + i / 64] |= UINT64_C (1) << (i % 64);
    if (index->pendants) index->pendants[i] = lengths[tips[i]];
  }
  status = prepare_paths (tree, tips, lengths, heights, traversal, index);
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = postorder[i], parent = crpx_tree_parent (tree, node);
    if (parent != CRPX_NODE_NONE)
      for (size_t word = 0; word < words; word++)
        descendants[(size_t)parent * words + word] |= descendants[(size_t)node * words + word];
  }
  size_t record_count = 0;
  for (size_t node = 0; node < nodes; node++) {
    if (node == crpx_tree_root (tree)) continue;
    uint64_t *bits = descendants + node * words;
    size_t ones = bit_count (bits, words);
    if (!ones || ones == taxa) continue;
    if (!rooted && (bits[0] & 1)) {
      for (size_t word = 0; word < words; word++) bits[word] = ~bits[word];
      if (taxa % 64) bits[words - 1] &= (UINT64_C (1) << (taxa % 64)) - 1;
    }
    records[record_count++] = (split_record){bits, words, lengths[node], ones > 1 && (rooted || ones < taxa - 1)};
  }
  /* Sort once, combine unary/root duplicates, then merge ordered rows during scoring. */
  qsort (records, record_count, sizeof (*records), compare_record);
  for (size_t position = 0; position < record_count; position++) {
    split_record record = records[position];
    if (!index->count || memcmp (index->splits + (index->count - 1) * words, record.bits, words * sizeof (uint64_t))) {
      memcpy (index->splits + index->count * words, record.bits, words * sizeof (uint64_t));
      index->nontrivial[index->count] = record.nontrivial;
      index->count++;
    }
    index->edge_lengths[index->count - 1] += record.length;
  }
  *out = index;
  index = NULL;
done:
  crpx_tree_comparison_free (index);
  crpx_tree_workspace_free (traversal);
  free (descendants);
  free (records);
  free (heights);
  free (lengths);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_comparison_compute_split_distances (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                              crpx_tree_distance_result *result)
{
  if (!first || !second || !result || first->taxa != second->taxa || first->rooted != second->rooted)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_distance_result distance = {0};
  distance.taxa = first->taxa;
  distance.first_tree_tips = first->tree_tips;
  distance.second_tree_tips = second->tree_tips;
  long double squared = 0, scale_squared = 0;
  size_t left = 0, right = 0;
  while (left < first->count || right < second->count) {
    int order = left == first->count ? 1
                : right == second->count
                    ? -1
                    : memcmp (first->splits + left * first->words, second->splits + right * second->words,
                              first->words * sizeof (uint64_t));
    double first_length = 0, second_length = 0;
    if (order <= 0) {
      bool nontrivial = first->nontrivial[left];
      distance.first_splits += nontrivial;
      distance.rf += nontrivial && order < 0;
      first_length = first->edge_lengths[left++];
    }
    if (order >= 0) {
      bool nontrivial = second->nontrivial[right];
      distance.second_splits += nontrivial;
      distance.rf += nontrivial && order > 0;
      second_length = second->edge_lengths[right++];
    }
    distance.length_scale += first_length + second_length;
    scale_squared += (long double)first_length * first_length + (long double)second_length * second_length;
    long double difference = (long double)first_length - second_length;
    distance.weighted_rf += (double)fabsl (difference);
    squared += difference * difference;
  }
  distance.branch_score = (double)sqrtl (squared);
  distance.branch_scale = (double)sqrtl (scale_squared);
  if (first->lengths && second->lengths &&
      (!isfinite (distance.branch_score) || !isfinite (distance.branch_scale) || !isfinite (distance.weighted_rf) ||
       !isfinite (distance.length_scale)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!first->lengths || !second->lengths)
    distance.weighted_rf = distance.branch_score = distance.length_scale = distance.branch_scale = NAN;
  *result = distance;
  return CRPX_OK;
}
/* Contiguous endpoints also serve path difference. Cast before subtraction of unsigned depths. */
static long double
depth_squares (const crpx_tree_comparison *first, const crpx_tree_comparison *second, bool ancestor)
{
  const uint32_t *a = ancestor ? first->mrca_depth : first->path_depth;
  const uint32_t *b = ancestor ? second->mrca_depth : second->path_depth;
  size_t pairs = crpx_private_path_pair_index (first->taxa, 0);
  uint64_t bound = first->nodes > second->nodes ? first->nodes : second->nodes;
  /* Use an exact integer reduction when the worst possible sum fits. */
  if (bound <= INT32_MAX && pairs <= UINT64_MAX / (bound * bound)) {
    uint64_t sum = 0;
    for (size_t i = 0; i < pairs; ++i) {
      int64_t d = (int64_t)a[i] - b[i];
      sum += (uint64_t)(d * d);
    }
    return sum;
  }
  long double total = 0;
  for (size_t i = 0; i < pairs; ++i) {
    long double delta = (long double)a[i] - b[i];
    total += delta * delta;
  }
  return total;
}

static long double
length_squares (const double *a, const double *b, size_t pairs)
{
  long double total = 0;
  for (size_t i = 0; i < pairs; ++i) {
    long double delta = (long double)a[i] - b[i];
    total += delta * delta;
  }
  return total;
}

static crpx_status
finish_norm (long double square, double *distance)
{
  double value = (double)sqrtl (square);
  if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *distance = value;
  return CRPX_OK;
}

crpx_status
crpx_tree_comparison_kendall_colijn (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                     double lambda, double *distance)
{
  if (!first || !second || !distance || !first->rooted || !second->rooted || first->taxa != second->taxa ||
      !isfinite (lambda) || lambda < 0 || lambda > 1 || (lambda && (!first->lengths || !second->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = first->taxa, pairs = crpx_private_path_pair_index (n, 0);
  if (!lambda) return finish_norm (depth_squares (first, second, true), distance);
  long double squared = length_squares (first->pendants, second->pendants, n) * lambda * lambda;
  if (lambda == 1) squared += length_squares (first->mrca_length, second->mrca_length, pairs);
  else
    for (size_t i = 0; i < pairs; ++i) {
      long double difference = (1 - lambda) * ((long double)first->mrca_depth[i] - second->mrca_depth[i]) +
                               lambda * ((long double)first->mrca_length[i] - second->mrca_length[i]);
      squared += difference * difference;
    }
  return finish_norm (squared, distance);
}

/* Expanding the squared shared paths (d_ik + d_jk - d_ij)/2 over all references leaves two sums. */
static crpx_status
reference_norm (size_t n, long double squares, long double row_squares, double *distance)
{ return finish_norm (((3.0L * n - 4) * squares - row_squares) / (4.0L * n), distance); }

static crpx_status
cophenetic (const crpx_tree_comparison *first, const crpx_tree_comparison *second, bool lengths, double *distance)
{
  if (!first || !second || !distance || first->taxa != second->taxa || first->rooted != second->rooted ||
      (lengths && (!first->lengths || !second->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (first->rooted) return crpx_tree_comparison_kendall_colijn (first, second, lengths ? 1 : 0, distance);
  size_t n = first->taxa;
  if (n < 3) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  long double squares = 0, row_squares = 0;
  if (!lengths) {
    /* The sum of fewer than 2^32 paths of fewer than 2^32 edges fits a uint64_t exactly. */
    squares = depth_squares (first, second, false);
    for (size_t i = 0; i < n; ++i) {
      uint64_t a = first->row_depth[i], b = second->row_depth[i];
      long double row = a >= b ? a - b : b - a;
      row_squares += row * row;
    }
  } else {
    /* Subtract before summing. Walk each packed row, then its column using successive row widths. */
    const double *a = first->path_length, *b = second->path_length;
    for (size_t i = 0; i < n; ++i) {
      long double row = 0;
      size_t p = crpx_private_path_pair_index (i, 0);
      for (size_t j = 0; j < i; ++j) {
        long double delta = (long double)a[p + j] - b[p + j];
        squares += delta * delta;
        row += delta;
      }
      /* The first transposed coordinate is (i+1,i). */
      p += 2 * i;
      for (size_t j = i + 1; j < n; p += j, ++j) row += (long double)a[p] - b[p];
      row_squares += row * row;
    }
  }
  return reference_norm (n, squares, row_squares, distance);
}

crpx_status
crpx_tree_comparison_cophenetic_topology (const crpx_tree_comparison *a, const crpx_tree_comparison *b,
                                          double *distance)
{ return cophenetic (a, b, false, distance); }

crpx_status
crpx_tree_comparison_cophenetic_length (const crpx_tree_comparison *a, const crpx_tree_comparison *b, double *distance)
{ return cophenetic (a, b, true, distance); }

/* Canonical split sides exclude tip zero and form nested or disjoint sets within one tree.
   Each other edge therefore lies inside the indicated side exactly when its side is a subset. */
typedef struct {
  const uint64_t *bits;
  long double edge, sides[2];
} h_distance_edge;

typedef struct {
  size_t tips;
  long double total, tip_path_sum, shortest_path, longest_path, shortest_adjacent, longest_adjacent;
} h_subtree;

static void
include_neighbour (h_subtree *side, const h_subtree *beyond, long double length)
{
  long double shortest = length + beyond->shortest_path, longest = length + beyond->longest_path;
  if (!side->tips || shortest < side->shortest_path) side->shortest_path = shortest;
  if (longest > side->longest_path) side->longest_path = longest;
  if (!side->tips || length < side->shortest_adjacent) side->shortest_adjacent = length;
  if (length > side->longest_adjacent) side->longest_adjacent = length;
  side->total += length + beyond->total;
  side->tip_path_sum += length * beyond->tips + beyond->tip_path_sum;
  side->tips += beyond->tips;
}

static long double
h_subtree_value (const h_subtree *side, crpx_h_subtree_weight method)
{
  switch (method) {
  case CRPX_H_SUBTREE_TOTAL_LENGTH:
    return side->total;
  case CRPX_H_SUBTREE_LENGTH_PER_TIP:
    return side->total / side->tips;
  case CRPX_H_MEAN_TIP_PATH:
    return side->tip_path_sum / side->tips;
  case CRPX_H_SHORTEST_TIP_PATH:
    return side->shortest_path;
  case CRPX_H_LONGEST_TIP_PATH:
    return side->longest_path;
  case CRPX_H_SHORTEST_ADJACENT_BRANCH:
    return side->shortest_adjacent;
  default:
    return side->longest_adjacent;
  }
}

typedef struct {
  size_t parent, child, sibling, tips;
  h_subtree inside, outside;
} h_induced_edge;

/* Split rows omit the reference tip and sort bytewise, so a proper subset precedes its superset.
   Reconstruct incidence on the induced tree: a split's nearest enclosing split is its parent edge.
   Working with these rows automatically suppresses unary paths and the binary storage root. */
static crpx_status
h_edge_neighbourhoods (const crpx_tree_comparison *tree, crpx_h_subtree_weight method, h_distance_edge *out)
{
  if (tree->count > SIZE_MAX / sizeof (h_induced_edge)) return CRPX_ERROR_OVERFLOW;
  h_induced_edge *edges = calloc (tree->count, sizeof (*edges));
  if (!edges) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < tree->count; ++i) {
    edges[i].tips = bit_count (tree->splits + i * tree->words, tree->words);
    edges[i].child = edges[i].parent = edges[i].sibling = SIZE_MAX;
  }
  for (size_t i = 0; i < tree->count; ++i) {
    size_t smallest = SIZE_MAX;
    const uint64_t *bits = tree->splits + i * tree->words;
    for (size_t j = i + 1; j < tree->count; ++j) {
      if (edges[j].tips <= edges[i].tips || edges[j].tips >= smallest) continue;
      const uint64_t *other = tree->splits + j * tree->words;
      size_t w = 0;
      while (w < tree->words && !(bits[w] & ~other[w])) ++w;
      if (w == tree->words) {
        edges[i].parent = j;
        smallest = edges[j].tips;
      }
    }
    size_t p = edges[i].parent;
    if (!edges[i].inside.tips) edges[i].inside.tips = 1;
    if (p != SIZE_MAX) {
      edges[i].sibling = edges[p].child;
      edges[p].child = i;
      include_neighbour (&edges[p].inside, &edges[i].inside, tree->edge_lengths[i]);
    }
  }
  /* With the reference tip at the top, the component beyond the top edge is one tip at distance zero. */
  for (size_t i = tree->count; i-- > 0;) {
    size_t p = edges[i].parent;
    if (p == SIZE_MAX) edges[i].outside.tips = 1;
    else {
      include_neighbour (&edges[i].outside, &edges[p].outside, tree->edge_lengths[p]);
      for (size_t j = edges[p].child; j != SIZE_MAX; j = edges[j].sibling)
        if (i != j) include_neighbour (&edges[i].outside, &edges[j].inside, tree->edge_lengths[j]);
    }
  }
  size_t used = 0;
  for (size_t i = 0; i < tree->count; ++i)
    if (tree->nontrivial[i]) {
      out[used].sides[0] = h_subtree_value (&edges[i].inside, method);
      out[used++].sides[1] = h_subtree_value (&edges[i].outside, method);
    }
  free (edges);
  return CRPX_OK;
}

static crpx_status
prepare_h_edges (const crpx_tree_comparison *tree, bool need_sides, crpx_h_subtree_weight method, h_distance_edge **out,
                 size_t *count)
{
  *count = 0;
  for (size_t i = 0; i < tree->count; ++i) *count += tree->nontrivial[i];
  if (*count > SIZE_MAX / sizeof (h_distance_edge)) return CRPX_ERROR_OVERFLOW;
  *out = *count ? calloc (*count, sizeof (**out)) : NULL;
  if (*count && !*out) return CRPX_ERROR_ALLOCATION;
  size_t used = 0;
  for (size_t i = 0; i < tree->count; ++i)
    if (tree->nontrivial[i]) {
      h_distance_edge *edge = *out + used++;
      edge->bits = tree->splits + i * tree->words;
      edge->edge = tree->edge_lengths[i];
    }
  crpx_status status = need_sides && *count ? h_edge_neighbourhoods (tree, method, *out) : CRPX_OK;
  if (!status && need_sides) for (size_t i = 0; i < *count; ++i)
    if (!isfinite ((*out)[i].sides[0]) || !isfinite ((*out)[i].sides[1])) return CRPX_ERROR_OVERFLOW;
  return status;
}

static long double
h_length_penalty (long double multiplier, long double difference)
{ return multiplier ? multiplier * difference * difference : 0; }

static long double
h_edge_cost (const h_distance_edge *a, const h_distance_edge *b, size_t taxa, size_t words, double edge_weight,
             double side_weight)
{
  size_t different = 0;
  for (size_t i = 0; i < words; ++i) {
    uint64_t difference = (a->bits ? a->bits[i] : 0) ^ (b->bits ? b->bits[i] : 0);
    different += bit_count (&difference, 1);
  }
  long double aligned = different, reversed = taxa - different;
  for (size_t i = 0; i < 2; ++i) {
    aligned += h_length_penalty (side_weight, a->sides[i] - b->sides[i]);
    reversed += h_length_penalty (side_weight, a->sides[i] - b->sides[1 - i]);
  }
  return fminl (aligned, reversed) + h_length_penalty (edge_weight, a->edge - b->edge);
}

crpx_status
crpx_tree_comparison_split_matching_h_distance (const crpx_tree_comparison *a, const crpx_tree_comparison *b,
                                                double edge_weight, crpx_h_subtree_weight method, double side_weight,
                                                double *distance, double *upper_bound)
{
  if (!a || !b || !distance || a->taxa != b->taxa || a->rooted || b->rooted || !isfinite (edge_weight) ||
      edge_weight < 0 || !isfinite (side_weight) || side_weight < 0 || distance == upper_bound ||
      method < CRPX_H_SUBTREE_TOTAL_LENGTH || method > CRPX_H_LONGEST_ADJACENT_BRANCH)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if ((edge_weight || side_weight) && (!a->lengths || !b->lengths)) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  h_distance_edge *left = NULL, *right = NULL, empty = {0};
  size_t rows = 0, cols = 0, *assignment = NULL;
  double *costs = NULL, value = 0, bound = 0;
  crpx_status status = prepare_h_edges (a, side_weight > 0, method, &left, &rows);
  if (!status) status = prepare_h_edges (b, side_weight > 0, method, &right, &cols);
  if (status) goto done;
  size_t n = rows > cols ? rows : cols;
  if (n) {
    long double feasible = 0;
    for (size_t i = 0; i < n; ++i)
      feasible += h_edge_cost (i < rows ? left + i : &empty, i < cols ? right + i : &empty,
                               a->taxa, a->words, edge_weight, side_weight);
    if (isnan (feasible)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    /* Costs above a feasible total cannot improve the optimum. */
    if (feasible > 0) {
      if (n > SIZE_MAX / n / sizeof (*costs)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      costs = malloc (n * n * sizeof (*costs));
      assignment = malloc (n * sizeof (*assignment));
      if (!costs || !assignment) {
        status = CRPX_ERROR_ALLOCATION;
        goto done;
      }
      for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
          costs[i * n + j] = (double)fminl (feasible, h_edge_cost (i < rows ? left + i : &empty,
                                                  j < cols ? right + j : &empty, a->taxa,
                                                  a->words, edge_weight, side_weight));
          if (!isfinite (costs[i * n + j])) {
            status = CRPX_ERROR_OVERFLOW;
            goto done;
          }
        }
      status = crpx_assignment_solve_jv (costs, n, n, assignment, &value);
      if (status) goto done;
      if (!isfinite (value)) {
        status = CRPX_ERROR_OVERFLOW;
        goto done;
      }
    }
    if (upper_bound) {
      /* Either orientation costs at most the maximum length penalties. One has <= floor(taxa/2) mismatches. */
      long double edge_max = 0, side_max = 0;
      for (size_t tree = 0; tree < 2; ++tree) {
        const h_distance_edge *edges = tree ? right : left;
        for (size_t i = 0; i < (tree ? cols : rows); ++i) {
          edge_max = fmaxl (edge_max, edges[i].edge);
          side_max = fmaxl (side_max, fmaxl (edges[i].sides[0], edges[i].sides[1]));
        }
      }
      bound = (double)(n * ((long double)(a->taxa / 2) + h_length_penalty (edge_weight, edge_max) +
                            2 * h_length_penalty (side_weight, side_max)));
      if (!isfinite (bound))
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                                 "The H-distance is finite but its upper bound exceeds double precision and is reported as infinity");
    }
  }
  *distance = value;
  if (upper_bound) *upper_bound = bound;
done:
  free (assignment);
  free (costs);
  free (right);
  free (left);
  return CRPX_REPORT_STATUS (status);
}

/* Each shared path is bounded by the longest observed path. There are choose(n-1,2)
   pair coordinates per reference tip in the unrooted RMS, and choose(n,2) in rooted KC. */
static void
cophenetic_coordinate_maxima (const crpx_tree_comparison *tree, long double *depth, long double *length,
                              long double *pendant)
{
  const uint32_t *counts = tree->rooted ? tree->mrca_depth : tree->path_depth;
  const double *lengths = tree->rooted ? tree->mrca_length : tree->path_length;
  for (size_t i = 0; i < crpx_private_path_pair_index (tree->taxa, 0); ++i) {
    if (counts[i] > *depth) *depth = counts[i];
    if (lengths[i] > *length) *length = lengths[i];
  }
  if (tree->rooted)
    for (size_t i = 0; i < tree->taxa; ++i)
      if (tree->pendants[i] > *pendant) *pendant = tree->pendants[i];
}

crpx_status
crpx_tree_comparison_cophenetic_endpoints (const crpx_tree_comparison *a, const crpx_tree_comparison *b,
                                           crpx_cophenetic_endpoints *distances, crpx_cophenetic_endpoints *bounds)
{
  if (!distances || distances == bounds) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_cophenetic_endpoints result, scale;
  crpx_status status = cophenetic (a, b, false, &result.topology);
  if (!status) status = cophenetic (a, b, true, &result.length);
  if (status) return status;
  if (bounds) {
    long double depth = 0, length = 0, pendant = 0, n = a->taxa;
    cophenetic_coordinate_maxima (a, &depth, &length, &pendant);
    cophenetic_coordinate_maxima (b, &depth, &length, &pendant);
    long double pairs = a->rooted ? n * (n - 1) / 2 : (n - 1) * (n - 2) / 2;
    scale.topology = (double)(sqrtl (pairs) * depth);
    scale.length = (double)hypotl (sqrtl (pairs) * length, sqrtl (n) * pendant);
    if (!isfinite (scale.topology) || !isfinite (scale.length)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    *bounds = scale;
  }
  *distances = result;
  return CRPX_OK;
}

/* Number vertices in preorder. Ancestry then becomes one interval test per row entry. */
typedef struct {
  crpx_node_id parent, last;
  double edge, height;
} coordinate_node;
struct crpx_cophenetic_index {
  size_t taxa, nodes;
  bool rooted, lengths;
  crpx_node_id *tips;
  coordinate_node *node;
};

void
crpx_cophenetic_index_free (crpx_cophenetic_index *index)
{
  if (!index) return;
  free (index->tips);
  free (index->node);
  free (index);
}

crpx_status
crpx_cophenetic_index_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, bool rooted, bool lengths,
                           crpx_cophenetic_index **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  size_t nodes = crpx_tree_node_count (tree);
  if (!tree || !tips || !taxa || taxa > nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (rooted && !crpx_tree_is_rooted (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_tree_workspace *traversal = NULL;
  crpx_status s = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  if (s == CRPX_OK) s = crpx_tree_workspace_refresh (traversal, tree);
  crpx_cophenetic_index *index = NULL;
  crpx_node_id *position = NULL;
  if (s != CRPX_OK) goto done;
  s = CRPX_ERROR_ALLOCATION;
  index = calloc (1, sizeof (*index));
  if (!index) goto done;
  index->nodes = nodes;
  index->taxa = taxa;
  index->rooted = rooted;
  index->lengths = lengths;
  index->node = calloc (nodes, sizeof (*index->node));
  index->tips = calloc (taxa, sizeof (*index->tips));
  position = calloc (nodes, sizeof (*position));
  if (!index->node || !index->tips || !position) goto done;
  const crpx_node_id *pre = crpx_tree_workspace_preorder (traversal);
  crpx_metric_edges edges = crpx_private_metric_edges (tree, rooted);
  for (size_t i = 1; i < nodes; ++i) {
    crpx_node_id v = pre[i], parent = position[crpx_tree_parent (tree, v)];
    position[v] = i;
    coordinate_node *node = index->node + i;
    node->parent = parent;
    node->last = i;
    node->edge = crpx_private_unit_edge (&edges, v);
    if (lengths) {
      s = crpx_private_metric_length (tree, v, &edges, 1, &node->edge);
      if (s != CRPX_OK) goto done;
    }
    if (rooted) {
      node->height = index->node[parent].height + node->edge;
      if (!isfinite (node->height)) {
        s = CRPX_ERROR_OVERFLOW;
        goto done;
      }
    }
  }
  for (size_t i = nodes - 1; i; --i) {
    coordinate_node *node = index->node + i, *parent = index->node + node->parent;
    if (node->last > parent->last) parent->last = node->last;
  }
  for (size_t i = 0; i < taxa; ++i) {
    crpx_node_id v = tips[i];
    if (v >= nodes || crpx_tree_first_child (tree, v) != CRPX_NODE_NONE || position[v] == CRPX_NODE_NONE) {
      s = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    index->tips[i] = position[v];
    position[v] = CRPX_NODE_NONE;
  }
  *out = index;
  index = NULL;
  s = CRPX_OK;
done:
  crpx_cophenetic_index_free (index);
  crpx_tree_workspace_free (traversal);
  free (position);
  return CRPX_REPORT_STATUS (s);
}

/* On the source path store either MRCA height or distance from source. Each side branch inherits
   the height where it joins the path, or accumulates its own positive distance from that point. */
static void
coordinate_row (const crpx_cophenetic_index *index, size_t i, double *row)
{
  const coordinate_node *node = index->node;
  crpx_node_id tip = index->tips[i];
  if (index->rooted) {
    row[0] = 0;
    for (size_t v = 1; v < index->nodes; ++v)
      row[v] = v <= tip && tip <= node[v].last ? node[v].height : row[node[v].parent];
  } else {
    row[tip] = 0;
    for (crpx_node_id v = tip; v; v = node[v].parent) row[node[v].parent] = row[v] + node[v].edge;
    for (size_t v = 1; v < index->nodes; ++v)
      if (v > tip || tip > node[v].last) row[v] = row[node[v].parent] + node[v].edge;
  }
}

/* Rationalise sqrt(B)-sqrt(B-Q_i) to preserve small contributions. */
static void
path_decreases (long double square, const long double *sum, size_t n, double *removal)
{
  long double norm = sqrtl (square);
  for (size_t i = 0; i < n; ++i) removal[i] = norm ? (double)(sum[i] / (norm + sqrtl (fmaxl (0, square - sum[i])))) : 0;
}

static crpx_status
compare_rows (const crpx_cophenetic_index *a, const crpx_cophenetic_index *b, double *distance, double *removal)
{
  if (!a || !b || !distance || a->taxa != b->taxa || a->rooted != b->rooted || a->lengths != b->lengths)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = a->taxa;
  if (!removal && !a->rooted && n < 3) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  double *x = calloc (a->nodes, sizeof (*x)), *y = calloc (b->nodes, sizeof (*y));
  long double *sum = calloc (n, sizeof (*sum));
  crpx_status s = CRPX_ERROR_ALLOCATION;
  if (!x || !y || !sum) goto done;
  long double square = 0, rows = 0;
  for (size_t i = 0; i < n; ++i) {
    if (a->rooted && a->lengths) {
      long double delta = (long double)a->node[a->tips[i]].edge - b->node[b->tips[i]].edge;
      square += delta * delta;
    }
    if (!i) continue;
    coordinate_row (a, i, x);
    coordinate_row (b, i, y);
    for (size_t j = 0; j < i; ++j) {
      long double delta = (long double)x[a->tips[j]] - y[b->tips[j]];
      square += delta * delta;
      if (!a->rooted) {
        long double term = removal ? delta * delta : delta;
        sum[i] += term;
        sum[j] += term;
      }
    }
  }
  if (removal || a->rooted) s = finish_norm (square, distance);
  else {
    for (size_t i = 0; i < n; ++i) rows += sum[i] * sum[i];
    s = reference_norm (n, square, rows, distance);
  }
  if (s == CRPX_OK && removal) path_decreases (square, sum, n, removal);
done:
  free (x);
  free (y);
  free (sum);
  return CRPX_REPORT_STATUS (s);
}

crpx_status
crpx_cophenetic_distance (const crpx_cophenetic_index *a, const crpx_cophenetic_index *b, double *distance)
{ return compare_rows (a, b, distance, NULL); }

crpx_status
crpx_cophenetic_path_removal_scores (const crpx_cophenetic_index *a, const crpx_cophenetic_index *b, double *scores,
                                     size_t capacity, double *distance)
{
  if (!a || a->rooted || !scores) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < a->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  return compare_rows (a, b, distance, scores);
}

static crpx_status
cophenetic_pair (const crpx_tree *a, const crpx_tree *b, bool lengths, double *distance)
{
  if (!a || !b || !distance || crpx_tree_is_rooted (a) != crpx_tree_is_rooted (b))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_cophenetic_index *x = NULL, *y = NULL;
  crpx_tip_correspondence *map = NULL;
  crpx_status status = crpx_tip_correspondence_new (a, b, &map);
  if (status == CRPX_OK)
    status = crpx_cophenetic_index_new (a, map->first, map->taxa, crpx_tree_is_rooted (a), lengths, &x);
  if (status == CRPX_OK)
    status = crpx_cophenetic_index_new (b, map->second, map->taxa, crpx_tree_is_rooted (b), lengths, &y);
  if (status == CRPX_OK) status = crpx_cophenetic_distance (x, y, distance);
  crpx_tip_correspondence_free (map);
  crpx_cophenetic_index_free (x);
  crpx_cophenetic_index_free (y);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_cophenetic_topology_distance (const crpx_tree *a, const crpx_tree *b, double *distance)
{ return cophenetic_pair (a, b, false, distance); }

crpx_status
crpx_tree_cophenetic_length_distance (const crpx_tree *a, const crpx_tree *b, double *distance)
{ return cophenetic_pair (a, b, true, distance); }

crpx_status
crpx_tree_comparison_path_difference (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                      bool weighted, double *distance)
{
  if (!first || !second || !distance || first->taxa != second->taxa || first->rooted != second->rooted ||
      (weighted && (!first->lengths || !second->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t pairs = crpx_private_path_pair_index (first->taxa, 0);
  return finish_norm (weighted ? length_squares (first->path_length, second->path_length, pairs)
                               : depth_squares (first, second, false),
                      distance);
}

crpx_status
crpx_tree_comparison_path_removal_scores (const crpx_tree_comparison *a, const crpx_tree_comparison *b, bool weighted,
                                          double *scores, size_t capacity, double *distance)
{
  if (!a || !b || !distance || !scores || a->taxa != b->taxa || a->rooted != b->rooted ||
      (weighted && (!a->lengths || !b->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < a->taxa) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  long double *sum = calloc (a->taxa, sizeof (*sum));
  if (!sum) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  long double square = 0;
  size_t p = 0;
  for (size_t i = 0; i < a->taxa; ++i)
    for (size_t j = 0; j < i; ++j, ++p) {
      long double delta = weighted ? (long double)a->path_length[p] - b->path_length[p]
                                   : (long double)a->path_depth[p] - b->path_depth[p];
      long double term = delta * delta;
      square += term;
      sum[i] += term;
      sum[j] += term;
    }
  crpx_status status = finish_norm (square, distance);
  if (status == CRPX_OK) path_decreases (square, sum, a->taxa, scores);
  free (sum);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_compute_weighted_split_distances (const crpx_tree *first, const crpx_tree *second, bool rooted,
                                            crpx_tree_distance_result *result)
{
  crpx_tree_comparison *left = NULL, *right = NULL;
  crpx_status status = prepare_pair (first, second, rooted, true, &left, &right);
  if (status == CRPX_OK) status = crpx_tree_comparison_compute_split_distances (left, right, result);
  crpx_tree_comparison_free (left);
  crpx_tree_comparison_free (right);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_kendall_colijn_distance (const crpx_tree *first, const crpx_tree *second, double lambda, double *distance)
{
  crpx_tree_comparison *left = NULL, *right = NULL;
  crpx_status status = prepare_pair (first, second, true, lambda != 0, &left, &right);
  if (status == CRPX_OK) status = crpx_tree_comparison_kendall_colijn (left, right, lambda, distance);
  crpx_tree_comparison_free (left);
  crpx_tree_comparison_free (right);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_path_difference (const crpx_tree *first, const crpx_tree *second, bool weighted, double *distance)
{
  crpx_tree_comparison *left = NULL, *right = NULL;
  crpx_status status = prepare_pair (first, second, false, weighted, &left, &right);
  if (status == CRPX_OK) status = crpx_tree_comparison_path_difference (left, right, weighted, distance);
  crpx_tree_comparison_free (left);
  crpx_tree_comparison_free (right);
  return CRPX_REPORT_STATUS (status);
}
static crpx_status
prepare_pair (const crpx_tree *first, const crpx_tree *second, bool rooted, bool lengths, crpx_tree_comparison **left,
              crpx_tree_comparison **right)
{
  crpx_tip_correspondence *correspondence = NULL;
  crpx_status status = crpx_tip_correspondence_new (first, second, &correspondence);
  if (status == CRPX_OK)
    status = crpx_tree_comparison_new (first, correspondence->first, correspondence->taxa, rooted, lengths, left);
  if (status == CRPX_OK)
    status = crpx_tree_comparison_new (second, correspondence->second, correspondence->taxa, rooted, lengths, right);
  crpx_tip_correspondence_free (correspondence);
  return CRPX_REPORT_STATUS (status);
}

static int
compare_record (const void *first, const void *second)
{
  const split_record *left = first, *right = second;
  return memcmp (left->bits, right->bits, left->words * sizeof (uint64_t));
}

static size_t
bit_count (const uint64_t *bits, size_t words)
{
  size_t count = 0;
  for (size_t i = 0; i < words; i++)
    for (uint64_t word = bits[i]; word; word &= word - 1) count++;
  return count;
}

typedef struct {
  const crpx_tree_comparison *reference;
  const crpx_tree_comparison *const *trees;
  crpx_tree_distance_result *results;
} comparison_batch;

static crpx_status
compare_prepared (void *data, size_t i, unsigned worker)
{
  (void)worker;
  const comparison_batch *b = data;
  return crpx_tree_comparison_compute_split_distances (b->reference, b->trees[i], b->results + i);
}

crpx_status
crpx_tree_comparison_compute_split_distances_batch (const crpx_tree_comparison *reference,
                                                    const crpx_tree_comparison *const *trees, size_t count,
                                                    crpx_tree_distance_result *results,
                                                    const crpx_execution_options *options, crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!reference || !trees || !results) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*results)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_execution_options plan = crpx_batch_plan (options, crpx_batch_block (1024, reference->taxa));
  comparison_batch batch = {reference, trees, results};
  return crpx_batch_run (count, compare_prepared, &batch, &plan, statuses);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_comparison_distance (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                               crpx_tree_distance_result *result)
{ return crpx_tree_comparison_compute_split_distances (first, second, result); }

crpx_status
crpx_tree_comparison_distance_batch (const crpx_tree_comparison *reference, const crpx_tree_comparison *const *trees,
                                     size_t count, crpx_tree_distance_result *results,
                                     const crpx_execution_options *options, crpx_status *statuses)
{ return crpx_tree_comparison_compute_split_distances_batch (reference, trees, count, results, options, statuses); }

crpx_status
crpx_tree_weighted_distances (const crpx_tree *first, const crpx_tree *second, bool rooted,
                              crpx_tree_distance_result *result)
{ return crpx_tree_compute_weighted_split_distances (first, second, rooted, result); }
