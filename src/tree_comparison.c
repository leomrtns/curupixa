/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "tree_comparison.h"
#include "tip_correspondence.h"
#include "tree_paths_internal.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
struct crpx_tree_comparison {
  size_t taxa, tree_tips, words, count;
  bool rooted, lengths;
  uint64_t *splits;
  uint8_t *nontrivial;
  double *edge_lengths, *mrca_depth, *mrca_length, *path_depth, *path_length, *pendants;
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

/* Pack only off-diagonal coordinates: scoring never uses duplicated upper triangles or diagonal MRCA entries. */
static size_t
pair_index (size_t a, size_t b)
{
  if (a < b) { size_t swap = a; a = b; b = swap; }
  return a % 2 ? a * ((a - 1) / 2) + b : (a / 2) * (a - 1) + b;
}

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
  size_t pair = pair_index (a, b);
  index->path_depth[pair] = (double)paths->depth[paths->tips[a]] + paths->depth[paths->tips[b]] -
                            2 * (double)paths->depth[ancestor] - (paths->bridge && ancestor == paths->root);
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
  free (index->path_length);
  free (index->pendants);
  free (index);
}
crpx_status
crpx_tree_comparison_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, bool rooted, bool with_lengths,
                          crpx_tree_comparison **out)
{ /* Prepare coordinates once; none of the comparison functions below allocates memory. */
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
  for (size_t i = 0; i < taxa; i++) {
    if (tips[i] >= nodes || crpx_tree_first_child (tree, tips[i]) != CRPX_NODE_NONE) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    for (size_t j = 0; j < i; j++) if (tips[i] == tips[j]) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  }
  size_t pairs = taxa % 2 ? taxa * ((taxa - 1) / 2) : (taxa / 2) * (taxa - 1);
  index = calloc (1, sizeof (*index));
  if (!index) { status = CRPX_ERROR_ALLOCATION; goto done; }
  index->taxa = taxa;
  index->tree_tips = crpx_tree_leaf_count (tree);
  index->words = words;
  index->rooted = rooted;
  index->lengths = with_lengths;
  index->splits = calloc (nodes * words, sizeof (uint64_t));
  index->edge_lengths = calloc (nodes, sizeof (double));
  index->nontrivial = calloc (nodes, 1);
  if (rooted) index->mrca_depth = calloc (pairs ? pairs : 1, sizeof (double));
  if (rooted && with_lengths) {
    index->mrca_length = calloc (pairs ? pairs : 1, sizeof (double));
    index->pendants = calloc (taxa, sizeof (double));
  }
  index->path_depth = calloc (pairs ? pairs : 1, sizeof (double));
  if (with_lengths) index->path_length = calloc (pairs ? pairs : 1, sizeof (double));
  descendants = calloc (nodes * words, sizeof (uint64_t));
  records = calloc (nodes, sizeof (*records));
  if (rooted && with_lengths) heights = calloc (nodes, sizeof (double));
  lengths = calloc (nodes, sizeof (double));
  if (!index->splits || !index->nontrivial || !index->edge_lengths || !index->path_depth || !descendants || !records ||
      !lengths || (rooted && !index->mrca_depth) || (with_lengths && !index->path_length) ||
      (rooted && with_lengths && (!index->mrca_length || !index->pendants || !heights))) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  const crpx_node_id *preorder = crpx_tree_workspace_preorder (traversal);
  const crpx_node_id *postorder = crpx_tree_workspace_postorder (traversal);
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = preorder[i], parent = crpx_tree_parent (tree, node);
    if (parent == CRPX_NODE_NONE) continue;
    if (with_lengths) {
      status = crpx_tree_branch_length (tree, node, lengths + node);
      if (status != CRPX_OK) goto done;
      if (!isfinite (lengths[node]) || lengths[node] < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    }
    if (heights) {
      heights[node] = heights[parent] + lengths[node];
      if (!isfinite (heights[node])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
  }
  for (size_t i = 0; i < taxa; i++) {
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
crpx_tree_comparison_distance (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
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
crpx_status
crpx_tree_comparison_kendall_colijn (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                     double lambda, double *distance)
{
  if (!first || !second || !distance || !first->rooted || !second->rooted || first->taxa != second->taxa ||
      !isfinite (lambda) || lambda < 0 || lambda > 1 || (lambda && (!first->lengths || !second->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  long double squared = 0;
  for (size_t i = 0; i < first->taxa; i++) {
    double terminal = lambda ? lambda * (first->pendants[i] - second->pendants[i]) : 0;
    squared += (long double)terminal * terminal;
    for (size_t j = 0; j < i; j++) {
      size_t position = pair_index (i, j);
      double difference = (1 - lambda) * (first->mrca_depth[position] - second->mrca_depth[position]) +
                          (lambda ? lambda * (first->mrca_length[position] - second->mrca_length[position]) : 0);
      squared += (long double)difference * difference;
    }
  }
  double value = (double)sqrtl (squared);
  if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *distance = value;
  return CRPX_OK;
}
/* For each reference k use the shared path (d_ik + d_jk - d_ij)/2. Expanding the squared differences over all triples reduces the cross
   terms to squared row sums. The resulting expression is symmetric in all tips and requires no rerooting. */
static crpx_status
cophenetic (const crpx_tree_comparison *first, const crpx_tree_comparison *second, bool lengths, double *distance)
{
  if (!first || !second || !distance || first->taxa != second->taxa || first->rooted != second->rooted ||
      (lengths && (!first->lengths || !second->lengths)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (first->rooted) return crpx_tree_comparison_kendall_colijn (first, second, lengths ? 1 : 0, distance);
  size_t n = first->taxa;
  if (n < 3) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  const double *a = lengths ? first->path_length : first->path_depth;
  const double *b = lengths ? second->path_length : second->path_depth;
  long double squares = 0, row_squares = 0;
  for (size_t i = 0; i < n; ++i) {
    long double row = 0;
    for (size_t j = 0; j < n; ++j) {
      if (i == j) continue;
      size_t p = pair_index (i, j);
      long double delta = (long double)a[p] - b[p];
      row += delta;
      if (i > j) squares += delta * delta;
    }
    row_squares += row * row;
  }
  double value = (double)sqrtl (((3.0L * n - 4) * squares - row_squares) / (4.0L * n));
  if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *distance = value;
  return CRPX_OK;
}

crpx_status
crpx_tree_comparison_cophenetic_topology (const crpx_tree_comparison *a, const crpx_tree_comparison *b,
                                          double *distance)
{ return cophenetic (a, b, false, distance); }

crpx_status
crpx_tree_comparison_cophenetic_length (const crpx_tree_comparison *a, const crpx_tree_comparison *b, double *distance)
{ return cophenetic (a, b, true, distance); }

static crpx_status
cophenetic_pair (const crpx_tree *a, const crpx_tree *b, bool lengths, double *distance)
{
  if (!a || !b || !distance || crpx_tree_is_rooted (a) != crpx_tree_is_rooted (b))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_comparison *x = NULL, *y = NULL;
  crpx_status status = prepare_pair (a, b, crpx_tree_is_rooted (a), lengths, &x, &y);
  if (status == CRPX_OK) status = cophenetic (x, y, lengths, distance);
  crpx_tree_comparison_free (x);
  crpx_tree_comparison_free (y);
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
  long double squared = 0;
  const double *left = weighted ? first->path_length : first->path_depth;
  const double *right = weighted ? second->path_length : second->path_depth;
  for (size_t i = 0; i < first->taxa; i++)
    for (size_t j = 0; j < i; j++) {
      long double difference = (long double)left[pair_index (i, j)] - right[pair_index (i, j)];
      squared += difference * difference;
    }
  double value = (double)sqrtl (squared);
  if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *distance = value;
  return CRPX_OK;
}

crpx_status
crpx_tree_weighted_distances (const crpx_tree *first, const crpx_tree *second, bool rooted,
                              crpx_tree_distance_result *result)
{
  crpx_tree_comparison *left = NULL, *right = NULL;
  crpx_status status = prepare_pair (first, second, rooted, true, &left, &right);
  if (status == CRPX_OK) status = crpx_tree_comparison_distance (left, right, result);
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
