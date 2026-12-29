/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "tree_comparison.h"
#include "execution_internal.h"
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
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = preorder[i], parent = crpx_tree_parent (tree, node);
    if (parent == CRPX_NODE_NONE) continue;
    if (with_lengths) {
      status = crpx_tree_get_branch_length (tree, node, lengths + node);
      if (status != CRPX_OK) goto done;
      if (!isfinite (lengths[node]) || lengths[node] < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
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
  size_t pairs = pair_index (first->taxa, 0);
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
  size_t n = first->taxa, pairs = pair_index (n, 0);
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
      size_t p = pair_index (i, 0);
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
  crpx_node_id first = crpx_tree_first_child (tree, pre[0]);
  crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, first);
  bool bridge = !rooted && second != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE;
  for (size_t i = 1; i < nodes; ++i) {
    crpx_node_id v = pre[i], parent = position[crpx_tree_parent (tree, v)];
    position[v] = i;
    coordinate_node *node = index->node + i;
    node->parent = parent;
    node->last = i;
    node->edge = bridge && !parent ? 0.5 : 1;
    if (lengths) {
      s = crpx_tree_get_branch_length (tree, v, &node->edge);
      if (s != CRPX_OK) goto done;
      if (!isfinite (node->edge) || node->edge < 0) {
        s = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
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
  size_t pairs = pair_index (first->taxa, 0);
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
