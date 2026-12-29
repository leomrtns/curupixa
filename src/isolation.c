/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Isolation trees partition a subsample by uniform random axis cuts. Each leaf is also a cluster label for comparing two observations. */
#include "outliers.h"
#include <math.h>
#include <stdlib.h>

typedef struct {
  size_t column, right;
  /* A leaf (column == SIZE_MAX) needs its path length in place of the cut. */
  union {
    double cut;
    double adjusted_depth;
  };
} isolation_node;

struct crpx_isolation_forest {
  size_t p, trees, *roots;
  double normaliser;
  isolation_node *nodes;
};

typedef struct {
  const double *x, *correction;
  size_t p, limit, used;
  isolation_node *nodes;
  crpx_rng_stream *stream;
} training;

static size_t
draw_index (crpx_rng_stream *stream, size_t count)
{
  uint64_t value;
  crpx_rng_stream_range (stream, count, &value);
  return (size_t)value;
}

static void
swap_id (size_t *x, size_t *y)
{
  size_t tmp = *x;
  *x = *y;
  *y = tmp;
}

/* Reservoir sampling among varying columns avoids empty children on sparse data. No node stores a copy of its observations or feature
   ranges. */
static bool
choose_cut (training *t, const size_t *ids, size_t n, isolation_node *node)
{
  size_t choices = 0;
  double low = 0, high = 0;
  for (size_t j = 0; j < t->p; ++j) {
    double a = t->x[ids[0] * t->p + j], b = a;
    for (size_t i = 1; i < n; ++i) {
      double x = t->x[ids[i] * t->p + j];
      if (x < a) a = x;
      if (x > b) b = x;
    }
    if (a < b && !draw_index (t->stream, ++choices)) { node->column = j; low = a; high = b; }
  }
  if (!choices) return false;
  double u = crpx_rng_stream_double (t->stream);
  /* Left includes equality. A rounded upper endpoint would empty the right. */
  node->cut = low * (1 - u) + high * u;
  if (node->cut >= high) node->cut = nextafter (high, low);
  if (node->cut < low) node->cut = low;
  return true;
}

static void
grow_subtree (training *t, size_t *ids, size_t n, size_t depth)
{
  isolation_node *node = t->nodes + t->used++;
  if (n == 1 || depth == t->limit || !choose_cut (t, ids, n, node)) {
    node->column = SIZE_MAX;
    node->adjusted_depth = depth + t->correction[n];
    return;
  }
  size_t left = 0;
  for (size_t i = 0; i < n; ++i) if (t->x[ids[i] * t->p + node->column] <= node->cut) swap_id (ids + i, ids + left++);
  /* Preorder layout implies that the left child immediately follows this node. Recursion depth is bounded by the number of bits in size_t. */
  grow_subtree (t, ids, left, depth + 1);
  node->right = t->used;
  grow_subtree (t, ids + left, n - left, depth + 1);
}

void
crpx_isolation_forest_free (crpx_isolation_forest *f)
{
  if (f) { free (f->nodes); free (f->roots); free (f); }
}

crpx_status
crpx_isolation_forest_new (const double *x, size_t n, size_t p, size_t sample, size_t trees, crpx_rng_stream *stream,
                           crpx_isolation_forest **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!x || !p || sample < 2 || sample > n || !trees || !crpx_rng_stream_valid (stream))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (double) / p || n > SIZE_MAX / sizeof (size_t) ||
      sample > SIZE_MAX / sizeof (isolation_node) / 2 / trees)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < n * p; ++i) if (!isfinite (x[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_isolation_forest *f = malloc (sizeof (*f));
  if (!f) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  size_t *ids = malloc (n * sizeof (*ids));
  double *correction = malloc ((sample + 1) * sizeof (*correction));
  f->roots = malloc (trees * sizeof (*f->roots));
  f->nodes = malloc (trees * (2 * sample - 1) * sizeof (*f->nodes));
  if (!ids || !correction || !f->roots || !f->nodes) {
    crpx_isolation_forest_free (f);
    free (ids);
    free (correction);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  f->p = p;
  f->trees = trees;
  /* Exact mean external search path c(k) = 2*(H_k-1). */
  correction[1] = 0;
  for (size_t i = 2; i <= sample; ++i) correction[i] = correction[i - 1] + 2.0 / i;
  f->normaliser = correction[sample];
  training t = {.x = x, .p = p, .nodes = f->nodes, .stream = stream, .correction = correction};
  for (size_t i = sample - 1; i; i >>= 1) ++t.limit;
  for (size_t i = 0; i < n; ++i) ids[i] = i;
  for (size_t i = 0; i < trees; ++i) {
    /* A partial shuffle is uniform starting from any previous permutation. */
    for (size_t j = 0; j < sample; ++j) swap_id (ids + j, ids + j + draw_index (stream, n - j));
    f->roots[i] = t.used;
    grow_subtree (&t, ids, sample, 0);
  }
  free (ids);
  free (correction);
  *out = f;
  return CRPX_OK;
}

crpx_status
crpx_isolation_forest_score_query (const crpx_isolation_forest *f, const double *query, size_t *leaf_ids, double *score)
{
  if (!f || !query || !score) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < f->p; ++i) if (!isfinite (query[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double depth_sum = 0;
  for (size_t i = 0; i < f->trees; ++i) {
    size_t node_id = f->roots[i];
    while (f->nodes[node_id].column != SIZE_MAX) {
      const isolation_node *node = f->nodes + node_id;
      node_id = query[node->column] <= node->cut ? node_id + 1 : node->right;
    }
    depth_sum += f->nodes[node_id].adjusted_depth;
    if (leaf_ids) leaf_ids[i] = node_id;
  }
  *score = exp2 (-(depth_sum / f->trees) / f->normaliser);
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_isolation_forest_evaluate (const crpx_isolation_forest *forest, const double *query, size_t *leaf_ids,
                                double *score)
{ return crpx_isolation_forest_score_query (forest, query, leaf_ids, score); }
