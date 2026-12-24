/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* A link pair is ordered at exactly one ancestor on each side. Once one order is fixed,
   each node of the other tree can therefore choose its child permutation independently. */
#include "tanglegram.h"
#include "lowlevel_algorithms.h"
#include "random_stream.h"
#include "tip_correspondence.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

#define DP_DEGREE 10
typedef crpx_node_id node_id;
struct crpx_tanglegram_tree {
  size_t nodes, leaves, forks, degree;
  bool rooted;
  node_id *offset;
  node_id *children, *pre, *tips, *fork;
};

/* Topology and traversal are immutable. Everything affected by link weights, orientation
   or the set of retained taxa belongs to this worker. */
typedef struct {
  const crpx_tanglegram_tree *tree;
  crpx_tanglegram_tree *owned;
  node_id *children, *order, *best, *target, *stack;
  node_id *rank, *offset, *begin, *end;
  bool *removed;
} layout;

typedef struct {
  double mean;
  node_id child;
} child_mean;
struct crpx_tanglegram_workspace {
  double *sum;
  child_mean *keys;
  layout side[2];
  size_t count, active, evaluations;
  size_t nodes[2], leaves[2], link_capacity, max_degree;
  uint64_t best, pairs;
  crpx_tanglegram_link *links;
  node_id *values, *buffer, *fenwick, *seen;
  crpx_tanglegram_options options;
  bool solved, exact, use_mean;
};

void
crpx_tanglegram_tree_free (crpx_tanglegram_tree *t)
{
  if (!t) return;
  free (t->offset);
  free (t);
}

crpx_status
crpx_tanglegram_tree_new (const crpx_tree *source, crpx_tanglegram_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!source) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate (source);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t n = crpx_tree_node_count (source);
  if (!n) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (n > (SIZE_MAX / sizeof (node_id) - 1) / 5) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tanglegram_tree *t = calloc (1, sizeof (*t));
  if (!t) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  t->nodes = n;
  t->leaves = crpx_tree_leaf_count (source);
  t->rooted = crpx_tree_is_rooted (source);
  /* Store the packed topology and traversal in one allocation. At most leaves-1 nodes fork. */
  t->offset = malloc ((3 * n + 1 + 2 * t->leaves) * sizeof (node_id));
  if (!t->offset) {
    crpx_tanglegram_tree_free (t);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  t->children = t->offset + n + 1;
  t->pre = t->children + n;
  t->tips = t->pre + n;
  t->fork = t->tips + t->leaves;
  size_t used = 0;
  for (size_t i = 0; i < n; ++i) {
    t->offset[i] = used;
    for (node_id c = crpx_tree_first_child (source, (node_id)i); c != CRPX_NODE_NONE;
         c = crpx_tree_next_sibling (source, c))
      t->children[used++] = c;
    if (used - t->offset[i] > t->degree) t->degree = used - t->offset[i];
  }
  t->offset[n] = used;
  /* Climb only completed paths. Reverse preorder later gives children before parents. */
  node_id v = crpx_tree_root (source);
  size_t tips = 0;
  for (size_t i = 0; i < n; ++i) {
    t->pre[i] = v;
    size_t d = t->offset[v + 1] - t->offset[v];
    if (d > 1) t->fork[t->forks++] = v;
    if (d) v = t->children[t->offset[v]];
    else {
      t->tips[tips++] = v;
      if (i + 1 == n) break;
      while (crpx_tree_next_sibling (source, v) == CRPX_NODE_NONE) v = crpx_tree_parent (source, v);
      v = crpx_tree_next_sibling (source, v);
    }
  }
  *out = t;
  return CRPX_OK;
}

void
crpx_tanglegram_workspace_free (crpx_tanglegram_workspace *w)
{
  if (!w) return;
  for (size_t i = 0; i < 2; ++i) {
    layout *s = w->side + i;
    crpx_tanglegram_tree_free (s->owned);
    free (s->children);
    free (s->removed);
  }
  free (w->sum);
  free (w->keys);
  free (w->values);
  free (w->buffer);
  free (w->fenwick);
  free (w->seen);
  free (w->links);
  free (w);
}

static bool
allocate_layout (layout *s, const crpx_tanglegram_tree *t, size_t count)
{
  size_t n = t->nodes;
  s->tree = t;
  /* The link-count bound lets all node and link indices use 32 bits. */
  s->children = malloc ((6 * n + 1 + 2 * t->leaves + count) * sizeof (node_id));
  s->removed = calloc (n, sizeof (bool));
  if (!s->children || !s->removed) return false;
  s->stack = s->children + n;
  s->rank = s->stack + n;
  s->offset = s->rank + n;
  s->begin = s->offset + n + 1;
  s->end = s->begin + n;
  s->order = s->end + n;
  s->best = s->order + t->leaves;
  s->target = s->best + t->leaves;
  return true;
}

/* Index both directions. Removing links leaves empty blocks in place, equivalent to pruning
   the tips and suppressing unary nodes for the crossing objective. */
static void
index_links (crpx_tanglegram_workspace *w)
{
  layout *a = w->side, *b = a + 1;
  for (size_t i = 0; i < 2; ++i) memset (a[i].offset, 0, (a[i].tree->nodes + 1) * sizeof (node_id));
  for (size_t i = 0; i < w->count; ++i) {
    crpx_tanglegram_link l = w->links[i];
    if (a->removed[l.first] || b->removed[l.second]) continue;
    ++a->offset[l.first + 1];
    ++b->offset[l.second + 1];
  }
  for (size_t i = 0; i < 2; ++i) {
    layout *s = a + i;
    const crpx_tanglegram_tree *t = s->tree;
    for (size_t j = 0; j < t->nodes; ++j) {
      s->offset[j + 1] += s->offset[j];
      s->rank[j] = s->offset[j];
    }
    /* Every descendant set has one contiguous slice in the original traversal. */
    size_t cursor = 0;
    for (size_t j = 0; j < t->leaves; ++j) {
      node_id v = t->tips[j];
      s->begin[v] = cursor;
      cursor += s->offset[v + 1] - s->offset[v];
      s->end[v] = cursor;
    }
    for (size_t j = t->nodes; j--;) {
      node_id v = t->pre[j];
      if (t->offset[v] == t->offset[v + 1]) continue;
      s->begin[v] = s->begin[t->children[t->offset[v]]];
      s->end[v] = s->end[t->children[t->offset[v + 1] - 1]];
    }
    w->active = cursor;
  }
  for (size_t i = 0; i < w->count; ++i) {
    crpx_tanglegram_link l = w->links[i];
    if (a->removed[l.first] || b->removed[l.second]) continue;
    a->target[a->rank[l.first]++] = l.second;
    b->target[b->rank[l.second]++] = l.first;
  }
}

static bool
valid_links (const crpx_tanglegram_tree *first, const crpx_tanglegram_tree *second, const crpx_tanglegram_link *links,
             size_t count)
{
  for (size_t i = 0; i < count; ++i) {
    node_id a = links[i].first, b = links[i].second;
    if (a >= first->nodes || b >= second->nodes || first->offset[a] != first->offset[a + 1] ||
        second->offset[b] != second->offset[b + 1])
      return false;
  }
  return true;
}

crpx_status
crpx_tanglegram_workspace_new_prepared (const crpx_tanglegram_tree *first, const crpx_tanglegram_tree *second,
                                        const crpx_tanglegram_link *links, size_t count,
                                        crpx_tanglegram_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!first || !second || (count && !links)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* All link-pair counts and products of degrees then fit uint64_t. */
  if (count > UINT32_MAX || count > SIZE_MAX / sizeof (uint64_t) ||
      first->nodes > (SIZE_MAX / sizeof (node_id) - count - 1) / 8 ||
      second->nodes > (SIZE_MAX / sizeof (node_id) - count - 1) / 8)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (!valid_links (first, second, links, count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tanglegram_workspace *w = calloc (1, sizeof (*w));
  if (!w) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  size_t n = first->leaves > second->leaves ? first->leaves : second->leaves;
  size_t d = first->degree > second->degree ? first->degree : second->degree;
  if (d > SIZE_MAX / sizeof (child_mean)) {
    free (w);
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  w->nodes[0] = first->nodes;
  w->nodes[1] = second->nodes;
  w->leaves[0] = first->leaves;
  w->leaves[1] = second->leaves;
  w->link_capacity = count;
  w->max_degree = d;
  w->sum = malloc ((first->nodes > second->nodes ? first->nodes : second->nodes) * sizeof (double));
  w->keys = malloc ((d ? d : 1) * sizeof (child_mean));
  w->fenwick = malloc ((n + 1) * sizeof (node_id));
  w->seen = malloc (n * sizeof (node_id));
  w->links = count ? malloc (count * sizeof (*links)) : NULL;
  w->values = malloc ((count ? count : 1) * sizeof (node_id));
  w->buffer = malloc ((count ? count : 1) * sizeof (node_id));
  if (!w->sum || !w->keys || !w->fenwick || !w->seen || !w->values || !w->buffer || (count && !w->links) ||
      !allocate_layout (w->side, first, count) || !allocate_layout (w->side + 1, second, count)) {
    crpx_tanglegram_workspace_free (w);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  if (count) memcpy (w->links, links, count * sizeof (*links));
  w->count = count;
  index_links (w);
  *out = w;
  return CRPX_OK;
}

crpx_status
crpx_tanglegram_workspace_bind (crpx_tanglegram_workspace **workspace, const crpx_tanglegram_tree *first,
                                const crpx_tanglegram_tree *second, const crpx_tanglegram_link *links, size_t count)
{
  if (!workspace || !first || !second || (count && !links)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tanglegram_workspace *w = *workspace;
  if (!w || count > w->link_capacity || first->nodes > w->nodes[0] || second->nodes > w->nodes[1] ||
      first->leaves > w->leaves[0] || second->leaves > w->leaves[1] || first->degree > w->max_degree ||
      second->degree > w->max_degree) {
    crpx_tanglegram_workspace *next = NULL;
    crpx_status status = crpx_tanglegram_workspace_new_prepared (first, second, links, count, &next);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    crpx_tanglegram_workspace_free (w);
    *workspace = next;
    return CRPX_OK;
  }
  if (!valid_links (first, second, links, count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < 2; ++i) {
    crpx_tanglegram_tree_free (w->side[i].owned);
    w->side[i].owned = NULL;
    w->side[i].tree = i ? second : first;
  }
  if (count) memcpy (w->links, links, count * sizeof (*links));
  w->count = count;
  w->solved = false;
  index_links (w);
  return CRPX_OK;
}

crpx_status
crpx_tanglegram_workspace_new (const crpx_tree *first, const crpx_tree *second, const crpx_tanglegram_link *links,
                               size_t count, crpx_tanglegram_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_tanglegram_tree *a = NULL, *b = NULL;
  crpx_status status = crpx_tanglegram_tree_new (first, &a);
  if (status == CRPX_OK) status = crpx_tanglegram_tree_new (second, &b);
  if (status == CRPX_OK) status = crpx_tanglegram_workspace_new_prepared (a, b, links, count, out);
  if (status == CRPX_OK) {
    (*out)->side[0].owned = a;
    (*out)->side[1].owned = b;
  } else {
    crpx_tanglegram_tree_free (a);
    crpx_tanglegram_tree_free (b);
  }
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tanglegram_workspace_new_against (const crpx_tree *first, const crpx_tanglegram_tree *reference,
                                       const node_id *mapping, crpx_tanglegram_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!mapping || !reference) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tanglegram_tree *t;
  crpx_status status = crpx_tanglegram_tree_new (first, &t);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  crpx_tanglegram_link *links = malloc (t->leaves * sizeof (*links));
  if (!links) status = CRPX_ERROR_ALLOCATION;
  else {
    for (size_t i = 0; i < t->leaves; ++i) {
      node_id v = t->tips[i];
      links[i] = (crpx_tanglegram_link){v, mapping[v]};
    }
    status = crpx_tanglegram_workspace_new_prepared (t, reference, links, t->leaves, out);
    free (links);
  }
  if (status == CRPX_OK) (*out)->side[0].owned = t;
  else crpx_tanglegram_tree_free (t);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tanglegram_workspace_new_matched (const crpx_tree *first, const crpx_tree *second, crpx_tanglegram_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_tip_correspondence *map;
  crpx_status status = crpx_tip_correspondence_new (first, second, &map);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  crpx_tanglegram_link *links = map->taxa <= SIZE_MAX / sizeof (*links) ? malloc (map->taxa * sizeof (*links)) : NULL;
  if (!links) status = CRPX_ERROR_ALLOCATION;
  else {
    for (size_t i = 0; i < map->taxa; ++i) links[i] = (crpx_tanglegram_link){map->first[i], map->second[i]};
    status = crpx_tanglegram_workspace_new (first, second, links, map->taxa, out);
    free (links);
  }
  crpx_tip_correspondence_free (map);
  return CRPX_REPORT_STATUS (status);
}

/* Preorder traversal with an explicit stack also handles long caterpillars. */
static void
leaf_order (layout *s)
{
  const crpx_tanglegram_tree *t = s->tree;
  size_t pending = 1, used = 0;
  s->stack[0] = t->pre[0];
  while (pending) {
    node_id v = s->stack[--pending];
    size_t start = t->offset[v], end = t->offset[v + 1];
    if (start == end) s->order[used++] = v;
    else
      while (end > start) s->stack[pending++] = s->children[--end];
  }
}

static void
set_ranks (layout *s)
{
  for (size_t i = 0; i < s->tree->leaves; ++i) s->rank[s->order[i]] = i;
}

/* Query before inserting each source group. Inclusive prefixes exclude equal targets.
   A reverse sweep adds incident crossings with later groups, one count at each endpoint. */
static uint64_t
count_order (crpx_tanglegram_workspace *w, layout *a, layout *b, bool reverse, crpx_tanglegram_tip *tips)
{
  size_t n = b->tree->leaves, previous = 0;
  uint64_t crossings = 0, pairs = 0;
  memset (w->fenwick, 0, (n + 1) * sizeof (node_id));
  memset (w->seen, 0, n * sizeof (node_id));
  for (size_t i = 0; i < a->tree->leaves; ++i) {
    size_t at = reverse ? a->tree->leaves - i - 1 : i;
    node_id v = a->order[at];
    uint64_t local = 0, eligible = 0;
    for (size_t j = a->offset[v]; j < a->offset[v + 1]; ++j) {
      size_t r = b->rank[a->target[j]];
      size_t prefix = 0;
      for (size_t k = reverse ? r : r + 1; k; k &= k - 1) prefix += w->fenwick[k];
      local += reverse ? prefix : previous - prefix;
      eligible += previous - w->seen[r];
    }
    if (tips) {
      if (!reverse) tips[at] = (crpx_tanglegram_tip){.tip = v};
      tips[at].crossings += local;
      tips[at].comparable_pairs += eligible;
    }
    crossings += local;
    pairs += eligible;
    for (size_t j = a->offset[v]; j < a->offset[v + 1]; ++j) {
      size_t r = b->rank[a->target[j]];
      ++w->seen[r];
      for (size_t k = r + 1; k <= n; k += k & (~k + 1)) ++w->fenwick[k];
      ++previous;
    }
  }
  w->pairs = pairs;
  return crossings;
}

/* Moving the first leaf past every other leaf adds one crossing for each larger target
   and removes one for each smaller target. Within-group terms cancel in the sum. */
static uint64_t
best_cut (crpx_tanglegram_workspace *w, layout *s, layout *other, uint64_t cost)
{
  size_t n = s->tree->leaves, cut = 0, below = 0;
  for (size_t i = 0; i < other->tree->leaves; ++i) {
    node_id v = other->order[i];
    w->seen[i] = below;
    below += other->offset[v + 1] - other->offset[v];
  }
  uint64_t best = cost;
  for (size_t i = 0; i + 1 < n; ++i) {
    node_id v = s->order[i];
    uint64_t add = 0, subtract = 0;
    for (size_t j = s->offset[v]; j < s->offset[v + 1]; ++j) {
      node_id target = s->target[j];
      size_t smaller = w->seen[other->rank[target]];
      subtract += smaller;
      add += w->active - smaller - (other->offset[target + 1] - other->offset[target]);
    }
    cost = cost + add - subtract;
    if (cost < best) {
      best = cost;
      cut = i + 1;
    }
  }
  if (cut) {
    memcpy (s->stack, s->order, cut * sizeof (node_id));
    memmove (s->order, s->order + cut, (n - cut) * sizeof (node_id));
    memcpy (s->order + n - cut, s->stack, cut * sizeof (node_id));
  }
  return best;
}

/* Count strictly reversed pairs of ranks in two sorted blocks. Equal targets contribute
   to neither orientation. Also merge the blocks when a parent needs their sorted union. */
static uint64_t
compare_blocks (const node_id *a, size_t n, const node_id *b, size_t m, node_id *out, uint64_t *reverse)
{
  size_t i = 0, j = 0;
  uint64_t cost = 0, ties = 0;
  while (i < n && j < m) {
    if (a[i] < b[j]) {
      if (out) out[i + j] = a[i];
      ++i;
    } else if (b[j] < a[i]) {
      cost += n - i;
      if (out) out[i + j] = b[j];
      ++j;
    } else {
      size_t x = i, y = j, rank = a[i];
      while (i < n && a[i] == rank) ++i;
      while (j < m && b[j] == rank) ++j;
      ties += (uint64_t)(i - x) * (j - y);
      cost += (uint64_t)(n - i) * (j - y);
      if (out)
        for (size_t k = x + y; k < i + j; ++k) out[k] = rank;
    }
  }
  if (out) {
    if (i < n) memcpy (out + i + j, a + i, (n - i) * sizeof (node_id));
    if (j < m) memcpy (out + i + j, b + j, (m - j) * sizeof (node_id));
  }
  *reverse = (uint64_t)n * m - ties - cost;
  return cost;
}

/* Append one child to an optimally ordered subset. All interactions with the appended
   block depend only on membership of the preceding subset. */
static uint64_t
order_polytomy (crpx_tanglegram_workspace *w, layout *s, const node_id *child, size_t d, node_id *order)
{
  uint64_t cost[DP_DEGREE][DP_DEGREE], dp[1u << DP_DEGREE];
  unsigned last[1u << DP_DEGREE];
  for (size_t i = 0; i < d; ++i) {
    node_id a = child[i];
    for (size_t j = 0; j < i; ++j) {
      node_id b = child[j];
      cost[i][j] = compare_blocks (w->values + s->begin[a], s->end[a] - s->begin[a], w->values + s->begin[b],
                                   s->end[b] - s->begin[b], NULL, &cost[j][i]);
    }
  }
  unsigned full = (1u << d) - 1;
  dp[0] = 0;
  for (unsigned mask = 1; mask <= full; ++mask) {
    dp[mask] = UINT64_MAX;
    for (unsigned i = 0; i < d; ++i)
      if (mask & (1u << i)) {
        unsigned rest = mask ^ (1u << i);
        uint64_t value = dp[rest];
        for (unsigned j = 0; j < d; ++j)
          if (rest & (1u << j)) value += cost[j][i];
        if (value <= dp[mask]) {
          dp[mask] = value;
          last[mask] = i;
        }
      }
  }
  for (unsigned mask = full; mask; mask ^= 1u << last[mask]) order[--d] = child[last[mask]];
  return dp[full];
}

static int
compare_nodes (const void *a, const void *b)
{
  node_id x = *(const node_id *)a, y = *(const node_id *)b;
  return (x > y) - (x < y);
}

/* Scatter opposite ranks in sorted order directly into the incoming links of each tip.
   The slice boundaries never depend on the tested permutations. */
static uint64_t
optimise_blocks (crpx_tanglegram_workspace *w, layout *s, const layout *other)
{
  const crpx_tanglegram_tree *t = s->tree;
  for (size_t i = 0; i < t->leaves; ++i) {
    node_id v = t->tips[i];
    s->rank[v] = s->begin[v];
  }
  for (size_t i = 0; i < other->tree->leaves; ++i) {
    node_id v = other->order[i];
    for (size_t j = other->offset[v]; j < other->offset[v + 1]; ++j)
      w->values[s->rank[other->target[j]]++] = other->rank[v];
  }
  uint64_t total = 0;
  for (size_t i = t->forks; i--;) {
    node_id v = t->fork[i];
    size_t start = t->offset[v], d = t->offset[v + 1] - start;
    const node_id *child = t->children + start;
    node_id *order = s->children + start;
    size_t lo = s->begin[v], hi = s->end[v];
    if (d == 2) {
      size_t mid = s->end[child[0]];
      uint64_t reverse;
      uint64_t keep =
          compare_blocks (w->values + lo, mid - lo, w->values + mid, hi - mid, i ? w->buffer + lo : NULL, &reverse);
      /* Preserve orientation on ties, matching a strict-improvement rotation. */
      bool flip = reverse < keep || (reverse == keep && order[0] == child[1]);
      order[0] = child[flip];
      order[1] = child[!flip];
      total += flip ? reverse : keep;
      if (i && lo < mid && mid < hi) memcpy (w->values + lo, w->buffer + lo, (hi - lo) * sizeof (node_id));
    } else {
      total += order_polytomy (w, s, child, d, order);
      if (i && hi > lo + 1) qsort (w->values + lo, hi - lo, sizeof (node_id), compare_nodes);
    }
  }
  return total;
}

static int
compare_mean (const void *a, const void *b)
{
  const child_mean *x = a, *y = b;
  if (x->mean != y->mean) return x->mean < y->mean ? -1 : 1;
  return (x->child > y->child) - (x->child < y->child);
}

/* Barycentres provide an inexpensive alternative for wide polytomies. Each link votes,
   so the parent takes a weighted average rather than an average of child averages. */
static void
mean_order (layout *s, const layout *other, double *sum, child_mean *keys)
{
  const crpx_tanglegram_tree *t = s->tree;
  for (size_t i = t->nodes; i--;) {
    node_id v = t->pre[i];
    size_t start = t->offset[v], d = t->offset[v + 1] - start;
    sum[v] = 0;
    if (!d) {
      for (size_t j = s->offset[v]; j < s->offset[v + 1]; ++j) sum[v] += other->rank[s->target[j]];
      continue;
    }
    for (size_t j = 0; j < d; ++j) {
      node_id c = t->children[start + j];
      sum[v] += sum[c];
      size_t count = s->end[c] - s->begin[c];
      keys[j] = (child_mean){count ? sum[c] / count : INFINITY, c};
    }
    if (d == 2) {
      bool flip = keys[1].mean < keys[0].mean;
      s->children[start] = keys[flip].child;
      s->children[start + 1] = keys[!flip].child;
    } else if (d > 2) {
      qsort (keys, d, sizeof (*keys), compare_mean);
      for (size_t j = 0; j < d; ++j) s->children[start + j] = keys[j].child;
    }
  }
}

static bool
available (const crpx_tanglegram_workspace *w)
{
  return w->best && w->evaluations < SIZE_MAX &&
         (!w->options.max_evaluations || w->evaluations < w->options.max_evaluations);
}

static void
record_order (crpx_tanglegram_workspace *w, uint64_t cost)
{
  ++w->evaluations;
  if (cost >= w->best) return;
  w->best = cost;
  for (layout *s = w->side; s != w->side + 2; ++s) memcpy (s->best, s->order, s->tree->leaves * sizeof (node_id));
}

static uint64_t
one_side (crpx_tanglegram_workspace *w, layout *s, layout *other)
{
  set_ranks (other);
  bool mean = w->use_mean || s->tree->degree > DP_DEGREE;
  uint64_t cost = 0;
  if (mean) mean_order (s, other, w->sum, w->keys);
  else cost = optimise_blocks (w, s, other);
  leaf_order (s);
  if (mean) cost = count_order (w, s, other, false, NULL);
  if (!s->tree->rooted) cost = best_cut (w, s, other, cost);
  record_order (w, cost);
  return cost;
}

static void
shuffle_layout (layout *s, crpx_rng_stream *rng)
{
  const crpx_tanglegram_tree *t = s->tree;
  memcpy (s->children, t->children, (t->nodes - 1) * sizeof (node_id));
  for (size_t i = 0; i < t->forks; ++i) {
    node_id v = t->fork[i];
    size_t start = t->offset[v];
    for (size_t n = t->offset[v + 1] - start; n > 1; --n) {
      uint64_t j;
      crpx_rng_stream_range (rng, n, &j);
      node_id saved = s->children[start + n - 1];
      s->children[start + n - 1] = s->children[start + j];
      s->children[start + j] = saved;
    }
  }
  leaf_order (s);
}

/* The first two starts favour opposite sides. Stop after a full round without a
   strict improvement. Tied rotations may still improve the other side. */
static void
alternate (crpx_tanglegram_workspace *w, size_t starts, bool warm)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, w->options.seed, 0);
  for (size_t k = 0; k < starts && available (w); ++k) {
    size_t side = k % 2;
    layout *fixed = &w->side[1 - side];
    if (k >= 2) shuffle_layout (fixed, &rng);
    else if (k || !warm) memcpy (fixed->order, fixed->tree->tips, fixed->tree->leaves * sizeof (node_id));
    uint64_t previous = k || !warm ? UINT64_MAX : w->best;
    while (available (w)) {
      one_side (w, w->side + side, fixed);
      if (!available (w)) break;
      uint64_t other = one_side (w, fixed, w->side + side);
      if (other >= previous) break;
      previous = other;
    }
  }
}

static void
swap_nodes (node_id *a, node_id *b)
{
  node_id tmp = *a;
  *a = *b;
  *b = tmp;
}
/* Enumerate one node's permutations in lexical order. On exhaustion restore its
   smallest permutation, ready for the next assignment of its parent. */
static bool
advance_fork (layout *s, size_t index)
{
  node_id v = s->tree->fork[index];
  size_t lo = s->tree->offset[v], hi = s->tree->offset[v + 1], pivot = hi - 1;
  node_id *p = s->children;
  while (pivot > lo && p[pivot - 1] > p[pivot]) --pivot;
  if (pivot > lo) {
    size_t j = hi - 1;
    while (p[j] < p[pivot - 1]) --j;
    swap_nodes (p + pivot - 1, p + j);
  }
  for (size_t i = pivot, j = hi - 1; i < j; ++i, --j) swap_nodes (p + i, p + j);
  return pivot > lo;
}

static void
first_permutation (layout *s)
{
  const crpx_tanglegram_tree *t = s->tree;
  for (size_t i = 0; i < t->forks; ++i) {
    node_id v = t->fork[i];
    qsort (s->children + t->offset[v], t->offset[v + 1] - t->offset[v], sizeof (node_id), compare_nodes);
  }
  leaf_order (s);
}

static bool
next_permutation (layout *s, size_t *cut, bool cuts)
{
  size_t n = s->tree->leaves;
  if (cuts && !s->tree->rooted && ++*cut < n) {
    node_id first = s->order[0];
    memmove (s->order, s->order + 1, (n - 1) * sizeof (node_id));
    s->order[n - 1] = first;
    return true;
  }
  *cut = 0;
  for (size_t i = s->tree->forks; i--;)
    if (advance_fork (s, i)) {
      leaf_order (s);
      return true;
    }
  return false;
}

/* A partial assignment fixes only the first depth forks in preorder. Tying all ranks
   within unresolved subtrees ignores their crossings, giving a lower bound over all
   completions. A tied group stays contiguous because no descendant can precede its parent. */
static void
prefix_ranks (layout *s, size_t depth)
{
  const crpx_tanglegram_tree *t = s->tree;
  s->stack[t->pre[0]] = 0;
  size_t assigned = 0;
  for (size_t i = 0; i < t->nodes; ++i) {
    node_id v = t->pre[i];
    size_t lo = t->offset[v], hi = t->offset[v + 1];
    if (hi - lo > 1 && assigned++ >= depth && !s->stack[v]) s->stack[v] = v + 1;
    for (size_t j = lo; j < hi; ++j) s->stack[t->children[j]] = s->stack[v];
  }
  for (size_t i = 0; i < t->leaves; ++i) {
    node_id v = s->order[i];
    s->rank[v] = i && s->stack[v] && s->stack[v] == s->stack[s->order[i - 1]] ? s->rank[s->order[i - 1]] : i;
  }
}

static bool
can_solve (const layout *s)
{ return s->tree->rooted && s->tree->degree <= DP_DEGREE; }

/* Enumerate one side only. Complete each leaf of the search tree with one exact sweep.
   A circular order needs a separate cut search, so prefix bounds require a rooted fixed side. */
static bool
bounded_search (crpx_tanglegram_workspace *w, layout *fixed, layout *moving)
{
  first_permutation (fixed);
  if (!fixed->tree->rooted) {
    size_t cut = 0;
    do {
      if (!available (w)) return false;
      one_side (w, moving, fixed);
    } while (next_permutation (fixed, &cut, true));
    return true;
  }
  size_t forks = fixed->tree->forks, depth = forks ? 1 : 0;
  while (available (w)) {
    leaf_order (fixed);
    if (depth == forks) one_side (w, moving, fixed);
    else {
      prefix_ranks (fixed, depth);
      ++w->evaluations;
      if (optimise_blocks (w, moving, fixed) < w->best) {
        ++depth;
        continue;
      }
    }
    while (depth && !advance_fork (fixed, depth - 1)) --depth;
    if (!depth) return true;
  }
  return false;
}

/* Wide polytomies on both sides, or two circular orders: retain a general exact path. */
static bool
enumerate_both (crpx_tanglegram_workspace *w)
{
  layout *a = w->side, *b = a + 1;
  size_t x = 0, y = 0;
  first_permutation (a);
  do {
    set_ranks (a);
    first_permutation (b);
    do {
      if (!available (w)) return false;
      uint64_t cost = count_order (w, b, a, false, NULL);
      if (!b->tree->rooted) cost = best_cut (w, b, a, cost);
      record_order (w, cost);
    } while (next_permutation (b, &y, false));
  } while (next_permutation (a, &x, true));
  return true;
}

/* Logarithms avoid overflowing factorials when selecting the cheaper enumeration. */
static double
log_orders (const crpx_tanglegram_tree *t)
{
  double size = t->rooted ? 0 : log ((double)t->leaves);
  for (size_t i = 0; i < t->forks; ++i) {
    node_id v = t->fork[i];
    size_t d = t->offset[v + 1] - t->offset[v];
    for (size_t j = 2; j <= d; ++j) size += log ((double)j);
  }
  return size;
}

/* Keep independent starts reproducible even after an earlier search changed tied blocks. */
static void
reset_children (crpx_tanglegram_workspace *w)
{
  for (layout *s = w->side; s != w->side + 2; ++s)
    memcpy (s->children, s->tree->children, (s->tree->nodes - 1) * sizeof (node_id));
}

/* Prefer enumeration of the smaller order space when either side admits an exact
   response. With a finite budget skip a search covering a tiny fraction of the space. */
static bool
certify (crpx_tanglegram_workspace *w)
{
  layout *a = w->side, *b = a + 1;
  bool both = !can_solve (a) && !can_solve (b);
  double x = log_orders (a->tree), y = log_orders (b->tree);
  bool first = can_solve (b) && (!can_solve (a) || x <= y);
  double work = both ? x + y : first ? x : y;
  if (w->options.max_evaluations && work > log (8.0 * w->options.max_evaluations)) return false;
  if (both) return enumerate_both (w);
  return first ? bounded_search (w, a, b) : bounded_search (w, b, a);
}

static void
two_sided_search (crpx_tanglegram_workspace *w, bool warm)
{
  bool certify_requested = w->options.method == CRPX_TANGLEGRAM_CERTIFY;
  size_t starts = w->options.starts;
  if (!starts) starts = certify_requested ? 2 : 1;
  w->use_mean = certify_requested || w->options.method == CRPX_TANGLEGRAM_MEAN_RANK;
  alternate (w, starts, warm);
  if (!certify_requested || !available (w)) return;

  /* Refine the best mean-rank layout using actual inversion counts. */
  layout *a = w->side, *b = a + 1;
  w->use_mean = false;
  memcpy (b->order, b->best, b->tree->leaves * sizeof (node_id));
  alternate (w, 1, true);

  /* On rooted binary trees a pass of strict improving swaps is exactly one
     block solve. Keep its independent local optimum as a second candidate. */
  if (available (w) && a->tree->rooted && b->tree->rooted && a->tree->degree == 2 && b->tree->degree == 2 &&
      starts > 1) {
    reset_children (w);
    alternate (w, 1, false);
  }
  if (available (w)) w->exact = certify (w);
}

static void
run_search (crpx_tanglegram_workspace *w, bool warm)
{
  layout *a = w->side, *b = a + 1;
  crpx_tanglegram_method method = w->options.method;
  w->evaluations = 0;
  w->best = UINT64_MAX;
  w->use_mean = false;
  w->exact = false;
  reset_children (w);
  if (!warm)
    for (size_t i = 0; i < 2; ++i) memcpy (a[i].order, a[i].tree->tips, a[i].tree->leaves * sizeof (node_id));
  set_ranks (b);
  record_order (w, count_order (w, a, b, false, NULL));
  if (available (w)) {
    if (method == CRPX_TANGLEGRAM_ORDER_FIRST || method == CRPX_TANGLEGRAM_ORDER_SECOND) {
      size_t side = method == CRPX_TANGLEGRAM_ORDER_SECOND;
      one_side (w, &a[side], &a[1 - side]);
      w->exact = can_solve (a + side);
    } else two_sided_search (w, warm);
  }
  w->exact = w->exact || !w->best;
  w->solved = true;
}

crpx_status
crpx_tanglegram_search (crpx_tanglegram_workspace *w, const crpx_tanglegram_options *options,
                        crpx_tanglegram_result *out)
{
  if (!w || !options || !out || (unsigned)options->method > CRPX_TANGLEGRAM_CERTIFY)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  w->options = *options;
  run_search (w, false);
  layout *a = w->side, *b = a + 1;
  *out =
      (crpx_tanglegram_result){w->best, w->evaluations, w->exact, a->best, b->best, a->tree->leaves, b->tree->leaves};
  return CRPX_OK;
}

crpx_status
crpx_tanglegram_score (crpx_tanglegram_workspace *w, crpx_tanglegram_result *out)
{
  return crpx_tanglegram_optimise (w, 1, out);
}

static bool
two_sided (const crpx_tanglegram_workspace *w)
{
  return w->options.method != CRPX_TANGLEGRAM_ORDER_FIRST && w->options.method != CRPX_TANGLEGRAM_ORDER_SECOND;
}

crpx_status
crpx_tanglegram_optimise (crpx_tanglegram_workspace *w, size_t max_evaluations, crpx_tanglegram_result *out)
{
  crpx_tanglegram_options options = {.max_evaluations = max_evaluations};
  return crpx_tanglegram_search (w, &options, out);
}

/* The following queries operate on the retained layout, even when the last trial
   during optimisation visited another permutation. */
static void
restore_layout (crpx_tanglegram_workspace *w)
{
  for (layout *s = w->side; s != w->side + 2; ++s) {
    memcpy (s->order, s->best, s->tree->leaves * sizeof (node_id));
    set_ranks (s);
  }
}

crpx_status
crpx_tanglegram_crossing_fraction (const crpx_tanglegram_workspace *w, double *fraction, uint64_t *pairs)
{
  if (!w || !w->solved || !fraction || !pairs) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *pairs = w->pairs;
  *fraction = w->pairs ? (double)w->best / w->pairs : 0;
  return CRPX_OK;
}

crpx_status
crpx_tanglegram_weighted_crossings (crpx_tanglegram_workspace *w, crpx_tanglegram_pair_weight weight, void *data,
                                    double *crossing_weight, double *eligible_weight)
{
  if (!w || !w->solved || !weight || !crossing_weight || !eligible_weight || crossing_weight == eligible_weight)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  restore_layout (w);
  long double total = 0, crossed = 0;
  for (size_t i = 0; i < w->count; ++i) {
    crpx_tanglegram_link a = w->links[i];
    for (size_t j = 0; j < i; ++j) {
      crpx_tanglegram_link b = w->links[j];
      if (a.first == b.first || a.second == b.second) continue;
      double value = NAN;
      crpx_status status = weight (a, b, data, &value);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (!isfinite (value) || value < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      total += value;
      if ((w->side[0].rank[a.first] < w->side[0].rank[b.first]) !=
          (w->side[1].rank[a.second] < w->side[1].rank[b.second]))
        crossed += value;
    }
  }
  if (total > DBL_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *crossing_weight = (double)crossed;
  *eligible_weight = (double)total;
  return CRPX_OK;
}

static int
by_crossings (const void *a, const void *b)
{
  const crpx_tanglegram_tip *x = a, *y = b;
  return (x->crossings < y->crossings) - (x->crossings > y->crossings);
}

crpx_status
crpx_tanglegram_tip_scores (crpx_tanglegram_workspace *w, crpx_tanglegram_side side, crpx_tanglegram_tip *tips,
                            size_t capacity)
{
  if (!w || !w->solved || !tips || (unsigned)side > 1) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  layout *a = w->side + side, *b = w->side + (1 - side);
  size_t n = a->tree->leaves;
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  restore_layout (w);
  count_order (w, a, b, false, tips);
  count_order (w, a, b, true, tips);
  qsort (tips, n, sizeof (*tips), by_crossings);
  for (size_t i = 0; i < n; ++i) {
    tips[i].fraction = tips[i].comparable_pairs ? (double)tips[i].crossings / tips[i].comparable_pairs : 0;
    tips[i].rank = i && tips[i - 1].crossings == tips[i].crossings ? tips[i - 1].rank : i + 1;
  }
  /* Scatter back in-place by cycling each row to its original tip position. */
  for (size_t i = 0; i < n; ++i)
    while (a->rank[tips[i].tip] != i) {
      size_t j = a->rank[tips[i].tip];
      crpx_tanglegram_tip tmp = tips[i];
      tips[i] = tips[j];
      tips[j] = tmp;
    }
  return CRPX_OK;
}

/* Test one embedding. Keep masks always refer to the previous crossing solution,
   so taxa remain identifiable when a better subset comes from another embedding. */
static size_t
subset_size (layout *a, layout *b, size_t *scratch, bool *keep, size_t best)
{
  size_t n = a->tree->leaves, m = 0, length;
  size_t *low = scratch, *high = low + n, *indices = high + n;
  set_ranks (b);
  /* Two source tips in this order have no crossing exactly when the maximum
     target rank of the first is at most the minimum target rank of the second. */
  for (size_t i = 0; i < n; ++i) {
    node_id v = a->order[i];
    if (a->offset[v] == a->offset[v + 1]) continue;
    low[m] = SIZE_MAX;
    high[m] = 0;
    for (size_t j = a->offset[v]; j < a->offset[v + 1]; ++j) {
      size_t r = b->rank[a->target[j]];
      if (r < low[m]) low[m] = r;
      if (r > high[m]) high[m] = r;
    }
    a->stack[m++] = v;
  }
  crpx_longest_ordered_intervals (low, high, m, indices, &length, indices + n, indices + 2 * n);
  if (n - m + length > best) {
    for (size_t i = 0; i < n; ++i) {
      node_id v = a->best[i];
      keep[i] = a->offset[v] == a->offset[v + 1];
    }
    for (size_t i = 0; i < length; ++i) keep[a->rank[a->stack[indices[i]]]] = true;
    best = n - m + length;
  }
  return best;
}

crpx_status
crpx_tanglegram_noncrossing_subset (crpx_tanglegram_workspace *w, crpx_tanglegram_side side, size_t limit, bool *keep,
                                    size_t capacity, size_t *retained, bool *exact)
{
  if (!w || !w->solved || !keep || !retained || !exact || (unsigned)side > 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  layout *a = w->side + side, *b = w->side + (1 - side);
  size_t n = a->tree->leaves;
  if (capacity < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (n > SIZE_MAX / sizeof (size_t) / 5) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *scratch = malloc (5 * n * sizeof (size_t));
  if (!scratch) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  restore_layout (w);
  size_t best = subset_size (a, b, scratch, keep, 0);
  /* A certified positive two-sided crossing minimum rules out retaining every tip. */
  size_t upper = n - (w->exact && w->best && two_sided (w));
  size_t used = 1, x = 0, y = 0;
  bool complete = false;
  if (best < upper && limit != 1) {
    first_permutation (a);
    do {
      first_permutation (b);
      do {
        if ((limit && used >= limit) || used == SIZE_MAX) goto done;
        ++used;
        best = subset_size (a, b, scratch, keep, best);
        if (best == upper) goto done;
      } while (next_permutation (b, &y, true));
    } while (next_permutation (a, &x, true));
    complete = true;
  }
done:
  free (scratch);
  *retained = best;
  *exact = complete || best == upper;
  return CRPX_OK;
}

/* Keep the caller's solution intact. Each deletion inherits a feasible pair of orders
   from its parent, so a finite search can never report a negative improvement. */
static crpx_status
deletion_trials (crpx_tanglegram_workspace *w, crpx_tanglegram_side side, bool greedy, size_t limit,
                 crpx_tanglegram_removal *scores, size_t *used)
{
  if (!w || !w->solved || (unsigned)side > 1 || !scores || !used || !two_sided (w))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  layout *s = w->side + side;
  size_t n = s->tree->leaves;
  if (!greedy && limit < n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  size_t total = w->side[0].tree->leaves + w->side[1].tree->leaves;
  if (total > SIZE_MAX / sizeof (node_id) / 3) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  node_id *scratch = malloc (3 * total * sizeof (node_id));
  if (!scratch) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_tanglegram_workspace saved = *w;
  node_id *current = scratch, *winner = scratch + total;
  size_t offset[2] = {0, w->side[0].tree->leaves};
  for (size_t j = 0; j < 2; ++j) {
    layout *p = w->side + j;
    memcpy (current + offset[j], p->best, p->tree->leaves * sizeof (node_id));
    p->best = scratch + 2 * total + offset[j];
  }
  uint64_t base = w->best;
  uint64_t base_pairs = w->pairs;
  bool certified = w->exact;
  *used = 0;
  while (*used < limit) {
    crpx_tanglegram_removal best = {0};
    bool winner_exact = false;
    uint64_t winner_pairs = 0;
    for (size_t i = 0; i < n; ++i) {
      node_id v = saved.side[side].best[i];
      if (s->removed[v]) continue;
      /* Deleting an unlinked tip changes no constraints. Never attribute a
         further local improvement from a fresh start to that tip. */
      if (s->begin[v] == s->end[v] || !base) {
        if (!greedy)
          scores[(*used)++] =
              (crpx_tanglegram_removal){v, base, 0, base_pairs ? (double)base / base_pairs : 0, certified};
        continue;
      }
      s->removed[v] = true;
      index_links (w);
      for (size_t j = 0; j < 2; ++j)
        memcpy (w->side[j].order, current + offset[j], w->side[j].tree->leaves * sizeof (node_id));
      run_search (w, true);
      s->removed[v] = false;
      crpx_tanglegram_removal row = {v, w->best, base - w->best, w->pairs ? (double)w->best / w->pairs : 0,
                                     certified && w->exact};
      if (!greedy) scores[(*used)++] = row;
      else if (row.improvement > best.improvement) {
        best = row;
        winner_exact = w->exact;
        winner_pairs = w->pairs;
        for (size_t j = 0; j < 2; ++j)
          memcpy (winner + offset[j], w->side[j].best, w->side[j].tree->leaves * sizeof (node_id));
      }
    }
    if (!greedy || !best.improvement) break;
    scores[(*used)++] = best;
    s->removed[best.tip] = true;
    node_id *tmp = current;
    current = winner;
    winner = tmp;
    base = best.crossings;
    base_pairs = winner_pairs;
    index_links (w);
    certified = winner_exact;
    if (!base) break;
  }
  memset (s->removed, 0, s->tree->nodes * sizeof (bool));
  *w = saved;
  index_links (w);
  free (scratch);
  return CRPX_OK;
}

crpx_status
crpx_tanglegram_removal_scores (crpx_tanglegram_workspace *w, crpx_tanglegram_side side,
                                crpx_tanglegram_removal *scores, size_t capacity)
{
  size_t used;
  return deletion_trials (w, side, false, capacity, scores, &used);
}

crpx_status
crpx_tanglegram_prune (crpx_tanglegram_workspace *w, crpx_tanglegram_side side, size_t limit,
                       crpx_tanglegram_removal *steps, size_t *used)
{ return deletion_trials (w, side, true, limit, steps, used); }
