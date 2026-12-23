/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Prepare shared 64-bit split signatures once, then project them without reparsing trees. All mutable state belongs to this call. */
#include "tree_representatives.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  const uint64_t *words;
  size_t size;
} mask_view;
typedef struct {
  const crpx_tree *tree;
  size_t nodes;
  uint64_t *descendants, *scratch;
  mask_view *splits;
  size_t split_count;
  crpx_node_id *tips;
  size_t *depth;
} rep_sample;
typedef struct {
  size_t taxa, words, samples;
  bool rooted, preserve_observed;
  const char **names;
  double *weights;
  rep_sample *sample;
  uint64_t *keep;
  size_t *group_slots, group_capacity;
} rep_input;

static int
compare_names (const void *first, const void *second)
{
  return strcmp (*(const char *const *)first, *(const char *const *)second);
}
static int
compare_masks (const void *first, const void *second)
{
  const mask_view *a = first, *b = second;
  for (size_t w = a->size; w; --w) {
    if (a->words[w - 1] < b->words[w - 1]) return -1;
    if (a->words[w - 1] > b->words[w - 1]) return 1;
  }
  return 0;
}
static size_t
bit_count (uint64_t word)
{
  size_t count = 0;
  while (word) { word &= word - 1; ++count; }
  return count;
}
static void
input_free (rep_input *input)
{
  if (!input) return;
  for (size_t i = 0; input->sample && i < input->samples; ++i) {
    free (input->sample[i].descendants);
    free (input->sample[i].scratch);
    free (input->sample[i].splits);
    free (input->sample[i].tips);
    free (input->sample[i].depth);
  }
  free (input->sample);
  free (input->names);
  free (input->weights);
  free (input->keep);
  free (input->group_slots);
  memset (input, 0, sizeof (*input));
}

/* Canonicalisation clears the first retained taxon on every unrooted split. This orientation is independent of storage roots. */
static void
project_sample (rep_input *input, size_t sample, size_t retained)
{
  rep_sample *s = input->sample + sample;
  s->split_count = 0;
  if (retained < 2) return;
  size_t anchor = 0;
  while (anchor < input->taxa && !(input->keep[anchor / 64] & (UINT64_C (1) << (anchor % 64)))) ++anchor;
  for (size_t node = 0; node < s->nodes; ++node) {
    uint64_t *mask = s->scratch + s->split_count * input->words;
    bool complement =
        !input->rooted && (s->descendants[node * input->words + anchor / 64] & (UINT64_C (1) << (anchor % 64)));
    size_t count = 0;
    for (size_t w = 0; w < input->words; ++w) {
      mask[w] = input->keep[w] &
                (complement ? ~s->descendants[node * input->words + w] : s->descendants[node * input->words + w]);
      count += bit_count (mask[w]);
    }
    if (count < 2 || count == retained || (!input->rooted && retained - count < 2)) continue;
    s->splits[s->split_count++] = (mask_view){mask, input->words};
  }
  qsort (s->splits, s->split_count, sizeof (*s->splits), compare_masks);
  size_t unique = 0;
  for (size_t i = 0; i < s->split_count; ++i)
    if (!unique || compare_masks (s->splits + i, s->splits + unique - 1)) s->splits[unique++] = s->splits[i];
  s->split_count = unique;
}
static bool
same_projection (const rep_sample *a, const rep_sample *b)
{
  if (a->split_count != b->split_count) return false;
  for (size_t i = 0; i < a->split_count; ++i) if (compare_masks (a->splits + i, b->splits + i)) return false;
  return true;
}
static size_t
projection_distance (const rep_sample *a, const rep_sample *b)
{
  size_t i = 0, j = 0, distance = 0;
  while (i < a->split_count && j < b->split_count) {
    int comparison = compare_masks (a->splits + i, b->splits + j);
    if (comparison < 0) {
      ++i;
      ++distance;
    } else if (comparison > 0) {
      ++j;
      ++distance;
    } else {
      ++i;
      ++j;
    }
  }
  return distance + a->split_count - i + b->split_count - j;
}

static crpx_status
input_new (const crpx_tree_space *space, const double *likelihoods, rep_input *input)
{
  memset (input, 0, sizeof (*input));
  if (!space || !(input->samples = crpx_tree_space_size (space)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  input->rooted = crpx_tree_space_is_rooted (space);
  const crpx_tree *first = crpx_tree_space_get (space, 0);
  input->taxa = crpx_tree_leaf_count (first);
  if (!input->taxa || input->taxa > SIZE_MAX - 63) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  input->words = (input->taxa + 63) / 64;
  input->sample = calloc (input->samples, sizeof (*input->sample));
  input->names = calloc (input->taxa, sizeof (*input->names));
  input->weights = calloc (input->samples, sizeof (*input->weights));
  input->keep = calloc (input->words, sizeof (*input->keep));
  input->group_capacity = 2;
  while (input->group_capacity / 2 < input->samples) {
    if (input->group_capacity > SIZE_MAX / 2 / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    input->group_capacity *= 2;
  }
  input->group_slots = calloc (input->group_capacity, sizeof (*input->group_slots));
  if (!input->group_slots || !input->sample || !input->names || !input->weights || !input->keep)
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  size_t named = 0;
  for (size_t node = 0; node < crpx_tree_node_count (first); ++node)
    if (crpx_tree_first_child (first, (crpx_node_id)node) == CRPX_NODE_NONE)
      input->names[named++] = crpx_tree_label (first, (crpx_node_id)node);
  for (size_t i = 0; i < named; ++i)
    if (!input->names[i] || !*input->names[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  qsort (input->names, input->taxa, sizeof (*input->names), compare_names);
  for (size_t i = 1; i < input->taxa; ++i)
    if (!strcmp (input->names[i - 1], input->names[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double likelihood_scale = 1;
  if (likelihoods) {
    likelihood_scale = 0;
    for (size_t i = 0; i < input->samples; ++i) {
      if (!isfinite (likelihoods[i]) || likelihoods[i] < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
      if (likelihoods[i] > likelihood_scale) likelihood_scale = likelihoods[i];
    }
    if (!likelihood_scale) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  long double total = 0;
  crpx_status status = CRPX_OK;
  crpx_tree_workspace *traversal = NULL;
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  for (size_t i = 0; status == CRPX_OK && i < input->samples; ++i) {
    rep_sample *s = input->sample + i;
    s->tree = crpx_tree_space_get (space, i);
    if (crpx_tree_is_rooted (s->tree) != input->rooted || crpx_tree_leaf_count (s->tree) != input->taxa) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      break;
    }
    status = crpx_tree_validate_policy (s->tree, CRPX_TREE_REQUIRE_NAMED_TIPS | CRPX_TREE_REQUIRE_UNIQUE_TIPS);
    if (status != CRPX_OK) break;
    s->nodes = crpx_tree_node_count (s->tree);
    if (s->nodes > SIZE_MAX / input->words / sizeof (uint64_t)) { status = CRPX_ERROR_OVERFLOW; break; }
    s->descendants = calloc (s->nodes * input->words, sizeof (uint64_t));
    s->scratch = calloc (s->nodes * input->words, sizeof (uint64_t));
    s->splits = calloc (s->nodes, sizeof (*s->splits));
    s->tips = malloc (input->taxa * sizeof (*s->tips));
    s->depth = calloc (s->nodes, sizeof (*s->depth));
    if (!s->descendants || !s->scratch || !s->splits || !s->tips || !s->depth) {
      status = CRPX_ERROR_ALLOCATION;
      break;
    }
    for (size_t node = 0; node < s->nodes; ++node)
      if (crpx_tree_first_child (s->tree, (crpx_node_id)node) == CRPX_NODE_NONE) {
        const char *label = crpx_tree_label (s->tree, (crpx_node_id)node);
        const char **found = bsearch (&label, input->names, input->taxa, sizeof (*input->names), compare_names);
        if (!found) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
        size_t taxon = (size_t)(found - input->names);
        s->tips[taxon] = (crpx_node_id)node;
        s->descendants[node * input->words + taxon / 64] = UINT64_C (1) << (taxon % 64);
      }
    if (status != CRPX_OK) break;
    status = crpx_tree_workspace_refresh (traversal, s->tree);
    if (status != CRPX_OK) break;
    const crpx_node_id *preorder = crpx_tree_workspace_preorder (traversal);
    for (size_t n = 0; n < s->nodes; ++n) {
      crpx_node_id node = preorder[n], parent = crpx_tree_parent (s->tree, node);
      s->depth[node] = parent == CRPX_NODE_NONE ? 0 : s->depth[parent] + 1;
    }
    const crpx_node_id *postorder = crpx_tree_workspace_postorder (traversal);
    for (size_t n = 0; n < s->nodes; ++n) {
      crpx_node_id node = postorder[n], parent = crpx_tree_parent (s->tree, node);
      if (parent != CRPX_NODE_NONE)
        for (size_t w = 0; w < input->words; ++w)
          s->descendants[parent * input->words + w] |= s->descendants[node * input->words + w];
    }
    uint64_t multiplicity;
    status = crpx_tree_space_weight (space, i, &multiplicity);
    double factor = likelihoods ? likelihoods[i] : 1;
    if (status != CRPX_OK) break;
    if (!isfinite (factor) || factor < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    long double mass = (long double)multiplicity * ((long double)factor / likelihood_scale);
    if (!isfinite (mass) || mass > DBL_MAX) { status = CRPX_ERROR_OVERFLOW; break; }
    input->weights[i] = (double)mass;
    total += mass;
  }
  crpx_tree_workspace_free (traversal);
  if (status == CRPX_OK && (!(total > 0) || !isfinite (total))) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) {
    for (size_t i = 0; i < input->samples; ++i) input->weights[i] = (double)(input->weights[i] / total);
    for (size_t t = 0; t < input->taxa; ++t) input->keep[t / 64] |= UINT64_C (1) << (t % 64);
    for (size_t i = 0; i < input->samples; ++i) project_sample (input, i, input->taxa);
  }
  return CRPX_REPORT_STATUS (status);
}

void
crpx_tree_representatives_free (crpx_tree_representatives *result)
{
  if (!result) return;
  for (size_t i = 0; i < result->count; ++i) crpx_tree_free (result->trees[i]);
  for (size_t i = 0; result->taxon_labels && i < result->taxa; ++i) free (result->taxon_labels[i]);
  free (result->trees);
  free (result->taxon_labels);
  free (result->retained);
  free (result->scores);
  free (result->masses);
  free (result->source_indices);
  free (result->assignments);
  free (result);
}
static crpx_status
result_new (rep_input *input, crpx_representative_method method, size_t capacity, crpx_tree_representatives **out)
{
  crpx_tree_representatives *r = calloc (1, sizeof (*r));
  if (!r) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  r->method = method;
  r->taxa = input->taxa;
  r->samples = input->samples;
  r->exact = true;
  r->converged = true;
  if (capacity > SIZE_MAX / input->taxa) { free (r); return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW); }
  r->trees = calloc (capacity, sizeof (*r->trees));
  r->scores = calloc (capacity, sizeof (*r->scores));
  r->masses = calloc (capacity, sizeof (*r->masses));
  r->source_indices = calloc (capacity, sizeof (*r->source_indices));
  r->retained = calloc (capacity * input->taxa, 1);
  r->taxon_labels = calloc (input->taxa, sizeof (*r->taxon_labels));
  if (!r->trees || !r->scores || !r->masses || !r->source_indices || !r->retained || !r->taxon_labels) {
    crpx_tree_representatives_free (r);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t t = 0; t < input->taxa; ++t) {
    size_t length = strlen (input->names[t]) + 1;
    r->taxon_labels[t] = malloc (length);
    if (!r->taxon_labels[t]) { crpx_tree_representatives_free (r); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    memcpy (r->taxon_labels[t], input->names[t], length);
  }
  *out = r;
  return CRPX_OK;
}

/* Observed representatives are exact copies. Pruned witnesses contract path lengths, propagating missing annotations. */
static crpx_status
restricted_tree (rep_input *input, size_t sample, crpx_tree **out)
{
  rep_sample *s = input->sample + sample;
  bool all = true;
  for (size_t i = 0; i < input->taxa; i++) if (!(input->keep[i / 64] & (UINT64_C (1) << (i % 64)))) all = false;
  if (all && input->preserve_observed) return crpx_tree_clone (s->tree, out);
  crpx_tree *tree = NULL;
  crpx_tree_workspace *traversal = NULL;
  crpx_node_id *mapped = malloc (s->nodes * sizeof (*mapped));
  unsigned char *present = calloc (s->nodes, 1), *branching = calloc (s->nodes, 1);
  if (!mapped || !present || !branching) {
    free (mapped);
    free (present);
    free (branching);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  crpx_status status = crpx_tree_new (&tree);
  if (status == CRPX_OK) status = crpx_tree_set_rooted (tree, input->rooted);
  if (status == CRPX_OK) status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (traversal, s->tree);
  if (status != CRPX_OK) goto done;
  for (size_t n = 0; n < s->nodes; ++n) {
    mapped[n] = CRPX_NODE_NONE;
    for (size_t w = 0; w < input->words; ++w)
      if (s->descendants[n * input->words + w] & input->keep[w]) { present[n] = 1; break; }
  }
  const crpx_node_id *preorder = crpx_tree_workspace_preorder (traversal);
  for (size_t n = 0; n < s->nodes; ++n) {
    crpx_node_id node = preorder[n];
    if (!present[node]) continue;
    size_t children = 0;
    for (crpx_node_id child = crpx_tree_first_child (s->tree, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (s->tree, child))
      children += present[child];
    branching[node] = children != 1;
    crpx_node_id parent = crpx_tree_parent (s->tree, node);
    while (parent != CRPX_NODE_NONE && !branching[parent]) parent = crpx_tree_parent (s->tree, parent);
    if (!branching[node]) continue;
    status = crpx_tree_add_node (tree, parent == CRPX_NODE_NONE ? CRPX_NODE_NONE : mapped[parent], mapped + node);
    if (status != CRPX_OK) goto done;
    status = crpx_tree_set_label (tree, mapped[node], crpx_tree_label (s->tree, node));
    /* The edge above a retained vertex represents the entire contracted source path. At the new root it is the inherited stem. */
    double length = 0;
    crpx_node_id walk = node;
    while (status == CRPX_OK && walk != parent) {
      double edge;
      status = crpx_tree_branch_length_or (s->tree, walk, NAN, &edge);
      length += edge;
      if (isinf (length)) { status = CRPX_ERROR_OVERFLOW; break; }
      walk = crpx_tree_parent (s->tree, walk);
    }
    if (status == CRPX_OK && !isnan (length)) status = crpx_tree_set_branch_length (tree, mapped[node], length);
    if (status != CRPX_OK) goto done;
  }
done:
  crpx_tree_workspace_free (traversal);
  free (mapped);
  free (present);
  free (branching);
  if (status != CRPX_OK) crpx_tree_free (tree);
  else *out = tree;
  return CRPX_REPORT_STATUS (status);
}
static crpx_status
append_result (rep_input *input, crpx_tree_representatives *r, size_t capacity, size_t source, double score,
               double mass)
{
  if (r->count == capacity) { r->truncated = true; return CRPX_OK; }
  size_t row = r->count;
  crpx_status status = restricted_tree (input, source, r->trees + row);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  r->scores[row] = score;
  r->masses[row] = mass;
  r->source_indices[row] = source;
  for (size_t t = 0; t < input->taxa; ++t)
    r->retained[row * input->taxa + t] = !!(input->keep[t / 64] & (UINT64_C (1) << (t % 64)));
  ++r->count;
  return CRPX_OK;
}
static void
clear_results (crpx_tree_representatives *result)
{
  for (size_t i = 0; i < result->count; ++i) { crpx_tree_free (result->trees[i]); result->trees[i] = NULL; }
  result->count = 0;
  result->truncated = false;
}
static size_t
work_limit (const crpx_representative_options *options)
{
  return options && options->max_evaluations ? options->max_evaluations : 1000000;
}
static size_t
result_limit (const crpx_representative_options *options)
{
  return options && options->max_results ? options->max_results : 1024;
}

/* The table is an index only: exact bit-vector equality resolves collisions. It does not stand in for topological comparison. */
static size_t
projection_hash (const rep_sample *sample)
{
  uint64_t hash = UINT64_C (1469598103934665603) ^ sample->split_count;
  for (size_t i = 0; i < sample->split_count; ++i)
    for (size_t w = 0; w < sample->splits[i].size; ++w) {
      hash ^= sample->splits[i].words[w];
      hash *= UINT64_C (1099511628211);
      hash ^= hash >> 32;
    }
  return (size_t)hash;
}

static void
report_limit (const crpx_tree_representatives *result, const char *function)
{
  if (!result->converged)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, function,
        "Representative search reached its evaluation budget; inspect exact/converged before using the result");
  if (result->truncated)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, function,
        "Representative list is capped or contains bounded dynamic-programming witnesses; inspect truncated and covered_mass");
}

/* Project each full topology and merge identical signatures. No subset evaluation allocates comparison objects. */
static double
modal_mass (rep_input *input, size_t *representative, double *group_masses, size_t *groups)
{
  *groups = 0;
  memset (input->group_slots, 0, input->group_capacity * sizeof (*input->group_slots));
  for (size_t i = 0; i < input->samples; ++i) {
    size_t slot = projection_hash (input->sample + i) & (input->group_capacity - 1);
    while (input->group_slots[slot] &&
           !same_projection (input->sample + i, input->sample + representative[input->group_slots[slot] - 1]))
      slot = (slot + 1) & (input->group_capacity - 1);
    size_t j;
    if (!input->group_slots[slot]) {
      j = (*groups)++;
      representative[j] = i;
      group_masses[j] = 0;
      input->group_slots[slot] = j + 1;
    } else j = input->group_slots[slot] - 1;
    group_masses[j] += input->weights[i];
  }
  double best = 0;
  for (size_t j = 0; j < *groups; ++j) if (group_masses[j] > best) best = group_masses[j];
  return best;
}

/* Enumerate combinations rather than a machine-word subset counter: taxa counts are unrestricted, and the work budget bounds cost. */
static bool
next_combination (size_t *indices, size_t chosen, size_t total)
{
  if (!chosen) return false;
  for (size_t k = chosen; k; --k) {
    size_t j = k - 1;
    if (indices[j] < total - chosen + j) {
      ++indices[j];
      for (size_t t = j + 1; t < chosen; ++t) indices[t] = indices[t - 1] + 1;
      return true;
    }
  }
  return false;
}
static void
select_taxa (rep_input *input, const size_t *indices, size_t retained)
{
  memset (input->keep, 0, input->words * sizeof (*input->keep));
  for (size_t j = 0; j < retained; ++j) input->keep[indices[j] / 64] |= UINT64_C (1) << (indices[j] % 64);
  for (size_t i = 0; i < input->samples; ++i) project_sample (input, i, retained);
}

typedef struct {
  size_t a, b, rank;
} pair_order;
static int
compare_pairs (const void *first, const void *second)
{
  const pair_order *a = first, *b = second;
  if (a->rank != b->rank) return a->rank < b->rank ? -1 : 1;
  if (a->a != b->a) return a->a < b->a ? -1 : 1;
  return (a->b > b->b) - (a->b < b->b);
}
static crpx_node_id
structural_lca (const rep_sample *sample, crpx_node_id a, crpx_node_id b)
{
  /* These LCAs describe storage orientation only; unrooted biology enters through the three-terminal median below. */
  while (sample->depth[a] > sample->depth[b]) a = crpx_tree_parent (sample->tree, a);
  while (sample->depth[b] > sample->depth[a]) b = crpx_tree_parent (sample->tree, b);
  while (a != b) { a = crpx_tree_parent (sample->tree, a); b = crpx_tree_parent (sample->tree, b); }
  return a;
}
static void
component_towards (const rep_input *input, const rep_sample *sample, crpx_node_id vertex, size_t taxon, uint64_t *out)
{
  bool below = !!(sample->descendants[vertex * input->words + taxon / 64] & (UINT64_C (1) << (taxon % 64)));
  crpx_node_id node = sample->tips[taxon];
  if (below)
    while (crpx_tree_parent (sample->tree, node) != vertex) node = crpx_tree_parent (sample->tree, node);
  for (size_t w = 0; w < input->words; ++w) {
    uint64_t full = w + 1 == input->words && input->taxa % 64 ? (UINT64_C (1) << (input->taxa % 64)) - 1 : UINT64_MAX;
    out[w] =
        below ? sample->descendants[node * input->words + w] : full & ~sample->descendants[vertex * input->words + w];
  }
}
static bool
binary_collection (const rep_input *input)
{
  for (size_t i = 0; i < input->samples; ++i)
    for (size_t node = 0; node < input->sample[i].nodes; ++node) {
      size_t children = 0;
      for (crpx_node_id child = crpx_tree_first_child (input->sample[i].tree, (crpx_node_id)node);
           child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (input->sample[i].tree, child))
        ++children;
      size_t maximum = !input->rooted && node == crpx_tree_root (input->sample[i].tree) ? 3 : 2;
      if (children > maximum) return false;
    }
  return true;
}
static size_t
pair_index (size_t a, size_t b, size_t taxa)
{
  return a < b ? a * taxa + b : b * taxa + a;
}

/* Binary rooted MAST(a,b) splits into independently optimal common ax|b and by|a sides. Tied kernels intersect before disjoint sides unite.
   For unrooted trees, anchoring at each retained tip converts common quartets into rooted triples; maximising over anchors covers every
   optimum, and intersecting all global ties gives the KAST. Only storage LCAs are used; no biological root is invented. */
static crpx_status
binary_agreement (rep_input *input, const crpx_representative_options *options, bool kernel,
                  crpx_tree_representatives **out)
{
  size_t n = input->taxa, words = input->words, capacity = kernel ? 1 : result_limit (options),
         limit = work_limit (options);
  if (n > SIZE_MAX / n || n * n > SIZE_MAX / words / sizeof (uint64_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t cells = n * n;
  size_t active = n - !input->rooted, anchors_required = input->rooted ? 1 : n;
  size_t states_per_anchor = active * (active - 1) / 2;
  /* A kernel requires all global ties. Reject a provably insufficient state budget before allocating the pair tables. */
  if (kernel && states_per_anchor > limit / anchors_required) return CRPX_REPORT_STATUS (CRPX_ERROR_CONVERGENCE);
  uint64_t *sides = malloc (cells * words * sizeof (*sides));
  uint64_t *witness = calloc (cells * words, sizeof (*witness)), *cores = calloc (cells * words, sizeof (*cores));
  uint64_t *temporary = calloc (6 * words, sizeof (*temporary));
  uint64_t *global_core = calloc (words, sizeof (*global_core));
  size_t *sizes = calloc (cells, sizeof (*sizes));
  pair_order *order = malloc (cells * sizeof (*order));
  crpx_tree_representatives *r = NULL;
  crpx_status status = result_new (input, kernel ? CRPX_REPRESENTATIVE_KAST : CRPX_REPRESENTATIVE_MAST, capacity, &r);
  if (status != CRPX_OK || !sides || !witness || !cores || !temporary || !global_core || !sizes || !order) {
    if (status == CRPX_OK) status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  size_t best = 0, anchors = input->rooted ? 1 : n;
  bool exhausted = false;
  for (size_t iteration = 0; iteration < anchors && !exhausted; ++iteration) {
    if (r->evaluations == limit) { exhausted = true; break; }
    size_t anchor = input->rooted ? SIZE_MAX : iteration;
    memset (sizes, 0, cells * sizeof (*sizes));
    memset (witness, 0, cells * words * sizeof (*witness));
    memset (cores, 0, cells * words * sizeof (*cores));
    size_t pairs = 0;
    for (size_t a = 0; a < n; ++a) if (a != anchor) {
      sizes[a * n + a] = 1;
      witness[(a * n + a) * words + a / 64] = cores[(a * n + a) * words + a / 64] = UINT64_C (1) << (a % 64);
      for (size_t b = a + 1; b < n; ++b)
        if (b != anchor) {
          for (size_t w = 0; w < words; ++w)
            sides[(a * n + b) * words + w] = sides[(b * n + a) * words + w] = UINT64_MAX;
          size_t rank = 0;
          for (size_t sample = 0; sample < input->samples; ++sample) {
            const rep_sample *s = input->sample + sample;
            crpx_node_id vertex = structural_lca (s, s->tips[a], s->tips[b]);
            if (anchor != SIZE_MAX) {
              crpx_node_id ar = structural_lca (s, s->tips[a], s->tips[anchor]);
              crpx_node_id br = structural_lca (s, s->tips[b], s->tips[anchor]);
              if (s->depth[ar] > s->depth[vertex]) vertex = ar;
              if (s->depth[br] > s->depth[vertex]) vertex = br;
            }
            component_towards (input, s, vertex, a, temporary);
            component_towards (input, s, vertex, b, temporary + words);
            size_t possibilities = 0;
            for (size_t w = 0; w < words; ++w) {
              sides[(a * n + b) * words + w] &= temporary[w];
              sides[(b * n + a) * words + w] &= temporary[words + w];
              possibilities +=
                  bit_count (sides[(a * n + b) * words + w]) + bit_count (sides[(b * n + a) * words + w]);
              if (!sample) rank += bit_count (temporary[w]) + bit_count (temporary[words + w]);
            }
            if (possibilities == 2)
              break; /* Both sides contain only their mandatory terminal; later trees cannot restore a candidate. */
          }
          order[pairs++] = (pair_order){a, b, rank};
        }
    }
    qsort (order, pairs, sizeof (*order), compare_pairs);
    for (size_t pair = 0; pair < pairs; ++pair) {
      if (r->evaluations == limit) { exhausted = true; break; }
      ++r->evaluations;
      size_t a = order[pair].a, b = order[pair].b, index = a * n + b;
      size_t side_best[2] = {1, 1};
      memset (temporary, 0, 4 * words * sizeof (*temporary));
      temporary[a / 64] = temporary[words + a / 64] = UINT64_C (1) << (a % 64);
      temporary[2 * words + b / 64] = temporary[3 * words + b / 64] = UINT64_C (1) << (b % 64);
      for (size_t side = 0; side < 2; ++side) {
        size_t first = side ? b : a, other = side ? a : b;
        uint64_t *chosen = temporary + 2 * side * words, *intersection = chosen + words;
        for (size_t x = 0; x < n; ++x)
          if (x != first && x != anchor && (sides[(first * n + other) * words + x / 64] & (UINT64_C (1) << (x % 64)))) {
            size_t child = pair_index (first, x, n);
            if (!sizes[child]) { status = CRPX_ERROR_TOPOLOGY; goto done; }
            if (sizes[child] > side_best[side]) {
              side_best[side] = sizes[child];
              memcpy (chosen, witness + child * words, words * sizeof (*chosen));
              memcpy (intersection, cores + child * words, words * sizeof (*intersection));
            } else if (sizes[child] == side_best[side])
              for (size_t w = 0; w < words; ++w) intersection[w] &= cores[child * words + w];
          }
      }
      sizes[index] = side_best[0] + side_best[1];
      size_t score = sizes[index] + (anchor != SIZE_MAX);
      for (size_t w = 0; w < words; ++w) {
        witness[index * words + w] = temporary[w] | temporary[2 * words + w];
        cores[index * words + w] = temporary[words + w] | temporary[3 * words + w];
        input->keep[w] = witness[index * words + w];
      }
      if (anchor != SIZE_MAX) input->keep[anchor / 64] |= UINT64_C (1) << (anchor % 64);
      if (score < best) continue;
      if (score > best) {
        best = score;
        clear_results (r);
        memcpy (global_core, cores + index * words, words * sizeof (*global_core));
        if (anchor != SIZE_MAX) global_core[anchor / 64] |= UINT64_C (1) << (anchor % 64);
      } else {
        for (size_t w = 0; w < words; ++w) {
          uint64_t mask = cores[index * words + w];
          if (anchor != SIZE_MAX && w == anchor / 64) mask |= UINT64_C (1) << (anchor % 64);
          global_core[w] &= mask;
        }
      }
      if (!kernel) {
        bool duplicate = false;
        for (size_t row = 0; row < r->count && !duplicate; ++row) {
          duplicate = true;
          for (size_t t = 0; t < n; ++t)
            if (r->retained[row * n + t] != !!(input->keep[t / 64] & (UINT64_C (1) << (t % 64)))) {
              duplicate = false;
              break;
            }
        }
        if (!duplicate) {
          status = append_result (input, r, capacity, 0, (double)score, 1);
          if (status != CRPX_OK) goto done;
        }
      }
    }
  }
  if (exhausted && (kernel || !r->count)) { status = CRPX_ERROR_CONVERGENCE; goto done; }
  size_t core_size = 0;
  for (size_t w = 0; w < words; ++w) core_size += bit_count (global_core[w]);
  if (kernel) {
    memcpy (input->keep, global_core, words * sizeof (*global_core));
    status = append_result (input, r, capacity, 0, (double)core_size, 1);
    if (status != CRPX_OK) goto done;
    r->source_indices[0] = SIZE_MAX;
  } else if (core_size < best)
    r->truncated = true; /* Witnesses do not enumerate the exponentially large optimal-solution DAG. */
  r->exact = !exhausted;
  r->converged = !exhausted;
  r->objective = kernel ? (double)core_size : (double)best;
  r->covered_mass = 1;
  report_limit (r, __func__);
  *out = r;
  r = NULL;
done:
  free (sides);
  free (witness);
  free (cores);
  free (temporary);
  free (global_core);
  free (sizes);
  free (order);
  crpx_tree_representatives_free (r);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
agreement_search (const crpx_tree_space *space, const crpx_representative_options *options, bool kernel,
                  crpx_tree_representatives **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  rep_input input;
  crpx_status status = input_new (space, NULL, &input);
  crpx_tree_representatives *r = NULL;
  size_t *indices = NULL;
  uint64_t *intersection = NULL;
  size_t capacity = kernel ? 1 : result_limit (options), limit = work_limit (options);
  if (status != CRPX_OK) goto done;
  size_t exhaustive_limit = options && options->exhaustive_taxa_limit ? options->exhaustive_taxa_limit : 16;
  bool identical = true;
  for (size_t i = 1; i < input.samples; ++i)
    if (!same_projection (input.sample, input.sample + i)) { identical = false; break; }
  if (!identical && input.taxa > 2 && input.taxa > exhaustive_limit && binary_collection (&input)) {
    status = binary_agreement (&input, options, kernel, out);
    goto done;
  }
  status = result_new (&input, kernel ? CRPX_REPRESENTATIVE_KAST : CRPX_REPRESENTATIVE_MAST, capacity, &r);
  indices = malloc (input.taxa * sizeof (*indices));
  intersection = malloc (input.words * sizeof (*intersection));
  if (status != CRPX_OK || !indices || !intersection) {
    if (status == CRPX_OK) status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  bool found = false, finished = false;
  for (size_t retained = input.taxa; retained && !found && !finished; --retained) {
    for (size_t j = 0; j < retained; ++j) indices[j] = j;
    do {
      if (r->evaluations == limit) { r->exact = false; r->converged = false; finished = true; break; }
      ++r->evaluations;
      select_taxa (&input, indices, retained);
      bool same = true;
      for (size_t i = 1; i < input.samples; ++i)
        if (!same_projection (input.sample, input.sample + i)) { same = false; break; }
      if (!same) continue;
      if (!found) memcpy (intersection, input.keep, input.words * sizeof (*intersection));
      else
        for (size_t w = 0; w < input.words; ++w) intersection[w] &= input.keep[w];
      found = true;
      if (!kernel) {
        status = append_result (&input, r, capacity, 0, (double)retained, 1);
        if (status != CRPX_OK) goto done;
      }
    } while (next_combination (indices, retained, input.taxa));
  }
  if (!found || (kernel && !r->exact)) { status = CRPX_ERROR_CONVERGENCE; goto done; }
  if (kernel) {
    memcpy (input.keep, intersection, input.words * sizeof (*intersection));
    size_t retained = 0;
    for (size_t w = 0; w < input.words; ++w) retained += bit_count (intersection[w]);
    status = append_result (&input, r, capacity, 0, (double)retained, 1);
    if (status != CRPX_OK) goto done;
    r->source_indices[0] = SIZE_MAX;
  }
  r->objective = r->scores[0];
  r->covered_mass = 1;
  report_limit (r, __func__);
  *out = r;
  r = NULL;
done:
  free (indices);
  free (intersection);
  input_free (&input);
  crpx_tree_representatives_free (r);
  return CRPX_REPORT_STATUS (status);
}
crpx_status
crpx_tree_space_mast (const crpx_tree_space *space, const crpx_representative_options *options,
                      crpx_tree_representatives **out)
{
  return CRPX_REPORT_STATUS (agreement_search (space, options, false, out));
}
crpx_status
crpx_tree_space_kast (const crpx_tree_space *space, const crpx_representative_options *options,
                      crpx_tree_representatives **out)
{
  return CRPX_REPORT_STATUS (agreement_search (space, options, true, out));
}

/* Return a capped binomial coefficient without overflowing; it is used only to select exact versus heuristic search. */
static size_t
subset_count (size_t total, size_t chosen, size_t cap)
{
  if (chosen > total) return 0;
  if (chosen > total - chosen) chosen = total - chosen;
  long double count = 1;
  for (size_t j = 1; j <= chosen; ++j) {
    count *= (long double)(total - chosen + j) / j;
    if (count > cap) return cap == SIZE_MAX ? SIZE_MAX : cap + 1;
  }
  return (size_t)(count + .5L);
}

/* Record each retained set/modal topology only once, including when separate optimisation starts revisit it. */
static crpx_status
remember_modal (rep_input *input, crpx_tree_representatives *r, size_t capacity, const size_t *representatives,
                const double *masses, size_t groups, double score, double *best, uint64_t *best_mask)
{
  double tolerance = 64 * DBL_EPSILON * fmax (1, fmax (*best, score));
  if (score < *best - tolerance) return CRPX_OK;
  if (score > *best + tolerance) {
    clear_results (r);
    *best = score;
    memcpy (best_mask, input->keep, input->words * sizeof (*best_mask));
  }
  for (size_t g = 0; g < groups; ++g) if (fabs (masses[g] - *best) <= tolerance) {
    bool duplicate = false;
    for (size_t row = 0; row < r->count && !duplicate; ++row)
      if (r->source_indices[row] == representatives[g]) {
        duplicate = true;
        for (size_t t = 0; t < input->taxa; ++t)
          if (r->retained[row * input->taxa + t] != !!(input->keep[t / 64] & (UINT64_C (1) << (t % 64)))) {
            duplicate = false;
            break;
          }
      }
    if (!duplicate) {
      crpx_status status = append_result (input, r, capacity, representatives[g], masses[g], masses[g]);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
  }
  return CRPX_OK;
}
static uint64_t
search_random (uint64_t *state)
{
  /* A reproducible optimiser schedule, never shared with a caller's scientific sampling stream. */
  *state += UINT64_C (0x9e3779b97f4a7c15);
  uint64_t value = *state;
  value = (value ^ (value >> 30)) * UINT64_C (0xbf58476d1ce4e5b9);
  value = (value ^ (value >> 27)) * UINT64_C (0x94d049bb133111eb);
  return value ^ (value >> 31);
}
static void
project_all (rep_input *input, size_t retained)
{
  for (size_t i = 0; i < input->samples; ++i) project_sample (input, i, retained);
}

crpx_status
crpx_tree_space_mapminer (const crpx_tree_space *space, double target, size_t maximum_removed,
                          const bool *protected_taxa, const double *likelihoods,
                          const crpx_representative_options *options, crpx_tree_representatives **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (target) || target <= 0 || target > 1) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  rep_input input;
  crpx_status status = input_new (space, likelihoods, &input);
  input.preserve_observed = true;
  crpx_tree_representatives *r = NULL;
  size_t *indices = NULL, *available = NULL, *representatives = NULL, *shuffle = NULL;
  double *masses = NULL;
  uint64_t *best_mask = NULL, *previous_mask = NULL;
  size_t capacity = result_limit (options), limit = work_limit (options);
  size_t exact_cap = options && options->max_exact_subsets ? options->max_exact_subsets : 4096;
  size_t restarts = options && options->search_restarts ? options->search_restarts : 8;
  if (status != CRPX_OK) goto done;
  if (maximum_removed >= input.taxa) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  status = result_new (&input, CRPX_REPRESENTATIVE_MAPMINER, capacity, &r);
  indices = malloc (input.taxa * sizeof (*indices));
  available = malloc (input.taxa * sizeof (*available));
  shuffle = malloc (input.taxa * sizeof (*shuffle));
  representatives = malloc (input.samples * sizeof (*representatives));
  masses = malloc (input.samples * sizeof (*masses));
  best_mask = malloc (input.words * sizeof (*best_mask));
  previous_mask = malloc (input.words * sizeof (*previous_mask));
  if (status != CRPX_OK || !indices || !available || !shuffle || !representatives || !masses || !best_mask ||
      !previous_mask) {
    if (status == CRPX_OK) status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  size_t removable = 0;
  for (size_t t = 0; t < input.taxa; ++t) if (!protected_taxa || !protected_taxa[t]) available[removable++] = t;
  if (maximum_removed > removable) maximum_removed = removable;
  memcpy (best_mask, input.keep, input.words * sizeof (*best_mask));
  uint64_t schedule = UINT64_C (0x38599abbc5fe2413);
  bool warned = false, exhausted = false;
  for (size_t removed = 0; removed <= maximum_removed; ++removed) {
    if (r->evaluations == limit && r->count) { r->exact = false; r->converged = false; break; }
    size_t retained = input.taxa - removed;
    memcpy (previous_mask, best_mask, input.words * sizeof (*best_mask));
    clear_results (r);
    double best = -1;
    if (subset_count (removable, removed, exact_cap) <= exact_cap) {
      /* Enumerating removed sets among unprotected taxa prevents skipped combinations from escaping the work budget. */
      for (size_t j = 0; j < removed; ++j) indices[j] = j;
      do {
        if (r->evaluations == limit) { r->exact = false; r->converged = false; exhausted = true; break; }
        for (size_t w = 0; w < input.words; ++w) input.keep[w] = UINT64_MAX;
        if (input.taxa % 64) input.keep[input.words - 1] = (UINT64_C (1) << (input.taxa % 64)) - 1;
        for (size_t j = 0; j < removed; ++j) {
          size_t taxon = available[indices[j]];
          input.keep[taxon / 64] &= ~(UINT64_C (1) << (taxon % 64));
        }
        ++r->evaluations;
        project_all (&input, retained);
        size_t groups;
        double score = modal_mass (&input, representatives, masses, &groups);
        status = remember_modal (&input, r, capacity, representatives, masses, groups, score, &best, best_mask);
        if (status != CRPX_OK) goto done;
      } while (next_combination (indices, removed, removable));
    } else {
      r->exact = false;
      if (!warned) {
        crpx_diagnostic_message (
            CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
            "MAPminer switched to budgeted multistart exchange search; global optimality is not established");
        warned = true;
      }
      for (size_t restart = 0; restart < restarts && !exhausted; ++restart) {
        /* First extend the preceding layer's best pruning. Other starts use reproducible Fisher-Yates permutations. */
        if (!restart) {
          memcpy (input.keep, previous_mask, input.words * sizeof (*input.keep));
          size_t missing = 0;
          for (size_t j = 0; j < removable; ++j)
            missing += !(input.keep[available[j] / 64] & (UINT64_C (1) << (available[j] % 64)));
          for (size_t j = 0; j < removable && missing < removed; ++j) {
            size_t t = available[j];
            if (input.keep[t / 64] & (UINT64_C (1) << (t % 64))) {
              input.keep[t / 64] &= ~(UINT64_C (1) << (t % 64));
              ++missing;
            }
          }
        } else {
          memcpy (shuffle, available, removable * sizeof (*shuffle));
          for (size_t j = removable; j > 1; --j) {
            size_t selected = (size_t)(search_random (&schedule) % j), value = shuffle[j - 1];
            shuffle[j - 1] = shuffle[selected];
            shuffle[selected] = value;
          }
          for (size_t w = 0; w < input.words; ++w) input.keep[w] = UINT64_MAX;
          if (input.taxa % 64) input.keep[input.words - 1] = (UINT64_C (1) << (input.taxa % 64)) - 1;
          for (size_t j = 0; j < removed; ++j) input.keep[shuffle[j] / 64] &= ~(UINT64_C (1) << (shuffle[j] % 64));
        }
        if (r->evaluations == limit) { exhausted = true; break; }
        ++r->evaluations;
        project_all (&input, retained);
        size_t groups;
        double current = modal_mass (&input, representatives, masses, &groups);
        status = remember_modal (&input, r, capacity, representatives, masses, groups, current, &best, best_mask);
        if (status != CRPX_OK) goto done;
        for (;;) {
          size_t drop = SIZE_MAX, restore = SIZE_MAX;
          double improved = current;
          for (size_t a = 0; a < removable && !exhausted; ++a) {
            size_t ta = available[a];
            if (!(input.keep[ta / 64] & (UINT64_C (1) << (ta % 64)))) continue;
            for (size_t b = 0; b < removable; ++b) {
              size_t tb = available[b];
              if (input.keep[tb / 64] & (UINT64_C (1) << (tb % 64))) continue;
              if (r->evaluations == limit) { exhausted = true; break; }
              input.keep[ta / 64] ^= UINT64_C (1) << (ta % 64);
              input.keep[tb / 64] ^= UINT64_C (1) << (tb % 64);
              ++r->evaluations;
              project_all (&input, retained);
              double trial = modal_mass (&input, representatives, masses, &groups);
              status = remember_modal (&input, r, capacity, representatives, masses, groups, trial, &best, best_mask);
              input.keep[ta / 64] ^= UINT64_C (1) << (ta % 64);
              input.keep[tb / 64] ^= UINT64_C (1) << (tb % 64);
              if (status != CRPX_OK) goto done;
              if (trial > improved + 64 * DBL_EPSILON) { improved = trial; drop = ta; restore = tb; }
            }
          }
          if (drop == SIZE_MAX || exhausted) break;
          input.keep[drop / 64] ^= UINT64_C (1) << (drop % 64);
          input.keep[restore / 64] ^= UINT64_C (1) << (restore % 64);
          current = improved;
        }
      }
      if (exhausted) r->converged = false;
    }
    r->objective = best;
    if (exhausted || best + 64 * DBL_EPSILON >= target) break;
  }
  if (!r->count) { status = exhausted ? CRPX_ERROR_CONVERGENCE : CRPX_ERROR_NOT_FOUND; goto done; }
  report_limit (r, __func__);
  *out = r;
  r = NULL;
done:
  free (indices);
  free (available);
  free (shuffle);
  free (representatives);
  free (masses);
  free (best_mask);
  free (previous_mask);
  input_free (&input);
  crpx_tree_representatives_free (r);
  return CRPX_REPORT_STATUS (status);
}

static double
medoid_cost (const double *distance, const double *weights, size_t samples, const size_t *medoids, size_t k,
             size_t *assignments, double *cluster_mass)
{
  if (cluster_mass) memset (cluster_mass, 0, k * sizeof (*cluster_mass));
  long double cost = 0;
  for (size_t i = 0; i < samples; ++i) {
    size_t best = 0;
    double nearest = distance[i * samples + medoids[0]];
    for (size_t j = 1; j < k; ++j) {
      double d = distance[i * samples + medoids[j]];
      if (d < nearest || (d == nearest && medoids[j] == i)) { best = j; nearest = d; }
    }
    cost += weights[i] * nearest;
    if (assignments) assignments[i] = best;
    if (cluster_mass) cluster_mass[best] += weights[i];
  }
  return (double)cost;
}
crpx_status
crpx_tree_space_medoids (const crpx_tree_space *space, size_t k, const double *likelihoods,
                         const crpx_representative_options *options, crpx_tree_representatives **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  rep_input input;
  crpx_status status = input_new (space, likelihoods, &input);
  input.preserve_observed = true;
  crpx_tree_representatives *r = NULL;
  double *distance = NULL, *masses = NULL;
  size_t *medoids = NULL, *ordering = NULL;
  unsigned char *eligible = NULL;
  size_t limit = work_limit (options);
  if (status != CRPX_OK) goto done;
  eligible = calloc (input.samples, 1);
  if (!eligible) { status = CRPX_ERROR_ALLOCATION; goto done; }
  size_t unique = 0;
  memset (input.group_slots, 0, input.group_capacity * sizeof (*input.group_slots));
  for (size_t i = 0; i < input.samples; ++i) {
    size_t slot = projection_hash (input.sample + i) & (input.group_capacity - 1);
    while (input.group_slots[slot] && !same_projection (input.sample + i, input.sample + input.group_slots[slot] - 1))
      slot = (slot + 1) & (input.group_capacity - 1);
    if (!input.group_slots[slot]) { input.group_slots[slot] = i + 1; eligible[i] = 1; ++unique; }
  }
  if (!k) k = unique < 2 ? unique : 2;
  if (k > unique) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  if (input.samples > SIZE_MAX / input.samples / sizeof (double)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  if (k > limit) { status = CRPX_ERROR_CONVERGENCE; goto done; }
  status = result_new (&input, CRPX_REPRESENTATIVE_MEDOIDS, k, &r);
  distance = calloc (input.samples * input.samples, sizeof (*distance));
  medoids = malloc (k * sizeof (*medoids));
  ordering = malloc (k * sizeof (*ordering));
  masses = calloc (k, sizeof (*masses));
  if (status != CRPX_OK || !distance || !medoids || !ordering || !masses) {
    if (status == CRPX_OK) status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  r->assignments = malloc (input.samples * sizeof (*r->assignments));
  if (!r->assignments) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < input.samples; ++i)
    for (size_t j = i + 1; j < input.samples; ++j)
      distance[i * input.samples + j] = distance[j * input.samples + i] =
          (double)projection_distance (input.sample + i, input.sample + j);
  /* BUILD adds the candidate producing the smallest weighted distance to the growing representative set. */
  bool budget_exhausted = false;
  for (size_t added = 0; added < k; ++added) {
    size_t selected = SIZE_MAX;
    double best = INFINITY;
    for (size_t candidate = 0; candidate < input.samples; ++candidate) {
      if (!eligible[candidate]) continue;
      bool duplicate = false;
      for (size_t j = 0; j < added; ++j) duplicate |= medoids[j] == candidate;
      if (duplicate) continue;
      if (r->evaluations == limit) { budget_exhausted = true; break; }
      ++r->evaluations;
      medoids[added] = candidate;
      double cost = medoid_cost (distance, input.weights, input.samples, medoids, added + 1, NULL, NULL);
      if (cost < best) { best = cost; selected = candidate; }
    }
    if (selected == SIZE_MAX) {
      /* A complete representative set is required even if BUILD exhausts its optimisation budget. */
      for (size_t candidate = 0; candidate < input.samples; ++candidate) {
        if (!eligible[candidate]) continue;
        bool duplicate = false;
        for (size_t j = 0; j < added; ++j) duplicate |= medoids[j] == candidate;
        if (!duplicate) { selected = candidate; break; }
      }
    }
    medoids[added] = selected;
  }
  double cost = medoid_cost (distance, input.weights, input.samples, medoids, k, NULL, NULL);
  bool local = false;
  while (!budget_exhausted) {
    double best = cost;
    size_t best_position = SIZE_MAX, best_candidate = SIZE_MAX;
    for (size_t candidate = 0; candidate < input.samples && !budget_exhausted; ++candidate) {
      if (!eligible[candidate]) continue;
      bool duplicate = false;
      for (size_t j = 0; j < k; ++j) duplicate |= medoids[j] == candidate;
      if (duplicate) continue;
      for (size_t position = 0; position < k; ++position) {
        if (r->evaluations == limit) { budget_exhausted = true; break; }
        ++r->evaluations;
        size_t previous = medoids[position];
        medoids[position] = candidate;
        double trial = medoid_cost (distance, input.weights, input.samples, medoids, k, NULL, NULL);
        medoids[position] = previous;
        if (trial < best - 64 * DBL_EPSILON * fmax (1, best)) {
          best = trial;
          best_position = position;
          best_candidate = candidate;
        }
      }
    }
    if (best_position == SIZE_MAX) { local = !budget_exhausted; break; }
    medoids[best_position] = best_candidate;
    cost = best;
  }
  r->objective = medoid_cost (distance, input.weights, input.samples, medoids, k, r->assignments, masses);
  /* Rank clusters by posterior mass and remap assignment IDs to that output order. */
  for (size_t j = 0; j < k; ++j) ordering[j] = j;
  for (size_t j = 1; j < k; ++j) {
    size_t value = ordering[j], p = j;
    while (p && (masses[ordering[p - 1]] < masses[value] ||
                 (masses[ordering[p - 1]] == masses[value] && medoids[ordering[p - 1]] > medoids[value]))) {
      ordering[p] = ordering[p - 1];
      --p;
    }
    ordering[p] = value;
  }
  for (size_t j = 0; j < k; ++j) {
    status = append_result (&input, r, k, medoids[ordering[j]], masses[ordering[j]], masses[ordering[j]]);
    if (status != CRPX_OK) goto done;
  }
  for (size_t i = 0; i < input.samples; ++i)
    for (size_t j = 0; j < k; ++j) if (r->assignments[i] == ordering[j]) { r->assignments[i] = j; break; }
  r->exact = k == 1 && local;
  r->converged = local;
  r->covered_mass = 1;
  report_limit (r, __func__);
  *out = r;
  r = NULL;
done:
  free (distance);
  free (masses);
  free (medoids);
  free (ordering);
  free (eligible);
  input_free (&input);
  crpx_tree_representatives_free (r);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_space_credible_set (const crpx_tree_space *space, double target, const double *likelihoods,
                              const crpx_representative_options *options, crpx_tree_representatives **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (target) || target <= 0 || target > 1) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  rep_input input;
  crpx_status status = input_new (space, likelihoods, &input);
  input.preserve_observed = true;
  crpx_tree_representatives *r = NULL;
  size_t *representatives = NULL, *ordering = NULL;
  double *masses = NULL;
  if (status != CRPX_OK) goto done;
  size_t capacity = result_limit (options);
  if (capacity > input.samples) capacity = input.samples;
  status = result_new (&input, CRPX_REPRESENTATIVE_CREDIBLE_SET, capacity, &r);
  representatives = malloc (input.samples * sizeof (*representatives));
  ordering = malloc (input.samples * sizeof (*ordering));
  masses = malloc (input.samples * sizeof (*masses));
  if (status != CRPX_OK || !representatives || !ordering || !masses) {
    if (status == CRPX_OK) status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  size_t groups;
  modal_mass (&input, representatives, masses, &groups);
  for (size_t j = 0; j < groups; ++j) ordering[j] = j;
  for (size_t j = 1; j < groups; ++j) {
    size_t value = ordering[j], p = j;
    while (p && masses[ordering[p - 1]] < masses[value]) { ordering[p] = ordering[p - 1]; --p; }
    ordering[p] = value;
  }
  for (size_t j = 0; j < groups && (target == 1 || r->covered_mass < target); ++j) {
    size_t g = ordering[j];
    if (!masses[g]) continue;
    if (r->count == capacity) { r->truncated = true; break; }
    status = append_result (&input, r, capacity, representatives[g], masses[g], masses[g]);
    if (status != CRPX_OK) goto done;
    r->covered_mass += masses[g];
  }
  r->objective = r->covered_mass;
  report_limit (r, __func__);
  *out = r;
  r = NULL;
done:
  free (representatives);
  free (ordering);
  free (masses);
  input_free (&input);
  crpx_tree_representatives_free (r);
  return CRPX_REPORT_STATUS (status);
}
