/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Weighted tree summaries share one packed-mask graph. Biological rootedness and storage orientation remain separate. */
#include "tree_summary.h"
#include "quartet_distance.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  size_t parent, left, right, next;
  double weight;
} summary_division;
typedef struct {
  crpx_tree *tree;
  size_t *features, count, group;
  double weight, cumulative;
} summary_entry;
typedef struct {
  size_t representative;
  double weight, cumulative;
} summary_topology;
struct crpx_tree_summary {
  bool rooted, binary;
  uint64_t samples;
  size_t taxa, words, entries, masks, capacity, features, divisions, division_capacity, full;
  char **labels;
  size_t *label_order;
  uint64_t *bits;
  size_t *sizes, *feature_ids, *mask_slots, *seen, *heads, mask_slot_capacity;
  size_t *division_slots, division_slot_capacity;
  double *weights;
  double total;
  summary_division *division;
  summary_entry *entry;
  summary_topology *topology;
  size_t topologies, map_entry;
  double topology_entropy;
};
static bool prefer_entry_on_tie (const crpx_tree_summary *model, size_t first, size_t second);
static crpx_status prepare_topologies (crpx_tree_summary *model);

static const uint64_t *
mask_at (const crpx_tree_summary *model, size_t id)
{ return model->bits + id * model->words; }
static bool
contains (const crpx_tree_summary *model, size_t outer, size_t inner)
{
  const uint64_t *a = mask_at (model, outer), *b = mask_at (model, inner);
  for (size_t k = 0; k < model->words; k++) if (b[k] & ~a[k]) return false;
  return true;
}
static bool
compatible (const crpx_tree_summary *model, size_t first, size_t second)
{
  bool intersection = false, first_only = false, second_only = false;
  const uint64_t *a = mask_at (model, first), *b = mask_at (model, second);
  for (size_t k = 0; k < model->words; k++) {
    intersection |= (a[k] & b[k]) != 0;
    first_only |= (a[k] & ~b[k]) != 0;
    second_only |= (b[k] & ~a[k]) != 0;
  }
  /* Unrooted masks exclude the reference tip, so ordinary cluster compatibility is sufficient. */
  return !intersection || !first_only || !second_only;
}
static int
mask_compare (const crpx_tree_summary *model, size_t first, size_t second)
{
  const uint64_t *a = mask_at (model, first), *b = mask_at (model, second);
  for (size_t w = 0; w < model->words; w++) {
    uint64_t different = a[w] ^ b[w];
    if (different) { uint64_t earliest = different & (UINT64_C (0) - different); return (a[w] & earliest) ? -1 : 1; }
  }
  return 0;
}
typedef struct {
  size_t id, size, words;
  const uint64_t *bits;
  double weight;
} summary_order;
static int
order_lexical (const void *first, const void *second)
{
  const summary_order *a = first, *b = second;
  for (size_t w = 0; w < a->words; w++) {
    uint64_t different = a->bits[w] ^ b->bits[w];
    if (different) {
      uint64_t earliest = different & (UINT64_C (0) - different);
      return (a->bits[w] & earliest) ? -1 : 1;
    }
  }
  return 0;
}
static int
order_size (const void *first, const void *second)
{
  const summary_order *a = first, *b = second;
  if (a->size != b->size) return a->size < b->size ? -1 : 1;
  return order_lexical (first, second);
}
static int
order_weight (const void *first, const void *second)
{
  const summary_order *a = first, *b = second;
  if (a->weight != b->weight) return a->weight > b->weight ? -1 : 1;
  return order_lexical (first, second);
}
static crpx_status
sort_component_ids (const crpx_tree_summary *model, size_t *ids, size_t count, bool by_size)
{
  if (count > SIZE_MAX / sizeof (summary_order)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  summary_order *order = malloc ((count ? count : 1) * sizeof (*order));
  if (!order) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < count; i++)
    order[i] =
        (summary_order){ids[i], model->sizes[ids[i]], model->words, mask_at (model, ids[i]), model->weights[ids[i]]};
  qsort (order, count, sizeof (*order), by_size ? order_size : order_lexical);
  for (size_t i = 0; i < count; i++) ids[i] = order[i].id;
  free (order);
  return CRPX_OK;
}
static int
label_compare (const void *first, const void *second)
{ return strcmp (*(const char *const *)first, *(const char *const *)second); }
size_t
crpx_tree_summary_find_label_index (const crpx_tree_summary *model, const char *label)
{
  if (!model || !label) return SIZE_MAX;
  size_t low = 0, high = model->taxa;
  while (low < high) {
    size_t mid = low + (high - low) / 2;
    size_t id = model->label_order ? model->label_order[mid] : mid;
    int comparison = strcmp (label, model->labels[id]);
    if (!comparison) return id;
    if (comparison < 0) high = mid;
    else low = mid + 1;
  }
  return SIZE_MAX;
}

crpx_status
crpx_tree_summary_orient (const crpx_tree_summary *model, const crpx_tree *tree, crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || !tree || crpx_tree_is_rooted (tree) != model->rooted)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_clone (tree, out);
  if (status != CRPX_OK || model->rooted) return status;
  crpx_diagnostic_message (
      CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
      "Rooting a copy on the reference tip for calculation only. Biological ancestry remains unknown.");
  if (model->taxa < 2) return crpx_tree_set_rooted (*out, true);
  crpx_node_id reference_tip = CRPX_NODE_NONE;
  for (size_t n = 0; n < crpx_tree_node_count (*out); n++)
    if (crpx_tree_first_child (*out, (crpx_node_id)n) == CRPX_NODE_NONE &&
        crpx_tree_get_label (*out, (crpx_node_id)n) &&
        !strcmp (crpx_tree_get_label (*out, (crpx_node_id)n), model->labels[0]))
      reference_tip = (crpx_node_id)n;
  if (reference_tip == CRPX_NODE_NONE) status = CRPX_ERROR_INVALID_ARGUMENT;
  else {
    crpx_node_id root = crpx_tree_root (*out), child = crpx_tree_first_child (*out, root);
    size_t degree = 0;
    while (child != CRPX_NODE_NONE) { degree++; child = crpx_tree_next_sibling (*out, child); }
    crpx_node_id new_root;
    status = crpx_tree_reroot_edge (*out, reference_tip, .5,
                                    degree == 2 ? CRPX_TREE_REUSE_BINARY_ROOT : CRPX_TREE_KEEP_OLD_ROOT, &new_root);
    if (status == CRPX_OK) status = crpx_tree_set_rooted (*out, true);
  }
  if (status != CRPX_OK) { crpx_tree_free (*out); *out = NULL; }
  return CRPX_REPORT_STATUS (status);
}

/* Open-addressed mask interning compares packed words after hashing; IDs remain stable when arrays grow. */
static uint64_t
mask_hash (const uint64_t *bits, size_t words)
{
  uint64_t hash = UINT64_C (1469598103934665603);
  for (size_t i = 0; i < words; i++) {
    uint64_t value = bits[i];
    value ^= value >> 30;
    value *= UINT64_C (0xbf58476d1ce4e5b9);
    value ^= value >> 27;
    value *= UINT64_C (0x94d049bb133111eb);
    hash = (hash ^ value ^ (value >> 31)) * UINT64_C (1099511628211);
  }
  return hash;
}
static crpx_status
intern_mask (crpx_tree_summary *model, const uint64_t *bits, size_t *id)
{
  if (!model->mask_slot_capacity || model->masks >= model->mask_slot_capacity / 2) {
    size_t capacity = model->mask_slot_capacity ? model->mask_slot_capacity * 2 : 64;
    if (capacity < model->mask_slot_capacity || capacity > SIZE_MAX / sizeof (size_t))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    size_t *slots = calloc (capacity, sizeof (*slots));
    if (!slots) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    for (size_t i = 0; i < model->masks; i++) {
      size_t position = (size_t)mask_hash (mask_at (model, i), model->words) & (capacity - 1);
      while (slots[position]) position = (position + 1) & (capacity - 1);
      slots[position] = i + 1;
    }
    free (model->mask_slots);
    model->mask_slots = slots;
    model->mask_slot_capacity = capacity;
  }
  size_t slot = (size_t)mask_hash (bits, model->words) & (model->mask_slot_capacity - 1);
  while (model->mask_slots[slot]) {
    size_t old = model->mask_slots[slot] - 1;
    if (!memcmp (bits, mask_at (model, old), model->words * sizeof (*bits))) { *id = old; return CRPX_OK; }
    slot = (slot + 1) & (model->mask_slot_capacity - 1);
  }
  if (model->masks == model->capacity) {
    size_t capacity = model->capacity ? model->capacity * 2 : 32;
    if (capacity < model->capacity || model->words > SIZE_MAX / capacity / sizeof (uint64_t))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    uint64_t *new_bits = realloc (model->bits, capacity * model->words * sizeof (*new_bits));
    if (!new_bits) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->bits = new_bits;
    size_t *sizes = realloc (model->sizes, capacity * sizeof (*sizes));
    if (!sizes) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->sizes = sizes;
    size_t *seen = realloc (model->seen, capacity * sizeof (*seen));
    if (!seen) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->seen = seen;
    size_t *heads = realloc (model->heads, capacity * sizeof (*heads));
    if (!heads) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->heads = heads;
    double *weights = realloc (model->weights, capacity * sizeof (*weights));
    if (!weights) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->weights = weights;
    model->capacity = capacity;
  }
  *id = model->masks++;
  memcpy (model->bits + *id * model->words, bits, model->words * sizeof (*bits));
  size_t size = 0;
  for (size_t w = 0; w < model->words; w++) {
    uint64_t value = bits[w];
    while (value) { value &= value - 1; size++; }
  }
  model->sizes[*id] = size;
  model->weights[*id] = 0;
  model->seen[*id] = 0;
  model->heads[*id] = SIZE_MAX;
  model->mask_slots[slot] = *id + 1;
  return CRPX_OK;
}
static bool
nontrivial (const crpx_tree_summary *model, size_t id)
{ return model->sizes[id] > 1 && model->sizes[id] < model->taxa - (model->rooted ? 0 : 1); }
static crpx_status
add_division (crpx_tree_summary *model, size_t parent, size_t left, size_t right, double weight)
{
  if (parent == left || parent == right) return CRPX_OK; /* Suppress unary storage vertices. */
  if (mask_compare (model, left, right) > 0) { size_t swap = left; left = right; right = swap; }
  uint64_t key[] = {parent, left, right};
  if (!model->division_slot_capacity || model->divisions >= model->division_slot_capacity / 2) {
    size_t capacity = model->division_slot_capacity ? model->division_slot_capacity * 2 : 64;
    if (capacity < model->division_slot_capacity || capacity > SIZE_MAX / sizeof (size_t))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    size_t *slots = calloc (capacity, sizeof (*slots));
    if (!slots) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    for (size_t i = 0; i < model->divisions; i++) {
      const summary_division *d = model->division + i;
      uint64_t old[] = {d->parent, d->left, d->right};
      size_t position = (size_t)mask_hash (old, 3) & (capacity - 1);
      while (slots[position]) position = (position + 1) & (capacity - 1);
      slots[position] = i + 1;
    }
    free (model->division_slots);
    model->division_slots = slots;
    model->division_slot_capacity = capacity;
  }
  size_t slot = (size_t)mask_hash (key, 3) & (model->division_slot_capacity - 1);
  while (model->division_slots[slot]) {
    summary_division *d = model->division + model->division_slots[slot] - 1;
    if (d->parent == parent && d->left == left && d->right == right) { d->weight += weight; return CRPX_OK; }
    slot = (slot + 1) & (model->division_slot_capacity - 1);
  }
  if (model->divisions == model->division_capacity) {
    size_t capacity = model->division_capacity ? model->division_capacity * 2 : 32;
    if (capacity < model->division_capacity || capacity > SIZE_MAX / sizeof (summary_division))
      return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    summary_division *replacement = realloc (model->division, capacity * sizeof (*replacement));
    if (!replacement) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    model->division = replacement;
    model->division_capacity = capacity;
  }
  model->division[model->divisions] = (summary_division){parent, left, right, model->heads[parent], weight};
  model->heads[parent] = model->divisions;
  model->division_slots[slot] = ++model->divisions;
  return CRPX_OK;
}

static crpx_status
prepare_entry (crpx_tree_summary *model, size_t index)
{
  summary_entry *entry = model->entry + index;
  crpx_tree *copy = NULL;
  const crpx_tree *oriented = entry->tree;
  crpx_tree_workspace *workspace = NULL;
  uint64_t *bits = NULL;
  size_t *ids = NULL;
  crpx_status status = CRPX_OK;
  if (!model->rooted) {
    status = crpx_tree_summary_orient (model, entry->tree, &copy);
    if (status != CRPX_OK) return status;
    oriented = copy;
  }
  size_t nodes = crpx_tree_node_count (oriented);
  if (nodes > SIZE_MAX / model->words / sizeof (uint64_t)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  bits = calloc (nodes * model->words, sizeof (*bits));
  ids = malloc (nodes * sizeof (*ids));
  entry->features = malloc (nodes * sizeof (*entry->features));
  if (!bits || !ids || !entry->features) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (workspace, oriented);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *order = crpx_tree_workspace_postorder (workspace);
  for (size_t p = 0; p < nodes; p++) {
    crpx_node_id node = order[p], child = crpx_tree_first_child (oriented, node), left = child, right = CRPX_NODE_NONE;
    uint64_t *mask = bits + (size_t)node * model->words;
    size_t degree = 0;
    if (child == CRPX_NODE_NONE) {
      size_t taxon = crpx_tree_summary_find_label_index (model, crpx_tree_get_label (oriented, node));
      if (taxon == SIZE_MAX) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      mask[taxon / 64] |= UINT64_C (1) << (taxon % 64);
    }
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (oriented, child)) {
      for (size_t w = 0; w < model->words; w++) mask[w] |= bits[(size_t)child * model->words + w];
      if (degree++ == 1) right = child;
    }
    if (degree && degree != 2) model->binary = false;
    status = intern_mask (model, mask, ids + node);
    if (status != CRPX_OK) goto done;
    if (model->seen[ids[node]] != index + 1) {
      model->seen[ids[node]] = index + 1;
      model->weights[ids[node]] += entry->weight;
      if (nontrivial (model, ids[node])) entry->features[entry->count++] = ids[node];
    }
    if (degree == 2) {
      status = add_division (model, ids[node], ids[left], ids[right], entry->weight);
      if (status != CRPX_OK) goto done;
    }
  }
  model->full = ids[crpx_tree_root (oriented)];
  status = sort_component_ids (model, entry->features, entry->count, false);
done:
  crpx_tree_workspace_free (workspace);
  crpx_tree_free (copy);
  free (bits);
  free (ids);
  return CRPX_REPORT_STATUS (status);
}

/* Keep caller bit order for explicit correspondences. The separate index permits logarithmic name lookup. */
typedef struct {
  const char *name;
  size_t id;
} named_taxon;

static int
compare_taxa (const void *a, const void *b)
{ return strcmp (((const named_taxon *)a)->name, ((const named_taxon *)b)->name); }

static crpx_status
prepare_labels (crpx_tree_summary *model, size_t taxa, const char *const *labels, bool alphabetical)
{
  if (!taxa || !labels) return CRPX_ERROR_INVALID_ARGUMENT;
  if (taxa > UINT32_MAX / 2 || taxa > SIZE_MAX / sizeof (named_taxon)) return CRPX_ERROR_OVERFLOW;
  model->words = taxa / 64 + (taxa % 64 != 0);
  model->labels = calloc (taxa, sizeof (*model->labels));
  if (!model->labels) return CRPX_ERROR_ALLOCATION;
  model->taxa = taxa;
  for (size_t i = 0; i < taxa; ++i) {
    if (!labels[i] || !*labels[i]) return CRPX_ERROR_INVALID_ARGUMENT;
    model->labels[i] = malloc (strlen (labels[i]) + 1);
    if (!model->labels[i]) return CRPX_ERROR_ALLOCATION;
    strcpy (model->labels[i], labels[i]);
  }
  if (alphabetical) {
    qsort (model->labels, taxa, sizeof (*model->labels), label_compare);
    for (size_t i = 1; i < taxa; ++i)
      if (!strcmp (model->labels[i - 1], model->labels[i])) return CRPX_ERROR_INVALID_ARGUMENT;
  } else {
    model->label_order = malloc (taxa * sizeof (size_t));
    if (!model->label_order) return CRPX_ERROR_ALLOCATION;
    named_taxon *order = malloc (taxa * sizeof (*order));
    if (!order) return CRPX_ERROR_ALLOCATION;
    for (size_t i = 0; i < taxa; ++i) order[i] = (named_taxon){labels[i], i};
    qsort (order, taxa, sizeof (*order), compare_taxa);
    for (size_t i = 0; i < taxa; ++i) {
      if (i && !strcmp (order[i - 1].name, order[i].name)) { free (order); return CRPX_ERROR_INVALID_ARGUMENT; }
      model->label_order[i] = order[i].id;
    }
    free (order);
  }
  return CRPX_OK;
}

static crpx_status
finish_summary (crpx_tree_summary *model, crpx_status status, crpx_tree_summary **out)
{
  if (status == CRPX_OK && !(model->total > 0)) status = CRPX_ERROR_INVALID_ARGUMENT;
  if (status == CRPX_OK) {
    /* Hashes for counting divisions and the per-entry duplicate flags are only needed while fitting. */
    free (model->seen);
    model->seen = NULL;
    free (model->division_slots);
    model->division_slots = NULL;
    model->feature_ids = malloc (model->masks * sizeof (*model->feature_ids));
    if (!model->feature_ids) status = CRPX_ERROR_ALLOCATION;
  }
  if (status == CRPX_OK) {
    for (size_t i = 0; i < model->masks; ++i) if (nontrivial (model, i)) model->feature_ids[model->features++] = i;
    status = sort_component_ids (model, model->feature_ids, model->features, false);
  }
  if (status == CRPX_OK && model->entries) status = prepare_topologies (model);
  if (status == CRPX_OK) *out = model;
  else crpx_tree_summary_free (model);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
record_entry (crpx_tree_summary *model, const crpx_tree *tree, const crpx_node_id *tips, uint64_t count, double factor)
{
  if (!tree || !count || !isfinite (factor) || factor < 0 || crpx_tree_leaf_count (tree) != model->taxa ||
      crpx_tree_is_rooted (tree) != model->rooted)
    return CRPX_ERROR_INVALID_ARGUMENT;
  double weight = count * factor;
  if (!isfinite (weight) || !isfinite (model->total + weight)) return CRPX_ERROR_OVERFLOW;
  size_t i = model->entries++;
  summary_entry *entry = model->entry + i;
  crpx_status status = crpx_tree_clone (tree, &entry->tree);
  if (status != CRPX_OK) return status;
  if (tips) {
    /* Duplicate tip IDs would leave a leaf unmapped. Reject them even if its old label happens to match. */
    size_t nodes = crpx_tree_node_count (tree);
    bool *seen = calloc (nodes, sizeof (*seen));
    if (!seen) return CRPX_ERROR_ALLOCATION;
    for (size_t t = 0; t < model->taxa; ++t) {
      crpx_node_id tip = tips[t];
      if (tip >= nodes || seen[tip] || crpx_tree_first_child (tree, tip) != CRPX_NODE_NONE) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        break;
      }
      seen[tip] = true;
      status = crpx_tree_set_label (entry->tree, tip, model->labels[t]);
      if (status != CRPX_OK) break;
    }
    free (seen);
    if (status != CRPX_OK) return status;
  } else {
    status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_NAMED_TIPS | CRPX_TREE_REQUIRE_UNIQUE_TIPS);
    if (status != CRPX_OK) return status;
    for (size_t n = 0; n < crpx_tree_node_count (tree); n++)
      if (crpx_tree_first_child (tree, (crpx_node_id)n) == CRPX_NODE_NONE &&
          crpx_tree_summary_find_label_index (model, crpx_tree_get_label (tree, (crpx_node_id)n)) == SIZE_MAX)
        return CRPX_ERROR_INVALID_ARGUMENT;
  }
  entry->weight = weight;
  model->total += weight;
  entry->cumulative = model->total;
  return weight ? prepare_entry (model, i) : CRPX_OK;
}

crpx_status
crpx_tree_summary_new (const crpx_tree_space *space, const double *likelihoods, crpx_tree_summary **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!space || !crpx_tree_space_size (space)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_summary *model = calloc (1, sizeof (*model));
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  model->rooted = crpx_tree_space_is_rooted (space);
  model->binary = true;
  size_t entries = crpx_tree_space_size (space);
  const crpx_tree *first = crpx_tree_space_get (space, 0);
  size_t taxa = crpx_tree_leaf_count (first);
  if (!taxa || entries > SIZE_MAX / sizeof (summary_entry) || taxa > SIZE_MAX / sizeof (char *))
    return finish_summary (model, CRPX_ERROR_INVALID_ARGUMENT, out);
  const char **labels = malloc (taxa * sizeof (*labels));
  if (!labels) return finish_summary (model, CRPX_ERROR_ALLOCATION, out);
  size_t used = 0;
  for (size_t i = 0; i < crpx_tree_node_count (first); ++i)
    if (crpx_tree_first_child (first, (crpx_node_id)i) == CRPX_NODE_NONE)
      labels[used++] = crpx_tree_get_label (first, (crpx_node_id)i);
  crpx_status status = prepare_labels (model, taxa, labels, true);
  free (labels);
  if (status != CRPX_OK) return finish_summary (model, status, out);
  model->entry = calloc (entries, sizeof (*model->entry));
  if (!model->entry) return finish_summary (model, CRPX_ERROR_ALLOCATION, out);
  for (size_t i = 0; i < entries && status == CRPX_OK; ++i) {
    uint64_t count;
    status = crpx_tree_space_get_entry_weight (space, i, &count);
    if (status == CRPX_OK && !likelihoods) {
      if (count > UINT64_MAX - model->samples) status = CRPX_ERROR_OVERFLOW;
      else model->samples += count;
    }
    if (status == CRPX_OK)
      status = record_entry (model, crpx_tree_space_get (space, i), NULL, count, likelihoods ? likelihoods[i] : 1);
  }
  return finish_summary (model, status, out);
}

crpx_status
crpx_tree_summary_new_from_log_factors (const crpx_tree_space *space, const double *logs, crpx_tree_summary **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!space || !logs || !crpx_tree_space_size (space)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t count = crpx_tree_space_size (space);
  if (count > SIZE_MAX / sizeof (double)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double maximum = -INFINITY;
  for (size_t i = 0; i < count; ++i) {
    if (isnan (logs[i]) || logs[i] == INFINITY) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (logs[i] > maximum) maximum = logs[i];
  }
  if (!isfinite (maximum)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  double *factors = malloc (count * sizeof (*factors));
  if (!factors) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < count; ++i) factors[i] = exp (logs[i] - maximum);
  crpx_status status = crpx_tree_summary_new (space, factors, out);
  free (factors);
  return status;
}

crpx_status
crpx_tree_summary_new_from_mapped_trees (const crpx_tree *const *trees, const crpx_node_id *const *tips, size_t count,
                                         size_t taxa, const char *const *labels, const uint64_t *multiplicities,
                                         const double *weights, crpx_tree_summary **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!trees || !tips || !count || (weights && multiplicities)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (summary_entry)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree_summary *model = calloc (1, sizeof (*model));
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  model->binary = true;
  crpx_status status = prepare_labels (model, taxa, labels, false);
  if (status != CRPX_OK) return finish_summary (model, status, out);
  model->entry = calloc (count, sizeof (*model->entry));
  if (!model->entry) return finish_summary (model, CRPX_ERROR_ALLOCATION, out);
  for (size_t i = 0; i < count && status == CRPX_OK; ++i) {
    if (weights && !weights[i]) continue;
    if (!tips[i] || !trees[i]) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    if (!model->entries) model->rooted = crpx_tree_is_rooted (trees[i]);
    uint64_t copies = multiplicities ? multiplicities[i] : 1;
    if (copies > UINT64_MAX - model->samples) { status = CRPX_ERROR_OVERFLOW; break; }
    if (!weights) model->samples += copies;
    status = record_entry (model, trees[i], tips[i], copies, weights ? weights[i] : 1);
  }
  return finish_summary (model, status, out);
}

crpx_status
crpx_tree_summary_new_from_bipartitions (size_t taxa, const char *const *labels, const crpx_bipartition_t *splits,
                                         const double *weights, size_t count, double total_weight,
                                         crpx_tree_summary **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if ((count && !splits) || !isfinite (total_weight) || total_weight <= 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_summary *model = calloc (1, sizeof (*model));
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = prepare_labels (model, taxa, labels, false);
  if (status != CRPX_OK) return finish_summary (model, status, out);
  model->total = total_weight;
  uint64_t *mask = calloc (model->words, sizeof (*mask));
  if (!mask) return finish_summary (model, CRPX_ERROR_ALLOCATION, out);
  /* Even an empty list defines the star on these taxa. Insert its leaves and full set once. */
  for (size_t t = 0; t < taxa && !status; ++t) {
    size_t id;
    mask[t / 64] = UINT64_C (1) << (t % 64);
    status = intern_mask (model, mask, &id);
    mask[t / 64] = 0;
  }
  uint64_t tail = taxa % 64 ? (UINT64_C (1) << (taxa % 64)) - 1 : UINT64_MAX;
  for (size_t w = 0; w < model->words; ++w) mask[w] = UINT64_MAX;
  mask[model->words - 1] = tail;
  if (!status) status = intern_mask (model, mask, &model->full);
  for (size_t i = 0; i < model->masks; ++i) model->weights[i] = total_weight;
  for (size_t i = 0; i < count && !status; ++i) {
    double weight = weights ? weights[i] : 1;
    if (!isfinite (weight) || weight < 0 || crpx_bipartition_size (splits[i]) != taxa) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      break;
    }
    if (!weight) continue;
    size_t ones = crpx_bipartition_count (splits[i]);
    if (ones < 2 || taxa - ones < 2) continue;
    const uint64_t *input = crpx_bipartition_words (splits[i], NULL);
    uint64_t flip = (input[0] & 1) ? UINT64_MAX : 0;
    for (size_t w = 0; w < model->words; ++w) mask[w] = input[w] ^ flip;
    mask[model->words - 1] &= tail;
    size_t id;
    status = intern_mask (model, mask, &id);
    if (status != CRPX_OK) break;
    model->weights[id] += weight;
    if (!isfinite (model->weights[id]) || model->weights[id] > total_weight) status = CRPX_ERROR_INVALID_ARGUMENT;
  }
  free (mask);
  return finish_summary (model, status, out);
}

void
crpx_tree_summary_free (crpx_tree_summary *model)
{
  if (!model) return;
  for (size_t i = 0; i < model->taxa; i++) free (model->labels ? model->labels[i] : NULL);
  for (size_t i = 0; i < model->entries; i++)
    if (model->entry) { crpx_tree_free (model->entry[i].tree); free (model->entry[i].features); }
  free (model->labels);
  free (model->label_order);
  free (model->entry);
  free (model->bits);
  free (model->sizes);
  free (model->weights);
  free (model->division);
  free (model->feature_ids);
  free (model->mask_slots);
  free (model->seen);
  free (model->heads);
  free (model->division_slots);
  free (model->topology);
  free (model);
}
bool
crpx_tree_summary_is_rooted (const crpx_tree_summary *model)
{ return model && model->rooted; }
size_t
crpx_tree_summary_taxa (const crpx_tree_summary *model)
{ return model ? model->taxa : 0; }
size_t
crpx_tree_summary_entries (const crpx_tree_summary *model)
{ return model ? model->entries : 0; }
const crpx_tree *
crpx_tree_summary_entry (const crpx_tree_summary *model, size_t index)
{ return model && index < model->entries ? model->entry[index].tree : NULL; }
double
crpx_tree_summary_entry_weight (const crpx_tree_summary *model, size_t index)
{ return model && index < model->entries ? model->entry[index].weight : NAN; }
const char *
crpx_tree_summary_label (const crpx_tree_summary *model, size_t taxon)
{ return model && taxon < model->taxa ? model->labels[taxon] : NULL; }
double
crpx_tree_summary_total_weight (const crpx_tree_summary *model)
{ return model ? model->total : 0; }

uint64_t
crpx_tree_summary_sample_count (const crpx_tree_summary *model)
{ return model ? model->samples : 0; }

bool
crpx_tree_summary_has_ccp (const crpx_tree_summary *model)
{ return model && model->binary && model->entries; }

size_t
crpx_tree_summary_component_count (const crpx_tree_summary *model)
{ return model ? model->masks : 0; }

size_t
crpx_tree_summary_full_component (const crpx_tree_summary *model)
{ return model ? model->full : SIZE_MAX; }

size_t
crpx_tree_summary_find_component (const crpx_tree_summary *model, const uint64_t *mask, size_t words)
{
  if (!model || !mask || words != model->words) return SIZE_MAX;
  size_t slot = (size_t)mask_hash (mask, words) & (model->mask_slot_capacity - 1);
  while (model->mask_slots[slot]) {
    size_t id = model->mask_slots[slot] - 1;
    if (!memcmp (mask, mask_at (model, id), words * sizeof (*mask))) return id;
    slot = (slot + 1) & (model->mask_slot_capacity - 1);
  }
  return SIZE_MAX;
}

crpx_status
crpx_tree_summary_component (const crpx_tree_summary *model, size_t id, crpx_tree_component *out)
{
  if (!model || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (id >= model->masks) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *out =
      (crpx_tree_component){mask_at (model, id), model->words, model->sizes[id], model->heads[id], model->weights[id]};
  return CRPX_OK;
}

crpx_status
crpx_tree_summary_division (const crpx_tree_summary *model, size_t id, crpx_tree_division *out)
{
  if (!model || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (id >= model->divisions) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  const summary_division *d = model->division + id;
  *out = (crpx_tree_division){d->parent, d->left,   d->right,
                              d->next,   d->weight, model->binary ? d->weight / model->weights[d->parent] : NAN};
  return CRPX_OK;
}

size_t
crpx_tree_summary_feature_count (const crpx_tree_summary *model)
{ return model ? model->features : 0; }
const uint64_t *
crpx_tree_summary_feature_words (const crpx_tree_summary *model, size_t feature, size_t *words)
{
  if (words) *words = model ? model->words : 0;
  return model && feature < model->features ? mask_at (model, model->feature_ids[feature]) : NULL;
}
double
crpx_tree_summary_feature_support (const crpx_tree_summary *model, size_t feature)
{ return model && feature < model->features ? model->weights[model->feature_ids[feature]] / model->total : NAN; }
double
crpx_tree_summary_feature_log_support (const crpx_tree_summary *model, size_t feature)
{
  if (!model || feature >= model->features) return (CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE), NAN);
  return log (model->weights[model->feature_ids[feature]]) - log (model->total);
}
size_t
crpx_tree_summary_feature_size (const crpx_tree_summary *model, size_t feature)
{ return model && feature < model->features ? model->sizes[model->feature_ids[feature]] : 0; }

/* Reconstruct the inclusion hierarchy once, attaching each singleton/cluster to its smallest strict containing cluster. */
static crpx_status
build_tree_from_components (const crpx_tree_summary *model, const size_t *selected, size_t count, crpx_tree **out)
{
  size_t capacity = count + model->taxa + 1;
  if (capacity < count || capacity > SIZE_MAX / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *ids = malloc (capacity * sizeof (*ids));
  crpx_node_id *nodes = malloc (capacity * sizeof (*nodes));
  if (!ids || !nodes) { free (ids); free (nodes); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  size_t used = 0;
  ids[used++] = model->full;
  for (size_t i = 0; i < count; i++) {
    bool duplicate = false;
    for (size_t j = 0; j < used; j++) if (ids[j] == selected[i]) duplicate = true;
    if (!duplicate) ids[used++] = selected[i];
  }
  for (size_t i = 0; i < model->masks; i++) if (model->sizes[i] == 1 && i != model->full) ids[used++] = i;
  for (size_t i = 1; i < used; i++) {
    size_t value = ids[i], j = i;
    while (j && (model->sizes[value] > model->sizes[ids[j - 1]] ||
                 (model->sizes[value] == model->sizes[ids[j - 1]] && mask_compare (model, value, ids[j - 1]) < 0))) {
      ids[j] = ids[j - 1];
      j--;
    }
    ids[j] = value;
  }
  crpx_status status = crpx_tree_new (out);
  for (size_t i = 0; status == CRPX_OK && i < used; i++) {
    size_t parent = 0;
    if (i) {
      for (size_t j = 1; j < i; j++)
        if (model->sizes[ids[j]] < model->sizes[ids[parent]] && contains (model, ids[j], ids[i])) parent = j;
      if (!contains (model, ids[parent], ids[i])) { status = CRPX_ERROR_TOPOLOGY; break; }
    }
    status = crpx_tree_add_node (*out, i ? nodes[parent] : CRPX_NODE_NONE, nodes + i);
    if (status == CRPX_OK && model->sizes[ids[i]] == 1) {
      const uint64_t *mask = mask_at (model, ids[i]);
      size_t taxon = 0;
      while (!((mask[taxon / 64] >> (taxon % 64)) & 1)) taxon++;
      status = crpx_tree_set_label (*out, nodes[i], model->labels[taxon]);
    }
  }
  if (status == CRPX_OK) status = crpx_tree_set_rooted (*out, model->rooted);
  if (status != CRPX_OK) { crpx_tree_free (*out); *out = NULL; }
  free (ids);
  free (nodes);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_summary_build_tree_from_features (const crpx_tree_summary *model, const size_t *features, size_t count,
                                            crpx_tree **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || (count && !features)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *ids = malloc ((count ? count : 1) * sizeof (*ids));
  if (!ids) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status status = CRPX_OK;
  for (size_t i = 0; i < count; i++) {
    if (features[i] >= model->features) { status = CRPX_ERROR_OUT_OF_RANGE; break; }
    ids[i] = model->feature_ids[features[i]];
    for (size_t j = 0; j < i; j++) if (!compatible (model, ids[i], ids[j])) { status = CRPX_ERROR_TOPOLOGY; break; }
    if (status != CRPX_OK) break;
  }
  if (status == CRPX_OK) status = build_tree_from_components (model, ids, count, out);
  free (ids);
  return CRPX_REPORT_STATUS (status);
}

static bool
prefer_entry_on_tie (const crpx_tree_summary *model, size_t first, size_t second)
{
  if (second == SIZE_MAX) return true;
  const summary_entry *a = model->entry + first, *b = model->entry + second;
  size_t common = a->count < b->count ? a->count : b->count;
  for (size_t i = 0; i < common; i++) {
    int comparison = mask_compare (model, a->features[i], b->features[i]);
    if (comparison) return comparison < 0;
  }
  return a->count > b->count;
}

/* A signature is the sorted set of interned nontrivial feature IDs. Hash collisions are always checked against the complete signature. */
static uint64_t
topology_hash (const summary_entry *entry)
{
  uint64_t hash = UINT64_C (1469598103934665603) ^ (uint64_t)entry->count;
  for (size_t i = 0; i < entry->count; i++) {
    uint64_t value = (uint64_t)entry->features[i];
    value ^= value >> 30;
    value *= UINT64_C (0xbf58476d1ce4e5b9);
    value ^= value >> 27;
    value *= UINT64_C (0x94d049bb133111eb);
    hash = (hash ^ value ^ (value >> 31)) * UINT64_C (1099511628211);
  }
  return hash;
}
static int
topology_weight_order (const void *first, const void *second)
{
  const summary_topology *a = first, *b = second;
  if (a->weight != b->weight) return a->weight > b->weight ? -1 : 1;
  return (a->representative > b->representative) - (a->representative < b->representative);
}
static crpx_status
prepare_topologies (crpx_tree_summary *model)
{
  size_t capacity = 8;
  while (capacity / 2 < model->entries) {
    if (capacity > SIZE_MAX / 2 / sizeof (size_t)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    capacity *= 2;
  }
  size_t *slots = calloc (capacity, sizeof (*slots));
  uint64_t *hashes = malloc (model->entries * sizeof (*hashes));
  model->topology = calloc (model->entries, sizeof (*model->topology));
  if (!slots || !hashes || !model->topology) {
    free (slots);
    free (hashes);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < model->entries; i++) if (model->entry[i].weight > 0) {
    const summary_entry *entry = model->entry + i;
    uint64_t hash = topology_hash (entry);
    size_t slot = (size_t)hash & (capacity - 1);
    while (slots[slot]) {
      size_t group = slots[slot] - 1;
      const summary_entry *other = model->entry + model->topology[group].representative;
      if (hashes[group] == hash && entry->count == other->count &&
          (!entry->count || !memcmp (entry->features, other->features, entry->count * sizeof (size_t))))
        break;
      slot = (slot + 1) & (capacity - 1);
    }
    if (!slots[slot]) {
      size_t group = model->topologies++;
      slots[slot] = group + 1;
      hashes[group] = hash;
      model->topology[group].representative = i;
    }
    model->entry[i].group = slots[slot] - 1;
    model->topology[slots[slot] - 1].weight += entry->weight;
  }
  free (hashes);
  qsort (model->topology, model->topologies, sizeof (*model->topology), topology_weight_order);
  /* Reuse the hash slots to translate each group ID into its new frequency rank. */
  for (size_t i = 0; i < model->topologies; ++i) slots[model->entry[model->topology[i].representative].group] = i;
  for (size_t i = 0; i < model->entries; ++i)
    if (model->entry[i].weight > 0) model->entry[i].group = slots[model->entry[i].group];
  free (slots);
  model->map_entry = model->topology[0].representative;
  double cumulative = 0;
  for (size_t i = 0; i < model->topologies; i++) {
    summary_topology *group = model->topology + i;
    double probability = group->weight / model->total;
    if (probability > 0) model->topology_entropy -= probability * (log (group->weight) - log (model->total));
    cumulative += probability;
    group->cumulative = fmin (1, cumulative);
    if (group->weight == model->topology[0].weight &&
        prefer_entry_on_tie (model, group->representative, model->map_entry))
      model->map_entry = group->representative;
  }
  return CRPX_OK;
}

crpx_status
crpx_tree_summary_find_entry_by_quantile (const crpx_tree_summary *model, double quantile, size_t *entry,
                                          double *log_frequency)
{
  if (!model || !entry || !(quantile >= 0 && quantile < 1)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!model->entries) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  /* The first strictly larger prefix bypasses zero weights. Bound any upward rounding. */
  double threshold = quantile * model->total;
  if (threshold >= model->total) threshold = nextafter (model->total, 0);
  size_t low = 0, high = model->entries;
  while (low < high) {
    size_t mid = low + (high - low) / 2;
    if (model->entry[mid].cumulative <= threshold) low = mid + 1;
    else high = mid;
  }
  *entry = low;
  if (log_frequency) *log_frequency = log (model->topology[model->entry[low].group].weight) - log (model->total);
  return CRPX_OK;
}

static double
entry_log_credibility (const crpx_tree_summary *model, const summary_entry *entry)
{
  double value = 0;
  for (size_t i = 0; i < entry->count; i++) value += (log (model->weights[entry->features[i]]) - log (model->total));
  return value;
}
/* Quartet preparation and scoring retain the source indices while trial topologies are replaced. */
static crpx_status
quartet_candidate_score (const crpx_tree_summary *model, const crpx_tree *tree, crpx_quartet_index *const *indices,
                         crpx_node_id *tips, double *score)
{
  for (size_t n = 0; n < crpx_tree_node_count (tree); n++)
    if (crpx_tree_first_child (tree, (crpx_node_id)n) == CRPX_NODE_NONE)
      tips[crpx_tree_summary_find_label_index (model, crpx_tree_get_label (tree, (crpx_node_id)n))] = (crpx_node_id)n;
  crpx_quartet_index *candidate = NULL;
  crpx_status status = crpx_quartet_index_new (tree, tips, model->taxa, &candidate);
  double value = 0;
  for (size_t j = 0; j < model->entries && status == CRPX_OK; j++) if (indices[j]) {
    crpx_quartet_counts result;
    status = crpx_quartet_index_compare (candidate, indices[j], &result);
    if (status == CRPX_OK) value += model->entry[j].weight / model->total * (double)result.resolved_agreement;
  }
  crpx_quartet_index_free (candidate);
  if (status == CRPX_OK) *score = value;
  return CRPX_REPORT_STATUS (status);
}
static crpx_status
select_quartet_tree (const crpx_tree_summary *model, bool search, size_t max_moves, bool *local_optimum,
                     crpx_tree **out, double *score)
{
  if (search && !model->binary) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_quartet_index **indices = calloc (model->entries, sizeof (*indices));
  crpx_node_id *tips = malloc (model->taxa * sizeof (*tips));
  if (!indices || !tips) { free (indices); free (tips); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  crpx_status status = CRPX_OK;
  size_t best = SIZE_MAX;
  double best_score = -INFINITY;
  for (size_t i = 0; i < model->entries && status == CRPX_OK; i++) if (model->entry[i].weight) {
    const crpx_tree *tree = model->entry[i].tree;
    for (size_t n = 0; n < crpx_tree_node_count (tree); n++)
      if (crpx_tree_first_child (tree, (crpx_node_id)n) == CRPX_NODE_NONE)
        tips[crpx_tree_summary_find_label_index (model, crpx_tree_get_label (tree, (crpx_node_id)n))] = (crpx_node_id)n;
    status = crpx_quartet_index_new (tree, tips, model->taxa, indices + i);
  }
  for (size_t i = 0; i < model->entries && status == CRPX_OK; i++) if (indices[i]) {
    double value = 0;
    for (size_t j = 0; j < model->entries && status == CRPX_OK; j++)
      if (indices[j]) {
        crpx_quartet_counts result;
        status = crpx_quartet_index_compare (indices[i], indices[j], &result);
        if (status == CRPX_OK) value += model->entry[j].weight / model->total * (double)result.resolved_agreement;
      }
    if (value > best_score || (value == best_score && prefer_entry_on_tie (model, i, best))) {
      best = i;
      best_score = value;
    }
  }
  crpx_tree *current = NULL;
  bool optimum = false;
  if (status == CRPX_OK)
    status = search ? crpx_tree_summary_orient (model, model->entry[best].tree, &current)
                    : crpx_tree_clone (model->entry[best].tree, &current);
  size_t moves = 0;
  while (status == CRPX_OK && search && (!max_moves || moves < max_moves)) {
    crpx_tree *next = NULL;
    double next_score = best_score;
    size_t nodes = crpx_tree_node_count (current);
    for (size_t n = 0; n < nodes && status == CRPX_OK; n++) {
      crpx_node_id node = (crpx_node_id)n, parent = crpx_tree_parent (current, node);
      crpx_node_id first = crpx_tree_first_child (current, node);
      if (parent == CRPX_NODE_NONE || first == CRPX_NODE_NONE) continue;
      crpx_node_id second = crpx_tree_next_sibling (current, first);
      if (second == CRPX_NODE_NONE || crpx_tree_next_sibling (current, second) != CRPX_NODE_NONE) continue;
      crpx_node_id sibling = crpx_tree_first_child (current, parent);
      if (sibling == node) sibling = crpx_tree_next_sibling (current, sibling);
      if (sibling == CRPX_NODE_NONE) continue;
      crpx_node_id opposite_first = crpx_tree_first_child (current, sibling);
      crpx_node_id opposite_second =
          opposite_first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (current, opposite_first);
      bool root_bridge = parent == crpx_tree_root (current) && opposite_second != CRPX_NODE_NONE &&
                         crpx_tree_next_sibling (current, opposite_second) == CRPX_NODE_NONE;
      /* The degree-two storage root subdivides one unrooted edge. Its two genuine NNI alternatives exchange branches across that bridge. */
      for (unsigned alternative = 0; alternative < (root_bridge ? 4u : 2u) && status == CRPX_OK; alternative++) {
        crpx_tree *trial = NULL;
        double trial_score = -INFINITY;
        crpx_node_id left = alternative < 2 ? (alternative ? second : first) : first;
        crpx_node_id right = alternative < 2 ? sibling : (alternative == 2 ? opposite_first : opposite_second);
        status = crpx_tree_clone (current, &trial);
        if (status == CRPX_OK) status = crpx_tree_swap_subtrees (trial, left, right);
        if (status == CRPX_OK) status = quartet_candidate_score (model, trial, indices, tips, &trial_score);
        if (status == CRPX_OK && trial_score > next_score + 8 * DBL_EPSILON * fmax (1, fabs (next_score))) {
          crpx_tree_free (next);
          next = trial;
          next_score = trial_score;
        } else crpx_tree_free (trial);
      }
    }
    if (status != CRPX_OK) { crpx_tree_free (next); break; }
    if (!next) { optimum = true; break; }
    crpx_tree_free (current);
    current = next;
    best_score = next_score;
    moves++;
  }
  if (status == CRPX_OK) {
    status = crpx_tree_set_rooted (current, search ? false : model->rooted);
    if (status == CRPX_OK && search && model->rooted)
      crpx_diagnostic_message (
          CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
          "Quartet reconstruction optimises unrooted relationships without a root constraint; its result is logically unrooted");
    if (status == CRPX_OK) {
      *out = current;
      current = NULL;
      if (score) *score = best_score;
      if (local_optimum) *local_optimum = optimum;
    }
  }
  crpx_tree_free (current);
  for (size_t i = 0; i < model->entries; i++) crpx_quartet_index_free (indices[i]);
  free (indices);
  free (tips);
  return CRPX_REPORT_STATUS (status);
}

/* Extended consensus and stochastic draws differ only in their priorities. */
crpx_status
crpx_tree_summary_build_greedy_consensus (const crpx_tree_summary *model, const double *priorities, crpx_tree **out,
                                          double *score)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t n = model->features;
  if (n > SIZE_MAX / sizeof (summary_order)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  summary_order *order = malloc ((n ? n : 1) * sizeof (*order));
  size_t *selected = malloc (model->taxa * sizeof (*selected));
  if (!order || !selected) { free (order); free (selected); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  for (size_t i = 0; i < n; ++i) {
    size_t id = model->feature_ids[i];
    double priority = priorities ? priorities[i] : model->weights[id];
    if (!isfinite (priority)) {
      free (order);
      free (selected);
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    }
    order[i] = (summary_order){id, model->sizes[id], model->words, mask_at (model, id), priority};
  }
  qsort (order, n, sizeof (*order), order_weight);
  size_t count = 0;
  double value = 0;
  for (size_t i = 0; i < n; ++i) {
    size_t feature = order[i].id;
    bool allowed = true;
    for (size_t j = 0; j < count; ++j) if (!compatible (model, feature, selected[j])) { allowed = false; break; }
    /* A nested or disjoint family has at most taxa-2 nontrivial proper subsets. */
    if (allowed) { selected[count++] = feature; value += model->weights[feature] / model->total; }
  }
  crpx_status status = build_tree_from_components (model, selected, count, out);
  if (status == CRPX_OK && score) *score = value;
  free (order);
  free (selected);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_summary_build_tree (const crpx_tree_summary *model, crpx_tree_summary_method method, crpx_tree **out,
                              double *score)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || method < CRPX_SUMMARY_EXTENDED || method > CRPX_SUMMARY_CCP_MAP)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if ((!model->entries && method != CRPX_SUMMARY_EXTENDED) ||
      (method == CRPX_SUMMARY_CCP_MAP && !crpx_tree_summary_has_ccp (model)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (method == CRPX_SUMMARY_QUARTET || method == CRPX_SUMMARY_QUARTET_OBSERVED)
    return select_quartet_tree (model, method == CRPX_SUMMARY_QUARTET, 0, NULL, out, score);
  if (method == CRPX_SUMMARY_MAP) {
    crpx_status status = crpx_tree_clone (model->entry[model->map_entry].tree, out);
    if (status == CRPX_OK && score) *score = model->topology[0].weight / model->total;
    return CRPX_REPORT_STATUS (status);
  }
  if (method == CRPX_SUMMARY_MCC) {
    if (!model->binary) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    size_t best = SIZE_MAX;
    double value = -INFINITY;
    for (size_t i = 0; i < model->entries; i++) if (model->entry[i].weight) {
      double candidate = entry_log_credibility (model, model->entry + i);
      bool prefer = candidate > value || (candidate == value && prefer_entry_on_tie (model, i, best));
      if (prefer) { best = i; value = candidate; }
    }
    crpx_status status = crpx_tree_clone (model->entry[best].tree, out);
    if (status == CRPX_OK && score) *score = value;
    return CRPX_REPORT_STATUS (status);
  }
  if (method == CRPX_SUMMARY_EXTENDED) return crpx_tree_summary_build_greedy_consensus (model, NULL, out, score);
  size_t *selected = malloc (model->taxa * sizeof (*selected));
  if (!selected) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  size_t count = 0;
  double value = 0;
  crpx_status status = CRPX_OK;
  /* Visit components in increasing size so each candidate division can reuse both optimal
     child scores. Store its index for reconstruction, along with the count needed for MrHIPSTR. */
  size_t components = model->masks;
  size_t *order = malloc (components * sizeof (*order)), *best_division = malloc (components * sizeof (*best_division));
  size_t *majority_count = calloc (components, sizeof (*majority_count)),
         *stack = malloc (components * sizeof (*stack));
  double *best = malloc (components * sizeof (*best));
  if (!order || !best_division || !majority_count || !stack || !best) {
    free (order);
    free (best_division);
    free (majority_count);
    free (stack);
    free (best);
    free (selected);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < components; i++) {
    order[i] = i;
    best_division[i] = SIZE_MAX;
    best[i] = model->sizes[i] == 1 ? 0 : -INFINITY;
  }
  status = sort_component_ids (model, order, components, true);
  if (status != CRPX_OK) {
    free (order);
    free (best_division);
    free (majority_count);
    free (stack);
    free (best);
    free (selected);
    return status;
  }
  for (size_t i = 0; i < components; i++) {
    size_t parent = order[i];
    if (model->sizes[parent] == 1) continue;
    bool is_feature = nontrivial (model, parent);
    double log_support = is_feature ? (log (model->weights[parent]) - log (model->total)) : 0;
    size_t has_majority = is_feature && model->weights[parent] > .5 * model->total;
    for (size_t j = model->heads[parent]; j != SIZE_MAX; j = model->division[j].next) {
      const summary_division *division = model->division + j;
      if (division->parent != parent || !isfinite (best[division->left]) || !isfinite (best[division->right])) continue;
      /* HIPSTR adds log support for the parent clade or split. CCD1 adds the log probability
         of this pair of children conditional on the parent. */
      double local_score =
          method == CRPX_SUMMARY_CCP_MAP ? log (division->weight) - log (model->weights[parent]) : log_support;
      double candidate = local_score + best[division->left] + best[division->right];
      size_t majority_features = has_majority + majority_count[division->left] + majority_count[division->right];
      bool better = best_division[parent] == SIZE_MAX;
      if (method == CRPX_SUMMARY_MRHIPSTR && majority_features != majority_count[parent])
        better = majority_features > majority_count[parent];
      else if (candidate != best[parent]) better = candidate > best[parent];
      else if (best_division[parent] != SIZE_MAX) {
        const summary_division *old = model->division + best_division[parent];
        int comparison = mask_compare (model, division->left, old->left);
        better = comparison < 0 || (!comparison && mask_compare (model, division->right, old->right) < 0);
      }
      if (better) {
        best_division[parent] = j;
        best[parent] = candidate;
        majority_count[parent] = majority_features;
      }
    }
  }
  if (!isfinite (best[model->full])) status = CRPX_ERROR_UNSUPPORTED;
  else {
    value = best[model->full];
    size_t pending = 0;
    stack[pending++] = model->full;
    while (pending) {
      size_t parent = stack[--pending];
      if (nontrivial (model, parent)) selected[count++] = parent;
      if (best_division[parent] != SIZE_MAX) {
        const summary_division *division = model->division + best_division[parent];
        stack[pending++] = division->right;
        stack[pending++] = division->left;
      }
    }
  }
  free (order);
  free (best_division);
  free (majority_count);
  free (stack);
  free (best);
  if (status == CRPX_OK) status = build_tree_from_components (model, selected, count, out);
  if (status == CRPX_OK && score) *score = value;
  free (selected);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_summary_optimise_quartets_nni (const crpx_tree_summary *model, size_t max_moves, bool *local_optimum,
                                         crpx_tree **out, double *score)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!model->entries) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  return select_quartet_tree (model, true, max_moves, local_optimum, out, score);
}

crpx_status
crpx_tree_summary_diagnose (const crpx_tree_summary *model, double requested_coverage,
                            crpx_tree_summary_diagnostics *out)
{
  if (!model || !out || !isfinite (requested_coverage) || requested_coverage <= 0 || requested_coverage > 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!model->entries) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_tree_summary_diagnostics result = {.entries = model->entries,
                                          .total_weight = model->total,
                                          .unique_topologies = model->topologies,
                                          .leading_frequency = model->topology[0].weight / model->total,
                                          .entropy = model->topology_entropy,
                                          .effective_topologies = exp (model->topology_entropy)};
  /* Full coverage includes every positive weight even when normalisation underflows. */
  size_t low = 0, high = model->topologies;
  if (requested_coverage < 1) {
    while (low < high) {
      size_t middle = low + (high - low) / 2;
      if (model->topology[middle].cumulative >= requested_coverage) high = middle;
      else low = middle + 1;
    }
    result.credible_entries = low < model->topologies ? low + 1 : model->topologies;
  } else result.credible_entries = model->topologies;
  result.coverage = model->topology[result.credible_entries - 1].cumulative;
  if (requested_coverage == 1) result.coverage = 1;
  *out = result;
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
size_t
crpx_tree_summary_label_index (const crpx_tree_summary *model, const char *label)
{ return crpx_tree_summary_find_label_index (model, label); }

crpx_status
crpx_tree_summary_from_features (const crpx_tree_summary *model, const size_t *features, size_t count, crpx_tree **out)
{ return crpx_tree_summary_build_tree_from_features (model, features, count, out); }

crpx_status
crpx_tree_summary_entry_quantile (const crpx_tree_summary *model, double quantile, size_t *entry, double *log_frequency)
{ return crpx_tree_summary_find_entry_by_quantile (model, quantile, entry, log_frequency); }

crpx_status
crpx_tree_summary_greedy_consensus (const crpx_tree_summary *model, const double *priorities, crpx_tree **out,
                                    double *score)
{ return crpx_tree_summary_build_greedy_consensus (model, priorities, out, score); }

crpx_status
crpx_tree_summary_estimate (const crpx_tree_summary *model, crpx_tree_summary_method method, crpx_tree **out,
                            double *score)
{ return crpx_tree_summary_build_tree (model, method, out, score); }

crpx_status
crpx_tree_summary_quartet_search (const crpx_tree_summary *model, size_t max_moves, bool *local_optimum,
                                  crpx_tree **out, double *score)
{ return crpx_tree_summary_optimise_quartets_nni (model, max_moves, local_optimum, out, score); }
