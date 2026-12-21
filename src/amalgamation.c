/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Szöllősi et al. (2013), Efficient Exploration of the Space of Reconciled Gene Trees, doi:10.1093/sysbio/syt054. Only the empirical
   conditional-clade component is implemented here. */
/* Build a conditional-clade distribution from sampled trees; evaluate and sample amalgamated gene trees. */
#include "amalgamation.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
  size_t left, right;
  long double count;
} clade_split;
typedef struct {
  uint64_t *mask;
  long double count;
  size_t taxon, split_count, split_capacity;
  clade_split *splits;
} conditional_clade;
struct crpx_amalgamation {
  size_t taxa, words, clade_count, clade_capacity, root;
  uint64_t samples;
  long double total_weight;
  char **labels;
  conditional_clade *clades;
  size_t *clade_slots, slot_capacity;
};
struct crpx_amalgamation_workspace {
  uint64_t *masks;
  size_t *clades;
  size_t node_capacity, mask_capacity;
  crpx_tree_workspace *traversal;
};

void
crpx_amalgamation_workspace_clear (crpx_amalgamation_workspace *workspace)
{
  if (!workspace) return;
  free (workspace->masks);
  free (workspace->clades);
  crpx_tree_workspace_free (workspace->traversal);
  memset (workspace, 0, sizeof (*workspace));
}

void
crpx_amalgamation_workspace_free (crpx_amalgamation_workspace *workspace)
{
  if (!workspace) return;
  crpx_amalgamation_workspace_clear (workspace);
  free (workspace);
}

crpx_status
crpx_amalgamation_workspace_new (crpx_amalgamation_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}

void
crpx_amalgamation_free (crpx_amalgamation *model)
{
  if (!model) return;
  for (size_t i = 0; i < model->clade_count; i++) { free (model->clades[i].mask); free (model->clades[i].splits); }
  if (model->labels)
    for (size_t i = 0; i < model->taxa; i++) free (model->labels[i]);
  free (model->labels);
  free (model->clades);
  free (model->clade_slots);
  free (model);
}

size_t
crpx_amalgamation_taxa (const crpx_amalgamation *model)
{
  return model ? model->taxa : 0;
}
size_t
crpx_amalgamation_clades (const crpx_amalgamation *model)
{
  return model ? model->clade_count : 0;
}
uint64_t
crpx_amalgamation_samples (const crpx_amalgamation *model)
{
  return model ? model->samples : 0;
}

static crpx_status
prepare_tree (const crpx_amalgamation *model, const crpx_tree *tree, const crpx_node_id *tips,
              crpx_amalgamation_workspace *workspace)
{
  size_t nodes = crpx_tree_node_count (tree);
  crpx_status status;
  if (tree && !crpx_tree_is_rooted (tree)) return crpx_tree_require_rooted (tree);
  if (!tree || !tips || crpx_tree_leaf_count (tree) != model->taxa)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (nodes > SIZE_MAX / model->words / sizeof (uint64_t) || nodes > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (nodes > workspace->node_capacity) {
    size_t *clades = realloc (workspace->clades, nodes * sizeof (*clades));
    if (!clades) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->clades = clades;
    workspace->node_capacity = nodes;
  }
  size_t mask_words = nodes * model->words;
  if (mask_words > workspace->mask_capacity) {
    uint64_t *masks = realloc (workspace->masks, mask_words * sizeof (*masks));
    if (!masks) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    workspace->masks = masks;
    workspace->mask_capacity = mask_words;
  }
  if (!workspace->traversal) {
    status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace->traversal);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  status = crpx_tree_workspace_refresh (workspace->traversal, tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  memset (workspace->masks, 0, mask_words * sizeof (*workspace->masks));
  for (size_t i = 0; i < nodes; i++) workspace->clades[i] = SIZE_MAX;
  for (size_t taxon = 0; taxon < model->taxa; taxon++) {
    crpx_node_id node = tips[taxon];
    if (node >= nodes || crpx_tree_first_child (tree, node) != CRPX_NODE_NONE || workspace->clades[node] != SIZE_MAX)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    workspace->clades[node] = taxon;
    workspace->masks[(size_t)node * model->words + taxon / 64] |= UINT64_C (1) << (taxon % 64);
  }
  const crpx_node_id *order = crpx_tree_workspace_postorder (workspace->traversal);
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = order[i], left = crpx_tree_first_child (tree, node);
    if (left == CRPX_NODE_NONE) continue;
    crpx_node_id right = crpx_tree_next_sibling (tree, left);
    if (right == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, right) != CRPX_NODE_NONE)
      return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
    for (size_t word = 0; word < model->words; word++)
      workspace->masks[(size_t)node * model->words + word] =
          workspace->masks[(size_t)left * model->words + word] | workspace->masks[(size_t)right * model->words + word];
  }
  return CRPX_OK;
}

/* Open-addressed interning keeps repeated clade queries proportional to packed mask size rather than the number of observed clades. */
static uint64_t
mask_hash (const uint64_t *mask, size_t words)
{
  uint64_t hash = UINT64_C (0xcbf29ce484222325);
  for (size_t i = 0; i < words; i++) {
    uint64_t value = mask[i];
    value ^= value >> 30;
    value *= UINT64_C (0xbf58476d1ce4e5b9);
    value ^= value >> 27;
    value *= UINT64_C (0x94d049bb133111eb);
    hash = (hash ^ (value ^ (value >> 31))) * UINT64_C (0x100000001b3);
  }
  return hash;
}

static size_t
find_clade (const crpx_amalgamation *model, const uint64_t *mask)
{
  if (!model->slot_capacity) return SIZE_MAX;
  size_t slot = (size_t)mask_hash (mask, model->words) & (model->slot_capacity - 1);
  while (model->clade_slots[slot] != SIZE_MAX) {
    size_t id = model->clade_slots[slot];
    if (!memcmp (model->clades[id].mask, mask, model->words * sizeof (*mask))) return id;
    slot = (slot + 1) & (model->slot_capacity - 1);
  }
  return SIZE_MAX;
}

static crpx_status
reserve_clade_slots (crpx_amalgamation *model)
{
  if (model->clade_count < model->slot_capacity / 2) return CRPX_OK;
  size_t capacity = model->slot_capacity ? model->slot_capacity * 2 : 16;
  if (capacity < model->slot_capacity || capacity > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *slots = malloc (capacity * sizeof (*slots));
  if (!slots) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < capacity; i++) slots[i] = SIZE_MAX;
  for (size_t id = 0; id < model->clade_count; id++) {
    size_t slot = (size_t)mask_hash (model->clades[id].mask, model->words) & (capacity - 1);
    while (slots[slot] != SIZE_MAX) slot = (slot + 1) & (capacity - 1);
    slots[slot] = id;
  }
  free (model->clade_slots);
  model->clade_slots = slots;
  model->slot_capacity = capacity;
  return CRPX_OK;
}

static crpx_status
record_tree (crpx_amalgamation *model, const crpx_tree *tree, crpx_amalgamation_workspace *workspace,
             long double weight)
{
  size_t nodes = crpx_tree_node_count (tree);
  const crpx_node_id *order = crpx_tree_workspace_postorder (workspace->traversal);
  for (size_t i = 0; i < nodes; i++) {
    crpx_node_id node = order[i], left = crpx_tree_first_child (tree, node);
    const uint64_t *mask = workspace->masks + (size_t)node * model->words;
    size_t clade_id = find_clade (model, mask);
    if (clade_id == SIZE_MAX) {
      crpx_status status = reserve_clade_slots (model);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (model->clade_count == model->clade_capacity) {
        size_t capacity = model->clade_capacity ? model->clade_capacity * 2 : 16;
        if (capacity < model->clade_capacity || capacity > SIZE_MAX / sizeof (conditional_clade))
          return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
        conditional_clade *grown = realloc (model->clades, capacity * sizeof (*grown));
        if (!grown) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
        model->clades = grown;
        model->clade_capacity = capacity;
      }
      clade_id = model->clade_count++;
      conditional_clade *clade = model->clades + clade_id;
      memset (clade, 0, sizeof (*clade));
      clade->taxon = left == CRPX_NODE_NONE ? workspace->clades[node] : SIZE_MAX;
      clade->mask = malloc (model->words * sizeof (*mask));
      if (!clade->mask) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
      memcpy (clade->mask, mask, model->words * sizeof (*mask));
      size_t slot = (size_t)mask_hash (mask, model->words) & (model->slot_capacity - 1);
      while (model->clade_slots[slot] != SIZE_MAX) slot = (slot + 1) & (model->slot_capacity - 1);
      model->clade_slots[slot] = clade_id;
    }
    conditional_clade *clade = model->clades + clade_id;
    clade->count += weight;
    if (left != CRPX_NODE_NONE) {
      crpx_node_id right = crpx_tree_next_sibling (tree, left);
      size_t first = workspace->clades[left], second = workspace->clades[right];
      if (first > second) { size_t swap = first; first = second; second = swap; }
      size_t split = 0;
      for (; split < clade->split_count; split++)
        if (clade->splits[split].left == first && clade->splits[split].right == second) break;
      if (split == clade->split_count) {
        if (clade->split_count == clade->split_capacity) {
          size_t capacity = clade->split_capacity ? clade->split_capacity * 2 : 2;
          if (capacity < clade->split_capacity || capacity > SIZE_MAX / sizeof (clade_split))
            return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
          clade_split *grown = realloc (clade->splits, capacity * sizeof (*grown));
          if (!grown) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
          clade->splits = grown;
          clade->split_capacity = capacity;
        }
        clade->splits[split] = (clade_split){first, second, 0};
        clade->split_count++;
      }
      clade->splits[split].count += weight;
    }
    workspace->clades[node] = clade_id;
  }
  model->root = workspace->clades[crpx_tree_root (tree)];
  return CRPX_OK;
}

static crpx_status
amalgamation_new (const crpx_tree *const *trees, const crpx_node_id *const *tip_nodes, size_t tree_count, size_t taxa,
                  const char *const *labels, const uint64_t *weights, const double *real_weights, bool real,
                  crpx_amalgamation **out)
{ /* Count observed clades and splits once, before evaluating or sampling trees. */
  crpx_amalgamation *model;
  crpx_amalgamation_workspace workspace = {0};
  crpx_status status = CRPX_OK;
  uint64_t samples = 0;
  long double total_weight = 0;
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!trees || !tip_nodes || !tree_count || !taxa || !labels) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (taxa > UINT32_MAX / 2 + (size_t)1 || taxa > SIZE_MAX / sizeof (char *))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < tree_count; i++) {
    long double weight = real ? (real_weights ? real_weights[i] : 1) : (weights ? weights[i] : 1);
    if (!isfinite (weight) || weight < 0 || (!real && !weight)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (!real) {
      uint64_t count = weights ? weights[i] : 1;
      if (samples > UINT64_MAX - count) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
      samples += count;
    }
    total_weight += weight;
    if (!isfinite (total_weight) || total_weight > DBL_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  if (!(total_weight > 0)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < taxa; i++) {
    if (!labels[i] || !*labels[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < i; j++)
      if (!strcmp (labels[i], labels[j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  model = calloc (1, sizeof (*model));
  if (!model) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  model->taxa = taxa;
  model->words = taxa / 64 + (taxa % 64 != 0);
  model->samples = samples;
  model->total_weight = total_weight;
  model->labels = calloc (taxa, sizeof (*model->labels));
  if (!model->labels) { crpx_amalgamation_free (model); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  for (size_t i = 0; i < taxa; i++) {
    size_t length = strlen (labels[i]) + 1;
    model->labels[i] = malloc (length);
    if (!model->labels[i]) { status = CRPX_ERROR_ALLOCATION; goto done; }
    memcpy (model->labels[i], labels[i], length);
  }
  for (size_t i = 0; i < tree_count; i++) {
    long double weight = real ? (real_weights ? real_weights[i] : 1) : (weights ? weights[i] : 1);
    if (!weight) continue;
    status = prepare_tree (model, trees[i], tip_nodes[i], &workspace);
    if (status == CRPX_OK) status = record_tree (model, trees[i], &workspace, weight);
    crpx_tree_workspace_reset (workspace.traversal);
    if (status != CRPX_OK) goto done;
  }
  *out = model;
  model = NULL;
done:
  crpx_amalgamation_workspace_clear (&workspace);
  crpx_amalgamation_free (model);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_amalgamation_new (const crpx_tree *const *trees, const crpx_node_id *const *tips, size_t count, size_t taxa,
                       const char *const *labels, const uint64_t *weights, crpx_amalgamation **out)
{
  return amalgamation_new (trees, tips, count, taxa, labels, weights, NULL, false, out);
}

crpx_status
crpx_amalgamation_new_weighted (const crpx_tree *const *trees, const crpx_node_id *const *tips, size_t count,
                                size_t taxa, const char *const *labels, const double *weights, crpx_amalgamation **out)
{
  return amalgamation_new (trees, tips, count, taxa, labels, NULL, weights, true, out);
}

double
crpx_amalgamation_total_weight (const crpx_amalgamation *model)
{
  return model ? (double)model->total_weight : 0;
}

const uint64_t *
crpx_amalgamation_clade_words (const crpx_amalgamation *model, size_t clade, size_t *words)
{
  if (words) *words = model ? model->words : 0;
  if (!model || clade >= model->clade_count) {
    CRPX_REPORT_STATUS (model ? CRPX_ERROR_OUT_OF_RANGE : CRPX_ERROR_INVALID_ARGUMENT);
    return NULL;
  }
  return model->clades[clade].mask;
}

double
crpx_amalgamation_clade_weight (const crpx_amalgamation *model, size_t clade)
{
  if (!model || clade >= model->clade_count) {
    CRPX_REPORT_STATUS (model ? CRPX_ERROR_OUT_OF_RANGE : CRPX_ERROR_INVALID_ARGUMENT);
    return NAN;
  }
  return (double)model->clades[clade].count;
}

size_t
crpx_amalgamation_split_count (const crpx_amalgamation *model, size_t clade)
{
  if (!model || clade >= model->clade_count) {
    CRPX_REPORT_STATUS (model ? CRPX_ERROR_OUT_OF_RANGE : CRPX_ERROR_INVALID_ARGUMENT);
    return 0;
  }
  return model->clades[clade].split_count;
}

crpx_status
crpx_amalgamation_split (const crpx_amalgamation *model, size_t clade, size_t split, size_t *left, size_t *right,
                         double *probability)
{
  if (!model || !left || !right || !probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (clade >= model->clade_count || split >= model->clades[clade].split_count)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  const clade_split *entry = model->clades[clade].splits + split;
  *left = entry->left;
  *right = entry->right;
  *probability = (double)(entry->count / model->clades[clade].count);
  return CRPX_OK;
}

crpx_status
crpx_amalgamation_log_probability (const crpx_amalgamation *model, const crpx_tree *tree, const crpx_node_id *tips,
                                   crpx_amalgamation_workspace *workspace, double *log_probability)
{ /* Multiply conditional split probabilities for the supplied topology in log space. */
  if (!model || !workspace || !log_probability) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = prepare_tree (model, tree, tips, workspace);
  double result = 0;
  if (status == CRPX_OK) {
    size_t nodes = crpx_tree_node_count (tree);
    const crpx_node_id *order = crpx_tree_workspace_postorder (workspace->traversal);
    for (size_t i = 0; i < nodes; i++) {
      crpx_node_id node = order[i], left = crpx_tree_first_child (tree, node);
      size_t clade_id = find_clade (model, workspace->masks + (size_t)node * model->words);
      workspace->clades[node] = clade_id;
      if (clade_id == SIZE_MAX) { result = -INFINITY; break; }
      if (left == CRPX_NODE_NONE) continue;
      crpx_node_id right = crpx_tree_next_sibling (tree, left);
      size_t first = workspace->clades[left], second = workspace->clades[right];
      if (first > second) { size_t swap = first; first = second; second = swap; }
      const conditional_clade *clade = model->clades + clade_id;
      size_t split = 0;
      for (; split < clade->split_count; split++)
        if (clade->splits[split].left == first && clade->splits[split].right == second) break;
      if (split == clade->split_count) { result = -INFINITY; break; }
      result += (double)(logl (clade->splits[split].count) - logl (clade->count));
    }
  }
  crpx_tree_workspace_reset (workspace->traversal);
  if (status == CRPX_OK) *log_probability = result;
  return CRPX_REPORT_STATUS (status);
}

typedef struct {
  size_t clade;
  crpx_node_id parent;
} pending_clade;

crpx_status
crpx_amalgamation_sample (const crpx_amalgamation *model, crpx_amalgamation_uniform uniform, void *state,
                          crpx_tree **out, double *log_probability)
{ /* Assemble a tree from sampled conditional splits; input sample trees need not contain this combination. */
  crpx_tree *tree = NULL;
  pending_clade *pending;
  crpx_status status;
  size_t used = 1;
  double result = 0;
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!model || !uniform) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (model->taxa > SIZE_MAX / 2 / sizeof (*pending)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  pending = malloc (2 * model->taxa * sizeof (*pending));
  if (!pending) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  pending[0] = (pending_clade){model->root, CRPX_NODE_NONE};
  status = crpx_tree_new (&tree);
  if (status == CRPX_OK) status = crpx_tree_reserve (tree, 2 * model->taxa - 1);
  while (status == CRPX_OK && used) {
    pending_clade next = pending[--used];
    const conditional_clade *clade = model->clades + next.clade;
    crpx_node_id node;
    status = crpx_tree_add_node (tree, next.parent, &node);
    if (status != CRPX_OK) break;
    if (clade->taxon != SIZE_MAX) { status = crpx_tree_set_label (tree, node, model->labels[clade->taxon]); continue; }
    size_t split = 0;
    if (clade->split_count > 1) {
      double draw;
      status = crpx_sample_uniform (uniform, state, &draw);
      if (status != CRPX_OK) break;
      long double target = (long double)draw * clade->count;
      long double cumulative = 0;
      for (; split + 1 < clade->split_count; split++) {
        cumulative += clade->splits[split].count;
        if (target < cumulative) break;
      }
    }
    const clade_split *selected = clade->splits + split;
    result += (double)(logl (selected->count) - logl (clade->count));
    pending[used++] = (pending_clade){selected->right, node};
    pending[used++] = (pending_clade){selected->left, node};
  }
  free (pending);
  if (status != CRPX_OK) { crpx_tree_free (tree); return CRPX_REPORT_STATUS (status); }
  status = crpx_tree_set_rooted (tree, true);
  if (status != CRPX_OK) { crpx_tree_free (tree); return CRPX_REPORT_STATUS (status); }
  *out = tree;
  if (log_probability) *log_probability = result;
  return CRPX_OK;
}
