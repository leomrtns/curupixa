/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * General-purpose tree operations reimplemented from biomcmc-lib's topology and Newick modules. */
/* Construct, traverse and rearrange trees with optional labels and branch lengths; analyses use separate workspaces. */
#include "tree.h"
#include "tree_edit.h"
#include "tree_paths_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef crpx_tree_links crpx_tree_node;

struct crpx_tree {
  crpx_tree_node *nodes;
  double *lengths;
  char **labels;
  size_t count, capacity;
  crpx_node_id root;
  bool rooted; /* Interpretation defaults rooted; it does not certify biological ancestry. */
  uint64_t revision, topology_revision;
  crpx_tree_edit *active_edit;
};

struct crpx_tree_workspace {
  const crpx_tree *tree;
  uint64_t revision;
  uint32_t features;
  size_t count, capacity;
  crpx_node_id *preorder, *postorder, *sisters;
  uint32_t *depth;
  uint8_t *updated;
};

struct crpx_tree_builder {
  const crpx_tree *tree;
  uint64_t revision;
  crpx_node_id *tails;
  size_t capacity;
};

typedef struct {
  crpx_tree_node links;
  double length;
  char *label;
  bool existed;
} tree_undo_node;

struct crpx_tree_edit {
  crpx_tree *tree;
  bool enabled, active, has_record, rolled_back;
  bool had_lengths, had_labels;
  size_t before_count, count, capacity, slot_capacity;
  crpx_node_id before_root;
  bool before_rooted;
  uint64_t before_revision, after_revision;
  uint32_t categories;
  tree_undo_node *undo;
  crpx_tree_node_change *changes;
  size_t *slots;
};

typedef struct {
  char *data;
  size_t size, capacity;
} tree_string;

static bool
valid_node (const crpx_tree *tree, crpx_node_id node)
{
  return tree && node < tree->count;
}

/* Sparse stable-ID lookup is owned entirely by the optional handle. */
static size_t
edit_slot (const crpx_tree_edit *edit, crpx_node_id node)
{
  size_t slot = ((size_t)node * UINT64_C (11400714819323198485)) & (edit->slot_capacity - 1);
  while (edit->slots[slot] && edit->changes[edit->slots[slot] - 1].node != node)
    slot = (slot + 1) & (edit->slot_capacity - 1);
  return slot;
}

crpx_status
crpx_tree_edit_reserve (crpx_tree_edit *edit, size_t nodes)
{
  if (!edit) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!edit->enabled) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (nodes <= edit->capacity) return CRPX_OK;
  size_t capacity = edit->capacity ? edit->capacity : 16;
  while (capacity < nodes) {
    if (capacity > SIZE_MAX / 2) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    capacity *= 2;
  }
  if (capacity > SIZE_MAX / 2 || capacity > SIZE_MAX / sizeof (tree_undo_node) ||
      capacity > SIZE_MAX / sizeof (crpx_tree_node_change) || capacity * 2 > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  tree_undo_node *undo = malloc (capacity * sizeof *undo);
  crpx_tree_node_change *changes = malloc (capacity * sizeof *changes);
  size_t *slots = calloc (capacity * 2, sizeof *slots);
  if (!undo || !changes || !slots) {
    free (undo);
    free (changes);
    free (slots);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  if (edit->count) {
    memcpy (undo, edit->undo, edit->count * sizeof *undo);
    memcpy (changes, edit->changes, edit->count * sizeof *changes);
  }
  free (edit->undo);
  free (edit->changes);
  free (edit->slots);
  edit->undo = undo;
  edit->changes = changes;
  edit->slots = slots;
  edit->capacity = capacity;
  edit->slot_capacity = capacity * 2;
  for (size_t i = 0; i < edit->count; i++) edit->slots[edit_slot (edit, changes[i].node)] = i + 1;
  return CRPX_OK;
}

/* An explicit handle authorizes mutation. Legacy calls pass NULL, so callbacks cannot acquire mutation access through ambient state. */
static crpx_status
edit_permission (const crpx_tree *tree, const crpx_tree_edit *edit)
{
  if (!tree || tree->active_edit != edit || (edit && (!edit->active || edit->tree != tree)))
    return CRPX_ERROR_INVALID_ARGUMENT;
  return CRPX_OK;
}

/* Reserve before any canonical write. Retain one revision for rollback. */
static crpx_status
edit_prepare (crpx_tree *tree, crpx_tree_edit *edit, size_t additional, uint32_t categories)
{
  crpx_status status = edit_permission (tree, edit);
  if (status != CRPX_OK) return status;
  if (!edit || !edit->enabled) return CRPX_OK;
  if (tree->revision >= UINT64_MAX - 1 ||
      ((categories & (CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_NODE_COUNT | CRPX_TREE_CHANGE_ROOT)) &&
       tree->topology_revision >= UINT64_MAX - 1))
    return CRPX_ERROR_OVERFLOW;
  if (additional > SIZE_MAX - edit->count) return CRPX_ERROR_OVERFLOW;
  return crpx_tree_edit_reserve (edit, edit->count + additional);
}

/* Called only after reservation, so recording cannot fail halfway through. */
static void
edit_save (crpx_tree *tree, crpx_tree_edit *edit, crpx_node_id node, uint32_t categories)
{
  if (!edit || !edit->enabled || node == CRPX_NODE_NONE) return;
  size_t slot = edit_slot (edit, node), index;
  if (edit->slots[slot]) index = edit->slots[slot] - 1;
  else {
    index = edit->count++;
    edit->slots[slot] = index + 1;
    tree_undo_node *undo = &edit->undo[index];
    undo->existed = node < edit->before_count;
    undo->links =
        node < tree->count ? tree->nodes[node] : (crpx_tree_node){CRPX_NODE_NONE, CRPX_NODE_NONE, CRPX_NODE_NONE};
    undo->length = node < tree->count && tree->lengths ? tree->lengths[node] : NAN;
    undo->label = undo->existed && tree->labels ? tree->labels[node] : NULL;
    edit->changes[index] = (crpx_tree_node_change){node, 0};
  }
  edit->changes[index].categories |= categories;
  edit->categories |= categories;
}

static void
edit_save_all (crpx_tree *tree, crpx_tree_edit *edit, uint32_t categories)
{
  if (edit && edit->enabled)
    for (size_t i = 0; i < tree->count; i++) edit_save (tree, edit, (crpx_node_id)i, categories);
}

/* A splice changes either the parent's first link or a predecessor's link. */
static crpx_node_id
child_predecessor (const crpx_tree *tree, crpx_node_id parent, crpx_node_id child)
{
  if (parent == CRPX_NODE_NONE) return CRPX_NODE_NONE;
  crpx_node_id previous = CRPX_NODE_NONE;
  for (crpx_node_id node = tree->nodes[parent].first_child; node != CRPX_NODE_NONE && node != child;
       node = tree->nodes[node].next_sibling)
    previous = node;
  return previous;
}

static crpx_status
string_append (tree_string *string, const char *text, size_t length)
{
  size_t needed, capacity;
  char *replacement;
  if (length > SIZE_MAX - string->size - 1) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  needed = string->size + length + 1;
  if (needed > string->capacity) {
    capacity = string->capacity ? string->capacity : 64;
    while (capacity < needed) {
      if (capacity > SIZE_MAX / 2) { capacity = needed; break; }
      capacity *= 2;
    }
    replacement = (char *)realloc (string->data, capacity);
    if (!replacement) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    string->data = replacement;
    string->capacity = capacity;
  }
  if (length) memcpy (string->data + string->size, text, length);
  string->size += length;
  string->data[string->size] = '\0';
  return CRPX_OK;
}

crpx_status
crpx_tree_new (crpx_tree **result)
{
  crpx_tree *tree;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  tree = (crpx_tree *)calloc (1, sizeof (*tree));
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  tree->root = CRPX_NODE_NONE;
  tree->rooted = true;
  tree->revision = 1;
  tree->topology_revision = 1;
  *result = tree;
  return CRPX_OK;
}

void
crpx_tree_free (crpx_tree *tree)
{
  size_t i;
  if (!tree) return;
  if (tree->active_edit) { CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return; }
  if (tree->labels)
    for (i = 0; i < tree->count; ++i) free (tree->labels[i]);
  free (tree->labels);
  free (tree->lengths);
  free (tree->nodes);
  free (tree);
}

static crpx_status
crpx_tree_reserve_impl (crpx_tree *tree, size_t capacity, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_node *nodes;
  double *lengths = NULL;
  char **labels = NULL;
  size_t i;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity <= tree->capacity) return CRPX_OK;
  if (capacity > UINT32_MAX || capacity > SIZE_MAX / sizeof (*nodes) || capacity > SIZE_MAX / sizeof (*lengths) ||
      capacity > SIZE_MAX / sizeof (*labels))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  nodes = (crpx_tree_node *)malloc (capacity * sizeof (*nodes));
  if (!nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  if (tree->lengths) {
    lengths = (double *)malloc (capacity * sizeof (*lengths));
    if (!lengths) { free (nodes); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    if (tree->count) memcpy (lengths, tree->lengths, tree->count * sizeof (*lengths));
    for (i = tree->count; i < capacity; ++i) lengths[i] = NAN;
  }
  if (tree->labels) {
    labels = (char **)calloc (capacity, sizeof (*labels));
    if (!labels) { free (lengths); free (nodes); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    if (tree->count) memcpy (labels, tree->labels, tree->count * sizeof (*labels));
  }
  if (tree->count) memcpy (nodes, tree->nodes, tree->count * sizeof (*nodes));
  free (tree->nodes);
  free (tree->lengths);
  free (tree->labels);
  tree->nodes = nodes;
  tree->lengths = lengths;
  tree->labels = labels;
  tree->capacity = capacity;
  return CRPX_OK;
}

static crpx_status
add_node_at_tail (crpx_tree *tree, crpx_node_id parent, crpx_node_id tail, crpx_node_id *result, crpx_tree_edit *edit)
{
  crpx_status status;
  size_t capacity;
  crpx_node_id node;
  if (!tree || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if ((!tree->count && parent != CRPX_NODE_NONE) || (tree->count && !valid_node (tree, parent)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (tree->count == UINT32_MAX || tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = edit_prepare (tree, edit, 3, CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_NODE_COUNT);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (tree->count == tree->capacity) {
    capacity = tree->capacity ? tree->capacity : 16;
    if (capacity <= tree->count) capacity = capacity > UINT32_MAX / 2 ? UINT32_MAX : capacity * 2;
    status = crpx_tree_reserve_impl (tree, capacity, edit);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  node = (crpx_node_id)tree->count;
  edit_save (tree, edit, parent, CRPX_TREE_CHANGE_TOPOLOGY);
  edit_save (tree, edit, tail, CRPX_TREE_CHANGE_TOPOLOGY);
  edit_save (tree, edit, node,
             CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_NODE_COUNT |
                 (parent == CRPX_NODE_NONE ? CRPX_TREE_CHANGE_ROOT : 0));
  tree->nodes[node].parent = parent;
  tree->nodes[node].first_child = CRPX_NODE_NONE;
  tree->nodes[node].next_sibling = CRPX_NODE_NONE;
  if (parent == CRPX_NODE_NONE) tree->root = node;
  else if (tail == CRPX_NODE_NONE) tree->nodes[parent].first_child = node;
  else tree->nodes[tail].next_sibling = node;
  ++tree->count;
  ++tree->revision;
  ++tree->topology_revision;
  *result = node;
  return CRPX_OK;
}

static crpx_status
crpx_tree_add_node_impl (crpx_tree *tree, crpx_node_id parent, crpx_node_id *result, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_node_id tail = CRPX_NODE_NONE;
  if (!tree || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (tree->count && !valid_node (tree, parent)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (valid_node (tree, parent)) {
    tail = tree->nodes[parent].first_child;
    if (tail != CRPX_NODE_NONE)
      while (tree->nodes[tail].next_sibling != CRPX_NODE_NONE) tail = tree->nodes[tail].next_sibling;
  }
  return CRPX_REPORT_STATUS (add_node_at_tail (tree, parent, tail, result, edit));
}

crpx_status
crpx_tree_builder_new (crpx_tree_builder **result)
{
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = (crpx_tree_builder *)calloc (1, sizeof (**result));
  return CRPX_REPORT_STATUS (*result ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_tree_builder_free (crpx_tree_builder *builder)
{
  if (builder) { free (builder->tails); free (builder); }
}
void
crpx_tree_builder_reset (crpx_tree_builder *builder)
{
  if (builder) { builder->tree = NULL; builder->revision = 0; }
}
size_t
crpx_tree_builder_storage_size (const crpx_tree_builder *builder)
{
  return builder ? sizeof (*builder) + builder->capacity * sizeof (crpx_node_id) : 0;
}
crpx_status
crpx_tree_builder_append (crpx_tree_builder *builder, crpx_tree *tree, crpx_node_id parent, crpx_node_id *result)
{
  if (!builder || !tree || !result || tree->active_edit) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if ((!tree->count && parent != CRPX_NODE_NONE) || (tree->count && !valid_node (tree, parent)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (tree->count == UINT32_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (builder->tree != tree || builder->revision != tree->topology_revision) {
    crpx_status status = crpx_tree_validate (tree);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    /* Mark stale before reallocating: failed refresh cannot certify old tails. */
    crpx_tree_builder_reset (builder);
  }
  if (tree->count + 1 > builder->capacity) {
    size_t capacity = builder->capacity ? builder->capacity : 16;
    while (capacity < tree->count + 1) {
      if (capacity > UINT32_MAX / 2) { capacity = tree->count + 1; break; }
      capacity *= 2;
    }
    if (capacity > SIZE_MAX / sizeof (crpx_node_id)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    crpx_node_id *tails = (crpx_node_id *)realloc (builder->tails, capacity * sizeof (*tails));
    if (!tails) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    builder->tails = tails;
    builder->capacity = capacity;
  }
  if (!builder->tree) {
    for (size_t i = 0; i < tree->count; ++i) {
      crpx_node_id child = tree->nodes[i].first_child;
      if (child != CRPX_NODE_NONE)
        while (tree->nodes[child].next_sibling != CRPX_NODE_NONE) child = tree->nodes[child].next_sibling;
      builder->tails[i] = child;
    }
    builder->tree = tree;
    builder->revision = tree->topology_revision;
  }
  crpx_node_id added, tail = parent == CRPX_NODE_NONE ? CRPX_NODE_NONE : builder->tails[parent];
  crpx_status status = add_node_at_tail (tree, parent, tail, &added, NULL);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  builder->tails[added] = CRPX_NODE_NONE;
  if (parent != CRPX_NODE_NONE) builder->tails[parent] = added;
  builder->revision = tree->topology_revision;
  *result = added;
  return CRPX_OK;
}

size_t
crpx_tree_node_count (const crpx_tree *tree)
{
  return tree ? tree->count : 0;
}
crpx_node_id
crpx_tree_root (const crpx_tree *tree)
{
  return tree ? tree->root : CRPX_NODE_NONE;
}
bool
crpx_tree_is_rooted (const crpx_tree *tree)
{
  return tree && tree->rooted;
}

crpx_status
crpx_tree_set_rooted (crpx_tree *tree, bool rooted)
{
  if (!tree || tree->active_edit) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (tree->rooted == rooted) return CRPX_OK;
  if (tree->revision == UINT64_MAX || tree->topology_revision == UINT64_MAX)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  tree->rooted = rooted;
  ++tree->revision;
  ++tree->topology_revision;
  return CRPX_OK;
}

crpx_status
crpx_tree_unroot (crpx_tree *tree)
{
  bool was_rooted = crpx_tree_is_rooted (tree);
  crpx_status status = crpx_tree_set_rooted (tree, false);
  if (status == CRPX_OK && was_rooted)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
        "Discarded rooted interpretation; retained the storage root and stable node IDs for traversal");
  return status;
}

crpx_status
crpx_tree_require_rooted (const crpx_tree *tree)
{
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (tree->rooted) return CRPX_OK;
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                           "This operation requires a logically rooted tree; establish an explicit root first");
  return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
}

uint64_t
crpx_tree_revision (const crpx_tree *tree)
{
  return tree ? tree->revision : 0;
}
crpx_node_id
crpx_tree_parent (const crpx_tree *tree, crpx_node_id node)
{
  return valid_node (tree, node) ? tree->nodes[node].parent : CRPX_NODE_NONE;
}
crpx_node_id
crpx_tree_first_child (const crpx_tree *tree, crpx_node_id node)
{
  return valid_node (tree, node) ? tree->nodes[node].first_child : CRPX_NODE_NONE;
}
crpx_node_id
crpx_tree_next_sibling (const crpx_tree *tree, crpx_node_id node)
{
  return valid_node (tree, node) ? tree->nodes[node].next_sibling : CRPX_NODE_NONE;
}

size_t
crpx_tree_leaf_count (const crpx_tree *tree)
{
  size_t i, count = 0;
  if (tree)
    for (i = 0; i < tree->count; ++i) count += tree->nodes[i].first_child == CRPX_NODE_NONE;
  return count;
}

size_t
crpx_tree_storage_size (const crpx_tree *tree)
{
  size_t i, size;
  if (!tree) return 0;
  size = sizeof (*tree) + tree->capacity * sizeof (*tree->nodes);
  if (tree->lengths) size += tree->capacity * sizeof (*tree->lengths);
  if (tree->labels) {
    size += tree->capacity * sizeof (*tree->labels);
    for (i = 0; i < tree->count; ++i) if (tree->labels[i]) size += strlen (tree->labels[i]) + 1;
  }
  return size;
}

crpx_status
crpx_tree_validate (const crpx_tree *tree)
{
  uint8_t *seen;
  crpx_node_id *stack, node, child;
  size_t pending = 0, visited = 0, siblings;
  crpx_status status = CRPX_OK;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!tree->count) return CRPX_REPORT_STATUS (tree->root == CRPX_NODE_NONE ? CRPX_OK : CRPX_ERROR_TOPOLOGY);
  if (!valid_node (tree, tree->root) || tree->nodes[tree->root].parent != CRPX_NODE_NONE ||
      tree->nodes[tree->root].next_sibling != CRPX_NODE_NONE)
    return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  seen = (uint8_t *)calloc (tree->count, sizeof (*seen));
  stack = (crpx_node_id *)malloc (tree->count * sizeof (*stack));
  if (!seen || !stack) { free (seen); free (stack); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
  stack[pending++] = tree->root;
  while (pending) {
    node = stack[--pending];
    if (!valid_node (tree, node) || seen[node]) { status = CRPX_ERROR_TOPOLOGY; break; }
    seen[node] = 1;
    ++visited;
    siblings = 0;
    for (child = tree->nodes[node].first_child; child != CRPX_NODE_NONE; child = tree->nodes[child].next_sibling) {
      if (!valid_node (tree, child) || tree->nodes[child].parent != node || pending == tree->count ||
          ++siblings > tree->count) {
        status = CRPX_ERROR_TOPOLOGY;
        break;
      }
      stack[pending++] = child;
    }
    if (status != CRPX_OK) break;
  }
  if (visited != tree->count) status = CRPX_ERROR_TOPOLOGY;
  free (stack);
  free (seen);
  return CRPX_REPORT_STATUS (status);
}

static int
compare_label_pointers (const void *a, const void *b)
{
  return strcmp (*(const char *const *)a, *(const char *const *)b);
}
crpx_status
crpx_tree_validate_policy (const crpx_tree *tree, uint32_t requirements)
{
  if (requirements & ~UINT32_C (255)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if ((requirements & CRPX_TREE_REQUIRE_ROOTED) && !tree->rooted) return crpx_tree_require_rooted (tree);
  const char **names = NULL;
  size_t named = 0;
  if (requirements & CRPX_TREE_REQUIRE_UNIQUE_TIPS) {
    if (tree->count > SIZE_MAX / sizeof (*names)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    names = tree->count ? (const char **)malloc (tree->count * sizeof (*names)) : NULL;
    if (tree->count && !names) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < tree->count; ++i) {
    crpx_node_id first = tree->nodes[i].first_child;
    if (first == CRPX_NODE_NONE && (requirements & (CRPX_TREE_REQUIRE_NAMED_TIPS | CRPX_TREE_REQUIRE_UNIQUE_TIPS))) {
      const char *name = tree->labels ? tree->labels[i] : NULL;
      if (!name || !*name) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      if (names) names[named++] = name;
    }
    if (first != CRPX_NODE_NONE && (requirements & CRPX_TREE_REQUIRE_BINARY)) {
      crpx_node_id second = tree->nodes[first].next_sibling;
      if (second == CRPX_NODE_NONE || tree->nodes[second].next_sibling != CRPX_NODE_NONE) {
        status = CRPX_ERROR_UNSUPPORTED;
        goto done;
      }
    }
    if (i == tree->root && !(requirements & CRPX_TREE_INCLUDE_ROOT_STEM)) continue;
    double length = tree->lengths ? tree->lengths[i] : NAN;
    if (isnan (length)) {
      if (requirements & CRPX_TREE_REQUIRE_COMPLETE_LENGTHS) { status = CRPX_ERROR_NOT_FOUND; goto done; }
    } else if (!isfinite (length) || ((requirements & CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS) && length < 0) ||
               ((requirements & CRPX_TREE_REQUIRE_POSITIVE_LENGTHS) && length <= 0)) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
  }
  if (named > 1) {
    qsort (names, named, sizeof (*names), compare_label_pointers);
    for (size_t i = 1; i < named; ++i)
      if (!strcmp (names[i - 1], names[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
  }
done:
  free (names);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
crpx_tree_set_label_impl (crpx_tree *tree, crpx_node_id node, const char *label, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t length;
  char *copy = NULL;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if ((!label && (!tree->labels || !tree->labels[node])) ||
      (label && tree->labels && tree->labels[node] && !strcmp (label, tree->labels[node])))
    return CRPX_OK;
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status prepared = edit_prepare (tree, edit, 1, CRPX_TREE_CHANGE_LABEL);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  if (label) {
    length = strlen (label);
    if (length == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    copy = (char *)malloc (length + 1);
    if (!copy) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    memcpy (copy, label, length + 1);
    if (!tree->labels) {
      tree->labels = (char **)calloc (tree->capacity, sizeof (*tree->labels));
      if (!tree->labels) { free (copy); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    }
  }
  edit_save (tree, edit, node, CRPX_TREE_CHANGE_LABEL);
  if (!edit || !edit->enabled || tree->labels[node] != edit->undo[edit->slots[edit_slot (edit, node)] - 1].label)
    free (tree->labels[node]);
  tree->labels[node] = copy;
  ++tree->revision;
  return CRPX_OK;
}

const char *
crpx_tree_get_label (const crpx_tree *tree, crpx_node_id node)
{
  return valid_node (tree, node) && tree->labels ? tree->labels[node] : NULL;
}

static crpx_status
crpx_tree_set_branch_length_impl (crpx_tree *tree, crpx_node_id node, double length, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t i;
  if (!tree || !isfinite (length)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (tree->lengths && tree->lengths[node] == length && signbit (tree->lengths[node]) == signbit (length))
    return CRPX_OK;
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status prepared = edit_prepare (tree, edit, 1, CRPX_TREE_CHANGE_LENGTH);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  if (!tree->lengths) {
    tree->lengths = (double *)malloc (tree->capacity * sizeof (*tree->lengths));
    if (!tree->lengths) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    for (i = 0; i < tree->capacity; ++i) tree->lengths[i] = NAN;
  }
  edit_save (tree, edit, node, CRPX_TREE_CHANGE_LENGTH);
  tree->lengths[node] = length;
  ++tree->revision;
  return CRPX_OK;
}

static crpx_status
crpx_tree_clear_branch_length_impl (crpx_tree *tree, crpx_node_id node, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (!tree->lengths || isnan (tree->lengths[node])) return CRPX_OK;
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status prepared = edit_prepare (tree, edit, 1, CRPX_TREE_CHANGE_LENGTH);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  edit_save (tree, edit, node, CRPX_TREE_CHANGE_LENGTH);
  tree->lengths[node] = NAN;
  ++tree->revision;
  return CRPX_OK;
}

crpx_status
crpx_tree_get_branch_length_range (const crpx_tree *tree, crpx_branch_length_range *range)
{
  if (!tree || !range) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_branch_length_range r = {0, 0, NAN, NAN};
  for (size_t v = 0; v < tree->count; ++v) if (v != tree->root) {
    double x = tree->lengths ? tree->lengths[v] : NAN;
    if (isnan (x)) { ++r.missing; continue; }
    if (!r.present || x < r.minimum) r.minimum = x;
    if (!r.present || x > r.maximum) r.maximum = x;
    ++r.present;
  }
  *range = r;
  return CRPX_OK;
}

crpx_status
crpx_tree_get_branch_length_or (const crpx_tree *tree, crpx_node_id node, double fallback, double *length)
{
  if (!tree || !length || isinf (fallback)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *length = tree->lengths && !isnan (tree->lengths[node]) ? tree->lengths[node] : fallback;
  return CRPX_OK;
}

crpx_status
crpx_tree_get_branch_length (const crpx_tree *tree, crpx_node_id node, double *length)
{
  if (!tree || !length) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (!tree->lengths || isnan (tree->lengths[node])) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  *length = tree->lengths[node];
  return CRPX_OK;
}

crpx_status
crpx_tree_clone (const crpx_tree *tree, crpx_tree **result)
{
  crpx_tree *copy;
  crpx_status status;
  size_t i;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = crpx_tree_new (&copy);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = crpx_tree_reserve (copy, tree->count);
  if (status != CRPX_OK) { crpx_tree_free (copy); return CRPX_REPORT_STATUS (status); }
  copy->count = tree->count;
  copy->root = tree->root;
  copy->rooted = tree->rooted;
  if (tree->count) memcpy (copy->nodes, tree->nodes, tree->count * sizeof (*tree->nodes));
  for (i = 0; i < tree->count; ++i) {
    if (tree->labels && tree->labels[i]) {
      status = crpx_tree_set_label (copy, (crpx_node_id)i, tree->labels[i]);
      if (status != CRPX_OK) { crpx_tree_free (copy); return CRPX_REPORT_STATUS (status); }
    }
    if (tree->lengths && !isnan (tree->lengths[i])) {
      status = crpx_tree_set_branch_length (copy, (crpx_node_id)i, tree->lengths[i]);
      if (status != CRPX_OK) { crpx_tree_free (copy); return CRPX_REPORT_STATUS (status); }
    }
  }
  *result = copy;
  return CRPX_OK;
}

static void
detach_child (crpx_tree *tree, crpx_node_id parent, crpx_node_id node)
{
  crpx_node_id child = tree->nodes[parent].first_child;
  if (child == node) tree->nodes[parent].first_child = tree->nodes[node].next_sibling;
  else {
    while (tree->nodes[child].next_sibling != node) child = tree->nodes[child].next_sibling;
    tree->nodes[child].next_sibling = tree->nodes[node].next_sibling;
  }
  tree->nodes[node].next_sibling = CRPX_NODE_NONE;
}

static void
append_child (crpx_tree *tree, crpx_node_id parent, crpx_node_id node)
{
  crpx_node_id child = tree->nodes[parent].first_child;
  if (child == CRPX_NODE_NONE) tree->nodes[parent].first_child = node;
  else {
    while (tree->nodes[child].next_sibling != CRPX_NODE_NONE) child = tree->nodes[child].next_sibling;
    tree->nodes[child].next_sibling = node;
  }
  tree->nodes[node].parent = parent;
  tree->nodes[node].next_sibling = CRPX_NODE_NONE;
}

static void
replace_child (crpx_tree *tree, crpx_node_id parent, crpx_node_id old_node, crpx_node_id new_node)
{
  crpx_node_id previous = tree->nodes[parent].first_child;
  if (previous == old_node) tree->nodes[parent].first_child = new_node;
  else {
    while (tree->nodes[previous].next_sibling != old_node) previous = tree->nodes[previous].next_sibling;
    tree->nodes[previous].next_sibling = new_node;
  }
}

static crpx_status
crpx_tree_swap_subtrees_impl (crpx_tree *tree, crpx_node_id first, crpx_node_id second, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_node_id first_parent, second_parent, first_next, second_next, ancestor;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, first) || !valid_node (tree, second)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (first == tree->root || second == tree->root) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (first == second) return CRPX_OK;
  first_parent = tree->nodes[first].parent;
  second_parent = tree->nodes[second].parent;
  if (first_parent == second_parent) return CRPX_OK;
  /* The uncle/nephew relationship used by NNI proves disjointness in constant time. */
  if (!((tree->nodes[first_parent].parent == second_parent && first_parent != second) ||
        (tree->nodes[second_parent].parent == first_parent && second_parent != first))) {
    for (ancestor = first_parent; ancestor != CRPX_NODE_NONE; ancestor = tree->nodes[ancestor].parent)
      if (ancestor == second) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
    for (ancestor = second_parent; ancestor != CRPX_NODE_NONE; ancestor = tree->nodes[ancestor].parent)
      if (ancestor == first) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  }
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status prepared = edit_prepare (tree, edit, 6, CRPX_TREE_CHANGE_TOPOLOGY);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  if (edit && edit->enabled) {
    crpx_node_id affected[] = {first,
                               second,
                               first_parent,
                               second_parent,
                               child_predecessor (tree, first_parent, first),
                               child_predecessor (tree, second_parent, second)};
    for (size_t i = 0; i < 6; i++) edit_save (tree, edit, affected[i], CRPX_TREE_CHANGE_TOPOLOGY);
  }
  first_next = tree->nodes[first].next_sibling;
  second_next = tree->nodes[second].next_sibling;
  replace_child (tree, first_parent, first, second);
  replace_child (tree, second_parent, second, first);
  tree->nodes[first].parent = second_parent;
  tree->nodes[first].next_sibling = second_next;
  tree->nodes[second].parent = first_parent;
  tree->nodes[second].next_sibling = first_next;
  ++tree->revision;
  ++tree->topology_revision;
  return CRPX_OK;
}

static crpx_status
crpx_tree_spr_impl (crpx_tree *tree, crpx_node_id prune, crpx_node_id regraft, double graft_fraction,
                    crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_node_id parent, grandparent, sister, first, second, ancestor, target_parent, target_next;
  double collapsed_length = NAN, target_length = NAN, stem_length = NAN;
  if (!tree || !isfinite (graft_fraction) || graft_fraction < 0 || graft_fraction > 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, prune) || !valid_node (tree, regraft)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (prune == tree->root) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  parent = tree->nodes[prune].parent;
  first = tree->nodes[parent].first_child;
  second = tree->nodes[first].next_sibling;
  if (second == CRPX_NODE_NONE || tree->nodes[second].next_sibling != CRPX_NODE_NONE)
    return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  sister = first == prune ? second : first;
  if (regraft == parent || regraft == sister) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  for (ancestor = regraft; ancestor != CRPX_NODE_NONE; ancestor = tree->nodes[ancestor].parent)
    if (ancestor == prune) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  grandparent = tree->nodes[parent].parent;
  bool changing_root = parent == tree->root || regraft == tree->root;
  crpx_metric_edges edges = crpx_private_metric_edges (tree, tree->rooted);
  bool complete_before_root_change = false;
  if (tree->lengths) {
    double above = tree->lengths[parent], below = tree->lengths[sister];
    target_length = tree->lengths[regraft];
    stem_length = tree->lengths[tree->root];
    if ((grandparent != CRPX_NODE_NONE && (isnan (above) || isnan (below))) ||
        (regraft != tree->root && isnan (target_length)) || (changing_root && !tree->rooted)) {
      crpx_branch_length_range range;
      crpx_tree_get_branch_length_range (tree, &range);
      if (range.present && range.missing) {
        if (grandparent != CRPX_NODE_NONE) {
          crpx_private_read_path_edge (tree, parent, &edges, 1, &above);
          crpx_private_read_path_edge (tree, sister, &edges, 1, &below);
        }
        if (regraft != tree->root) crpx_private_read_path_edge (tree, regraft, &edges, 1, &target_length);
        /* A new storage root changes which missing edges would receive half a unit. */
        complete_before_root_change = changing_root && !tree->rooted;
      }
    }
    collapsed_length = above + below;
    if (grandparent != CRPX_NODE_NONE && isinf (collapsed_length)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  uint32_t categories = CRPX_TREE_CHANGE_TOPOLOGY | (tree->lengths ? CRPX_TREE_CHANGE_LENGTH : 0);
  if (parent == tree->root || regraft == tree->root) categories |= CRPX_TREE_CHANGE_ROOT;
  crpx_status prepared = edit_prepare (tree, edit, complete_before_root_change ? tree->count : 8, categories);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  if (edit && edit->enabled) {
    crpx_node_id affected[] = {parent,
                               grandparent,
                               sister,
                               prune,
                               regraft,
                               tree->nodes[regraft].parent,
                               child_predecessor (tree, grandparent, parent),
                               child_predecessor (tree, tree->nodes[regraft].parent, regraft)};
    for (size_t i = 0; i < 8; i++) edit_save (tree, edit, affected[i], categories);
  }
  if (complete_before_root_change) {
    for (crpx_node_id v = 0; v < tree->count; ++v) if (v != tree->root && isnan (tree->lengths[v])) {
      edit_save (tree, edit, v, CRPX_TREE_CHANGE_LENGTH);
      crpx_private_read_path_edge (tree, v, &edges, 1, tree->lengths + v);
    }
  }
  if (grandparent == CRPX_NODE_NONE) {
    tree->root = sister;
    tree->nodes[sister].parent = CRPX_NODE_NONE;
    tree->nodes[sister].next_sibling = CRPX_NODE_NONE;
    if (tree->lengths) tree->lengths[sister] = stem_length;
  } else {
    replace_child (tree, grandparent, parent, sister);
    tree->nodes[sister].parent = grandparent;
    tree->nodes[sister].next_sibling = tree->nodes[parent].next_sibling;
    if (tree->lengths) tree->lengths[sister] = collapsed_length;
  }
  target_parent = tree->nodes[regraft].parent;
  target_next = tree->nodes[regraft].next_sibling;
  if (target_parent == CRPX_NODE_NONE) {
    tree->root = parent;
    tree->nodes[parent].parent = CRPX_NODE_NONE;
    tree->nodes[parent].next_sibling = CRPX_NODE_NONE;
    if (tree->lengths) { tree->lengths[parent] = stem_length; tree->lengths[regraft] = 0; }
  } else {
    replace_child (tree, target_parent, regraft, parent);
    tree->nodes[parent].parent = target_parent;
    tree->nodes[parent].next_sibling = target_next;
    if (tree->lengths) {
      tree->lengths[parent] = target_length * graft_fraction;
      tree->lengths[regraft] = target_length - tree->lengths[parent];
    }
  }
  tree->nodes[parent].first_child = prune;
  tree->nodes[prune].parent = parent;
  tree->nodes[prune].next_sibling = regraft;
  tree->nodes[regraft].parent = parent;
  tree->nodes[regraft].next_sibling = CRPX_NODE_NONE;
  ++tree->revision;
  ++tree->topology_revision;
  return CRPX_OK;
}

static crpx_status
crpx_tree_reparent_impl (crpx_tree *tree, crpx_node_id node, crpx_node_id parent, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_node_id ancestor;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node) || !valid_node (tree, parent)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (node == tree->root) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  for (ancestor = parent; ancestor != CRPX_NODE_NONE; ancestor = tree->nodes[ancestor].parent)
    if (ancestor == node) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (tree->nodes[node].parent == parent) return CRPX_OK;
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status prepared = edit_prepare (tree, edit, 5, CRPX_TREE_CHANGE_TOPOLOGY);
  if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
  crpx_node_id old_parent = tree->nodes[node].parent;
  if (edit && edit->enabled) {
    crpx_node_id affected[] = {node, old_parent, parent, child_predecessor (tree, old_parent, node),
                               child_predecessor (tree, parent, CRPX_NODE_NONE)};
    for (size_t i = 0; i < 5; i++) edit_save (tree, edit, affected[i], CRPX_TREE_CHANGE_TOPOLOGY);
  }
  detach_child (tree, tree->nodes[node].parent, node);
  append_child (tree, parent, node);
  ++tree->revision;
  ++tree->topology_revision;
  return CRPX_OK;
}

/* After a biological root is declared these two records represent separate branches. */
static void
materialise_root_halves (crpx_tree *tree, crpx_tree_edit *edit)
{
  if (!tree->lengths || tree->rooted) return;
  crpx_metric_edges edges = crpx_private_metric_edges (tree, false);
  crpx_node_id halves[] = {edges.first_half, edges.second_half};
  if (halves[0] == CRPX_NODE_NONE || (!isnan (tree->lengths[halves[0]]) && !isnan (tree->lengths[halves[1]]))) return;
  crpx_branch_length_range range;
  crpx_tree_get_branch_length_range (tree, &range);
  if (!range.present) return;
  for (unsigned i = 0; i < 2; ++i) if (isnan (tree->lengths[halves[i]])) {
    edit_save (tree, edit, halves[i], CRPX_TREE_CHANGE_LENGTH);
    crpx_private_read_path_edge (tree, halves[i], &edges, 1, tree->lengths + halves[i]);
  }
}

static crpx_status
crpx_tree_reroot_impl (crpx_tree *tree, crpx_node_id node, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_node_id parent, grandparent, current;
  double edge_length = NAN, next_length, stem_length = NAN;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (node == tree->root) {
    if (!tree->rooted && tree->lengths) {
      if (tree->revision >= UINT64_MAX - 1 || tree->topology_revision >= UINT64_MAX - 1)
        return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
      crpx_status s = edit_prepare (tree, edit, 2, CRPX_TREE_CHANGE_LENGTH | CRPX_TREE_CHANGE_ROOT);
      if (s != CRPX_OK) return CRPX_REPORT_STATUS (s);
      materialise_root_halves (tree, edit);
    }
    return CRPX_OK;
  }
  if (tree->nodes[node].first_child == CRPX_NODE_NONE ||
      tree->nodes[tree->nodes[tree->root].first_child].next_sibling == CRPX_NODE_NONE)
    return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  uint32_t categories =
      CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_ROOT | (tree->lengths ? CRPX_TREE_CHANGE_LENGTH : 0);
  if (edit && edit->enabled) {
    size_t budget = 0;
    for (crpx_node_id path = node; path != CRPX_NODE_NONE; path = tree->nodes[path].parent) {
      if (budget == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
      budget++;
      for (crpx_node_id child = tree->nodes[path].first_child; child != CRPX_NODE_NONE;
           child = tree->nodes[child].next_sibling) {
        if (budget == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
        budget++;
      }
    }
    crpx_status prepared = edit_prepare (tree, edit, budget, categories);
    if (prepared != CRPX_OK) return CRPX_REPORT_STATUS (prepared);
    for (crpx_node_id path = node; path != CRPX_NODE_NONE; path = tree->nodes[path].parent) {
      edit_save (tree, edit, path, categories);
      for (crpx_node_id child = tree->nodes[path].first_child; child != CRPX_NODE_NONE;
           child = tree->nodes[child].next_sibling)
        edit_save (tree, edit, child, CRPX_TREE_CHANGE_TOPOLOGY);
    }
  }
  materialise_root_halves (tree, edit);
  if (tree->lengths) { edge_length = tree->lengths[node]; stem_length = tree->lengths[tree->root]; }
  current = node;
  parent = tree->nodes[node].parent;
  detach_child (tree, parent, node);
  tree->nodes[node].parent = CRPX_NODE_NONE;
  while (parent != CRPX_NODE_NONE) {
    grandparent = tree->nodes[parent].parent;
    if (grandparent != CRPX_NODE_NONE) detach_child (tree, grandparent, parent);
    append_child (tree, current, parent);
    if (tree->lengths) {
      next_length = tree->lengths[parent];
      tree->lengths[parent] = edge_length;
      edge_length = next_length;
    }
    current = parent;
    parent = grandparent;
  }
  tree->root = node;
  if (tree->lengths) tree->lengths[node] = stem_length;
  ++tree->revision;
  ++tree->topology_revision;
  return CRPX_OK;
}

static crpx_status
crpx_tree_reroot_edge_impl (crpx_tree *tree, crpx_node_id child, double fraction, crpx_tree_edge_root_policy policy,
                            crpx_node_id *result, crpx_tree_edit *edit)
{
  if (edit_permission (tree, edit) != CRPX_OK) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!tree || !result || !isfinite (fraction) || fraction < 0 || fraction > 1 ||
      (policy != CRPX_TREE_REUSE_BINARY_ROOT && policy != CRPX_TREE_KEEP_OLD_ROOT))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!valid_node (tree, child)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (child == tree->root) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (tree->revision == UINT64_MAX || (policy == CRPX_TREE_KEEP_OLD_ROOT && tree->count == UINT32_MAX))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_status status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  crpx_node_id old_root = tree->root, parent = tree->nodes[child].parent;
  crpx_node_id a = tree->nodes[old_root].first_child, b = tree->nodes[a].next_sibling;
  if (b == CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (policy == CRPX_TREE_REUSE_BINARY_ROOT && tree->nodes[b].next_sibling != CRPX_NODE_NONE)
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  size_t count = tree->count + (policy == CRPX_TREE_KEEP_OLD_ROOT), capacity = tree->capacity;
  if (count > capacity) capacity = capacity > UINT32_MAX / 2 ? UINT32_MAX : capacity * 2;
  if (capacity < count || capacity > SIZE_MAX / sizeof (crpx_tree_node) || capacity > SIZE_MAX / sizeof (double) ||
      capacity > SIZE_MAX / sizeof (char *))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_tree copy = *tree;
  copy.active_edit = NULL;
  copy.nodes = (crpx_tree_node *)malloc (capacity * sizeof (*copy.nodes));
  copy.lengths = tree->lengths ? (double *)malloc (capacity * sizeof (*copy.lengths)) : NULL;
  copy.labels = tree->labels ? (char **)calloc (capacity, sizeof (*copy.labels)) : NULL;
  if (!copy.nodes || (tree->lengths && !copy.lengths) || (tree->labels && !copy.labels)) {
    free (copy.nodes);
    free (copy.lengths);
    free (copy.labels);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  memcpy (copy.nodes, tree->nodes, tree->count * sizeof (*copy.nodes));
  if (copy.labels) memcpy (copy.labels, tree->labels, tree->count * sizeof (*copy.labels));
  if (copy.lengths) {
    memcpy (copy.lengths, tree->lengths, tree->count * sizeof (*copy.lengths));
    for (size_t i = tree->count; i < capacity; ++i) copy.lengths[i] = NAN;
  }
  copy.capacity = capacity;
  copy.revision = 1;
  crpx_node_id root = policy == CRPX_TREE_KEEP_OLD_ROOT ? (crpx_node_id)tree->count : old_root;
  /* Splitting or joining an unannotated segment can discard the measured part of a path.
     In a partly measured tree, complete the affected segments before the edit. */
  bool half = !crpx_tree_is_rooted (tree) && tree->nodes[b].next_sibling == CRPX_NODE_NONE;
  bool join_or_reinterpret = half || policy == CRPX_TREE_REUSE_BINARY_ROOT;
  if (copy.lengths && (isnan (copy.lengths[child]) ||
                       (join_or_reinterpret && (isnan (copy.lengths[a]) || isnan (copy.lengths[b]))))) {
    crpx_branch_length_range range;
    crpx_tree_get_branch_length_range (tree, &range);
    if (range.present) {
      if (isnan (copy.lengths[child])) copy.lengths[child] = half && parent == old_root ? 0.5 : 1;
      if (join_or_reinterpret) {
        if (isnan (copy.lengths[a])) copy.lengths[a] = half ? 0.5 : 1;
        if (isnan (copy.lengths[b])) copy.lengths[b] = half ? 0.5 : 1;
      }
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                               "Using unit lengths for missing segments affected by rerooting");
    }
  }
  double edge = copy.lengths ? copy.lengths[child] : NAN;
  double stem = copy.lengths ? copy.lengths[old_root] : NAN;
  /* The remainder preserves the edge when one requested segment underflows. */
  double to_parent = edge * fraction, to_child = edge - to_parent;
  if (policy == CRPX_TREE_REUSE_BINARY_ROOT) {
    double joined = copy.lengths ? copy.lengths[a] + copy.lengths[b] : NAN;
    if (isinf (joined)) { status = CRPX_ERROR_OVERFLOW; goto failed; }
    if (parent == old_root) {
      crpx_node_id other = child == a ? b : a;
      to_parent += copy.lengths ? copy.lengths[other] : NAN;
      if (isinf (to_parent)) { status = CRPX_ERROR_OVERFLOW; goto failed; }
      parent = other;
      a = other;
      b = child;
    } else if (copy.nodes[a].first_child == CRPX_NODE_NONE) {
      crpx_node_id swap = a;
      a = b;
      b = swap;
    }
    copy.root = a;
    copy.nodes[a].parent = CRPX_NODE_NONE;
    copy.nodes[a].next_sibling = CRPX_NODE_NONE;
    append_child (&copy, a, b);
    if (copy.lengths) { copy.lengths[a] = stem; copy.lengths[b] = joined; }
    copy.nodes[old_root] = (crpx_tree_node){CRPX_NODE_NONE, CRPX_NODE_NONE, CRPX_NODE_NONE};
  }
  /* The length policy was applied on the original orientation, before suppressing its root. */
  copy.rooted = true;
  status = crpx_tree_reroot_impl (&copy, parent, NULL);
  if (status != CRPX_OK) goto failed;
  detach_child (&copy, parent, child);
  copy.nodes[root] = (crpx_tree_node){CRPX_NODE_NONE, child, CRPX_NODE_NONE};
  copy.nodes[child].parent = root;
  copy.nodes[child].next_sibling = parent;
  copy.nodes[parent].parent = root;
  copy.nodes[parent].next_sibling = CRPX_NODE_NONE;
  copy.root = root;
  copy.count = count;
  if (copy.lengths) { copy.lengths[root] = stem; copy.lengths[parent] = to_parent; copy.lengths[child] = to_child; }
  uint32_t categories = CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_ROOT |
                        (tree->lengths ? CRPX_TREE_CHANGE_LENGTH : 0) |
                        (count != tree->count ? CRPX_TREE_CHANGE_NODE_COUNT : 0);
  status = edit_prepare (tree, edit, count, categories);
  if (status != CRPX_OK) goto failed;
  edit_save_all (tree, edit, categories);
  if (count != tree->count) edit_save (tree, edit, (crpx_node_id)tree->count, categories);
  free (tree->nodes);
  free (tree->lengths);
  free (tree->labels);
  tree->nodes = copy.nodes;
  tree->lengths = copy.lengths;
  tree->labels = copy.labels;
  tree->count = count;
  tree->capacity = capacity;
  tree->root = root;
  ++tree->revision;
  ++tree->topology_revision;
  *result = root;
  return CRPX_OK;
failed:
  free (copy.nodes);
  free (copy.lengths);
  free (copy.labels);
  return CRPX_REPORT_STATUS (status);
}

/* Skip whitespace and nested Newick comments, without consulting or changing a process locale. */
static bool
newick_space (unsigned char c)
{
  return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\v' || c == '\f';
}

static crpx_status
skip_newick_space (const char *text, size_t *position)
{
  size_t depth;
  for (;;) {
    while (newick_space ((unsigned char)text[*position])) ++*position;
    if (text[*position] != '[') return CRPX_OK;
    depth = 1;
    ++*position;
    while (depth) {
      if (!text[*position]) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      if (text[*position] == '[') ++depth;
      else if (text[*position] == ']') --depth;
      ++*position;
    }
  }
}

static bool
newick_delimiter (char c)
{
  return c == '(' || c == ')' || c == ',' || c == ':' || c == ';' || c == '[' || c == ']';
}

static crpx_status
parse_label (const char *text, size_t *position, char **result)
{
  size_t begin;
  tree_string label = {NULL, 0, 0};
  crpx_status status;
  *result = NULL;
  if (text[*position] == '\'') {
    ++*position;
    for (;;) {
      if (!text[*position]) { free (label.data); return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE); }
      if (text[*position] == '\'') {
        ++*position;
        if (text[*position] != '\'') break;
      }
      status = string_append (&label, text + *position, 1);
      if (status != CRPX_OK) { free (label.data); return CRPX_REPORT_STATUS (status); }
      ++*position;
    }
    if (!label.data) {
      status = string_append (&label, "", 0);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
  } else {
    begin = *position;
    while (text[*position] && !newick_delimiter (text[*position]) && !newick_space ((unsigned char)text[*position])) {
      if (text[*position] == '\'') return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      ++*position;
    }
    if (begin == *position) return CRPX_OK;
    status = string_append (&label, text + begin, *position - begin);
    if (status != CRPX_OK) { free (label.data); return CRPX_REPORT_STATUS (status); }
  }
  *result = label.data;
  return CRPX_OK;
}

static bool
ascii_digit (char c)
{
  return c >= '0' && c <= '9';
}

/* Decimal conversion deliberately avoids strtod's process-locale dependency and shared errno. Retain 19 significant digits in long double;
   format/parse round trips are within floating-point rounding. */
static crpx_status
parse_length (const char *text, size_t *position, double *result)
{
  bool negative = false, decimal = false, any_digit = false, significant = false, exponent_negative = false;
  unsigned kept = 0;
  long double mantissa = 0.0L, value;
  int64_t fractional = 0, skipped = 0, exponent = 0;
  char c;
  if (text[*position] == '+' || text[*position] == '-') negative = text[(*position)++] == '-';
  for (;;) {
    c = text[*position];
    if (ascii_digit (c)) {
      any_digit = true;
      if (decimal) ++fractional;
      if (c != '0') significant = true;
      if (significant) {
        if (kept < 19) {
          mantissa = mantissa * 10.0L + (c - '0');
          ++kept;
        } else ++skipped;
      }
      ++*position;
    } else if (c == '.' && !decimal) {
      decimal = true;
      ++*position;
    } else break;
  }
  if (!any_digit) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  if (text[*position] == 'e' || text[*position] == 'E') {
    ++*position;
    if (text[*position] == '+' || text[*position] == '-') exponent_negative = text[(*position)++] == '-';
    if (!ascii_digit (text[*position])) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    while (ascii_digit (text[*position])) {
      if (exponent < 1000000) exponent = exponent * 10 + (text[*position] - '0');
      ++*position;
    }
  }
  if (exponent_negative) exponent = -exponent;
  exponent += skipped - fractional;
  value = mantissa == 0.0L ? 0.0L : mantissa * powl (10.0L, (long double)exponent);
  if (negative) value = -value;
  *result = (double)value;
  return CRPX_REPORT_STATUS (isfinite (*result) ? CRPX_OK : CRPX_ERROR_PARSE);
}

static crpx_status
parse_suffix (const char *text, size_t *position, crpx_tree *tree, crpx_node_id node)
{
  char *label;
  double length;
  crpx_status status = skip_newick_space (text, position);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = parse_label (text, position, &label);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (label) {
    status = crpx_tree_set_label (tree, node, label);
    free (label);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  status = skip_newick_space (text, position);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (text[*position] == ':') {
    ++*position;
    status = skip_newick_space (text, position);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    status = parse_length (text, position, &length);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    status = crpx_tree_set_branch_length (tree, node, length);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  return CRPX_REPORT_STATUS (skip_newick_space (text, position));
}

typedef struct {
  crpx_node_id node, tail;
} newick_frame;

/* Only leading whole-comment tokens declare rootedness. Embedded label text and nested comments are never interpreted as declarations. */
static crpx_status
read_rooting (const char *text, crpx_tree_read_rooting policy, bool *rooted, bool *declared, size_t *error_offset)
{
  if (policy < CRPX_TREE_ROOTING_FROM_INPUT || policy > CRPX_TREE_ROOTING_UNROOTED)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t position = 0;
  *rooted = policy != CRPX_TREE_ROOTING_UNROOTED;
  *declared = false;
  for (;;) {
    while (newick_space ((unsigned char)text[position])) ++position;
    if (text[position] != '[') break;
    size_t begin = position++, token = position, depth = 1;
    while (newick_space ((unsigned char)text[token])) ++token;
    if (text[token] == '&') ++token;
    char flag = text[token];
    if (flag == 'R' || flag == 'r' || flag == 'U' || flag == 'u') {
      ++token;
      while (newick_space ((unsigned char)text[token])) ++token;
      if (text[token] == ']') {
        bool value = flag == 'R' || flag == 'r';
        if ((*declared && *rooted != value) ||
            (policy != CRPX_TREE_ROOTING_FROM_INPUT && value != (policy == CRPX_TREE_ROOTING_ROOTED))) {
          if (error_offset) *error_offset = begin;
          crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                   "Contradictory rooting declarations in the input or caller's reading policy");
          return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
        }
        *rooted = value;
        *declared = true;
      }
    }
    while (text[position] && depth) {
      if (text[position] == '[') ++depth;
      if (text[position] == ']') --depth;
      ++position;
    }
    if (depth) {
      if (error_offset) *error_offset = position;
      return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    }
  }
  return CRPX_OK;
}

crpx_status
crpx_tree_new_from_newick (const char *newick, crpx_tree **result, size_t *error_offset)
{
  return crpx_tree_new_from_newick_with_rooting (newick, CRPX_TREE_ROOTING_FROM_INPUT, result, error_offset);
}

crpx_status
crpx_tree_new_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting, crpx_tree **result,
                                        size_t *error_offset)
{
  crpx_tree *tree = NULL;
  newick_frame *stack = NULL, *replacement;
  size_t position = 0, depth = 0, capacity = 0;
  crpx_node_id parent, node;
  bool expect_subtree = true;
  crpx_status status;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (error_offset) *error_offset = 0;
  if (!newick) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  bool rooted, declared;
  status = read_rooting (newick, rooting, &rooted, &declared, error_offset);
  if (status != CRPX_OK) return status;
  status = crpx_tree_new (&tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  tree->rooted = rooted;
  for (;;) {
    status = skip_newick_space (newick, &position);
    if (status != CRPX_OK) break;
    if (expect_subtree) {
      if (!newick[position] || (newick[position] == ';' && depth)) { status = CRPX_ERROR_PARSE; break; }
      if (newick[position] == '(' && depth == capacity) {
        size_t next = capacity ? capacity * 2 : 16;
        if (next < capacity || next > SIZE_MAX / sizeof (*stack)) { status = CRPX_ERROR_OVERFLOW; break; }
        replacement = (newick_frame *)realloc (stack, next * sizeof (*stack));
        if (!replacement) { status = CRPX_ERROR_ALLOCATION; break; }
        stack = replacement;
        capacity = next;
      }
      parent = depth ? stack[depth - 1].node : CRPX_NODE_NONE;
      status = add_node_at_tail (tree, parent, depth ? stack[depth - 1].tail : CRPX_NODE_NONE, &node, NULL);
      if (status != CRPX_OK) break;
      if (depth) stack[depth - 1].tail = node;
      if (newick[position] == '(') {
        ++position;
        stack[depth].node = node;
        stack[depth++].tail = CRPX_NODE_NONE;
        continue;
      }
      status = parse_suffix (newick, &position, tree, node);
      if (status != CRPX_OK) break;
      expect_subtree = false;
    }
    if (newick[position] == ',' && depth) {
      ++position;
      expect_subtree = true;
    } else if (newick[position] == ')' && depth) {
      node = stack[--depth].node;
      ++position;
      status = parse_suffix (newick, &position, tree, node);
      if (status != CRPX_OK) break;
    } else if (newick[position] == ';' && !depth) {
      ++position;
      status = skip_newick_space (newick, &position);
      if (status == CRPX_OK && newick[position]) status = CRPX_ERROR_PARSE;
      break;
    } else {
      status = CRPX_ERROR_PARSE;
      break;
    }
  }
  free (stack);
  if (error_offset) *error_offset = position;
  if (status != CRPX_OK) { crpx_tree_free (tree); return CRPX_REPORT_STATUS (status); }
  if (!declared && rooting == CRPX_TREE_ROOTING_FROM_INPUT)
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
        "No explicit rooting declaration; treating the supplied Newick root as rooted, including polytomies");
  *result = tree;
  return CRPX_OK;
}

static crpx_status
write_suffix (const crpx_tree *tree, crpx_node_id node, tree_string *string)
{
  const char *label = crpx_tree_get_label (tree, node);
  crpx_status status;
  size_t i;
  bool quote;
  char number[128], decimal[128];
  int count;
  if (label) {
    quote = !*label;
    for (i = 0; label[i]; ++i)
      if (newick_space ((unsigned char)label[i]) || newick_delimiter (label[i]) || label[i] == '\'') quote = true;
    if (quote) {
      status = string_append (string, "'", 1);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
    for (i = 0; label[i]; ++i) {
      status = string_append (string, label + i, 1);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (quote && label[i] == '\'') {
        status = string_append (string, "'", 1);
        if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      }
    }
    if (quote) {
      status = string_append (string, "'", 1);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    }
  }
  if (tree->lengths && !isnan (tree->lengths[node])) {
    size_t source = 0, target = 0;
    count = snprintf (number, sizeof (number), "%.17g", tree->lengths[node]);
    if (count < 0 || (size_t)count >= sizeof (number)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    /* %g uses ASCII digits and a locale-specific decimal separator. Replace that separator without calling setlocale or localeconv, both of
       which expose shared locale state. */
    while (number[source]) {
      if (ascii_digit (number[source]) || number[source] == '+' || number[source] == '-' || number[source] == 'e' ||
          number[source] == 'E')
        decimal[target++] = number[source++];
      else {
        decimal[target++] = '.';
        do {
          ++source;
        } while (number[source] && !ascii_digit (number[source]) && number[source] != 'e' && number[source] != 'E');
      }
    }
    status = string_append (string, ":", 1);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
    status = string_append (string, decimal, target);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  return CRPX_OK;
}

crpx_status
crpx_tree_to_newick (const crpx_tree *tree, char **result)
{
  tree_string string = {NULL, 0, 0};
  crpx_node_id node;
  crpx_status status;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!tree->count) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = string_append (&string, tree->rooted ? "[&R] " : "[&U] ", 5);
  if (status != CRPX_OK) { free (string.data); return CRPX_REPORT_STATUS (status); }
  node = tree->root;
  for (;;) {
    if (tree->nodes[node].first_child != CRPX_NODE_NONE) {
      status = string_append (&string, "(", 1);
      if (status != CRPX_OK) break;
      node = tree->nodes[node].first_child;
      continue;
    }
    status = write_suffix (tree, node, &string);
    if (status != CRPX_OK) break;
    for (;;) {
      if (node == tree->root) {
        status = string_append (&string, ";", 1);
        goto finished;
      }
      if (tree->nodes[node].next_sibling != CRPX_NODE_NONE) {
        status = string_append (&string, ",", 1);
        if (status != CRPX_OK) goto finished;
        node = tree->nodes[node].next_sibling;
        break;
      }
      node = tree->nodes[node].parent;
      status = string_append (&string, ")", 1);
      if (status != CRPX_OK) goto finished;
      status = write_suffix (tree, node, &string);
      if (status != CRPX_OK) goto finished;
    }
  }
finished:
  if (status != CRPX_OK) { free (string.data); return CRPX_REPORT_STATUS (status); }
  *result = string.data;
  return CRPX_OK;
}

void
crpx_tree_string_free (char *string)
{
  free (string);
}

crpx_status
crpx_tree_workspace_new (uint32_t features, crpx_tree_workspace **result)
{
  crpx_tree_workspace *workspace;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!features || (features & ~((uint32_t)CRPX_TREE_WORKSPACE_ALL)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  workspace = (crpx_tree_workspace *)calloc (1, sizeof (*workspace));
  if (!workspace) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  workspace->features = features;
  *result = workspace;
  return CRPX_OK;
}

void
crpx_tree_workspace_free (crpx_tree_workspace *workspace)
{
  if (!workspace) return;
  free (workspace->preorder);
  free (workspace->postorder);
  free (workspace->depth);
  free (workspace->sisters);
  free (workspace->updated);
  free (workspace);
}

size_t
crpx_tree_workspace_storage_size (const crpx_tree_workspace *workspace)
{
  size_t bytes;
  if (!workspace) return 0;
  bytes = sizeof (*workspace);
  if (workspace->preorder) bytes += workspace->capacity * sizeof (*workspace->preorder);
  if (workspace->postorder) bytes += workspace->capacity * sizeof (*workspace->postorder);
  if (workspace->sisters) bytes += workspace->capacity * sizeof (*workspace->sisters);
  if (workspace->depth) bytes += workspace->capacity * sizeof (*workspace->depth);
  if (workspace->updated) bytes += workspace->capacity * sizeof (*workspace->updated);
  return bytes;
}

void
crpx_tree_workspace_reset (crpx_tree_workspace *workspace)
{
  if (!workspace) return;
  workspace->tree = NULL;
  workspace->revision = 0;
  workspace->count = 0;
}

bool
crpx_tree_workspace_is_current (const crpx_tree_workspace *workspace, const crpx_tree *tree)
{
  return workspace && tree && workspace->tree == tree && workspace->revision == tree->revision;
}

crpx_status
crpx_tree_workspace_refresh (crpx_tree_workspace *workspace, const crpx_tree *tree)
{
  crpx_node_id *preorder = NULL, *postorder = NULL, *sisters = NULL;
  uint32_t *depths = NULL;
  uint8_t *updated = NULL;
  crpx_node_id node, first, second;
  uint32_t depth = 0;
  size_t pre = 0, post = 0, i;
  crpx_status status;
  if (!workspace || !tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (crpx_tree_workspace_is_current (workspace, tree)) return CRPX_OK;
  status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (tree->count > workspace->capacity) {
    if (workspace->features & CRPX_TREE_WORKSPACE_TRAVERSAL) {
      preorder = (crpx_node_id *)malloc (tree->count * sizeof (*preorder));
      postorder = (crpx_node_id *)malloc (tree->count * sizeof (*postorder));
      if (!preorder || !postorder) goto allocation_failed;
    }
    if (workspace->features & CRPX_TREE_WORKSPACE_DEPTH) {
      depths = (uint32_t *)malloc (tree->count * sizeof (*depths));
      if (!depths) goto allocation_failed;
    }
    if (workspace->features & CRPX_TREE_WORKSPACE_SISTERS) {
      sisters = (crpx_node_id *)malloc (tree->count * sizeof (*sisters));
      if (!sisters) goto allocation_failed;
    }
    if (workspace->features & CRPX_TREE_WORKSPACE_UPDATED) {
      updated = (uint8_t *)malloc (tree->count * sizeof (*updated));
      if (!updated) goto allocation_failed;
    }
    free (workspace->preorder);
    workspace->preorder = preorder;
    free (workspace->postorder);
    workspace->postorder = postorder;
    free (workspace->depth);
    workspace->depth = depths;
    free (workspace->sisters);
    workspace->sisters = sisters;
    free (workspace->updated);
    workspace->updated = updated;
    workspace->capacity = tree->count;
  }
  if (workspace->updated && tree->count) memset (workspace->updated, 0, tree->count * sizeof (*workspace->updated));
  if (workspace->sisters) {
    for (i = 0; i < tree->count; ++i) workspace->sisters[i] = CRPX_NODE_NONE;
    for (i = 0; i < tree->count; ++i) {
      first = tree->nodes[i].first_child;
      if (first == CRPX_NODE_NONE) continue;
      second = tree->nodes[first].next_sibling;
      if (second != CRPX_NODE_NONE && tree->nodes[second].next_sibling == CRPX_NODE_NONE) {
        workspace->sisters[first] = second;
        workspace->sisters[second] = first;
      }
    }
  }
  node = tree->root;
  while (node != CRPX_NODE_NONE) {
    if (workspace->preorder) workspace->preorder[pre++] = node;
    if (workspace->depth) workspace->depth[node] = depth;
    if (tree->nodes[node].first_child != CRPX_NODE_NONE) { node = tree->nodes[node].first_child; ++depth; continue; }
    for (;;) {
      if (workspace->postorder) workspace->postorder[post++] = node;
      if (tree->nodes[node].next_sibling != CRPX_NODE_NONE) { node = tree->nodes[node].next_sibling; break; }
      node = tree->nodes[node].parent;
      if (node == CRPX_NODE_NONE) break;
      --depth;
    }
  }
  workspace->tree = tree;
  workspace->revision = tree->revision;
  workspace->count = tree->count;
  return CRPX_OK;
allocation_failed:
  free (preorder);
  free (postorder);
  free (depths);
  free (sisters);
  free (updated);
  return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
}

size_t
crpx_tree_workspace_node_count (const crpx_tree_workspace *workspace)
{
  return workspace ? workspace->count : 0;
}
const crpx_node_id *
crpx_tree_workspace_preorder (const crpx_tree_workspace *workspace)
{
  return workspace ? workspace->preorder : NULL;
}
const crpx_node_id *
crpx_tree_workspace_postorder (const crpx_tree_workspace *workspace)
{
  return workspace ? workspace->postorder : NULL;
}
const uint32_t *
crpx_tree_workspace_depth (const crpx_tree_workspace *workspace)
{
  return workspace ? workspace->depth : NULL;
}
const crpx_node_id *
crpx_tree_workspace_sisters (const crpx_tree_workspace *workspace)
{
  return workspace ? workspace->sisters : NULL;
}

crpx_status
crpx_tree_workspace_set_updated (crpx_tree_workspace *workspace, const crpx_tree *tree, crpx_node_id node,
                                 uint8_t flags)
{
  if (!workspace || !tree || flags > CRPX_TREE_UPDATED_BOTH) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!(workspace->features & CRPX_TREE_WORKSPACE_UPDATED)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (!crpx_tree_workspace_is_current (workspace, tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  workspace->updated[node] = flags;
  return CRPX_OK;
}

crpx_status
crpx_tree_workspace_get_updated (const crpx_tree_workspace *workspace, const crpx_tree *tree, crpx_node_id node,
                                 uint8_t *flags)
{
  if (!workspace || !tree || !flags) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!(workspace->features & CRPX_TREE_WORKSPACE_UPDATED)) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (!crpx_tree_workspace_is_current (workspace, tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  if (!valid_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  *flags = workspace->updated[node];
  return CRPX_OK;
}

/* Optional reversible editing. The canonical tree owns current strings; the journal temporarily retains replaced baseline strings until
   commit/rollback. */
crpx_status
crpx_tree_edit_new (bool enabled, crpx_tree_edit **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof **out);
  if (!*out) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  (*out)->enabled = enabled;
  return CRPX_OK;
}

bool
crpx_tree_edit_is_enabled (const crpx_tree_edit *edit)
{
  return edit && edit->enabled;
}
bool
crpx_tree_edit_is_active (const crpx_tree_edit *edit)
{
  return edit && edit->active;
}
crpx_tree *
crpx_tree_edit_get_tree (const crpx_tree_edit *edit)
{
  return edit ? edit->tree : NULL;
}

size_t
crpx_tree_edit_storage_size (const crpx_tree_edit *edit)
{
  if (!edit) return 0;
  size_t size = sizeof *edit + edit->capacity * (sizeof *edit->undo + sizeof *edit->changes) +
                edit->slot_capacity * sizeof *edit->slots;
  if (edit->active && edit->enabled)
    for (size_t i = 0; i < edit->count; i++) {
      char *label = edit->undo[i].label;
      crpx_node_id node = edit->changes[i].node;
      if ((edit->changes[i].categories & CRPX_TREE_CHANGE_LABEL) && label &&
          (!edit->tree->labels || edit->tree->labels[node] != label))
        size += strlen (label) + 1;
    }
  return size;
}

crpx_status
crpx_tree_edit_begin (crpx_tree_edit *edit, crpx_tree *tree)
{
  if (!edit || !tree || edit->active || tree->active_edit) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  edit->tree = tree;
  edit->active = true;
  edit->has_record = true;
  edit->rolled_back = false;
  edit->before_count = tree->count;
  edit->before_root = tree->root;
  edit->before_rooted = tree->rooted;
  edit->before_revision = tree->revision;
  edit->had_lengths = tree->lengths != NULL;
  edit->had_labels = tree->labels != NULL;
  edit->count = 0;
  edit->categories = 0;
  if (edit->slot_capacity) memset (edit->slots, 0, edit->slot_capacity * sizeof *edit->slots);
  tree->active_edit = edit;
  return CRPX_OK;
}

crpx_status
crpx_tree_edit_commit (crpx_tree_edit *edit)
{
  if (!edit || !edit->active || !edit->tree || edit->tree->active_edit != edit)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (edit->enabled)
    for (size_t i = 0; i < edit->count; i++) {
      crpx_node_id node = edit->changes[i].node;
      char *original = edit->undo[i].label;
      if ((edit->changes[i].categories & CRPX_TREE_CHANGE_LABEL) && original &&
          (!edit->tree->labels || edit->tree->labels[node] != original))
        free (original);
    }
  edit->after_revision = edit->tree->revision;
  edit->tree->active_edit = NULL;
  edit->active = false;
  return CRPX_OK;
}

crpx_status
crpx_tree_edit_rollback (crpx_tree_edit *edit)
{
  if (!edit || !edit->active || !edit->tree || edit->tree->active_edit != edit)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!edit->enabled) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_tree *tree = edit->tree;
  bool changed = tree->revision != edit->before_revision;
  /* Each enabled forward edit reserves this final revision before writing. */
  if (changed && tree->revision == UINT64_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < edit->count; i++) {
    crpx_node_id node = edit->changes[i].node;
    tree_undo_node *undo = &edit->undo[i];
    if ((edit->changes[i].categories & CRPX_TREE_CHANGE_LABEL) && tree->labels && tree->labels[node] != undo->label)
      free (tree->labels[node]);
    if (tree->labels) tree->labels[node] = undo->label;
    if (tree->lengths) tree->lengths[node] = undo->length;
    if (undo->existed) tree->nodes[node] = undo->links;
  }
  for (size_t i = edit->before_count; i < tree->count; i++) {
    if (tree->labels) tree->labels[i] = NULL;
    if (tree->lengths) tree->lengths[i] = NAN;
  }
  tree->count = edit->before_count;
  tree->root = edit->before_root;
  tree->rooted = edit->before_rooted;
  if (!edit->had_lengths) { free (tree->lengths); tree->lengths = NULL; }
  if (!edit->had_labels) { free (tree->labels); tree->labels = NULL; }
  if (changed) {
    tree->revision++;
    if (edit->categories & (CRPX_TREE_CHANGE_TOPOLOGY | CRPX_TREE_CHANGE_ROOT | CRPX_TREE_CHANGE_NODE_COUNT))
      tree->topology_revision++;
  }
  edit->after_revision = tree->revision;
  tree->active_edit = NULL;
  edit->active = false;
  edit->rolled_back = true;
  return CRPX_OK;
}

void
crpx_tree_edit_free (crpx_tree_edit *edit)
{
  if (!edit) return;
  if (edit->active) {
    if (edit->enabled) crpx_tree_edit_rollback (edit);
    else crpx_tree_edit_commit (edit);
  }
  free (edit->undo);
  free (edit->changes);
  free (edit->slots);
  free (edit);
}

crpx_status
crpx_tree_edit_get_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record)
{
  if (!edit || !record || !edit->has_record || !edit->tree) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!edit->enabled) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  if (!edit->active && edit->tree->revision != edit->after_revision)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *record = (crpx_tree_edit_record){edit->tree,    edit->before_revision, edit->tree->revision, edit->categories,
                                    edit->changes, edit->count,           edit->rolled_back};
  return CRPX_OK;
}

/* Existing entry points pass no authorization token and retain their behavior whenever the caller has not opted into an active edit. */
crpx_status
crpx_tree_reserve (crpx_tree *tree, size_t capacity)
{
  return crpx_tree_reserve_impl (tree, capacity, NULL);
}
crpx_status
crpx_tree_add_node (crpx_tree *tree, crpx_node_id parent, crpx_node_id *node)
{
  return crpx_tree_add_node_impl (tree, parent, node, NULL);
}
crpx_status
crpx_tree_set_label (crpx_tree *tree, crpx_node_id node, const char *label)
{
  return crpx_tree_set_label_impl (tree, node, label, NULL);
}
crpx_status
crpx_tree_set_branch_length (crpx_tree *tree, crpx_node_id node, double length)
{
  return crpx_tree_set_branch_length_impl (tree, node, length, NULL);
}
crpx_status
crpx_tree_clear_branch_length (crpx_tree *tree, crpx_node_id node)
{
  return crpx_tree_clear_branch_length_impl (tree, node, NULL);
}
crpx_status
crpx_tree_reparent (crpx_tree *tree, crpx_node_id node, crpx_node_id parent)
{
  return crpx_tree_reparent_impl (tree, node, parent, NULL);
}
crpx_status
crpx_tree_reroot (crpx_tree *tree, crpx_node_id node)
{
  if (tree && tree->rooted)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Replacing the root of an already rooted tree");
  uint64_t before = tree ? tree->revision : 0;
  crpx_status status = crpx_tree_reroot_impl (tree, node, NULL);
  if (status == CRPX_OK && !tree->rooted) {
    /* Even an unchanged storage root can acquire biological meaning; invalidate cached interpretations. */
    if (tree->revision == before) status = crpx_tree_set_rooted (tree, true);
    else tree->rooted = true;
  }
  return status;
}
crpx_status
crpx_tree_reroot_edge (crpx_tree *tree, crpx_node_id child, double fraction, crpx_tree_edge_root_policy policy,
                       crpx_node_id *root)
{
  if (tree && tree->rooted)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Replacing the root of an already rooted tree");
  uint64_t before = tree ? tree->revision : 0;
  crpx_status status = crpx_tree_reroot_edge_impl (tree, child, fraction, policy, root, NULL);
  if (status == CRPX_OK && !tree->rooted) {
    /* Even an unchanged storage root can acquire biological meaning; invalidate cached interpretations. */
    if (tree->revision == before) status = crpx_tree_set_rooted (tree, true);
    else tree->rooted = true;
  }
  return status;
}
crpx_status
crpx_tree_swap_subtrees (crpx_tree *tree, crpx_node_id first, crpx_node_id second)
{
  return crpx_tree_swap_subtrees_impl (tree, first, second, NULL);
}
crpx_status
crpx_tree_spr (crpx_tree *tree, crpx_node_id prune, crpx_node_id regraft, double fraction)
{
  return crpx_tree_spr_impl (tree, prune, regraft, fraction, NULL);
}

/* Every journaled operation carries its handle explicitly into the same canonical implementation, including nested internal reserve
   operations. */
crpx_status
crpx_tree_edit_add_node (crpx_tree_edit *edit, crpx_node_id parent, crpx_node_id *node)
{
  return crpx_tree_add_node_impl (edit ? edit->tree : NULL, parent, node, edit);
}
crpx_status
crpx_tree_edit_set_label (crpx_tree_edit *edit, crpx_node_id node, const char *label)
{
  return crpx_tree_set_label_impl (edit ? edit->tree : NULL, node, label, edit);
}
crpx_status
crpx_tree_edit_set_branch_length (crpx_tree_edit *edit, crpx_node_id node, double length)
{
  return crpx_tree_set_branch_length_impl (edit ? edit->tree : NULL, node, length, edit);
}
crpx_status
crpx_tree_edit_clear_branch_length (crpx_tree_edit *edit, crpx_node_id node)
{
  return crpx_tree_clear_branch_length_impl (edit ? edit->tree : NULL, node, edit);
}
crpx_status
crpx_tree_edit_reparent (crpx_tree_edit *edit, crpx_node_id node, crpx_node_id parent)
{
  return crpx_tree_reparent_impl (edit ? edit->tree : NULL, node, parent, edit);
}
crpx_status
crpx_tree_edit_reroot (crpx_tree_edit *edit, crpx_node_id node)
{
  bool was_rooted = edit && edit->tree && edit->tree->rooted;
  uint64_t before = edit && edit->tree ? edit->tree->revision : 0;
  crpx_status status = crpx_tree_reroot_impl (edit ? edit->tree : NULL, node, edit);
  if (status == CRPX_OK && !was_rooted) {
    if (edit->tree->revision == before) {
      if (before == UINT64_MAX || edit->tree->topology_revision == UINT64_MAX)
        return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
      ++edit->tree->revision;
      ++edit->tree->topology_revision;
    }
    edit->tree->rooted = true;
  }
  return status;
}
crpx_status
crpx_tree_edit_reroot_edge (crpx_tree_edit *edit, crpx_node_id child, double fraction,
                            crpx_tree_edge_root_policy policy, crpx_node_id *root)
{
  crpx_status status = crpx_tree_reroot_edge_impl (edit ? edit->tree : NULL, child, fraction, policy, root, edit);
  if (status == CRPX_OK) edit->tree->rooted = true;
  return status;
}
crpx_status
crpx_tree_edit_swap_subtrees (crpx_tree_edit *edit, crpx_node_id first, crpx_node_id second)
{
  return crpx_tree_swap_subtrees_impl (edit ? edit->tree : NULL, first, second, edit);
}
crpx_status
crpx_tree_edit_spr (crpx_tree_edit *edit, crpx_node_id prune, crpx_node_id regraft, double fraction)
{
  return crpx_tree_spr_impl (edit ? edit->tree : NULL, prune, regraft, fraction, edit);
}

bool
crpx_tree_has_branch_lengths (const crpx_tree *tree)
{
  if (tree && tree->lengths)
    for (size_t i = 0; i < tree->count; i++) if (!isnan (tree->lengths[i])) return true;
  return false;
}

/*! Validate a fixed-ID graph before publishing any changed relationship. Leaf identity, labels and branch values stay attached to the same
   nodes. Undo records cover only differing triples; validation scratch is transient. */
crpx_status
crpx_tree_edit_rewire (crpx_tree_edit *edit, const crpx_tree_links *links, size_t count, crpx_node_id root)
{
  if (!edit || !edit->active || !edit->tree || (!links && count))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree *tree = edit->tree;
  if (edit_permission (tree, edit) != CRPX_OK || count != tree->count)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < count; i++)
    if ((tree->nodes[i].first_child == CRPX_NODE_NONE) != (links[i].first_child == CRPX_NODE_NONE))
      return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  crpx_tree proposed = *tree;
  proposed.nodes = (crpx_tree_node *)links;
  proposed.root = root;
  proposed.active_edit = NULL;
  crpx_status status = crpx_tree_validate (&proposed);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t changed = 0;
  for (size_t i = 0; i < count; i++) if (memcmp (&tree->nodes[i], &links[i], sizeof *links)) changed++;
  if (!changed && root == tree->root) return CRPX_OK;
  if (tree->revision == UINT64_MAX || tree->topology_revision == UINT64_MAX)
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  uint32_t categories = CRPX_TREE_CHANGE_TOPOLOGY | (root != tree->root ? CRPX_TREE_CHANGE_ROOT : 0);
  status = edit_prepare (tree, edit, changed, categories);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t i = 0; i < count; i++) if (memcmp (&tree->nodes[i], &links[i], sizeof *links)) {
    edit_save (tree, edit, (crpx_node_id)i, categories);
    tree->nodes[i] = links[i];
  }
  tree->root = root;
  tree->revision++;
  tree->topology_revision++;
  return CRPX_OK;
}

crpx_status
crpx_tree_edit_replace_topology (crpx_tree_edit *edit, crpx_node_id root, const crpx_node_id *parents,
                                 const crpx_node_id *first_children, const crpx_node_id *next_siblings, size_t count)
{
  if (!edit || (!parents && count) || (!first_children && count) || (!next_siblings && count) ||
      count > SIZE_MAX / sizeof (crpx_tree_links))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_links *links = count ? malloc (count * sizeof *links) : NULL;
  if (count && !links) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  for (size_t i = 0; i < count; i++) links[i] = (crpx_tree_links){parents[i], first_children[i], next_siblings[i]};
  crpx_status status = crpx_tree_edit_rewire (edit, links, count, root);
  free (links);
  return status;
}

/* Forward the original ABI to the same implementation as the public names above. */
const char *
crpx_tree_label (const crpx_tree *tree, crpx_node_id node)
{ return crpx_tree_get_label (tree, node); }

crpx_status
crpx_tree_branch_length (const crpx_tree *tree, crpx_node_id node, double *length)
{ return crpx_tree_get_branch_length (tree, node, length); }

crpx_status
crpx_tree_branch_length_or (const crpx_tree *tree, crpx_node_id node, double fallback, double *length)
{ return crpx_tree_get_branch_length_or (tree, node, fallback, length); }

bool
crpx_tree_edit_enabled (const crpx_tree_edit *edit)
{ return crpx_tree_edit_is_enabled (edit); }

crpx_tree *
crpx_tree_edit_tree (const crpx_tree_edit *edit)
{ return crpx_tree_edit_get_tree (edit); }

crpx_status
crpx_tree_edit_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record)
{ return crpx_tree_edit_get_changes (edit, record); }

crpx_status
crpx_tree_from_newick (const char *newick, crpx_tree **result, size_t *error_offset)
{ return crpx_tree_new_from_newick (newick, result, error_offset); }

crpx_status
crpx_tree_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting, crpx_tree **result,
                                    size_t *error_offset)
{ return crpx_tree_new_from_newick_with_rooting (newick, rooting, result, error_offset); }
