/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * General-purpose replacements for biomcmc-lib topology randomisation. */
/* Generate or rearrange tree topologies using an explicit random stream. */
#include "topology_randomise.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t
random_bounded (crpx_tree_random_function random_word, void *state, uint64_t bound)
{
  uint64_t word, threshold = (UINT64_C (0) - bound) % bound;
  do {
    word = random_word (state);
  } while (word < threshold);
  return word % bound;
}

typedef struct {
  crpx_node_id first, second;
} random_children;
typedef struct {
  crpx_node_id source, parent;
} random_frame;

crpx_status
crpx_tree_new_random_binary (size_t leaves, const char *const *labels, crpx_tree_random_function random_word,
                             void *state, crpx_tree **result)
{
  crpx_tree *tree = NULL;
  crpx_node_id *active = NULL, node;
  random_children *children = NULL;
  random_frame *stack = NULL, frame;
  size_t count, i, first, second, pending, next;
  char label[32];
  crpx_status status;
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!leaves || !random_word) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (leaves - 1 > (UINT32_MAX - 1) / 2 || leaves > SIZE_MAX / sizeof (*active))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  count = leaves * 2 - 1;
  if (count > SIZE_MAX / sizeof (*children) || count > SIZE_MAX / sizeof (*stack))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (labels)
    for (i = 0; i < leaves; ++i) if (!labels[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  active = (crpx_node_id *)malloc (leaves * sizeof (*active));
  children = (random_children *)malloc (count * sizeof (*children));
  stack = (random_frame *)malloc (count * sizeof (*stack));
  if (!active || !children || !stack) { status = CRPX_ERROR_ALLOCATION; goto finished; }
  for (i = 0; i < leaves; ++i) active[i] = (crpx_node_id)i;
  next = leaves;
  for (i = leaves; i > 1; --i) {
    first = (size_t)random_bounded (random_word, state, i);
    node = active[first];
    active[first] = active[i - 1];
    second = (size_t)random_bounded (random_word, state, i - 1);
    children[next].first = node;
    children[next].second = active[second];
    active[second] = (crpx_node_id)next++;
  }
  status = crpx_tree_new (&tree);
  if (status != CRPX_OK) goto finished;
  status = crpx_tree_reserve (tree, count);
  if (status != CRPX_OK) goto finished;
  stack[0].source = active[0];
  stack[0].parent = CRPX_NODE_NONE;
  pending = 1;
  while (pending) {
    frame = stack[--pending];
    status = crpx_tree_add_node (tree, frame.parent, &node);
    if (status != CRPX_OK) goto finished;
    if (frame.source < leaves) {
      if (!labels) snprintf (label, sizeof (label), "%u", (unsigned)frame.source);
      status = crpx_tree_set_label (tree, node, labels ? labels[frame.source] : label);
      if (status != CRPX_OK) goto finished;
    } else {
      stack[pending].source = children[frame.source].second;
      stack[pending++].parent = node;
      stack[pending].source = children[frame.source].first;
      stack[pending++].parent = node;
    }
  }
finished:
  free (active);
  free (children);
  free (stack);
  if (status != CRPX_OK) crpx_tree_free (tree);
  else *result = tree;
  return CRPX_REPORT_STATUS (status);
}

static crpx_node_id
binary_sister (const crpx_tree *tree, crpx_node_id node)
{
  crpx_node_id parent = crpx_tree_parent (tree, node), first, second;
  if (parent == CRPX_NODE_NONE) return CRPX_NODE_NONE;
  first = crpx_tree_first_child (tree, parent);
  second = crpx_tree_next_sibling (tree, first);
  if (second == CRPX_NODE_NONE || crpx_tree_next_sibling (tree, second) != CRPX_NODE_NONE) return CRPX_NODE_NONE;
  return first == node ? second : first;
}

static bool
binary_node (const crpx_tree *tree, crpx_node_id node)
{
  crpx_node_id first = crpx_tree_first_child (tree, node), second;
  if (first == CRPX_NODE_NONE) return false;
  second = crpx_tree_next_sibling (tree, first);
  return second != CRPX_NODE_NONE && crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE;
}

crpx_status
crpx_tree_nni (crpx_tree *tree, crpx_node_id node, unsigned child_choice)
{
  crpx_node_id sister, child;
  if (!tree || child_choice > 1) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (node >= crpx_tree_node_count (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  sister = binary_sister (tree, node);
  if (sister == CRPX_NODE_NONE || !binary_node (tree, node)) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  child = crpx_tree_first_child (tree, node);
  if (child_choice) child = crpx_tree_next_sibling (tree, child);
  return CRPX_REPORT_STATUS (crpx_tree_swap_subtrees (tree, child, sister));
}

/* An unrooted convenience draw uses the existing edge kernel and journal. Rooted convenience laws below are retained only for explicitly
   rooted trees. Branch-length transport on general unrooted SPR requires an explicit policy; the topology-only kernel rejects such inputs
   before changing the tree. */
static crpx_status
random_unrooted (crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_tree_random_function random_word, void *state)
{
  if (crpx_tree_has_branch_lengths (tree)) {
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
        "Unrooted random moves require a tree with all lengths cleared, including the root stem");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  crpx_node_id reference_tip = CRPX_NODE_NONE;
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++)
    if (crpx_tree_first_child (tree, i) == CRPX_NODE_NONE) { reference_tip = (crpx_node_id)i; break; }
  crpx_tree_edit *edit = NULL;
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_proposal_info info;
  crpx_status status = crpx_tree_edit_new (true, &edit);
  if (status == CRPX_OK) status = crpx_tree_proposal_workspace_new (&workspace);
  if (status == CRPX_OK) status = crpx_tree_edit_begin (edit, tree);
  if (status == CRPX_OK)
    status = crpx_tree_proposal_apply_random (edit, kind, reference_tip, random_word, state, workspace, &info);
  if (status == CRPX_OK) status = crpx_tree_edit_commit (edit);
  else if (crpx_tree_edit_is_active (edit)) (void)crpx_tree_edit_rollback (edit);
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_edit_free (edit);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_random_nni (crpx_tree *tree, crpx_tree_random_function random_word, void *state)
{
  size_t i, eligible = 0;
  crpx_node_id selected = CRPX_NODE_NONE, node;
  if (!tree || !random_word) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_is_rooted (tree)) return random_unrooted (tree, CRPX_TREE_PROPOSAL_UNROOTED_NNI, random_word, state);
  for (i = 0; i < crpx_tree_node_count (tree); ++i) {
    node = (crpx_node_id)i;
    if (!binary_node (tree, node) || binary_sister (tree, node) == CRPX_NODE_NONE) continue;
    if (!random_bounded (random_word, state, ++eligible)) selected = node;
  }
  if (selected == CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  return CRPX_REPORT_STATUS (crpx_tree_nni (tree, selected, (unsigned)random_bounded (random_word, state, 2)));
}

crpx_status
crpx_tree_random_spr (crpx_tree *tree, double graft_fraction, crpx_tree_random_function random_word, void *state)
{
  crpx_tree_workspace *workspace = NULL;
  const crpx_node_id *preorder, *postorder;
  uint32_t *sizes = NULL;
  crpx_node_id selected = CRPX_NODE_NONE, node, parent, sister, target = CRPX_NODE_NONE;
  size_t count, i, eligible = 0, selected_begin = 0, selected_end, rank;
  crpx_status status;
  if (!tree || !random_word || !isfinite (graft_fraction) || graft_fraction < 0 || graft_fraction > 1)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_tree_is_rooted (tree)) return random_unrooted (tree, CRPX_TREE_PROPOSAL_UNROOTED_SPR, random_word, state);
  count = crpx_tree_node_count (tree);
  if (count < 4) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  sizes = (uint32_t *)malloc (count * sizeof (*sizes));
  if (!sizes) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace);
  if (status != CRPX_OK) goto finished;
  status = crpx_tree_workspace_refresh (workspace, tree);
  if (status != CRPX_OK) goto finished;
  preorder = crpx_tree_workspace_preorder (workspace);
  postorder = crpx_tree_workspace_postorder (workspace);
  for (i = 0; i < count; ++i) sizes[i] = 1;
  for (i = 0; i < count; ++i) {
    node = postorder[i];
    parent = crpx_tree_parent (tree, node);
    if (parent != CRPX_NODE_NONE) sizes[parent] += sizes[node];
  }
  for (i = 0; i < count; ++i) {
    node = preorder[i];
    if (binary_sister (tree, node) == CRPX_NODE_NONE || count - sizes[node] <= 2) continue;
    if (!random_bounded (random_word, state, ++eligible)) { selected = node; selected_begin = i; }
  }
  if (selected == CRPX_NODE_NONE) { status = CRPX_ERROR_NOT_FOUND; goto finished; }
  parent = crpx_tree_parent (tree, selected);
  sister = binary_sister (tree, selected);
  selected_end = selected_begin + sizes[selected];
  rank = (size_t)random_bounded (random_word, state, count - sizes[selected] - 2);
  for (i = 0; i < count; ++i) {
    if (i >= selected_begin && i < selected_end) continue;
    node = preorder[i];
    if (node == parent || node == sister) continue;
    if (!rank) { target = node; break; }
    --rank;
  }
  status = crpx_tree_spr (tree, selected, target, graft_fraction);
finished:
  free (sizes);
  crpx_tree_workspace_free (workspace);
  return CRPX_REPORT_STATUS (status);
}

/* Additive Metropolis interfaces: the old random_* laws above stay unchanged. Auxiliary move descriptions can coincide in topology space.
   The inverse description is a bijection, so Hastings' ratio applies to descriptions before summing them, rather than mistaking one
   description's probability for a marginal topology probability. Hastings (1970), doi:10.1093/biomet/57.1.97; Green (1995),
   doi:10.1093/biomet/82.4.711. */
typedef struct {
  crpx_node_id neighbours[3], up, old_children[3];
  size_t degree, size, preorder;
} proposal_node;
struct crpx_tree_proposal_workspace {
  crpx_tree_links *links;
  proposal_node *nodes;
  crpx_node_id *stack, *candidates;
  size_t capacity, count;
  crpx_node_id root, reference_tip, reference_neighbour;
  bool artificial_root;
};

/*! Allocate empty caller-owned scratch; arrays grow lazily outside the tree. */
crpx_status
crpx_tree_proposal_workspace_new (crpx_tree_proposal_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = (crpx_tree_proposal_workspace *)calloc (1, sizeof (**out));
  return *out ? CRPX_OK : CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
}

/*! Free scratch without retaining or destroying any tree or edit handle. */
void
crpx_tree_proposal_workspace_free (crpx_tree_proposal_workspace *workspace)
{
  if (!workspace) return;
  free (workspace->links);
  free (workspace->nodes);
  free (workspace->stack);
  free (workspace->candidates);
  free (workspace);
}

/*! Report retained bytes, excluding allocator metadata. */
size_t
crpx_tree_proposal_workspace_storage_size (const crpx_tree_proposal_workspace *workspace)
{
  return workspace
             ? sizeof (*workspace) + workspace->capacity * (sizeof (*workspace->links) + sizeof (*workspace->nodes) +
                                                            2 * sizeof (*workspace->stack))
             : 0;
}

/*! Reserve all scratch before publication; allocation failure preserves it. */
static crpx_status
proposal_reserve (crpx_tree_proposal_workspace *workspace, size_t count)
{
  crpx_tree_links *links;
  proposal_node *nodes;
  crpx_node_id *stack, *candidates;
  size_t capacity = workspace->capacity ? workspace->capacity : 16;
  if (count <= workspace->capacity) return CRPX_OK;
  while (capacity < count) {
    if (capacity > SIZE_MAX / 2) { capacity = count; break; }
    capacity *= 2;
  }
  if (capacity > SIZE_MAX / (sizeof (*nodes) + sizeof (*links) + 2 * sizeof (*stack))) return CRPX_ERROR_OVERFLOW;
  links = (crpx_tree_links *)malloc (capacity * sizeof (*links));
  nodes = (proposal_node *)malloc (capacity * sizeof (*nodes));
  stack = (crpx_node_id *)malloc (capacity * sizeof (*stack));
  candidates = (crpx_node_id *)malloc (capacity * sizeof (*candidates));
  if (!links || !nodes || !stack || !candidates) {
    free (links);
    free (nodes);
    free (stack);
    free (candidates);
    return CRPX_ERROR_ALLOCATION;
  }
  free (workspace->links);
  free (workspace->nodes);
  free (workspace->stack);
  free (workspace->candidates);
  workspace->links = links;
  workspace->nodes = nodes;
  workspace->stack = stack;
  workspace->candidates = candidates;
  workspace->capacity = capacity;
  return CRPX_OK;
}

/*! Classify only supported unrooted kernels. */
static bool
proposal_unrooted (crpx_tree_proposal_kind kind)
{
  return kind == CRPX_TREE_PROPOSAL_UNROOTED_SPR || kind == CRPX_TREE_PROPOSAL_UNROOTED_NNI;
}

/*! Append one edge to a binary unrooted graph with degree at most three. */
static crpx_status
proposal_connect (crpx_tree_proposal_workspace *workspace, crpx_node_id first, crpx_node_id second)
{
  proposal_node *a = &workspace->nodes[first], *b = &workspace->nodes[second];
  if (a->degree >= 3 || b->degree >= 3) return CRPX_ERROR_TOPOLOGY;
  a->neighbours[a->degree++] = second;
  b->neighbours[b->degree++] = first;
  return CRPX_OK;
}

/*! Remove a known edge from scratch, never from the public tree directly. */
static crpx_status
proposal_disconnect (crpx_tree_proposal_workspace *workspace, crpx_node_id first, crpx_node_id second)
{
  proposal_node *a = &workspace->nodes[first], *b = &workspace->nodes[second];
  size_t i, j;
  for (i = 0; i < a->degree && a->neighbours[i] != second; ++i) {}
  for (j = 0; j < b->degree && b->neighbours[j] != first; ++j) {}
  if (i == a->degree || j == b->degree) return CRPX_ERROR_TOPOLOGY;
  a->neighbours[i] = a->neighbours[--a->degree];
  b->neighbours[j] = b->neighbours[--b->degree];
  return CRPX_OK;
}

/* Traverse away from the reference tip so the same edge IDs work at every storage root. */
static void
proposal_orient (crpx_tree_proposal_workspace *workspace)
{
  size_t pending = 0, order = 0, i;
  crpx_node_id node, neighbour;
  workspace->nodes[workspace->reference_tip].up = CRPX_NODE_NONE;
  workspace->stack[pending++] = workspace->reference_tip;
  while (pending) {
    node = workspace->stack[--pending];
    workspace->nodes[node].preorder = order++;
    for (i = 0; i < workspace->nodes[node].degree; ++i) {
      neighbour = workspace->nodes[node].neighbours[i];
      if (neighbour == workspace->nodes[node].up) continue;
      workspace->nodes[neighbour].up = node;
      workspace->stack[pending++] = neighbour;
    }
  }
  workspace->reference_neighbour = workspace->nodes[workspace->reference_tip].neighbours[0];
}

/*! Iterative preorder and reverse accumulation give O(1) subtree membership. */
static void
proposal_rooted_sizes (crpx_tree_proposal_workspace *workspace)
{
  size_t pending = 0, order = 0, i;
  crpx_node_id node, child, parent;
  workspace->stack[pending++] = workspace->root;
  while (pending) {
    node = workspace->stack[--pending];
    workspace->nodes[node].preorder = order;
    workspace->candidates[order++] = node;
    workspace->nodes[node].size = 1;
    for (child = workspace->links[node].first_child; child != CRPX_NODE_NONE;
         child = workspace->links[child].next_sibling)
      workspace->stack[pending++] = child;
  }
  for (i = order; i > 0; --i) {
    node = workspace->candidates[i - 1];
    parent = workspace->links[node].parent;
    if (parent != CRPX_NODE_NONE) workspace->nodes[parent].size += workspace->nodes[node].size;
  }
}

/* Check the logical root and the absence of lengths before copying links into the proposal workspace. */
static crpx_status
proposal_load (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
               crpx_tree_proposal_workspace *workspace)
{
  size_t i, children, root_children = 0;
  crpx_node_id node, child;
  crpx_status status;
  if (!tree || !workspace || kind < CRPX_TREE_PROPOSAL_ROOTED_SPR || kind > CRPX_TREE_PROPOSAL_UNROOTED_NNI)
    return CRPX_ERROR_INVALID_ARGUMENT;
  status = crpx_tree_validate (tree);
  if (status != CRPX_OK) return status;
  if (!proposal_unrooted (kind) && !crpx_tree_is_rooted (tree)) return crpx_tree_require_rooted (tree);
  if (proposal_unrooted (kind) && crpx_tree_is_rooted (tree)) {
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
        "Unrooted proposals require an unrooted tree. Check the logical root before editing.");
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  if (crpx_tree_has_branch_lengths (tree)) return CRPX_ERROR_UNSUPPORTED;
  workspace->count = crpx_tree_node_count (tree);
  if (!workspace->count) return CRPX_ERROR_TOPOLOGY;
  status = proposal_reserve (workspace, workspace->count);
  if (status != CRPX_OK) return status;
  workspace->root = crpx_tree_root (tree);
  workspace->reference_tip = reference_tip;
  workspace->artificial_root = false;
  for (i = 0; i < workspace->count; ++i) {
    node = (crpx_node_id)i;
    workspace->links[i].parent = crpx_tree_parent (tree, node);
    workspace->links[i].first_child = crpx_tree_first_child (tree, node);
    workspace->links[i].next_sibling = crpx_tree_next_sibling (tree, node);
    workspace->nodes[i].degree = 0;
    children = 0;
    for (child = workspace->links[i].first_child; child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (tree, child)) {
      if (children == 3) return CRPX_ERROR_UNSUPPORTED;
      workspace->nodes[i].old_children[children++] = child;
    }
    for (size_t j = children; j < 3; ++j) workspace->nodes[i].old_children[j] = CRPX_NODE_NONE;
    if (node == workspace->root) root_children = children;
    else if (children && children != 2) return CRPX_ERROR_UNSUPPORTED;
    if (!proposal_unrooted (kind) && children && children != 2) return CRPX_ERROR_UNSUPPORTED;
  }
  if (!proposal_unrooted (kind)) {
    if (root_children && root_children != 2) return CRPX_ERROR_UNSUPPORTED;
    proposal_rooted_sizes (workspace);
    return CRPX_OK;
  }
  if (reference_tip >= workspace->count) return CRPX_ERROR_OUT_OF_RANGE;
  if (workspace->links[reference_tip].first_child != CRPX_NODE_NONE) return CRPX_ERROR_TOPOLOGY;
  if (root_children != 2 && root_children != 3) return CRPX_ERROR_UNSUPPORTED;
  workspace->artificial_root = root_children == 2;
  for (i = 0; i < workspace->count; ++i) {
    node = (crpx_node_id)i;
    child = workspace->links[i].parent;
    if (child == CRPX_NODE_NONE || (workspace->artificial_root && child == workspace->root)) continue;
    status = proposal_connect (workspace, node, child);
    if (status != CRPX_OK) return status;
  }
  if (workspace->artificial_root) {
    /* Suppress the storage root by joining its two original children directly. */
    const crpx_node_id *ends = workspace->nodes[workspace->root].old_children;
    status = proposal_connect (workspace, ends[0], ends[1]);
    if (status != CRPX_OK) return status;
  }
  if (workspace->nodes[reference_tip].degree != 1) return CRPX_ERROR_TOPOLOGY;
  workspace->reference_neighbour = workspace->nodes[reference_tip].neighbours[0];
  proposal_orient (workspace);
  return CRPX_OK;
}

/*! Return the other child of a binary parent in scratch relationships. */
static crpx_node_id
proposal_sister (const crpx_tree_proposal_workspace *workspace, crpx_node_id node)
{
  crpx_node_id parent = workspace->links[node].parent, first, second;
  if (parent == CRPX_NODE_NONE) return CRPX_NODE_NONE;
  first = workspace->links[parent].first_child;
  second = workspace->links[first].next_sibling;
  if (second == CRPX_NODE_NONE || workspace->links[second].next_sibling != CRPX_NODE_NONE) return CRPX_NODE_NONE;
  return first == node ? second : first;
}

/*! Count descriptions locally. SPR excludes the cut and adjacent edges; NNI targets distance-two edges in the line graph (Semple and Steel,
   2003). */
static size_t
proposal_target_count (const crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_kind kind, crpx_node_id first)
{
  crpx_node_id parent, neighbour;
  size_t edges, total = 0, i;
  if (first >= workspace->count) return 0;
  if (!proposal_unrooted (kind)) {
    if (proposal_sister (workspace, first) == CRPX_NODE_NONE) return 0;
    if (kind == CRPX_TREE_PROPOSAL_ROOTED_NNI) return workspace->links[first].first_child == CRPX_NODE_NONE ? 0 : 2;
    return workspace->count - workspace->nodes[first].size > 2 ? workspace->count - workspace->nodes[first].size - 2
                                                               : 0;
  }
  if (first == workspace->reference_tip || (workspace->artificial_root && first == workspace->root)) return 0;
  parent = workspace->nodes[first].up;
  if (parent == CRPX_NODE_NONE) return 0;
  if (kind == CRPX_TREE_PROPOSAL_UNROOTED_SPR) {
    edges = workspace->count - 1 - (workspace->artificial_root ? 1 : 0);
    return edges - workspace->nodes[first].degree - workspace->nodes[parent].degree + 1;
  }
  for (i = 0; i < workspace->nodes[first].degree; ++i) {
    neighbour = workspace->nodes[first].neighbours[i];
    if (neighbour != parent) total += workspace->nodes[neighbour].degree - 1;
  }
  for (i = 0; i < workspace->nodes[parent].degree; ++i) {
    neighbour = workspace->nodes[parent].neighbours[i];
    if (neighbour != first) total += workspace->nodes[neighbour].degree - 1;
  }
  return total;
}

/*! Count first descriptions without identifying coincident neighbours. */
static size_t
proposal_source_count (const crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_kind kind)
{
  size_t count = 0, i;
  for (i = 0; i < workspace->count; ++i) count += proposal_target_count (workspace, kind, (crpx_node_id)i) != 0;
  return count;
}

/*! Test a pair in O(1) using rooted intervals or local unrooted adjacency. */
static bool
proposal_target_eligible (const crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_kind kind,
                          crpx_node_id first, crpx_node_id second)
{
  crpx_node_id parent, sister, other_parent;
  size_t i;
  if (first >= workspace->count || second >= workspace->count || !proposal_target_count (workspace, kind, first))
    return false;
  if (!proposal_unrooted (kind)) {
    if (kind == CRPX_TREE_PROPOSAL_ROOTED_NNI) return workspace->links[second].parent == first;
    parent = workspace->links[first].parent;
    sister = proposal_sister (workspace, first);
    return second != parent && second != sister &&
           !(workspace->nodes[second].preorder >= workspace->nodes[first].preorder &&
             workspace->nodes[second].preorder - workspace->nodes[first].preorder < workspace->nodes[first].size);
  }
  if (second == workspace->reference_tip || (workspace->artificial_root && second == workspace->root)) return false;
  parent = workspace->nodes[first].up;
  other_parent = workspace->nodes[second].up;
  if (first == second || first == other_parent || parent == second || parent == other_parent) return false;
  if (kind == CRPX_TREE_PROPOSAL_UNROOTED_SPR) return true;
  for (i = 0; i < workspace->nodes[first].degree; ++i)
    if (workspace->nodes[first].neighbours[i] == second || workspace->nodes[first].neighbours[i] == other_parent)
      return true;
  for (i = 0; i < workspace->nodes[parent].degree; ++i)
    if (workspace->nodes[parent].neighbours[i] == second || workspace->nodes[parent].neighbours[i] == other_parent)
      return true;
  return false;
}

/*! Enumerate borrowed descriptor IDs in reproducible ascending order. */
crpx_status
crpx_tree_proposal_list_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                                    crpx_node_id first, crpx_tree_proposal_workspace *workspace,
                                    const crpx_node_id **candidates, size_t *count)
{
  size_t i, total = 0;
  crpx_status status;
  if (!candidates || !count) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = proposal_load (tree, kind, reference_tip, workspace);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (first != CRPX_NODE_NONE && first >= workspace->count) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  for (i = 0; i < workspace->count; ++i)
    if (first == CRPX_NODE_NONE ? proposal_target_count (workspace, kind, (crpx_node_id)i) != 0
                                : proposal_target_eligible (workspace, kind, first, (crpx_node_id)i))
      workspace->candidates[total++] = (crpx_node_id)i;
  *candidates = workspace->candidates;
  *count = total;
  return CRPX_OK;
}

/*! Replace a child in scratch without changing its sibling-list position. */
static void
proposal_replace_child (crpx_tree_proposal_workspace *workspace, crpx_node_id parent, crpx_node_id old_child,
                        crpx_node_id new_child)
{
  crpx_node_id child = workspace->links[parent].first_child;
  if (child == old_child) workspace->links[parent].first_child = new_child;
  else {
    while (workspace->links[child].next_sibling != old_child) child = workspace->links[child].next_sibling;
    workspace->links[child].next_sibling = new_child;
  }
}

/*! Rooted topology-only SPR reuses the cut parent, as in tree_spr(), without continuous parameters. The inverse regraft ID is the old
   sister. */
static void
proposal_rooted_spr (crpx_tree_proposal_workspace *workspace, crpx_node_id prune, crpx_node_id regraft,
                     crpx_node_id *inverse)
{
  crpx_node_id parent = workspace->links[prune].parent, sister = proposal_sister (workspace, prune);
  crpx_node_id grandparent = workspace->links[parent].parent, target_parent, target_next;
  *inverse = sister;
  if (grandparent == CRPX_NODE_NONE) {
    workspace->root = sister;
    workspace->links[sister].parent = CRPX_NODE_NONE;
    workspace->links[sister].next_sibling = CRPX_NODE_NONE;
  } else {
    proposal_replace_child (workspace, grandparent, parent, sister);
    workspace->links[sister].parent = grandparent;
    workspace->links[sister].next_sibling = workspace->links[parent].next_sibling;
  }
  target_parent = workspace->links[regraft].parent;
  target_next = workspace->links[regraft].next_sibling;
  if (target_parent == CRPX_NODE_NONE) {
    workspace->root = parent;
    workspace->links[parent].parent = CRPX_NODE_NONE;
    workspace->links[parent].next_sibling = CRPX_NODE_NONE;
  } else {
    proposal_replace_child (workspace, target_parent, regraft, parent);
    workspace->links[parent].parent = target_parent;
    workspace->links[parent].next_sibling = target_next;
  }
  workspace->links[parent].first_child = prune;
  workspace->links[prune].parent = parent;
  workspace->links[prune].next_sibling = regraft;
  workspace->links[regraft].parent = parent;
  workspace->links[regraft].next_sibling = CRPX_NODE_NONE;
}

/*! Swap a chosen child with its uncle; the old uncle is the inverse child ID. */
static void
proposal_rooted_nni (crpx_tree_proposal_workspace *workspace, crpx_node_id node, crpx_node_id child,
                     crpx_node_id *inverse)
{
  crpx_node_id parent = workspace->links[node].parent, sister = proposal_sister (workspace, node);
  crpx_node_id child_next = workspace->links[child].next_sibling, sister_next = workspace->links[sister].next_sibling;
  *inverse = sister;
  proposal_replace_child (workspace, node, child, sister);
  proposal_replace_child (workspace, parent, sister, child);
  workspace->links[sister].parent = node;
  workspace->links[sister].next_sibling = child_next;
  workspace->links[child].parent = parent;
  workspace->links[child].next_sibling = sister_next;
}

/* Restore a valid storage root next to the reference tip. Child order does not affect proposal probabilities. */
static void
proposal_unrooted_links (crpx_tree_proposal_workspace *workspace)
{
  crpx_node_id graph_root = workspace->reference_neighbour, child, children[3], swap;
  size_t i, j, count, k;
  if (!workspace->artificial_root) workspace->root = graph_root;
  for (i = 0; i < workspace->count; ++i) {
    workspace->links[i].parent = workspace->nodes[i].up;
    workspace->links[i].first_child = workspace->links[i].next_sibling = CRPX_NODE_NONE;
  }
  workspace->links[workspace->root].parent = CRPX_NODE_NONE;
  workspace->links[workspace->reference_tip].parent = workspace->artificial_root ? workspace->root : graph_root;
  if (workspace->artificial_root) workspace->links[graph_root].parent = workspace->root;
  for (i = 0; i < workspace->count; ++i) {
    count = 0;
    if (i == workspace->reference_tip) continue;
    if (workspace->artificial_root && i == workspace->root) {
      children[count++] = workspace->reference_tip;
      children[count++] = graph_root;
    } else {
      for (j = 0; j < workspace->nodes[i].degree; ++j) {
        child = workspace->nodes[i].neighbours[j];
        if (child == workspace->nodes[i].up && (workspace->artificial_root || i != graph_root)) continue;
        children[count++] = child;
      }
    }
    for (j = 0; j < count; ++j)
      for (k = j + 1; k < count; ++k)
        if (children[k] < children[j]) { swap = children[j]; children[j] = children[k]; children[k] = swap; }
    k = 0;
    for (j = 0; j < 3; ++j) {
      child = workspace->nodes[i].old_children[j];
      for (size_t q = k; q < count; ++q)
        if (children[q] == child) { swap = children[k]; children[k++] = child; children[q] = swap; break; }
    }
    if (count) workspace->links[i].first_child = children[0];
    for (j = 1; j < count; ++j) workspace->links[children[j - 1]].next_sibling = children[j];
  }
}

/*! Suppress the cut endpoint on the target side and insert that same vertex into the target edge. A target below the cut moves the
   complementary side, which rooted SPR alone cannot express. */
static crpx_status
proposal_unrooted_move (crpx_tree_proposal_workspace *workspace, crpx_node_id first, crpx_node_id second,
                        crpx_node_id *inverse)
{
  crpx_node_id cut_parent = workspace->nodes[first].up, target_parent = workspace->nodes[second].up;
  crpx_node_id ancestor, graft, moving, other[2];
  size_t i, found = 0;
  crpx_status status;
  bool target_below = false;
  for (ancestor = second; ancestor != CRPX_NODE_NONE; ancestor = workspace->nodes[ancestor].up)
    if (ancestor == first) { target_below = true; break; }
  graft = target_below ? first : cut_parent;
  moving = target_below ? cut_parent : first;
  for (i = 0; i < workspace->nodes[graft].degree; ++i)
    if (workspace->nodes[graft].neighbours[i] != moving) other[found++] = workspace->nodes[graft].neighbours[i];
  if (found != 2) return CRPX_ERROR_TOPOLOGY;
  status = proposal_disconnect (workspace, graft, other[0]);
  if (status == CRPX_OK) status = proposal_disconnect (workspace, graft, other[1]);
  if (status == CRPX_OK) status = proposal_connect (workspace, other[0], other[1]);
  if (status == CRPX_OK) status = proposal_disconnect (workspace, second, target_parent);
  if (status == CRPX_OK) status = proposal_connect (workspace, graft, second);
  if (status == CRPX_OK) status = proposal_connect (workspace, graft, target_parent);
  if (status != CRPX_OK) return status;
  proposal_orient (workspace);
  *inverse = workspace->nodes[other[0]].up == other[1] ? other[0] : other[1];
  proposal_unrooted_links (workspace);
  return CRPX_OK;
}

/*! Compute both description probabilities before publishing through the edit API. A failed final rewire leaves tree and scalar outputs
   unchanged. */
crpx_status
crpx_tree_proposal_apply (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                          crpx_node_id first, crpx_node_id second, crpx_tree_proposal_workspace *workspace,
                          crpx_tree_proposal_info *info)
{
  crpx_tree_proposal_info result;
  crpx_tree *tree;
  crpx_status status;
  if (!edit || !crpx_tree_edit_is_active (edit) || !info) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  tree = crpx_tree_edit_get_tree (edit);
  status = proposal_load (tree, kind, reference_tip, workspace);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (first >= workspace->count || second >= workspace->count) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  if (!proposal_target_eligible (workspace, kind, first, second)) return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  result.first = result.inverse_first = first;
  result.second = second;
  result.source_count = proposal_source_count (workspace, kind);
  result.target_count = proposal_target_count (workspace, kind, first);
  if (kind == CRPX_TREE_PROPOSAL_ROOTED_SPR) proposal_rooted_spr (workspace, first, second, &result.inverse_second);
  else if (kind == CRPX_TREE_PROPOSAL_ROOTED_NNI)
    proposal_rooted_nni (workspace, first, second, &result.inverse_second);
  else {
    status = proposal_unrooted_move (workspace, first, second, &result.inverse_second);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  }
  if (!proposal_unrooted (kind)) proposal_rooted_sizes (workspace);
  if (!proposal_target_eligible (workspace, kind, result.inverse_first, result.inverse_second))
    return CRPX_REPORT_STATUS (CRPX_ERROR_TOPOLOGY);
  result.reverse_source_count = proposal_source_count (workspace, kind);
  result.reverse_target_count = proposal_target_count (workspace, kind, result.inverse_first);
  /* These probabilities refer to one pair of choices. Other pairs may give the same topology. */
  result.log_forward = -log ((double)result.source_count) - log ((double)result.target_count);
  result.log_reverse = -log ((double)result.reverse_source_count) - log ((double)result.reverse_target_count);
  status = crpx_tree_edit_rewire (edit, workspace->links, workspace->count, workspace->root);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  *info = result;
  return CRPX_OK;
}

/* Draw a first ID uniformly, then draw uniformly among its legal partners. */
crpx_status
crpx_tree_proposal_apply_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                                 crpx_tree_random_function random_word, void *state,
                                 crpx_tree_proposal_workspace *workspace, crpx_tree_proposal_info *info)
{
  const crpx_node_id *candidates;
  crpx_node_id first, second;
  size_t count;
  crpx_status status;
  if (!edit || !crpx_tree_edit_is_active (edit) || !random_word || !info)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = crpx_tree_proposal_list_candidates (crpx_tree_edit_get_tree (edit), kind, reference_tip, CRPX_NODE_NONE,
                                               workspace, &candidates, &count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (!count) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  first = candidates[random_bounded (random_word, state, count)];
  status = crpx_tree_proposal_list_candidates (crpx_tree_edit_get_tree (edit), kind, reference_tip, first, workspace,
                                               &candidates, &count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  second = candidates[random_bounded (random_word, state, count)];
  return CRPX_REPORT_STATUS (crpx_tree_proposal_apply (edit, kind, reference_tip, first, second, workspace, info));
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_random_binary (size_t leaves, const char *const *labels, crpx_tree_random_function random_word, void *state,
                         crpx_tree **result)
{ return crpx_tree_new_random_binary (leaves, labels, random_word, state, result); }

crpx_status
crpx_tree_proposal_candidates (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                               crpx_node_id first, crpx_tree_proposal_workspace *workspace,
                               const crpx_node_id **candidates, size_t *count)
{ return crpx_tree_proposal_list_candidates (tree, kind, reference_tip, first, workspace, candidates, count); }

crpx_status
crpx_tree_proposal_random (crpx_tree_edit *edit, crpx_tree_proposal_kind kind, crpx_node_id reference_tip,
                           crpx_tree_random_function random_word, void *state, crpx_tree_proposal_workspace *workspace,
                           crpx_tree_proposal_info *info)
{ return crpx_tree_proposal_apply_random (edit, kind, reference_tip, random_word, state, workspace, info); }
