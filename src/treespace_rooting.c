/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Orient every split by treating the side without the reference tip as a clade. */
#include "treespace_rooting.h"
#include <stdlib.h>
#include <string.h>

static crpx_node_id
find_tip (const crpx_tree *tree, const char *name)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); ++i)
    if (crpx_tree_first_child (tree, (crpx_node_id)i) == CRPX_NODE_NONE &&
        !strcmp (crpx_tree_get_label (tree, (crpx_node_id)i), name))
      return (crpx_node_id)i;
  return CRPX_NODE_NONE;
}

crpx_status
crpx_tree_space_root_at_reference_tip (const crpx_tree_space *space, const char *reference_tip, crpx_tree_space **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!space || !crpx_tree_space_size (space)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const crpx_tree *first = crpx_tree_space_get (space, 0);
  crpx_status status = crpx_tree_validate_policy (first, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
  if (status != CRPX_OK) return status;
  if (crpx_tree_leaf_count (first) < 2) return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  const char *reference_label = reference_tip;
  if (!reference_label)
    for (size_t i = 0; i < crpx_tree_node_count (first); ++i)
      if (crpx_tree_first_child (first, (crpx_node_id)i) == CRPX_NODE_NONE) {
        const char *label = crpx_tree_get_label (first, (crpx_node_id)i);
        if (!reference_label || strcmp (label, reference_label) < 0) reference_label = label;
      }
  if (find_tip (first, reference_label) == CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  crpx_tree_space *rooted = NULL;
  status = crpx_tree_space_new (&rooted);
  if (status != CRPX_OK) return status;
  if (crpx_tree_space_is_rooted (space))
    crpx_diagnostic_message (
        CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
        "Replacing existing biological roots by an explicitly requested common computational root");
  crpx_diagnostic_message (
      CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__,
      "Every reference tip gives the same number of distinct clades. This choice supplies a computational root.");
  for (size_t t = 0; t < crpx_tree_space_size (space); ++t) {
    const crpx_tree *tree = crpx_tree_space_get (space, t);
    status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_UNIQUE_TIPS);
    if (status != CRPX_OK) break;
    if (crpx_tree_leaf_count (tree) != crpx_tree_leaf_count (first)) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
    for (size_t i = 0; i < crpx_tree_node_count (first); ++i)
      if (crpx_tree_first_child (first, (crpx_node_id)i) == CRPX_NODE_NONE &&
          find_tip (tree, crpx_tree_get_label (first, (crpx_node_id)i)) == CRPX_NODE_NONE) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        break;
      }
    if (status != CRPX_OK) break;
    crpx_tree *copy = NULL;
    status = crpx_tree_clone (tree, &copy);
    if (status != CRPX_OK) break;
    /* Rooting is intentionally replaced; suppress per-tree replacement warnings after the single collection warning above. */
    status = crpx_tree_set_rooted (copy, false);
    /* Reuse a degree-two root to avoid introducing a new subdivision on each call. */
    crpx_node_id first_child = crpx_tree_first_child (copy, crpx_tree_root (copy));
    crpx_node_id second_child = crpx_tree_next_sibling (copy, first_child), root;
    bool binary_root = second_child != CRPX_NODE_NONE && crpx_tree_next_sibling (copy, second_child) == CRPX_NODE_NONE;
    crpx_tree_edge_root_policy policy = binary_root ? CRPX_TREE_REUSE_BINARY_ROOT : CRPX_TREE_KEEP_OLD_ROOT;
    if (status == CRPX_OK) status = crpx_tree_reroot_edge (copy, find_tip (copy, reference_label), .5, policy, &root);
    uint64_t weight;
    if (status == CRPX_OK) status = crpx_tree_space_get_entry_weight (space, t, &weight);
    if (status == CRPX_OK) status = crpx_tree_space_add (rooted, copy, weight);
    crpx_tree_free (copy);
    if (status != CRPX_OK) break;
  }
  if (status != CRPX_OK) { crpx_tree_space_free (rooted); return CRPX_REPORT_STATUS (status); }
  *out = rooted;
  return CRPX_OK;
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_space_root_compact (const crpx_tree_space *space, const char *reference_tip, crpx_tree_space **out)
{ return crpx_tree_space_root_at_reference_tip (space, reference_tip, out); }
