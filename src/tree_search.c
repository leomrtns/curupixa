/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Search tree topologies by NNI using an objective supplied by the application. */
#include "tree_search.h"
#include <math.h>

static crpx_status
score_topology (const crpx_tree *tree, crpx_tree_objective objective, void *state, double *score, size_t *evaluations)
{
  crpx_status status;
  if (*evaluations == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = objective (tree, state, score);
  (*evaluations)++;
  if (status == CRPX_OK && !isfinite (*score)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
search_nni (const crpx_tree *start, crpx_tree_objective objective, void *state, size_t max_moves, bool suppress_root,
            crpx_tree_search_result *result)
{ /* Evaluate neighbouring topologies with the supplied objective and accept only strict improvements. */
  crpx_tree_search_result search = {0};
  crpx_status status;
  if (!start || !objective || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = crpx_tree_validate (start);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = crpx_tree_clone (start, &search.tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (suppress_root) {
    if (crpx_tree_is_rooted (start))
      crpx_diagnostic_message (
          CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
          "Unrooted NNI search ignores the supplied biological root and returns an unrooted result");
    /* A degree-three storage root is a genuine unrooted vertex. Insert only a computational degree-two root; this leaves every existing tip
       ID intact. */
    crpx_node_id root = crpx_tree_root (search.tree), first = crpx_tree_first_child (search.tree, root);
    size_t children = 0;
    for (crpx_node_id child = first; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (search.tree, child))
      children++;
    if (children == 3) {
      crpx_node_id new_root;
      status = crpx_tree_reroot_edge (search.tree, first, .5, CRPX_TREE_KEEP_OLD_ROOT, &new_root);
      if (status != CRPX_OK) goto failed;
    }
    status = crpx_tree_set_rooted (search.tree, false);
    if (status != CRPX_OK) goto failed;
  }
  status = crpx_tree_validate_policy (search.tree, CRPX_TREE_REQUIRE_BINARY);
  if (status != CRPX_OK) goto failed;
  status = score_topology (search.tree, objective, state, &search.score, &search.evaluations);
  if (status != CRPX_OK) goto failed;
  while (!max_moves || search.moves < max_moves) {
    double best_score = search.score;
    crpx_node_id best_child = CRPX_NODE_NONE, best_sibling = CRPX_NODE_NONE;
    for (size_t index = 0; index < crpx_tree_node_count (search.tree); index++) {
      crpx_node_id node = (crpx_node_id)index, child = crpx_tree_first_child (search.tree, node);
      crpx_node_id parent = crpx_tree_parent (search.tree, node), sibling;
      if (parent == CRPX_NODE_NONE || child == CRPX_NODE_NONE) continue;
      sibling = crpx_tree_first_child (search.tree, parent);
      if (sibling == node) sibling = crpx_tree_next_sibling (search.tree, sibling);
      crpx_node_id children[] = {child, crpx_tree_next_sibling (search.tree, child)};
      for (size_t side = 0; side < 2; side++) {
        double score;
        status = crpx_tree_swap_subtrees (search.tree, children[side], sibling);
        if (status != CRPX_OK) goto failed;
        status = score_topology (search.tree, objective, state, &score, &search.evaluations);
        if (status != CRPX_OK) goto failed;
        status = crpx_tree_swap_subtrees (search.tree, children[side], sibling);
        if (status != CRPX_OK) goto failed;
        if (score < best_score) { best_score = score; best_child = children[side]; best_sibling = sibling; }
      }
    }
    /* Suppress the artificial binary root conceptually. Its two incident edges form one unrooted edge, whose NNI alternatives exchange
       grandchildren on opposite sides. Ordinary rooted moves only relocate this root. */
    if (suppress_root) {
      crpx_node_id left = crpx_tree_first_child (search.tree, crpx_tree_root (search.tree));
      crpx_node_id right = crpx_tree_next_sibling (search.tree, left);
      if (left != CRPX_NODE_NONE && right != CRPX_NODE_NONE) {
        crpx_node_id left_child = crpx_tree_first_child (search.tree, left);
        crpx_node_id right_child = crpx_tree_first_child (search.tree, right);
        if (left_child != CRPX_NODE_NONE && right_child != CRPX_NODE_NONE) {
          crpx_node_id alternatives[] = {right_child, crpx_tree_next_sibling (search.tree, right_child)};
          for (size_t side = 0; side < 2; side++) {
            double score;
            status = crpx_tree_swap_subtrees (search.tree, left_child, alternatives[side]);
            if (status != CRPX_OK) goto failed;
            status = score_topology (search.tree, objective, state, &score, &search.evaluations);
            if (status != CRPX_OK) goto failed;
            status = crpx_tree_swap_subtrees (search.tree, left_child, alternatives[side]);
            if (status != CRPX_OK) goto failed;
            if (score < best_score) { best_score = score; best_child = left_child; best_sibling = alternatives[side]; }
          }
        }
      }
    }
    if (best_child == CRPX_NODE_NONE) { search.local_optimum = true; break; }
    status = crpx_tree_swap_subtrees (search.tree, best_child, best_sibling);
    if (status != CRPX_OK) goto failed;
    search.score = best_score;
    search.moves++;
  }
  /* The last candidate may have been rejected. Refresh the caller’s cache for the returned topology. */
  status = score_topology (search.tree, objective, state, &search.score, &search.evaluations);
  if (status != CRPX_OK) goto failed;
  *result = search;
  return CRPX_OK;
failed:
  crpx_tree_free (search.tree);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_search_nni (const crpx_tree *start, crpx_tree_objective objective, void *state, size_t max_moves,
                      crpx_tree_search_result *result)
{
  return CRPX_REPORT_STATUS (search_nni (start, objective, state, max_moves, !crpx_tree_is_rooted (start), result));
}

crpx_status
crpx_tree_search_unrooted_nni (const crpx_tree *start, crpx_tree_objective objective, void *state, size_t max_moves,
                               crpx_tree_search_result *result)
{
  return CRPX_REPORT_STATUS (search_nni (start, objective, state, max_moves, true, result));
}
