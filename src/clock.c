/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
#include "clock.h"
#include <math.h>
crpx_status
crpx_clock_compute_lengths_from_ages (const crpx_tree *tree, const double *ages, const double *rates, double mean_rate,
                                      double *lengths, size_t count)
{ /* Validate before writing, so a failed proposal leaves the previous lengths intact. */
  if (!tree || !ages || !lengths || !count || count != crpx_tree_node_count (tree) ||
      (!rates && (!isfinite (mean_rate) || mean_rate <= 0)) || lengths == ages || lengths == rates)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Ages increase towards a biological ancestor; the storage orientation alone is insufficient. */
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t node = 0; node < count; node++) {
    if (!isfinite (ages[node])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    crpx_node_id parent = crpx_tree_parent (tree, (crpx_node_id)node);
    if (parent == CRPX_NODE_NONE) continue;
    double rate = rates ? rates[node] : mean_rate, duration = ages[parent] - ages[node];
    if (!isfinite (rate) || rate <= 0 || !isfinite (duration) || duration < 0)
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (!isfinite (duration * rate)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  for (size_t node = 0; node < count; node++) {
    crpx_node_id parent = crpx_tree_parent (tree, (crpx_node_id)node);
    lengths[node] = parent == CRPX_NODE_NONE ? 0 : (ages[parent] - ages[node]) * (rates ? rates[node] : mean_rate);
  }
  return CRPX_OK;
}
crpx_status
crpx_clock_compute_ages_from_lengths (const crpx_tree *tree, const double *tip_ages, double tolerance,
                                      crpx_tree_workspace *workspace, double *ages, size_t count)
{ /* Reconstruct times from descendants, checking every independent path to a tip. */
  if (!tree || !workspace || !ages || !count || count != crpx_tree_node_count (tree) || !isfinite (tolerance) ||
      tolerance < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (workspace, tree);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  const crpx_node_id *postorder = crpx_tree_workspace_postorder (workspace);
  if (!postorder) {
    crpx_tree_workspace_reset (workspace);
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  for (size_t i = 0; i < count && status == CRPX_OK; i++) {
    crpx_node_id node = postorder[i], child = crpx_tree_first_child (tree, node);
    if (child == CRPX_NODE_NONE) {
      ages[node] = tip_ages ? tip_ages[node] : 0;
      if (!isfinite (ages[node])) status = CRPX_ERROR_INVALID_ARGUMENT;
      continue;
    }
    bool first_child = true;
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
      double length;
      status = crpx_tree_get_branch_length (tree, child, &length);
      if (status != CRPX_OK) break;
      double parent_age = ages[child] + length;
      if (length < 0 || !isfinite (parent_age)) { status = CRPX_ERROR_INVALID_ARGUMENT; break; }
      /* Each child gives an independent age for this parent. Compare consecutive estimates. */
      if (!first_child &&
          fabs (parent_age - ages[node]) > tolerance * fmax (1, fmax (fabs (parent_age), fabs (ages[node])))) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        break;
      }
      ages[node] = parent_age;
      first_child = false;
    }
  }
  crpx_tree_workspace_reset (workspace);
  return CRPX_REPORT_STATUS (status);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_clock_lengths (const crpx_tree *tree, const double *ages, const double *rates, double mean_rate, double *lengths,
                    size_t count)
{ return crpx_clock_compute_lengths_from_ages (tree, ages, rates, mean_rate, lengths, count); }

crpx_status
crpx_tree_ages (const crpx_tree *tree, const double *tip_ages, double tolerance, crpx_tree_workspace *workspace,
                double *ages, size_t count)
{ return crpx_clock_compute_ages_from_lengths (tree, tip_ages, tolerance, workspace, ages, count); }
