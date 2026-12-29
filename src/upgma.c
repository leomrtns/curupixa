/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * Reimplementation of biomcmc-lib distance-based tree construction.
 * BioNJ equations follow Gascuel (1997), doi:10.1093/oxfordjournals.molbev.a025808. */
/* Materialise a labelled phylogeny directly from the merge rows. A stack
   preserves historical preorder IDs even for a completely unbalanced tree. */
#include "upgma.h"
#include <stdio.h>
#include <stdlib.h>

typedef struct {
  crpx_node_id source, parent;
  double length;
} clustering_frame;

crpx_status
crpx_tree_new_from_dendrogram (const crpx_dendrogram *dendrogram, const char *const *labels, crpx_tree **result)
{
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!dendrogram) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t leaves = crpx_dendrogram_size (dendrogram);
  const crpx_merge *rows = crpx_dendrogram_merges (dendrogram);
  crpx_tree *tree = NULL;
  clustering_frame *stack, frame;
  size_t count = leaves * 2 - 1, pending;
  crpx_node_id node;
  crpx_status status;
  char label[32];
  if (leaves > SIZE_MAX / sizeof (*stack)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  stack = (clustering_frame *)malloc (leaves * sizeof (*stack));
  if (!stack) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  status = crpx_tree_new (&tree);
  if (status != CRPX_OK) goto finished;
  status = crpx_tree_reserve (tree, count);
  if (status != CRPX_OK) goto finished;
  stack[0] = (clustering_frame){(crpx_node_id)(count - 1), CRPX_NODE_NONE, 0};
  pending = 1;
  while (pending) {
    frame = stack[--pending];
    status = crpx_tree_add_node (tree, frame.parent, &node);
    if (status != CRPX_OK) goto finished;
    if (frame.parent != CRPX_NODE_NONE) {
      status = crpx_tree_set_branch_length (tree, node, frame.length);
      if (status != CRPX_OK) goto finished;
    }
    if (frame.source < leaves) {
      if (labels && !labels[frame.source]) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto finished;
      }
      if (!labels) snprintf (label, sizeof (label), "%u", (unsigned)frame.source);
      status = crpx_tree_set_label (tree, node, labels ? labels[frame.source] : label);
      if (status != CRPX_OK) goto finished;
    } else {
      const crpx_merge *row = &rows[frame.source - leaves];
      /* The last child pushed receives the next node ID, preserving the dendrogram's child order. */
      stack[pending++] = (clustering_frame){row->second, node, row->second_length};
      stack[pending++] = (clustering_frame){row->first, node, row->first_length};
    }
  }
  crpx_join_method method = crpx_dendrogram_method (dendrogram);
  status = crpx_tree_set_rooted (tree, method != CRPX_JOIN_NJ && method != CRPX_JOIN_BIONJ);
finished:
  free (stack);
  if (status != CRPX_OK) crpx_tree_free (tree);
  else *result = tree;
  return CRPX_REPORT_STATUS (status);
}

static crpx_status
build_tree_from_distances (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                           crpx_join_method method, bool preserve_negative, crpx_tree **result)
{
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (labels && distances)
    for (size_t i = 0; i < crpx_distance_matrix_size (distances); ++i)
      if (!labels[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_dendrogram *dendrogram = NULL;
  crpx_status status = crpx_dendrogram_new (distances, method, preserve_negative, &dendrogram);
  if (status == CRPX_OK) status = crpx_tree_new_from_dendrogram (dendrogram, labels, result);
  crpx_dendrogram_free (dendrogram);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_tree_new_upgma (const struct crpx_distance_matrix_struct *distances, const char *const *labels, crpx_tree **result)
{
  return build_tree_from_distances (distances, labels, CRPX_LINKAGE_AVERAGE, false, result);
}

crpx_status
crpx_tree_new_single_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                              crpx_tree **result)
{
  return build_tree_from_distances (distances, labels, CRPX_LINKAGE_SINGLE, false, result);
}

crpx_status
crpx_tree_new_complete_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                crpx_tree **result)
{
  return build_tree_from_distances (distances, labels, CRPX_LINKAGE_COMPLETE, false, result);
}

crpx_status
crpx_tree_new_neighbour_joining (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                                 bool preserve_negative, crpx_tree **result)
{
  return build_tree_from_distances (distances, labels, CRPX_JOIN_NJ, preserve_negative, result);
}

crpx_status
crpx_tree_new_bionj (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                     bool preserve_negative, crpx_tree **result)
{
  return build_tree_from_distances (distances, labels, CRPX_JOIN_BIONJ, preserve_negative, result);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_tree_from_dendrogram (const crpx_dendrogram *dendrogram, const char *const *labels, crpx_tree **result)
{ return crpx_tree_new_from_dendrogram (dendrogram, labels, result); }

crpx_status
crpx_tree_complete_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                            crpx_tree **result)
{ return crpx_tree_new_complete_linkage (distances, labels, result); }

crpx_status
crpx_tree_single_linkage (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                          crpx_tree **result)
{ return crpx_tree_new_single_linkage (distances, labels, result); }

crpx_status
crpx_tree_upgma (const struct crpx_distance_matrix_struct *distances, const char *const *labels, crpx_tree **result)
{ return crpx_tree_new_upgma (distances, labels, result); }

crpx_status
crpx_tree_neighbour_joining (const struct crpx_distance_matrix_struct *distances, const char *const *labels,
                             bool preserve_negative, crpx_tree **result)
{ return crpx_tree_new_neighbour_joining (distances, labels, preserve_negative, result); }

crpx_status
crpx_tree_bionj (const struct crpx_distance_matrix_struct *distances, const char *const *labels, bool preserve_negative,
                 crpx_tree **result)
{ return crpx_tree_new_bionj (distances, labels, preserve_negative, result); }
