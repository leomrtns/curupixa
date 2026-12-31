/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * General-purpose replacements for biomcmc-lib tree distance operations. */
/*! \file topology_distance.h
   \brief Calculate paths, group separation, individual diversity and rooted or unrooted RF distances. */
#ifndef CRPX_TOPOLOGY_DISTANCE_H
#define CRPX_TOPOLOGY_DISTANCE_H
#include "tree.h"
#include "distance_matrix.h"
#include "partition.h"

/* LCA and ancestor queries describe storage orientation and remain available on unrooted trees for path algorithms. A rooted RF request requires both trees to be explicitly logically rooted. */
#ifdef __cplusplus
extern "C" {
#endif

/* Ancestry includes the node itself. Queries cost O(tree height), without allocating a workspace. */
crpx_status crpx_tree_is_ancestor (const crpx_tree *tree, crpx_node_id ancestor, crpx_node_id node, bool *result);
crpx_status crpx_tree_lca (const crpx_tree *tree, crpx_node_id first, crpx_node_id second, crpx_node_id *result);
/* The root's stem length is excluded. NaN missing_length requests an error for absent edges; a finite missing_length supplies a default.
   At an unrooted binary storage root, each missing half receives half the default. Imputation emits a warning.
   Output arguments remain unchanged on failure. */
crpx_status crpx_tree_patristic_distance (const crpx_tree *tree, crpx_node_id first, crpx_node_id second,
                                          double missing_length, double *result);
/* Leaves use increasing node-ID order. The output is packed symmetric storage. Non-negative edge lengths/defaults are required; root stems
   are ignored for either logical rootedness. Descendant lists merge in postorder, writing each tip pair once at its storage LCA. Unary
   nodes and polytomies are supported. Work is O(leaves * nodes), with O(nodes + leaves) scratch in addition to the output matrix. The
   optional leaf_order output must be released with crpx_tree_node_ids_free(). */
crpx_status crpx_tree_patristic_matrix (const crpx_tree *tree, double missing_length, crpx_distance_matrix_t *result,
                                        crpx_node_id **leaf_order);
void crpx_tree_node_ids_free (crpx_node_id *nodes);
/*! Group distances, silhouettes and diversity shares use n = leaf count. All arrays follow increasing tip
   node ID, like patristic_matrix. Pass true to use nonnegative lengths, substituting one for missing edges with a warning, or false to count
   edges regardless of annotations. Exclude the stem. Count the two halves at an unrooted binary storage
   root as one edge in unit mode. Retain unary paths and multifurcations. Supply disjoint caller-owned
   arrays and use outputs only on success. The two half-edge convention also applies to missing lengths.

   For labels[n] containing every group 0..k-1, write to sums[i*k+g] the sum of distances from tip i
   to group g, including self at zero. Require 1 <= k <= n. O(k * nodes) time and O(nodes) scratch. */
crpx_status crpx_tree_group_distance_sums (const crpx_tree *tree, bool with_lengths, const size_t *labels,
                                           size_t n, size_t k, double *sums);
/*! Same input conventions with 2 <= k <= n. As for crpx_partition_silhouette, write items[n] and
   optionally the arithmetic mean width. Choose the smallest competing label on ties. Singletons
   and two zero means give width zero. O(k * nodes) time and O(nodes) scratch, without a matrix. */
crpx_status crpx_tree_silhouette (const crpx_tree *tree, bool with_lengths, const size_t *labels, size_t n,
                                  size_t k, crpx_silhouette *items, double *mean);
/*! Allocate total phylogenetic diversity among tips. shares[i] is the expected increase on adding
   tip i in a uniformly random ordering, computed exactly in O(nodes) time and scratch. Rooted trees
   include paths to the root (Fair Proportion). Unrooted trees span the selected tips only (Shapley
   value with singleton diversity zero). For loss on deletion see crpx_tree_tip_diversity_loss. */
crpx_status crpx_tree_tip_diversity_shares (const crpx_tree *tree, bool with_lengths, size_t n, double *shares);
/* Exact Robinson-Foulds distance: count clades/splits present in exactly one tree. Leaves must have unique labels, and both trees must
   contain the same labels. Internal labels, child order, branch lengths, unary duplicate splits and trivial splits are ignored. rooted=true
   compares rooted clades; false compares unrooted bipartitions. Separate temporary bitsets cost O(nodes * ceil(leaves/64)) storage; the
   backbone is unchanged. */
crpx_status crpx_tree_rf_distance (const crpx_tree *first, const crpx_tree *second, bool rooted, size_t *result);

#ifdef __cplusplus
}
#endif
#endif
