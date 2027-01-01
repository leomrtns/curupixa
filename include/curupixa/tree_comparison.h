/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/*! \file tree_comparison.h
   \brief Prepare explicit tip correspondences for repeated split, length and rooted-vector comparisons.
   Robinson and Foulds (1981), doi:10.1016/0025-5564(81)90043-2; Kendall and Colijn (2016), doi:10.1093/molbev/msw124. */
#ifndef CURUPIXA_TREE_COMPARISON_H
#define CURUPIXA_TREE_COMPARISON_H
#include "execution.h"
#include "tree.h"
/* A rooted=true preparation requires explicitly rooted input. Unrooted split/path comparisons remain available for either logical interpretation; rooted Kendall-Colijn coordinates require rooted preparations. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_tree_comparison crpx_tree_comparison;
typedef struct {
  size_t taxa, first_tree_tips, second_tree_tips, first_splits, second_splits, rf;
  double weighted_rf, branch_score, length_scale, branch_scale;
} crpx_tree_distance_result;
/* tips lists distinct leaves in common taxon order. Other leaves remain in the input tree but do not contribute coordinates; this choice is
   explicit, never inferred by intersecting labels. with_lengths=true preserves observed nonnegative lengths, omits the stem and uses one for a missing
   edge (half for each missing segment at an unrooted binary storage root), with a warning. Unary
   split lengths are summed; the two sides of a binary storage root are combined for unrooted comparisons. Pair coordinates are computed
   together in postorder using direct nonnegative path sums, avoiding cancellation below large shared root paths. Requested-pair arrays use
   packed off-diagonal storage; unrooted preparations omit rooted KC coordinates, and with_lengths=false omits weighted coordinates.
   Preparation takes O(nodes*taxa + taxa^2 + nodes*log(nodes)*ceil(taxa/64)) worst-case work and O(nodes*ceil(taxa/64) + taxa^2) storage.
   Unrooted preparations need representable selected path lengths, not representable absolute root distances. Rooted preparations also need
   representable root distances for KC. Input trees are not retained or modified. */
crpx_status crpx_tree_comparison_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa, bool rooted,
                                      bool with_lengths, crpx_tree_comparison **out);
void crpx_tree_comparison_free (crpx_tree_comparison *comparison);
/* RF counts nontrivial unique splits; weighted RF sums absolute differences of edge lengths, including pendant edges. Branch score is the
   Euclidean norm of those differences, with absent splits assigned length zero. length_scale is the sum of edge lengths in both
   representations; branch_scale is the square root of the sum of squared lengths in both, for an optional branch-score denominator. No
   default normalisation: rf/(first_splits+second_splits) and weighted_rf/length_scale are available when denominators are positive. Length
   scores are NAN if lengths were not prepared. */
crpx_status crpx_tree_comparison_compute_split_distances (const crpx_tree_comparison *first,
                                                          const crpx_tree_comparison *second,
                                                          crpx_tree_distance_result *result);
/* Compare one reference against trees[count] prepared in the same taxon order and rooting
   convention. Preparations are immutable and may repeat. Each result uses the scalar length policy.
   Write results[count] and optional statuses[count] in input order. Failed items leave their result
   unchanged. See crpx_batch_run() for dispatch, empty batches and error reporting. */
crpx_status crpx_tree_comparison_compute_split_distances_batch (const crpx_tree_comparison *reference,
                                                                const crpx_tree_comparison *const *trees, size_t count,
                                                                crpx_tree_distance_result *results,
                                                                const crpx_execution_options *options,
                                                                crpx_status *statuses);
typedef enum {
  CRPX_H_SUBTREE_TOTAL_LENGTH,
  CRPX_H_SUBTREE_LENGTH_PER_TIP,
  CRPX_H_MEAN_TIP_PATH,
  CRPX_H_SHORTEST_TIP_PATH,
  CRPX_H_LONGEST_TIP_PATH,
  CRPX_H_SHORTEST_ADJACENT_BRANCH,
  CRPX_H_LONGEST_ADJACENT_BRANCH
} crpx_h_subtree_weight;
/*! Minimum-cost matching of all nontrivial unrooted splits on the original taxa. Each aligned pair costs
   its number of mismatched taxa plus edge_weight times the squared length difference of the two edges and
   side_weight times the sum of squared differences of the selected measurements on their two sides. Choose the cheaper orientation.
   Pad only to equalise counts, using the empty split with zero lengths. Weights are finite and nonnegative.
   Positive coefficients require both preparations with lengths. Optional upper_bound uses the maximum observed
   lengths and split count. O(s^3 + s^2 ceil(taxa/64)) time, O(s^2) scratch for O(s) edges including pendants.
   Results remain unchanged on failure. */
/* If only the optional upper bound overflows, return the finite distance and an infinite bound with a warning.
   Use the bound for normalisation only when finite and positive. */
crpx_status crpx_tree_comparison_split_matching_h_distance (const crpx_tree_comparison *first,
                                                            const crpx_tree_comparison *second, double edge_weight,
                                                            crpx_h_subtree_weight method, double side_weight,
                                                            double *distance, double *upper_bound);
typedef struct {
  double topology, length;
} crpx_cophenetic_endpoints;
/*! Return the two rooted Kendall-Colijn endpoints or both unrooted shared-path distances.
   Requires two length preparations with matching orientation and taxon order. Optional bounds use the maxima
   of the observed coordinate ranges. O(taxa^2) time, constant scratch. No interpolation parameter. */
crpx_status crpx_tree_comparison_cophenetic_endpoints (const crpx_tree_comparison *first,
                                                       const crpx_tree_comparison *second,
                                                       crpx_cophenetic_endpoints *distances,
                                                       crpx_cophenetic_endpoints *bounds);
/* Cophenetic vectors, topology and length endpoints separately. Rooted comparisons give the Kendall-Colijn endpoints (MRCA depth plus
   terminal coordinates). Unrooted comparisons use the shared path from each possible reference tip k towards i and j, i<j, k distinct. The
   distance is the root mean square over k of the Euclidean vector distances. This Curupixa extension needs at least three selected tips.
   Both preparations must use the same rooting convention. Polytomies are retained. O(taxa^2) time, constant extra storage. Length mode
   uses the weights fixed at preparation. */
crpx_status crpx_tree_comparison_cophenetic_topology (const crpx_tree_comparison *first,
                                                      const crpx_tree_comparison *second, double *distance);
crpx_status crpx_tree_comparison_cophenetic_length (const crpx_tree_comparison *first,
                                                    const crpx_tree_comparison *second, double *distance);
/*! Linear-space alternative for one cophenetic endpoint or path difference. Snapshot distinct leaves in
   common taxon order. Rooted comparisons require logical roots. Length mode uses the same per-edge fallback as crpx_tree_comparison_new().
   Polytomies and unary nodes are retained. Immutable after preparation, no source pointers survive.
   O(nodes) preparation, O(taxa * nodes) comparison time, O(nodes) retained and temporary space. */
typedef struct crpx_cophenetic_index crpx_cophenetic_index;
crpx_status crpx_cophenetic_index_new (const crpx_tree *tree, const crpx_node_id *tips, size_t taxa,
                                       bool rooted, bool lengths, crpx_cophenetic_index **out);
void crpx_cophenetic_index_free (crpx_cophenetic_index *index);
/*! Both indices must use the same orientation and units. Unrooted comparisons require at least three tips. */
crpx_status crpx_cophenetic_distance (const crpx_cophenetic_index *a, const crpx_cophenetic_index *b, double *distance);
/*! Unrooted indices only. Return path difference and the fall in that norm upon omitting each tip's
   incident pairs. Write taxa doubles in input order. Length mode gives exact patristic removal scores.
   Edge counts keep original paths, including vertices which become unary. */
crpx_status crpx_cophenetic_path_removal_scores (const crpx_cophenetic_index *a, const crpx_cophenetic_index *b,
                                                 double *scores, size_t capacity, double *distance);

/* One-off versions dispatch on matching logical flags and match all tip labels. */
crpx_status crpx_tree_cophenetic_topology_distance (const crpx_tree *first, const crpx_tree *second, double *distance);
crpx_status crpx_tree_cophenetic_length_distance (const crpx_tree *first, const crpx_tree *second, double *distance);
/* KC uses (1-lambda)*MRCA edge depth + lambda*MRCA root distance for each pair; pendant coordinates are (1-lambda)+lambda*pendant_length.
   Euclidean distance. It is a rooted metric, not a weighted sum of RF and path difference. */
crpx_status crpx_tree_comparison_kendall_colijn (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                                 double lambda, double *distance);
/* Euclidean pairwise path difference; weighted=false counts edges, true uses lengths. */
crpx_status crpx_tree_comparison_path_difference (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                                  bool weighted, double *distance);
/* As path_difference, also write each decrease after dropping incident pairs, in prepared tip order.
   Requires capacity >= taxa. O(taxa) scratch. Edge-count mode retains the original path coordinates.
   Both orientations supported. On mapped comparisons each entry represents one gene copy. */
crpx_status crpx_tree_comparison_path_removal_scores (const crpx_tree_comparison *first,
                                                       const crpx_tree_comparison *second, bool weighted,
                                                       double *scores, size_t capacity, double *distance);
/* One-off counterparts using the same complete-label policy as ordinary RF. Use prepared comparisons above for repeated scoring. No tip
   intersection. */
crpx_status crpx_tree_compute_weighted_split_distances (const crpx_tree *first, const crpx_tree *second, bool rooted,
                                                        crpx_tree_distance_result *result);
crpx_status crpx_tree_kendall_colijn_distance (const crpx_tree *first, const crpx_tree *second, double lambda,
                                               double *distance);
crpx_status crpx_tree_path_difference (const crpx_tree *first, const crpx_tree *second, bool weighted,
                                       double *distance);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_comparison_distance (const crpx_tree_comparison *first, const crpx_tree_comparison *second,
                                           crpx_tree_distance_result *result);
crpx_status crpx_tree_comparison_distance_batch (const crpx_tree_comparison *reference,
                                                 const crpx_tree_comparison *const *trees, size_t count,
                                                 crpx_tree_distance_result *results,
                                                 const crpx_execution_options *options, crpx_status *statuses);
crpx_status crpx_tree_weighted_distances (const crpx_tree *first, const crpx_tree *second, bool rooted,
                                          crpx_tree_distance_result *result);

#ifdef __cplusplus
}
#endif
#endif
