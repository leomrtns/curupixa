/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file tanglegram.h
   \brief Order linked tips, count crossings and rank taxa. See the Tanglegrams and rogue taxa chapter. */
#ifndef CURUPIXA_TANGLEGRAM_H
#define CURUPIXA_TANGLEGRAM_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  crpx_node_id first, second;
} crpx_tanglegram_link;
typedef struct crpx_tanglegram_tree crpx_tanglegram_tree;
typedef struct crpx_tanglegram_workspace crpx_tanglegram_workspace;
typedef struct {
  uint64_t crossings;
  size_t evaluations;
  bool exact;
  const crpx_node_id *first_order, *second_order;
  size_t first_leaves, second_leaves;
} crpx_tanglegram_result;

/*! Snapshot an ordered topology, including logical rooting. Rooted descendant sets stay contiguous. Unrooted trees
   allow every cut of the circular leaf order. Each side can have its own interpretation. Unary nodes and polytomies
   are preserved. Lengths, internal labels and biological root inference play no part. Share read-only across workers. */
crpx_status crpx_tanglegram_tree_new (const crpx_tree *source, crpx_tanglegram_tree **out);
void crpx_tanglegram_tree_free (crpx_tanglegram_tree *tree);
/*! Borrow both snapshots until the next successful bind or workspace destruction. Links are copied and use original node IDs. Unlinked tips remain.
   Links sharing an endpoint cannot cross. Identical links retain multiplicity. Use one workspace per concurrent search. */
crpx_status crpx_tanglegram_workspace_new_prepared (const crpx_tanglegram_tree *first,
                                                    const crpx_tanglegram_tree *second,
                                                    const crpx_tanglegram_link *links, size_t count,
                                                    crpx_tanglegram_workspace **out);
/*! Reuse workspace buffers with another prepared pair. On success earlier results expire and both new
   snapshots are borrowed until the next successful rebind or destruction. Failure preserves the original binding.
   Pass NULL for *workspace to initialise. Storage grows if the new pair exceeds the existing capacity. */
crpx_status crpx_tanglegram_workspace_bind (crpx_tanglegram_workspace **workspace, const crpx_tanglegram_tree *first,
                                            const crpx_tanglegram_tree *second, const crpx_tanglegram_link *links,
                                            size_t count);
/*! Prepare a new first tree against a borrowed reference snapshot. mapping[first tip ID] gives the reference tip ID
   for every first-tree tip, allowing paralogs. The workspace owns its first snapshot and copies the mapping. */
crpx_status crpx_tanglegram_workspace_new_against (const crpx_tree *first, const crpx_tanglegram_tree *reference,
                                                   const crpx_node_id *mapping, crpx_tanglegram_workspace **out);
/*! Own both snapshots. No input pointers survive construction. */
crpx_status crpx_tanglegram_workspace_new (const crpx_tree *first, const crpx_tree *second,
                                           const crpx_tanglegram_link *links, size_t count,
                                           crpx_tanglegram_workspace **result);
/*! Same ownership, one link per matching unique name. Requires identical named tip sets. */
crpx_status crpx_tanglegram_workspace_new_matched (const crpx_tree *first, const crpx_tree *second,
                                                   crpx_tanglegram_workspace **out);
void crpx_tanglegram_workspace_free (crpx_tanglegram_workspace *workspace);

typedef enum {
  CRPX_TANGLEGRAM_AUTO,        /**< Default to one alternating local search. */
  CRPX_TANGLEGRAM_ALTERNATE,   /**< Stop after local searches. */
  CRPX_TANGLEGRAM_MEAN_RANK,   /**< Order child blocks by mean opposite rank. */
  CRPX_TANGLEGRAM_ORDER_FIRST, /**< Keep the second order fixed. */
  CRPX_TANGLEGRAM_ORDER_SECOND, /**< Keep the first order fixed. */
  CRPX_TANGLEGRAM_CERTIFY      /**< Refine and certify. Zero budget requests exhaustive search. */
} crpx_tanglegram_method;
typedef struct {
  crpx_tanglegram_method method;
  size_t max_evaluations; /**< Initial order, candidate passes and search bounds. Zero removes the limit. */
  size_t
      starts; /**< Zero selects two for CERTIFY, one otherwise. One starts on the first side, two try both, further starts shuffle. */
  uint64_t seed;
} crpx_tanglegram_options;
/*! Each search restarts from the snapshot. Orders are borrowed until the next search, successful bind or free. A false exact flag
   means an upper bound. For ORDER_FIRST/SECOND, exact refers only to that side (rooted, degrees <=10, or zero cost).
   Binary passes merge descendant ranks in O(nodes + links * height); small polytomies use subset DP. Global search
   can take exponential time, factorial in degree. Only CERTIFY attempts enumeration. */
crpx_status crpx_tanglegram_search (crpx_tanglegram_workspace *workspace, const crpx_tanglegram_options *options,
                                    crpx_tanglegram_result *result);
/*! Count crossings in snapshot order without any rotations. One evaluation, O(nodes + links log tips).
   Retains the supplied layout for the same queries as a search. exact refers to global optimality. */
crpx_status crpx_tanglegram_score (crpx_tanglegram_workspace *workspace, crpx_tanglegram_result *result);
/*! AUTO shortcut. Zero runs to local convergence. Use search with CERTIFY for the former exhaustive default. */
crpx_status crpx_tanglegram_optimise (crpx_tanglegram_workspace *workspace, size_t max_evaluations,
                                      crpx_tanglegram_result *result);

typedef enum { CRPX_TANGLEGRAM_FIRST, CRPX_TANGLEGRAM_SECOND } crpx_tanglegram_side;
typedef struct {
  crpx_node_id tip;
  uint64_t crossings, comparable_pairs;
  double fraction; /**< Incident crossings / eligible incident pairs, zero if none. */
  size_t rank;     /**< One-based descending crossing count, ties share rank. */
} crpx_tanglegram_tip;
/*! After a search, divide crossings by pairs sharing neither endpoint. Zero when no pair qualifies.
   This dissimilarity can vanish for distinct topologies. */
crpx_status crpx_tanglegram_crossing_fraction (const crpx_tanglegram_workspace *workspace, double *fraction,
                                               uint64_t *comparable_pairs);
/*! Score the retained layout with a caller-defined symmetric weight per eligible pair (e.g. patristic distance).
   Return finite nonnegative weights. The callback can return a failure to stop. O(links^2), no new allocation.
   Weighted scoring leaves the unweighted optimisation and ranks unchanged. */
typedef crpx_status (*crpx_tanglegram_pair_weight) (crpx_tanglegram_link a, crpx_tanglegram_link b, void *data,
                                                    double *weight);
crpx_status crpx_tanglegram_weighted_crossings (crpx_tanglegram_workspace *workspace,
                                                crpx_tanglegram_pair_weight weight, void *data, double *crossing_weight,
                                                double *eligible_weight);
/*! Write one row per tip in the returned side's order, including unlinked tips. O(nodes + links log tips + tips log tips). */
crpx_status crpx_tanglegram_tip_scores (crpx_tanglegram_workspace *workspace, crpx_tanglegram_side side,
                                        crpx_tanglegram_tip *scores, size_t capacity);
/*! After a search, mark a largest noncrossing subset in the selected side's order. Retain all
   or none of a tip's links and keep unlinked tips.
   One evaluation solves the current layout exactly by interval subsequences. More evaluations search alternative layouts. Zero requests
   exhaustive search. exact reports global optimality of the size. The original search result remains available. */
crpx_status crpx_tanglegram_noncrossing_subset (crpx_tanglegram_workspace *workspace, crpx_tanglegram_side side,
                                                size_t max_evaluations, bool *keep, size_t capacity, size_t *retained,
                                                bool *exact);

typedef struct {
  crpx_node_id tip;
  uint64_t crossings, improvement; /**< Remaining count and reduction from the preceding solution. */
  double fraction;                 /**< Remaining crossings per comparable pair. */
  bool exact;                      /**< Both counts certified for this deletion. */
} crpx_tanglegram_removal;
/*! After a two-sided search, omit each tip's incident links independently. Return one row per tip in result order.
   Reuse the same options and retain the inherited layout as a candidate. The original search result survives. */
crpx_status crpx_tanglegram_removal_scores (crpx_tanglegram_workspace *workspace, crpx_tanglegram_side side,
                                            crpx_tanglegram_removal *scores, size_t capacity);
/*! Repeatedly take the largest strict decrease in crossing count, breaking ties in original result order.
   Write at most limit steps. This path is greedy even with exact individual searches. */
crpx_status crpx_tanglegram_prune (crpx_tanglegram_workspace *workspace, crpx_tanglegram_side side, size_t limit,
                                   crpx_tanglegram_removal *steps, size_t *used);

typedef struct {
  crpx_node_id tip;
  size_t rank; /**< Descending mean incident crossing fraction, ties share rank. */
  double mean_fraction, variance, exclusion_frequency, mean_improvement;
} crpx_tanglegram_rogue;
/*! Compare matching named trees with a fixed reference, or all unordered pairs of draws when reference is NULL.
   Use entry multiplicities. Tip IDs and ascending ID order refer to the reference or the first entry. Supply one row
   per tip. Fractions use n-1 possible partners. Variance is the weighted population variance. Exclusion uses one
   fixed-layout LIS witness. Optional mean improvement is the raw crossing reduction after reoptimisation, otherwise
   NAN. Two-sided options only. exact covers crossing searches, not uniqueness of the ranking. */
crpx_status crpx_tree_space_tanglegram_rogues (const crpx_tree_space *space, const crpx_tree *reference,
                                               const crpx_tanglegram_options *options, bool reoptimise,
                                               crpx_tanglegram_rogue *scores, size_t capacity, bool *exact);
#ifdef __cplusplus
}
#endif
#endif
