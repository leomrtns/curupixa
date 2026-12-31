/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file tree_representatives.h
   \brief Weighted representative trees, agreement kernels and posterior-supported taxon pruning.
   Link curupixa::phylogenetics. Collections must contain the same uniquely named taxa and logical rootedness. */
#ifndef CURUPIXA_TREE_REPRESENTATIVES_H
#define CURUPIXA_TREE_REPRESENTATIVES_H
#include "newick_space.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
  CRPX_REPRESENTATIVE_MEDOIDS,
  CRPX_REPRESENTATIVE_MAST,
  CRPX_REPRESENTATIVE_KAST,
  CRPX_REPRESENTATIVE_MAPMINER,
  CRPX_REPRESENTATIVE_CREDIBLE_SET
} crpx_representative_method;

typedef enum {
  CRPX_MEDOID_DEFAULT, /**< Warn once, then use RF. */
  CRPX_MEDOID_RF,
  CRPX_MEDOID_WEIGHTED_RF,
  CRPX_MEDOID_BRANCH_SCORE,
  CRPX_MEDOID_PATH_EDGES,
  CRPX_MEDOID_PATRISTIC,
  CRPX_MEDOID_COPHENETIC_TOPOLOGY,
  CRPX_MEDOID_COPHENETIC_LENGTH,
  CRPX_MEDOID_QUARTET,
  CRPX_MEDOID_TRIPLET,
  CRPX_MEDOID_SPLIT_ASSIGNMENT,
  CRPX_MEDOID_DSPR,
  CRPX_MEDOID_CUSTOM
} crpx_medoid_distance;

/* Supply a symmetric finite nonnegative dissimilarity with zero diagonal. The callback receives borrowed original trees, called once for
   each unordered pair. Return an error to stop. */
typedef crpx_status (*crpx_medoid_distance_function) (const crpx_tree *a, const crpx_tree *b, void *state,
                                                      double *distance);

typedef struct {
  size_t max_evaluations;       /**< Zero selects 1,000,000 subset/candidate evaluations. */
  size_t max_results;           /**< Zero selects 1024 retained solutions; medoids use k instead. */
  size_t max_exact_subsets;     /**< MAPminer: zero selects 4096 subsets per exact layer. */
  size_t search_restarts;       /**< MAPminer: zero selects eight reproducible exchange-search starts. */
  size_t exhaustive_taxa_limit; /**< MAST/KAST: zero selects 16; larger binary problems use pair dynamic programming. */
  crpx_medoid_distance medoid_distance;          /**< Only used by crpx_tree_space_find_medoids(). */
  crpx_medoid_distance_function custom_distance; /**< Required for CUSTOM. */
  void *distance_state;                          /**< Borrowed callback data, owned by this worker. */
} crpx_representative_options;

typedef struct {
  crpx_representative_method method;
  size_t count, taxa, samples, evaluations;
  crpx_tree **trees;       /**< Owned representative trees, ranked by decreasing score. */
  char **taxon_labels;     /**< Owned labels in lexical order. */
  unsigned char *retained; /**< count*taxa flags in taxon_labels order. */
  double *scores;          /**< Method-specific score; see each function. Larger is more representative. */
  size_t *source_indices;  /**< Representative original entry, or SIZE_MAX for a kernel. */
  size_t *assignments;     /**< samples entries for medoids, otherwise NULL. Values index returned trees. */
  double objective;        /**< Mean nearest-medoid distance or best score. Credible set returns coverage. */
  double coverage;         /**< Sum of credible-set frequencies, one for medoids/agreements, NAN for MAPminer. */
  bool exact;              /**< Exhaustive search/optimality established under the stated search space. */
  bool converged;          /**< Medoid local optimum or complete subset layer reached before the work budget. */
  bool truncated;          /**< The list may omit optimal DAG witnesses, or max_results capped eligible results. */
} crpx_tree_representatives;

/* Full observed representatives are cloned with labels and lengths. Restricted witnesses retain labels on surviving vertices and sum
   lengths along contracted paths; any missing segment keeps that path missing. Node labels/supports are inherited annotations, never
   re-estimated supports for the reduced distribution. No length fitting occurs inside topology selection. */
/*! Release all returned trees, names and arrays; NULL is accepted. Results retain no input pointers. */
void crpx_tree_representatives_free (crpx_tree_representatives *result);

/*! PAM BUILD plus best-improvement swaps. Minimise the mean distance to the nearest medoid. Entry weights are multiplicity times optional
   finite nonnegative likelihood factors, normalised to sum to one. Scores are sums of assigned normalised weights, ranked largest first.
   Entries with identical distance rows share one eligible representative. k=0 selects up to two representatives. Select
   options.medoid_distance explicitly. Omission warns and uses RF. An explicit choice that fails returns its error. Weighted RF, branch
   score, patristic and cophenetic length use nonnegative lengths with the unit fallback for missing edges. Other built-ins ignore lengths. RF, branch scores, paths and
   cophenetic coordinates follow logical rootedness. Quartets, assignment and bidirectional mean greedy dSPR use unrooted splits. Triplets
   require roots. Multifurcations remain unresolved. Store O(entries^2) distances plus per-tree indices during preparation. Exact for k=1
   with a complete search. A work limit returns a usable local result with exact=false. Schubert and Rousseeuw (2021),
   doi:10.1016/j.is.2021.101804. */
crpx_status crpx_tree_space_find_medoids (const crpx_tree_space *space, size_t k, const double *likelihoods,
                                          const crpx_representative_options *options, crpx_tree_representatives **out);

/*! Find maximum agreement subtrees, suppressing unary paths. Scores are retained taxon counts. All trees participate. Up to
   exhaustive_taxa_limit (default16), enumerate retained subsets from largest to smallest and complete the first feasible layer. Larger
   binary collections use common-triple pair dynamic programming; unrooted collections consider every retained anchor using median-directed
   components. This establishes the exact size and KAST without enumerating an exponential solution DAG. MAST returns capped distinct
   witnesses; truncated warns when that witness list is not certified complete. Multifurcations use budgeted exhaustive subsets. A work
   limit returns exact=false if a candidate was found, otherwise CONVERGENCE and NULL. Finden and Gordon (1985), Obtaining common pruned
   trees, Journal of Classification 2:255–276; Swenson et al. (2012), The Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030. */
crpx_status crpx_tree_space_find_mast (const crpx_tree_space *space, const crpx_representative_options *options,
                                       crpx_tree_representatives **out);

/*! Intersect retained taxa across ALL maximum agreement subtrees. The kernel can be empty; then trees[0] is an empty tree and score zero.
   Binary pair dynamic programming intersects tied optimum subsolutions before combining independent sides. Neither witness-list truncation
   nor max_results affects that intersection. A work limit before the complete optimum is established returns CONVERGENCE and NULL.
   Small/multifurcating problems use the exhaustive search described above. Scores are kernel taxon counts. Swenson et al. (2012), The
   Kernel of Maximum Agreement Subtrees, IEEE/ACM TCBB 9:1023–1030. */
crpx_status crpx_tree_space_find_kast (const crpx_tree_space *space, const crpx_representative_options *options,
                                       crpx_tree_representatives **out);

/*! Search removal counts 0..maximum_removed for projected MAP probability >=minimum_frequency (0<minimum_frequency<=1). For each retained
   taxon set, merge identical restricted topologies and sum their normalised weights. Return the best-scoring retained sets at the smallest
   successful removal count; if minimum_frequency is unattainable within the requested range, return the best sets at maximum_removed.
   protected_taxa may be NULL or taxa flags in lexical taxon-label order. likelihoods follows medoids. Scores give the modal relative
   frequency, objective its best value. Tied modal topologies on the same retained set are all eligible results. Exhaustion returns
   exact=false when a usable candidate exists, otherwise CONVERGENCE. Small layers are searched exhaustively; larger layers use reproducible
   multistart exchange search with exact=false. max_evaluations remains a total work budget and warning diagnostics report the heuristic
   fallback. Cranston and Rannala (2007), doi:10.1080/10635150701485091. */
crpx_status crpx_tree_space_find_mapminer_subtrees (const crpx_tree_space *space, double minimum_frequency,
                                                    size_t maximum_removed, const bool *protected_taxa,
                                                    const double *likelihoods,
                                                    const crpx_representative_options *options,
                                                    crpx_tree_representatives **out);

/*! Group duplicate topologies and sum normalised weights as in medoids. Retain the shortest prefix in descending frequency order reaching
   requested_coverage in (0,1]. Ties use source order. scores[i] is the relative frequency of topology i. coverage is their sum. A
   max_results limit sets truncated if more topologies were needed. */
crpx_status crpx_tree_space_select_credible_set (const crpx_tree_space *space, double requested_coverage,
                                                 const double *likelihoods, const crpx_representative_options *options,
                                                 crpx_tree_representatives **out);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_tree_space_medoids (const crpx_tree_space *space, size_t k, const double *likelihoods,
                                     const crpx_representative_options *options, crpx_tree_representatives **out);
crpx_status crpx_tree_space_mast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);
crpx_status crpx_tree_space_kast (const crpx_tree_space *space, const crpx_representative_options *options,
                                  crpx_tree_representatives **out);
crpx_status crpx_tree_space_mapminer (const crpx_tree_space *space, double minimum_frequency, size_t maximum_removed,
                                      const bool *protected_taxa, const double *likelihoods,
                                      const crpx_representative_options *options, crpx_tree_representatives **out);
crpx_status crpx_tree_space_credible_set (const crpx_tree_space *space, double requested_coverage,
                                          const double *likelihoods, const crpx_representative_options *options,
                                          crpx_tree_representatives **out);

#ifdef __cplusplus
}
#endif
#endif
