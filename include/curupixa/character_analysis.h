/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file character_analysis.h
   \brief Calculate likelihood or Sankoff parsimony from the same discrete-character observations. */
#ifndef CURUPIXA_CHARACTER_ANALYSIS_H
#define CURUPIXA_CHARACTER_ANALYSIS_H
#include "execution.h"
#include "character_data.h"
#include "likelihood.h"
/* Unordered parsimony is independent of root position. Custom costs on an unrooted tree
   must be symmetric and satisfy the triangle inequality. Violations give UNSUPPORTED. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_character_analysis crpx_character_analysis;
/* Allocate one analysis workspace per worker. Each call borrows the tree, data
   and model. Workers may share immutable data and models and a read-only tree.
   Likelihood evaluation follows the length, root and numerical rules in likelihood.h. */
crpx_status crpx_character_analysis_new (crpx_character_analysis **out);
void crpx_character_analysis_free (crpx_character_analysis *analysis);
crpx_status crpx_character_analysis_evaluate_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                                         const crpx_substitution_model *model,
                                                         const crpx_likelihood_options *options,
                                                         crpx_character_analysis *analysis, double *log_likelihood);
/* Sankoff parsimony treats each multifurcation as a simultaneous split and ignores lengths.
   Use NULL costs and cost_count=0 for unordered unit changes, taking O(nodes*states*patterns).
   Otherwise supply states^2 finite non-negative entries with a zero diagonal in
   costs[parent_state*states+child_state]. Directed costs require a rooted tree.
   Scoring then costs O(edges*states^2*patterns), plus O(states^3) to check the triangle
   inequality for unrooted input. Positive tip likelihoods mark the allowed states.
   Workspace storage is O(nodes*states + patterns + taxa). Only success writes the weighted
   total. Unit scores above 2^53 return OVERFLOW to avoid rounding single changes. */
crpx_status crpx_character_analysis_score_parsimony (const crpx_tree *tree, const crpx_character_data *data,
                                                     const double *costs, size_t cost_count,
                                                     crpx_character_analysis *analysis, double *score);
/* Borrow unweighted pattern values until the next call of the same kind or free.
   Use the count to detect empty data. A failed scalar call invalidates the corresponding view. */
const double *crpx_character_analysis_get_pattern_parsimony_scores (const crpx_character_analysis *analysis,
                                                                    size_t *count);
const double *crpx_character_analysis_get_pattern_log_likelihoods (const crpx_character_analysis *analysis,
                                                                   size_t *count);
/* Borrowed workspace for likelihood partial-vector access; never free it. */
crpx_likelihood_workspace *crpx_character_analysis_likelihood_workspace (crpx_character_analysis *analysis);

/*! Score count trees against shared observations, following the same root, length and polytomy
   rules as the scalar operations. Provide slots distinct workspaces, enough for crpx_batch_workers(count,
   options). Reuse across batches. Only scalar results for successful items are defined. Batch likelihood
   reuses one pattern of partials regardless of retain_partials. Any edge_values array must apply
   to each tree in node ID order. Use a scalar call for per-pattern views. See execution.h for statuses. */
crpx_status crpx_character_analysis_evaluate_likelihood_batch (
    const crpx_tree *const *trees, size_t count, const crpx_character_data *data, const crpx_substitution_model *model,
    const crpx_likelihood_options *likelihood, crpx_character_analysis *const *workspaces, size_t slots,
    double *results, const crpx_execution_options *options, crpx_status *statuses);
crpx_status crpx_character_analysis_score_parsimony_batch (const crpx_tree *const *trees, size_t count,
                                                           const crpx_character_data *data, const double *costs,
                                                           size_t cost_count,
                                                           crpx_character_analysis *const *workspaces, size_t slots,
                                                           double *results, const crpx_execution_options *options,
                                                           crpx_status *statuses);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_character_analysis_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options,
                                                crpx_character_analysis *analysis, double *log_likelihood);
crpx_status crpx_character_analysis_likelihood_batch (
    const crpx_tree *const *trees, size_t count, const crpx_character_data *data, const crpx_substitution_model *model,
    const crpx_likelihood_options *likelihood, crpx_character_analysis *const *workspaces, size_t slots,
    double *results, const crpx_execution_options *options, crpx_status *statuses);
crpx_status crpx_character_analysis_parsimony (const crpx_tree *tree, const crpx_character_data *data,
                                               const double *costs, size_t cost_count,
                                               crpx_character_analysis *analysis, double *score);
crpx_status crpx_character_analysis_parsimony_batch (const crpx_tree *const *trees, size_t count,
                                                     const crpx_character_data *data, const double *costs,
                                                     size_t cost_count, crpx_character_analysis *const *workspaces,
                                                     size_t slots, double *results,
                                                     const crpx_execution_options *options, crpx_status *statuses);
const double *crpx_character_analysis_pattern_scores (const crpx_character_analysis *analysis, size_t *count);
const double *crpx_character_analysis_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count);

#ifdef __cplusplus
}
#endif
#endif
