/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file character_analysis.h
   \brief Calculate likelihood or Sankoff parsimony from the same discrete-character observations. */
#ifndef CURUPIXA_CHARACTER_ANALYSIS_H
#define CURUPIXA_CHARACTER_ANALYSIS_H
#include "execution.h"
#include "character_data.h"
#include "likelihood.h"
/* Unordered parsimony is root invariant. Custom costs on an unrooted tree must satisfy symmetry and the triangle inequality; otherwise UNSUPPORTED is returned rather than using the storage orientation as biology. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_character_analysis crpx_character_analysis;
/* A worker-owned reusable workspace gives likelihood and parsimony the same tree/data mapping, pattern weights and error convention. No
   tree, data or model ownership is transferred; the objects need remain alive only during a call. Separate workers may share immutable
   data/models and a read-only tree. */
crpx_status crpx_character_analysis_new (crpx_character_analysis **out);
void crpx_character_analysis_free (crpx_character_analysis *analysis);
crpx_status crpx_character_analysis_likelihood (const crpx_tree *tree, const crpx_character_data *data,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options,
                                                crpx_character_analysis *analysis, double *log_likelihood);
/* Hard-polytomy Sankoff parsimony for any state count. NULL costs with count=0 means unordered unit change cost, evaluated in
   O(nodes*states*patterns). Otherwise costs[parent_state*states+child_state] has states² finite nonnegative entries and zero diagonal;
   asymmetric costs are permitted and rooting matters. This general case costs O(edges*states²*patterns). Positive tip likelihood entries
   define allowed states; their relative magnitudes do not change costs. Returns checked weighted total only on success. Unit scores are
   represented exactly up to 2^53; larger totals return OVERFLOW. A failed call clears the pattern-score view. Workspace storage is
   O(nodes*states + patterns
   + taxa). */
crpx_status crpx_character_analysis_parsimony (const crpx_tree *tree, const crpx_character_data *data,
                                               const double *costs, size_t cost_count,
                                               crpx_character_analysis *analysis, double *score);
const double *crpx_character_analysis_pattern_scores (const crpx_character_analysis *analysis, size_t *count);
const double *crpx_character_analysis_pattern_log_likelihoods (const crpx_character_analysis *analysis, size_t *count);
/* Borrowed workspace for likelihood partial-vector access; never free it. */
crpx_likelihood_workspace *crpx_character_analysis_likelihood_workspace (crpx_character_analysis *analysis);

/*! Score count trees against shared observations, following the same root, length and polytomy
   rules as the scalar operations. Provide slots distinct workspaces, enough for crpx_batch_workers(count,
   options). Reuse across batches. Only scalar results for successful items are defined. Batch likelihood
   reuses one pattern of partials regardless of retain_partials. Any edge_values array must apply
   to each tree in node ID order. Use a scalar call for per-pattern views. See execution.h for statuses. */
crpx_status crpx_character_analysis_likelihood_batch (
    const crpx_tree *const *trees, size_t count, const crpx_character_data *data, const crpx_substitution_model *model,
    const crpx_likelihood_options *likelihood, crpx_character_analysis *const *workspaces, size_t slots,
    double *results, const crpx_execution_options *options, crpx_status *statuses);
crpx_status crpx_character_analysis_parsimony_batch (const crpx_tree *const *trees, size_t count,
                                                     const crpx_character_data *data, const double *costs,
                                                     size_t cost_count, crpx_character_analysis *const *workspaces,
                                                     size_t slots, double *results,
                                                     const crpx_execution_options *options, crpx_status *statuses);

#ifdef __cplusplus
}
#endif
#endif
