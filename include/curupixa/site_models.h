/* SPDX-License-Identifier: MIT */
/*! \file site_models.h
    \brief Finite mixtures of discrete character models and conditioning on observed variation. */
#ifndef CURUPIXA_SITE_MODELS_H
#define CURUPIXA_SITE_MODELS_H
#include "likelihood.h"
/* Tree edge durations retain observed values. Missing durations receive one per biological edge
   with a warning. Model-specific positive-variance and non-negative-length requirements still apply. */
#ifdef __cplusplus
extern "C" {
#endif

/*! Each site draws one category for the entire tree. Supply a borrowed model, a positive
   finite multiplier of branch lengths or prior means, and a positive finite weight before
   ascertainment. The weights are normalised. Rates keep the supplied scale.
   A table replaces zero before scaling the length for lookup. A common law takes rate 1 only. */
typedef struct {
  const crpx_substitution_model *model;
  double rate, weight;
} crpx_site_category;

/*! Equal-weight, mean-one discrete gamma categories (Yang 1994). Allocate count entries.
   The output is unchanged on failure. A quantile bin rounded to rate zero gives OUT_OF_RANGE. */
crpx_status crpx_site_categories_init_gamma (const crpx_substitution_model *model, double shape, size_t count,
                                             crpx_site_category *categories);

typedef struct crpx_site_likelihood_workspace crpx_site_likelihood_workspace;
/*! Allocate once per worker. Views expire on the next evaluation, reconstruction or free.
   Each call borrows the tree, observations, model(s), filter and options only until return. */
crpx_status crpx_site_likelihood_workspace_new (crpx_site_likelihood_workspace **out);
void crpx_site_likelihood_workspace_free (crpx_site_likelihood_workspace *workspace);

/*! Supply count categories in the same state order as data. A single unit-rate category
   suffices for ascertainment alone. An optional exclude_constant[states] contains 1 for
   each true state whose constant tip column was excluded at collection, 0 otherwise.
   All ones condition on variation. {1,0} for binary data conditions on at least one presence.
   Ambiguous observations sum only over retained tip assignments. Site weights count
   independent replicates. Every category follows crpx_likelihood_evaluate()
   for rooting, edge parameters and polytomies. Partial retention is controlled internally.
   A zero retention probability is INVALID_ARGUMENT. Impossible observations contribute
   -INFINITY for positive pattern weight. On failure the score is unchanged and views invalid. */
crpx_status crpx_site_likelihood_evaluate (const crpx_tree *tree, const crpx_character_data *data,
                                           const crpx_site_category *categories, size_t count,
                                           const unsigned char *exclude_constant,
                                           const crpx_likelihood_options *options,
                                           crpx_site_likelihood_workspace *workspace, double *log_likelihood);
/*! Same score, plus marginal node probabilities conditional on the retained data.
   An impossible pattern (even with zero weight) gives INVALID_ARGUMENT. */
crpx_status crpx_site_likelihood_reconstruct_marginals (const crpx_tree *tree, const crpx_character_data *data,
                                                        const crpx_site_category *categories, size_t count,
                                                        const unsigned char *exclude_constant,
                                                        const crpx_likelihood_options *options,
                                                        crpx_site_likelihood_workspace *workspace,
                                                        double *log_likelihood);

/*! Natural logarithm of the probability of retaining a site, zero without filtering.
   Returns NaN without a successful calculation. */
double crpx_site_likelihood_log_retention (const crpx_site_likelihood_workspace *workspace);
/*! Felsenstein ascertainment for a known total count of omitted constant features.
   After evaluation or reconstruction, return the weighted joint log likelihood of
   retained observations and omitted features, summing over their unknown states.
   O(1) work. Omits any parameter-independent factor for unknown site positions.
   A positive count requires an active exclusion filter. An impossible count gives
   -INFINITY. On error the output is unchanged. All workspace views remain valid. */
crpx_status crpx_site_likelihood_evaluate_with_omitted_count (const crpx_site_likelihood_workspace *workspace,
                                                              size_t omitted_count, double *log_likelihood);
/*! Unweighted log likelihood per compact pattern, conditional on retention when
    filtered. The scalar score sums these values with pattern multiplicities. */
const double *crpx_site_likelihood_get_pattern_log_likelihoods (const crpx_site_likelihood_workspace *workspace,
                                                                size_t *patterns);
/*! Posterior category vector in input order. NULL if invalid or impossible. */
const double *crpx_site_likelihood_category_probabilities (const crpx_site_likelihood_workspace *workspace,
                                                           size_t pattern);
/*! Posterior state vector in character order after reconstruction. NULL for invalid indices
   or a score-only call. Pattern indices follow crpx_character_data_site_patterns(). */
const double *crpx_site_likelihood_node_probabilities (const crpx_site_likelihood_workspace *workspace,
                                                       crpx_node_id node, size_t pattern);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_site_categories_gamma (const crpx_substitution_model *model, double shape, size_t count,
                                        crpx_site_category *categories);
crpx_status crpx_site_likelihood_reconstruct (const crpx_tree *tree, const crpx_character_data *data,
                                              const crpx_site_category *categories, size_t count,
                                              const unsigned char *exclude_constant,
                                              const crpx_likelihood_options *options,
                                              crpx_site_likelihood_workspace *workspace, double *log_likelihood);
const double *crpx_site_likelihood_pattern_logs (const crpx_site_likelihood_workspace *workspace, size_t *patterns);
crpx_status crpx_site_likelihood_with_omitted_count (const crpx_site_likelihood_workspace *workspace,
                                                     size_t omitted_count, double *log_likelihood);

#ifdef __cplusplus
}
#endif
#endif
