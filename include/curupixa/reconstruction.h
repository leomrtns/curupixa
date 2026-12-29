/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file reconstruction.h
   \brief Reconstruct marginal, joint or sampled ancestral states from discrete observations. */
#ifndef CURUPIXA_RECONSTRUCTION_H
#define CURUPIXA_RECONSTRUCTION_H
#include "likelihood.h"
#include "sampling.h"
/* Marginal node-state reconstruction supports logically unrooted trees under the likelihood pulley conditions. Joint maxima require a rooted tree. Conditional sampling follows marginal rooting rules. Unrooted custom parsimony costs must be a symmetric metric; directed or non-metric costs require logical rootedness. */
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_reconstruction_workspace crpx_reconstruction_workspace;
typedef struct crpx_likelihood_reconstruction crpx_likelihood_reconstruction;
typedef struct crpx_parsimony_reconstruction crpx_parsimony_reconstruction;
typedef enum { CRPX_PARSIMONY_UNORDERED, CRPX_PARSIMONY_ORDERED, CRPX_PARSIMONY_CUSTOM } crpx_parsimony_cost_mode;
/* Optional, worker-owned reconstruction buffers. The constructor allocates no node/state arrays. Calls retain capacities but no input
   identities/pointers. Results own their arrays independently of workspace, tree, data and model. Separate workers can share immutable
   inputs; synchronise tree mutation. */
crpx_status crpx_reconstruction_workspace_new (crpx_reconstruction_workspace **out);
/* Release all retained arrays and nested workspaces; owned results survive. The workspace can be reused and lazily allocates again on the
   next call. */
void crpx_reconstruction_workspace_clear (crpx_reconstruction_workspace *workspace);
void crpx_reconstruction_workspace_free (crpx_reconstruction_workspace *workspace);
/* Full marginal posterior of each node conditional on ALL tip observations, using the model's supplied root distribution and the same
   branch/root conventions as likelihood_evaluate(). options.retain_partials is ignored: reconstruction needs partials. The score is the
   identical weighted log likelihood. An impossible pattern has no conditional distribution and returns INVALID_ARGUMENT, even if its weight
   is zero. Polytomies are supported. These are marginal probabilities, not a joint MAP assignment or samples. Poisson/F81 passes cost
   O(patterns*nodes*states), HKY has four states. Full output and retained downward partials cost O(patterns*nodes*states); additional
   worker scratch costs O(nodes*states). Explicit generators may cache states^2 transitions per edge. Constructors set *out=NULL on failure; earlier owned results remain valid through later calls. */
crpx_status crpx_likelihood_reconstruct_marginals (const crpx_tree *tree, const crpx_character_data *data,
                                                   const crpx_substitution_model *model,
                                                   const crpx_likelihood_options *options,
                                                   crpx_reconstruction_workspace *workspace,
                                                   crpx_likelihood_reconstruction **out);
/* As above with one optional model per incoming edge. See crpx_likelihood_evaluate_branch_models(). */
crpx_status crpx_likelihood_reconstruct_marginals_branch_models (const crpx_tree *tree, const crpx_character_data *data,
                                                                 const crpx_branch_models *models,
                                                                 const crpx_likelihood_options *options,
                                                                 crpx_reconstruction_workspace *workspace,
                                                                 crpx_likelihood_reconstruction **out);

void crpx_likelihood_reconstruction_free (crpx_likelihood_reconstruction *result);
size_t crpx_likelihood_reconstruction_nodes (const crpx_likelihood_reconstruction *result);
size_t crpx_likelihood_reconstruction_patterns (const crpx_likelihood_reconstruction *result);
size_t crpx_likelihood_reconstruction_states (const crpx_likelihood_reconstruction *result);
double crpx_likelihood_reconstruction_get_log_likelihood (const crpx_likelihood_reconstruction *result);
/* Borrow one probability per state, in model order, until result destruction.
   Use crpx_character_data_site_patterns() to convert original site indices to patterns.
   Invalid node or pattern indices return NULL. */
const double *crpx_likelihood_reconstruction_probabilities (const crpx_likelihood_reconstruction *result,
                                                            crpx_node_id node, size_t pattern);
/* Retain both sides of each edge for repeated single-branch length changes. The snapshot
   copies weights and messages and borrows the immutable models until freed. It needs no
   tree, data, model array or workspace after construction. Use FIXED with a generator or a transition table.
   On a collapsed root the first child addresses the combined edge. The
   second child carries an identity and cannot be varied. Every pattern must have positive likelihood at preparation.
   O(nodes * patterns * states) storage, two tree passes, safe for concurrent reads. */
typedef struct crpx_likelihood_directions crpx_likelihood_directions;
typedef struct {
  double log_likelihood, first_derivative, second_derivative;
} crpx_branch_score;
crpx_status crpx_likelihood_directions_new (const crpx_tree *tree, const crpx_character_data *data,
                                            const crpx_branch_models *models, const crpx_likelihood_options *options,
                                            crpx_reconstruction_workspace *workspace, crpx_likelihood_directions **out);
void crpx_likelihood_directions_free (crpx_likelihood_directions *directions);
/* Borrow normalised nonnegative vectors until free. Each contains one entry per state.
   exp(log_scale) * parent_side^T P(t) child_side is the unweighted pattern likelihood.
   The parent side includes the root law. A child ID identifies its incoming edge.
   Entries below the double range can round to zero. Grid scores retain log weights for such cuts. */
crpx_status crpx_likelihood_directions_vectors (const crpx_likelihood_directions *directions, crpx_node_id child,
                                                size_t pattern, const double **parent_side, const double **child_side,
                                                double *log_scale);
/* Weighted log likelihood and its first two derivatives with respect to this edge's
   length >= 0, keeping all other lengths at preparation values. One transition and
   two generator products per pattern. An impossible observation or underflow of the
   scaled likelihood returns NUMERIC. A table on the target edge returns UNSUPPORTED
   because it has no generator. On error the output remains unchanged. */
crpx_status crpx_likelihood_evaluate_branch_length (const crpx_likelihood_directions *directions, crpx_node_id child,
                                                    double length, crpx_branch_score *out);

/* Score each candidate matrix at one edge without revisiting other edges.
   Grid and snapshot must share the alphabet. Supply pattern for one independent
   observation (no multiplicity), or SIZE_MAX to share this edge's candidate across
   all observations with their original weights. For independent lengths use one
   call per pattern and weight the resulting log integrals. Prior weights are
   nonnegative, finite, not all zero, or NULL for uniform. count must equal the
   number of grid points. Output log_scores[count] contains log likelihoods.
   Optional log_posterior[count] is normalised for crpx_sample_index_from_log_weights().
   Optional log_integral averages likelihoods under the normalised prior before
   taking the log. Disjoint caller buffers are valid on success only. An impossible
   integral returns -INFINITY, or NUMERIC if a posterior was requested. Uses
   scaled vectors with a log fallback for tiny terms. Evaluation costs
   O(count * requested patterns * states^2) and allocates no storage.
   At an unrooted binary storage root, collapse before varying the divided edge. */
crpx_status crpx_likelihood_evaluate_branch_grid (const crpx_likelihood_directions *directions, crpx_node_id child,
                                                  const crpx_substitution_model *grid, size_t pattern,
                                                  const double *prior, size_t count, double *log_scores,
                                                  double *log_posterior, double *log_integral);

/* Hard-polytomy Sankoff reconstruction, with one coherent optimal assignment (smallest state on exact local ties) and
   all globally admissible node states. UNORDERED is unit change cost, ORDERED is |parent_state-child_state|; both run
   in O(patterns*nodes*states). CUSTOM accepts states^2 finite nonnegative row-major directed costs, zero diagonal, and
   costs O(patterns*edges*states^2). Non-CUSTOM requires costs=NULL,cost_count=0. Branch lengths are ignored. Positive
   observation weights mean allowed states, as in parsimony scoring. Reconstructions minimise each unweighted pattern
   separately; pattern weights affect the reported total only, including when a pattern has weight zero.
   relative_tolerance >=0 controls ONLY the ambiguity-set comparison: |conditional_cost-optimum| <=
   tolerance*max(1,|conditional_cost|,|optimum|). Zero gives exact floating-point equality. For fractional costs,
   choose a tolerance reflecting accumulated round-off; integer costs need none. Weighted unit/ordered scores are exact
   up to 2^53; larger totals fail. This opt-in function leaves score-only API costs unchanged. */
crpx_status crpx_parsimony_reconstruct (const crpx_tree *tree, const crpx_character_data *data,
                                        crpx_parsimony_cost_mode mode, const double *costs, size_t cost_count,
                                        double relative_tolerance, crpx_reconstruction_workspace *workspace,
                                        crpx_parsimony_reconstruction **out);
void crpx_parsimony_reconstruction_free (crpx_parsimony_reconstruction *result);
size_t crpx_parsimony_reconstruction_nodes (const crpx_parsimony_reconstruction *result);
size_t crpx_parsimony_reconstruction_patterns (const crpx_parsimony_reconstruction *result);
size_t crpx_parsimony_reconstruction_states (const crpx_parsimony_reconstruction *result);
double crpx_parsimony_reconstruction_score (const crpx_parsimony_reconstruction *result);
const double *crpx_parsimony_reconstruction_pattern_scores (const crpx_parsimony_reconstruction *result);
/* Read one state of a jointly optimal assignment. Invalid indices return SIZE_MAX.
   The next accessor returns a byte per state indicating membership in any global
   optimum, or NULL on invalid indices. Independent choices can disagree across nodes. */
size_t crpx_parsimony_reconstruction_get_assigned_state (const crpx_parsimony_reconstruction *result, crpx_node_id node,
                                                         size_t pattern);
const unsigned char *crpx_parsimony_reconstruction_optimal_states (const crpx_parsimony_reconstruction *result,
                                                                   crpx_node_id node, size_t pattern);
typedef struct {
  size_t nodes, patterns;
  size_t *assignment;
  double *pattern_log_joint;
} crpx_joint_reconstruction;
/* sample=false returns a joint maximum-probability assignment using max-product pruning. sample=true draws a coherent assignment
   conditional on all observations. Unlike independent draws from marginal ASR, parent-child dependence is retained. uniform/state are used
   only for sampling; options and workspace follow marginal ASR. Outputs own their arrays; assignment[pattern*nodes+node]. No branch
   histories are sampled here. Pattern logs include tip observation weights and root prior.
   Max-product with explicit generators caches states^2 transitions per edge. Conditional sampling
   can compute one row per parent for matrix-free kernels. */
crpx_status crpx_likelihood_reconstruct_joint_states (const crpx_tree *tree, const crpx_character_data *data,
                                                      const crpx_substitution_model *model,
                                                      const crpx_likelihood_options *options, bool sample,
                                                      crpx_uniform_function uniform, void *state,
                                                      crpx_reconstruction_workspace *workspace,
                                                      crpx_joint_reconstruction **out);
/* Joint traceback under the same branch assignments as marginal reconstruction. */
crpx_status crpx_likelihood_reconstruct_joint_states_branch_models (
    const crpx_tree *tree, const crpx_character_data *data, const crpx_branch_models *models,
    const crpx_likelihood_options *options, bool sample, crpx_uniform_function uniform, void *state,
    crpx_reconstruction_workspace *workspace, crpx_joint_reconstruction **out);

void crpx_joint_reconstruction_free (crpx_joint_reconstruction *result);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_likelihood_reconstruct (const crpx_tree *tree, const crpx_character_data *data,
                                         const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                         crpx_reconstruction_workspace *workspace,
                                         crpx_likelihood_reconstruction **out);
crpx_status crpx_likelihood_reconstruct_branches (const crpx_tree *tree, const crpx_character_data *data,
                                                  const crpx_branch_models *models,
                                                  const crpx_likelihood_options *options,
                                                  crpx_reconstruction_workspace *workspace,
                                                  crpx_likelihood_reconstruction **out);
crpx_status crpx_likelihood_joint_states (const crpx_tree *tree, const crpx_character_data *data,
                                          const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                          bool sample, crpx_uniform_function uniform, void *state,
                                          crpx_reconstruction_workspace *workspace, crpx_joint_reconstruction **out);
crpx_status crpx_likelihood_joint_states_branches (const crpx_tree *tree, const crpx_character_data *data,
                                                   const crpx_branch_models *models,
                                                   const crpx_likelihood_options *options, bool sample,
                                                   crpx_uniform_function uniform, void *state,
                                                   crpx_reconstruction_workspace *workspace,
                                                   crpx_joint_reconstruction **out);
double crpx_likelihood_reconstruction_score (const crpx_likelihood_reconstruction *result);
size_t crpx_parsimony_reconstruction_assignment (const crpx_parsimony_reconstruction *result, crpx_node_id node,
                                                 size_t pattern);

#ifdef __cplusplus
}
#endif
#endif
