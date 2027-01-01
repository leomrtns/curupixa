/* Copyright (C) 2006-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file likelihood.h
   \brief Evaluate discrete-state tree likelihoods with reusable numerical storage and optional prepared tip mapping.

   Felsenstein (1981), Evolutionary trees from DNA sequences: a maximum likelihood approach, doi:10.1007/BF01734359. */
#ifndef CURUPIXA_LIKELIHOOD_H
#define CURUPIXA_LIKELIHOOD_H
#include <stdbool.h>
#include "character_data.h"
#include "substitution_model.h"
/* For unrooted input, each rate matrix must satisfy detailed balance at the same
   stationary frequencies. With a binary storage root and sitewise exponential lengths
   or transition tables, use collapse_binary_root to describe one unrooted edge. */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_likelihood_workspace crpx_likelihood_workspace;
typedef struct crpx_likelihood_binding crpx_likelihood_binding;
/* For trial tree edits with commit or rejection, use likelihood_session.h. */
typedef struct {
  crpx_branch_mode branch_mode;
  const double *edge_values;
  size_t edge_count;
  double mean_branch_length;
  bool collapse_binary_root;
  double root_edge_value;
  bool retain_partials;
} crpx_likelihood_options;
/* Optional edge-specific processes. baseline supplies the root law and the default on every edge.
   by_node is NULL with count zero, or has one slot per node. NULL entries use baseline. Root slot
   is ignored. Models must share the state order and dimension. Borrow only during evaluation.
   For unrooted trees every process must satisfy detailed balance at the same frequencies. */
typedef struct {
  const crpx_substitution_model *baseline;
  const crpx_substitution_model *const *by_node;
  size_t count;
} crpx_branch_models;
/* Same lengths, workspace, error and score conventions as crpx_likelihood_evaluate.
   A binary unrooted storage root or a collapsed root requires identical process pointers on its two halves. */
crpx_status crpx_likelihood_evaluate_branch_models (const crpx_tree *tree, const crpx_character_data *data,
                                                    const crpx_branch_models *models,
                                                    const crpx_likelihood_options *options,
                                                    crpx_likelihood_workspace *workspace, double *log_likelihood);

/* Initialise fixed-length mode, no override array/root collapse, retained partials; exponential mean/root value defaults to 0.1. NULL
   options means these defaults. */
void crpx_likelihood_options_init (crpx_likelihood_options *options);
crpx_status crpx_likelihood_workspace_new (crpx_likelihood_workspace **out);
void crpx_likelihood_workspace_free (crpx_likelihood_workspace *workspace);
/* Release retained numerical capacities and invalidate borrowed result views. */
void crpx_likelihood_workspace_clear (crpx_likelihood_workspace *workspace);
size_t crpx_likelihood_workspace_storage_size (const crpx_likelihood_workspace *workspace);
/* Prepare a fixed topology and its correspondence to the observations for repeated parameter fitting. The binding copies the tree and keeps
   a reference to the data, so you may release the original inputs. Rebuild it after changing the topology or the copied labels/lengths.
   Several threads can share a binding if each uses its own numerical workspace. */
crpx_status crpx_likelihood_binding_new (const crpx_tree *tree, const crpx_character_data *data,
                                         crpx_likelihood_binding **out);
void crpx_likelihood_binding_free (crpx_likelihood_binding *binding);
/* Use node IDs from the stored tree for edge overrides. The binding reuses its validated
   topology, tip mapping and traversal order. Each call recomputes the transitions from
   the supplied model and lengths. Matrix exponentiation may require temporary storage. */
crpx_status crpx_likelihood_evaluate_prepared (const crpx_likelihood_binding *binding,
                                               const crpx_substitution_model *model,
                                               const crpx_likelihood_options *options,
                                               crpx_likelihood_workspace *workspace, double *log_likelihood);
/* Score a prepared tree with an explicit instantaneous rate matrix Q (rates,
   reversible, ordered, copy-number, hidden or sequence models built on these).
   Supply CRPX_BRANCH_FIXED and DBL_EPSILON <= tolerance < 1 per edge. Each length
   times the largest exit rate must be <= 64. Return lower and upper bounds for
   the weighted log likelihood in exact arithmetic. Bounds cover truncation only,
   excluding floating-point roundoff. The lower bound may be -INFINITY. Workspace views
   contain truncated quantities. If the interval is too wide, repeat the
   prepared evaluation without truncation. On error the result is unchanged. */
typedef struct {
  double lower, upper;
} crpx_log_likelihood_interval;
crpx_status crpx_likelihood_evaluate_truncated (const crpx_likelihood_binding *binding,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options, double tolerance,
                                                crpx_likelihood_workspace *workspace,
                                                crpx_log_likelihood_interval *interval);

/* Standard pruning on any rooted tree, including unary nodes and polytomies. Fixed mode uses tree edge lengths unless edge_values supplies
   one value per node (root entry ignored). Missing/negative/nonfinite lengths return an error.
   With a transition table select FIXED. A common gamma or discrete law supplies the
   entire edge transition and ignores input lengths. Grids use the stored or overridden
   length for lookup. Unrooted binary storage roots require explicit collapse for
   tables. The identity half remains exact even with a positive zero replacement. Exponential mode uses per-node prior means,
   or mean_branch_length for every edge. Integrate each edge length independently at each site.
   A length shared across sites requires integrating the product of their likelihoods. collapse_binary_root requires two root children, replaces their transitions by one
   root_edge_value kernel and one identity kernel, and ignores their two original edge parameters. For reversible models this treats the
   artificial root as one unrooted edge. Root stem lengths are always ignored. All other degree-two vertices remain explicit model edges.
   The workspace borrows no inputs between calls. Share immutable data/models and read-only trees using one workspace per concurrent worker.
   Log-space partials prevent product underflow. For rare paths under explicit Q, FIXED_LOG also sums
   transitions in log space (time times maximum exit rate <= 2048). Default FIXED uses ordinary
   double transitions, so individual probabilities below the representable range may become zero. Zero-probability data return OK with -INFINITY; zero-weight patterns do not contribute to
   the total. On failure the scalar output is unchanged and cached views become invalid. */
/* Fixed-length evaluation supplies unit durations for missing edges, halved at an unrooted binary
   storage root, with one warning per evaluation. Measured zeros retain the identity transition.
   Explicit edge_values are validated as supplied. Exact grids must contain the effective durations. */
crpx_status crpx_likelihood_evaluate (const crpx_tree *tree, const crpx_character_data *data,
                                      const crpx_substitution_model *model, const crpx_likelihood_options *options,
                                      crpx_likelihood_workspace *workspace, double *log_likelihood);
const double *crpx_likelihood_workspace_pattern_log_likelihoods (const crpx_likelihood_workspace *workspace,
                                                                 size_t *count);
/* Returned log partials are normalised by max(log partial)=0; add log_scale to recover their original logs. All -INFINITY denotes an
   impossible subtree. Views remain valid until the next evaluation/free. Retention costs O(patterns*nodes*states); retain_partials=false
   uses O(nodes*states) partial storage and makes partial queries return NOT_FOUND. For repeated dense
   products a cache may add O(edges*states^2) entries. Allocated capacities are retained
   for reuse until workspace destruction. */
crpx_status crpx_likelihood_workspace_log_partial (const crpx_likelihood_workspace *workspace, crpx_node_id node,
                                                   size_t pattern, const double **values, double *log_scale);
/* Scaled ordinary values exp(log partial), with the same log_scale. The borrowed scratch vector is overwritten by the next ordinary-partial
   query/evaluation. Use the log partials to retain extremely small state contributions. */
crpx_status crpx_likelihood_workspace_partial (crpx_likelihood_workspace *workspace, crpx_node_id node, size_t pattern,
                                               const double **values, double *log_scale);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
crpx_status crpx_likelihood_evaluate_branches (const crpx_tree *tree, const crpx_character_data *data,
                                               const crpx_branch_models *models, const crpx_likelihood_options *options,
                                               crpx_likelihood_workspace *workspace, double *log_likelihood);

#ifdef __cplusplus
}
#endif
#endif
