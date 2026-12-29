/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Verify biological-root contracts independently of parser fixtures. Reversible pruning uses the pulley principle; directed models and
   root-depth summaries must reject explicitly unrooted input without changing caller outputs. */
#include "phylogenetics.h"
#include "phylogenetic_regression.h"
#include <assert.h>
#include <math.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static crpx_node_id
leaf (const crpx_tree *tree, const char *label)
{
  for (crpx_node_id n = 0; n < crpx_tree_node_count (tree); ++n)
    if (crpx_tree_get_label (tree, n) && !strcmp (label, crpx_tree_get_label (tree, n))) return n;
  assert (0);
  return CRPX_NODE_NONE;
}
int
main (void)
{
  crpx_tree *tree, *copy;
  OK (crpx_tree_new_from_newick ("[&U] ((A:.2,B:.3):.4,C:.5);", &tree, NULL));
  assert (!crpx_tree_is_rooted (tree));
  crpx_node_id tips[] = {leaf (tree, "A"), leaf (tree, "B"), leaf (tree, "C")};
  crpx_ancestry_index *ancestry;
  OK (crpx_ancestry_index_new (tree, &ancestry));
  assert (!crpx_ancestry_index_is_rooted (ancestry));
  crpx_node_id ancestor;
  OK (crpx_ancestry_index_lca (ancestry, tips[0], tips[1], &ancestor));
  crpx_triplet_index *triples = NULL;
  assert (crpx_triplet_index_new (tree, tips, 3, &triples) == CRPX_ERROR_UNSUPPORTED && !triples);
  size_t rf = 99;
  assert (crpx_tree_rf_distance (tree, tree, true, &rf) == CRPX_ERROR_UNSUPPORTED && rf == 99);
  OK (crpx_tree_rf_distance (tree, tree, false, &rf));
  assert (rf == 0);
  crpx_covariance *covariance = NULL;
  assert (crpx_phylogenetic_covariance_new (tree, tips, 3, NULL, &covariance) == CRPX_ERROR_UNSUPPORTED);
  crpx_trait_covariance_options covariance_options;
  crpx_trait_covariance_options_init (&covariance_options);
  covariance_options.kind = CRPX_TRAIT_OU_STATIONARY;
  covariance_options.alpha = 1;
  OK (crpx_phylogenetic_covariance_new (tree, tips, 3, &covariance_options, &covariance));
  crpx_covariance_free (covariance);
  const char *names[] = {"A", "B", "C"};
  size_t observations[] = {0, 1, 0};
  crpx_character_data *data;
  crpx_substitution_model *model;
  crpx_likelihood_workspace *workspace;
  OK (crpx_character_data_new_from_states (names, 3, 1, 2, observations, NULL, false, &data));
  OK (crpx_substitution_model_new_poisson (2, &model));
  assert (crpx_substitution_model_is_reversible (model));
  OK (crpx_likelihood_workspace_new (&workspace));
  double first, second;
  OK (crpx_likelihood_evaluate (tree, data, model, NULL, workspace, &first));
  OK (crpx_tree_clone (tree, &copy));
  OK (crpx_tree_reroot_edge (copy, leaf (copy, "A"), .3, CRPX_TREE_REUSE_BINARY_ROOT, &ancestor));
  /* A mutating rooting method may declare its output rooted; explicitly test the same geometry as unrooted. */
  OK (crpx_tree_set_rooted (copy, false));
  crpx_character_analysis *metric_analysis;
  OK (crpx_character_analysis_new (&metric_analysis));
  const double metric_costs[] = {0, 2, 2, 0};
  double first_parsimony, second_parsimony;
  OK (crpx_character_analysis_score_parsimony (tree, data, metric_costs, 4, metric_analysis, &first_parsimony));
  OK (crpx_character_analysis_score_parsimony (copy, data, metric_costs, 4, metric_analysis, &second_parsimony));
  assert (first_parsimony == second_parsimony);
  crpx_character_analysis_free (metric_analysis);
  OK (crpx_likelihood_evaluate (copy, data, model, NULL, workspace, &second));
  assert (fabs (first - second) < 1e-12);
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  second = 77;
  assert (crpx_likelihood_evaluate (tree, data, model, &options, workspace, &second) == CRPX_ERROR_UNSUPPORTED);
  assert (second == 77);
  options.collapse_binary_root = true;
  options.root_edge_value = .9;
  OK (crpx_likelihood_evaluate (tree, data, model, &options, workspace, &second));
  crpx_character_analysis *analysis;
  OK (crpx_character_analysis_new (&analysis));
  const double directed_costs[] = {0, 1, 3, 0};
  second = 77;
  assert (crpx_character_analysis_score_parsimony (tree, data, directed_costs, 4, analysis, &second) ==
          CRPX_ERROR_UNSUPPORTED);
  assert (second == 77);
  const double root_weights[] = {.1, .2, .3, .4};
  const double symmetric_generator[] = {-3, 1, 1, 1, 1, -3, 1, 1, 1, 1, -3, 1, 1, 1, 1, -3};
  crpx_substitution_model *directed;
  crpx_character_data *data4;
  OK (crpx_substitution_model_new_from_four_state_rates (symmetric_generator, root_weights, &directed));
  assert (!crpx_substitution_model_is_reversible (directed));
  OK (crpx_character_data_new_from_states (names, 3, 1, 4, observations, NULL, false, &data4));
  assert (crpx_likelihood_evaluate (tree, data4, directed, NULL, workspace, &second) == CRPX_ERROR_UNSUPPORTED);
  assert (second == 77);
  OK (crpx_tree_set_rooted (tree, true));
  OK (crpx_likelihood_evaluate (tree, data4, directed, NULL, workspace, &second));
  OK (crpx_character_analysis_score_parsimony (tree, data, directed_costs, 4, analysis, &second));
  crpx_character_analysis_free (analysis);
  crpx_substitution_model_free (directed);
  crpx_character_data_free (data4);
  OK (crpx_triplet_index_new (tree, tips, 3, &triples));
  OK (crpx_tree_rf_distance (tree, tree, true, &rf));
  crpx_triplet_index_free (triples);
  crpx_tree_free (copy);
  crpx_tree_free (tree);
  crpx_ancestry_index_free (ancestry);
  crpx_substitution_model_free (model);
  crpx_likelihood_workspace_free (workspace);
  crpx_character_data_free (data);
  return 0;
}
