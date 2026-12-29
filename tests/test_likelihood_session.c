/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Verify transactional dirty-node pruning against full Felsenstein pruning
 * (Felsenstein, 1981, J Mol Evol 17:368-376, doi:10.1007/BF01734359). */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "likelihood_session.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)

static crpx_node_id
named (const crpx_tree *tree, const char *name)
{
  for (crpx_node_id n = 0; n < crpx_tree_node_count (tree); ++n)
    if (crpx_tree_get_label (tree, n) && !strcmp (crpx_tree_get_label (tree, n), name)) return n;
  assert (0);
  return CRPX_NODE_NONE;
}

static void
same_score (crpx_tree *tree, crpx_character_data *data, crpx_substitution_model *model,
            const crpx_likelihood_options *options, crpx_likelihood_workspace *workspace, double actual)
{
  double expected;
  OK (crpx_likelihood_evaluate (tree, data, model, options, workspace, &expected));
  if (expected != actual) assert (fabs (expected - actual) < 1e-10 * (1 + fabs (expected)));
}

int
main (void)
{
  const char *names[] = {"a", "b", "c", "d", "e", "f", "g", "h"};
  size_t states[17 * 8];
  for (size_t site = 0; site < 17; ++site)
    for (size_t taxon = 0; taxon < 8; ++taxon) states[8 * site + taxon] = (site * taxon + site + taxon) % 4;
  crpx_character_data *data;
  crpx_tree *tree;
  crpx_substitution_model *model;
  crpx_likelihood_workspace *full;
  crpx_likelihood_session *session, *off;
  crpx_tree_edit *edit;
  double pi[] = {.1, .2, .3, .4}, score, original;
  OK (crpx_character_data_new_from_states (names, 8, 17, 4, states, NULL, true, &data));
  OK (crpx_tree_new_from_newick ("(((a:.1,b:.2):.3,(c:.2,d:.3):.4):.2,((e:.2,f:.1):.2,(g:.4,h:.2):.1):.3);", &tree,
                                 NULL));
  OK (crpx_tree_set_rooted (tree, true));
  OK (crpx_substitution_model_new_hky (pi, 2.7, &model));
  OK (crpx_likelihood_workspace_new (&full));
  crpx_likelihood_session_options settings;
  crpx_likelihood_session_options_init (&settings);
  assert (!settings.enable_incremental);
  OK (crpx_likelihood_session_new (tree, data, NULL, &off));
  settings.enable_incremental = true;
  OK (crpx_likelihood_session_new (tree, data, &settings, &session));
  OK (crpx_tree_edit_new (true, &edit));
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.retain_partials = false;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &original));
  same_score (tree, data, model, &options, full, original);
  assert (!crpx_likelihood_session_has_pending_trial (session));
  OK (crpx_likelihood_session_evaluate (off, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  assert (crpx_likelihood_session_recomputed_nodes (off) == crpx_tree_node_count (tree));
  assert (crpx_likelihood_session_storage_size (session) > crpx_likelihood_session_storage_size (off));
  OK (crpx_likelihood_session_commit (session));
  OK (crpx_likelihood_session_reject (session));
  crpx_node_id a = named (tree, "a"), h = named (tree, "h");
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_branch_length (edit, a, .71));
  OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
  same_score (tree, data, model, &options, full, score);
  assert (crpx_likelihood_session_recomputed_nodes (session) < crpx_tree_node_count (tree));
  OK (crpx_likelihood_session_reject (session));
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  assert (fabs (score - original) < 1e-10);
  assert (!crpx_likelihood_session_recomputed_nodes (session));
  OK (crpx_likelihood_session_commit (session));
  for (size_t repeat = 0; repeat < 12; repeat++) {
    OK (crpx_tree_edit_begin (edit, tree));
    OK (crpx_tree_edit_swap_subtrees (edit, a, h));
    OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
    same_score (tree, data, model, &options, full, score);
    if (repeat % 2) OK (crpx_likelihood_session_reject (session));
    else OK (crpx_likelihood_session_commit (session));
  }
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_spr (edit, a, h, .35));
  OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_reject (session));
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_branch_length (edit, a, .81));
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  options.mean_branch_length = -1;
  score = 123;
  assert (crpx_likelihood_session_evaluate (session, model, &options, edit, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (score == 123);
  assert (crpx_likelihood_session_commit (session) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_likelihood_session_reject (session));
  options.mean_branch_length = .13;
  options.collapse_binary_root = true;
  options.root_edge_value = .27;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (session));
  crpx_substitution_model_free (model);
  double exchanges[] = {.2, 1.7, .4, .9, 2.1, .6};
  OK (crpx_substitution_model_new_gtr (pi, exchanges, &model));
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  crpx_substitution_model_free (model); /* No model pointer retained by the session. */
  OK (crpx_likelihood_session_commit (session));
  OK (crpx_substitution_model_new_gtr (pi, exchanges, &model));
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  assert (!crpx_likelihood_session_recomputed_nodes (session));
  OK (crpx_likelihood_session_reject (session));
  double edges[15];
  for (size_t n = 0; n < 15; ++n) edges[n] = .1;
  options.collapse_binary_root = false;
  options.edge_values = edges;
  options.edge_count = 15;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (session));
  edges[a] = .63;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  assert (crpx_likelihood_session_recomputed_nodes (session) < 15);
  OK (crpx_likelihood_session_reject (session));
  options.edge_values = NULL;
  options.edge_count = 0;
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_reroot (edit, crpx_tree_parent (tree, a)));
  OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_reject (session));
  /* Rewire a multi-operation candidate, including a changed root, by stable IDs. */
  crpx_tree_links links[15];
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_swap_subtrees (edit, a, h));
  OK (crpx_tree_edit_swap_subtrees (edit, named (tree, "b"), named (tree, "g")));
  OK (crpx_tree_edit_reroot (edit, crpx_tree_parent (tree, a)));
  crpx_node_id candidate_root = crpx_tree_root (tree);
  for (crpx_node_id n = 0; n < 15; ++n)
    links[n] = (crpx_tree_links){crpx_tree_parent (tree, n), crpx_tree_first_child (tree, n),
                                 crpx_tree_next_sibling (tree, n)};
  OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_reject (session));
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_rewire (edit, links, 15, candidate_root));
  OK (crpx_likelihood_session_evaluate (session, model, &options, edit, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (session));
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  assert (!crpx_likelihood_session_recomputed_nodes (session));
  OK (crpx_likelihood_session_reject (session));
  /* Impossible-pattern scales remain coherent across acceptance and recovery. */
  options.edge_values = edges;
  options.edge_count = 15;
  options.branch_mode = CRPX_BRANCH_FIXED;
  for (size_t n = 0; n < 15; ++n) edges[n] = 0;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  assert (score == -INFINITY);
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (session));
  for (size_t n = 0; n < 15; ++n) edges[n] = .1;
  OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
  assert (isfinite (score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (session));
  /* Same-count reparenting may turn an observed leaf into an internal node. */
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_reparent (edit, a, h));
  assert (crpx_likelihood_session_evaluate (session, model, &options, edit, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_likelihood_session_reject (session));
  /* Immutable tip mapping cannot silently survive renamed or newly added tips. */
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_label (edit, a, "renamed"));
  assert (crpx_likelihood_session_evaluate (session, model, &options, edit, &score) == CRPX_ERROR_UNSUPPORTED);
  OK (crpx_likelihood_session_reject (session));
  OK (crpx_tree_edit_begin (edit, tree));
  crpx_node_id extra;
  OK (crpx_tree_edit_add_node (edit, crpx_tree_root (tree), &extra));
  assert (crpx_likelihood_session_evaluate (session, model, &options, edit, &score) == CRPX_ERROR_UNSUPPORTED);
  OK (crpx_likelihood_session_reject (session));
  assert (crpx_tree_node_count (tree) == 15);
  /* Nonreversible four-state kernels, fixed lengths and integrated lengths. */
  crpx_substitution_model_free (model);
  double generator[] = {-1.2, .2, .3, .7, .8, -1.1, .1, .2, .2, .4, -.9, .3, .7, .4, .2, -1.3};
  OK (crpx_substitution_model_new_from_four_state_rates (generator, pi, &model));
  options.edge_values = edges;
  options.edge_count = 15;
  for (size_t mode = 0; mode < 2; ++mode) {
    options.branch_mode = mode ? CRPX_BRANCH_SITEWISE_EXPONENTIAL : CRPX_BRANCH_FIXED;
    OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score));
    same_score (tree, data, model, &options, full, score);
    OK (crpx_likelihood_session_commit (session));
  }
  /* Full mode accepts an explicitly disabled edit with no optional undo journal. */
  crpx_tree_edit *no_journal;
  OK (crpx_tree_edit_new (false, &no_journal));
  OK (crpx_tree_edit_begin (no_journal, tree));
  OK (crpx_tree_edit_set_branch_length (no_journal, a, .45));
  assert (crpx_likelihood_session_evaluate (session, model, &options, no_journal, &score) == CRPX_ERROR_UNSUPPORTED);
  OK (crpx_likelihood_session_evaluate (off, model, &options, no_journal, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_reject (off));
  assert (!crpx_tree_edit_is_active (no_journal));
  crpx_tree_edit_free (no_journal);
  OK (crpx_tree_set_branch_length (tree, a, .44));
  assert (crpx_likelihood_session_evaluate (session, model, &options, NULL, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_likelihood_session_evaluate (off, model, &options, NULL, &score));
  same_score (tree, data, model, &options, full, score);
  OK (crpx_likelihood_session_commit (off));
  crpx_likelihood_session_free (session);
  crpx_likelihood_session_free (off);
  crpx_tree_edit_free (edit);
  crpx_likelihood_workspace_free (full);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  puts ("likelihood sessions: dirty-node/full equivalence, commit/reject, models, errors and off mode passed");
  return 0;
}
