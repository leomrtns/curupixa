/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "tree_representatives.h"
#include "topology_distance.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <pthread.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static crpx_tree_space *
collection (bool rooted)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_set_rooted (space, rooted));
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, rooted));
  OK (crpx_tree_space_add (space, tree, 8));
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("((A,C),(B,D));", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, rooted));
  OK (crpx_tree_space_add (space, tree, 2));
  crpx_tree_free (tree);
  return space;
}

static void
check_medoids (void)
{
  crpx_tree_space *space = collection (false);
  crpx_tree_representatives *r;
  OK (crpx_tree_space_find_medoids (space, 0, NULL, NULL, &r));
  assert (r->count == 2 && r->scores[0] == .8 && r->scores[1] == .2 && r->objective == 0);
  assert (r->assignments[0] == 0 && r->assignments[1] == 1);
  assert (!crpx_tree_is_rooted (r->trees[0]));
  crpx_tree_representatives_free (r);
  OK (crpx_tree_space_find_medoids (space, 1, NULL, NULL, &r));
  assert (r->count == 1 && r->source_indices[0] == 0 && r->exact);
  assert (fabs (r->objective - .4) < 1e-14);
  crpx_tree_representatives_free (r);
  double likelihoods[] = {1, 10};
  OK (crpx_tree_space_find_medoids (space, 1, likelihoods, NULL, &r));
  assert (r->source_indices[0] == 1);
  crpx_tree_representatives_free (r);
  likelihoods[0] = likelihoods[1] = 1e308;
  OK (crpx_tree_space_find_medoids (space, 1, likelihoods, NULL, &r));
  assert (r->source_indices[0] == 0);
  crpx_tree_representatives_free (r);
  double tiny[] = {1, 1e-16};
  OK (crpx_tree_space_select_credible_set (space, 1, tiny, NULL, &r));
  assert (r->count == 2);
  crpx_tree_representatives_free (r);
  likelihoods[0] = likelihoods[1] = 0;
  assert (crpx_tree_space_find_medoids (space, 1, likelihoods, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  crpx_representative_options options = {.max_evaluations = 1};
  OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
  assert (!r->exact && r->count == 1);
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
}

static crpx_status
custom_distance (const crpx_tree *a, const crpx_tree *b, void *state, double *out)
{
  assert (a && b);
  *out = *(double *)state;
  return CRPX_OK;
}

static void
count_rf_warnings (void *state, crpx_diagnostic_level level, const char *file, int line, const char *function,
                   const char *message)
{
  (void)file;
  (void)line;
  (void)function;
  if (level == CRPX_DIAGNOSTIC_WARNING && strstr (message, "RF")) ++*(unsigned *)state;
}

static void
check_medoid_distances (void)
{
  crpx_tree_space *space = collection (false);
  crpx_tree_representatives *r;
  unsigned warnings = 0;
  crpx_diagnostic_handler old = crpx_diagnostic_set_handler (count_rf_warnings, &warnings);
  OK (crpx_tree_space_find_medoids (space, 1, NULL, NULL, &r));
  assert (warnings == 1);
  crpx_tree_representatives_free (r);
  crpx_representative_options options = {.medoid_distance = CRPX_MEDOID_RF};
  OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
  crpx_tree_representatives_free (r);
  options.medoid_distance = CRPX_MEDOID_TRIPLET;
  assert (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r) == CRPX_ERROR_UNSUPPORTED && !r);
  options.medoid_distance = CRPX_MEDOID_PATRISTIC;
  OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
  double unit_objective = r->objective;
  crpx_tree_representatives_free (r);
  options.medoid_distance = CRPX_MEDOID_PATH_EDGES;
  OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
  assert (r->objective == unit_objective);
  crpx_tree_representatives_free (r);
  assert (warnings == 1);
  crpx_diagnostic_set_handler (old.callback, old.user_data);
  double value = 7;
  options.medoid_distance = CRPX_MEDOID_CUSTOM;
  options.custom_distance = custom_distance;
  options.distance_state = &value;
  OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
  assert (fabs (r->objective - 1.4) < 1e-12);
  crpx_tree_representatives_free (r);
  value = NAN;
  assert (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  crpx_tree_space_free (space);

  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space,
                                  "((A:1,B:1):1,(C:1,D:1):1);((A:4,B:1):1,(C:1,D:1):1);"
                                  "((A:1,C:1):1,(B:1,D:1):1);",
                                  NULL));
  for (int rooted = 0; rooted <= 1; ++rooted) {
    OK (crpx_tree_space_set_rooted (space, rooted));
    for (int method = CRPX_MEDOID_RF; method < CRPX_MEDOID_CUSTOM; ++method) {
      if (!rooted && method == CRPX_MEDOID_TRIPLET) continue;
      options = (crpx_representative_options){.medoid_distance = (crpx_medoid_distance)method};
      bool lengths = method == CRPX_MEDOID_WEIGHTED_RF || method == CRPX_MEDOID_BRANCH_SCORE ||
                     method == CRPX_MEDOID_PATRISTIC || method == CRPX_MEDOID_COPHENETIC_LENGTH;
      OK (crpx_tree_space_find_medoids (space, lengths ? 3 : 2, NULL, &options, &r));
      assert (r->objective == 0 && (r->assignments[0] != r->assignments[1]) == lengths);
      crpx_tree_representatives_free (r);
      OK (crpx_tree_space_find_medoids (space, 1, NULL, &options, &r));
      assert (r->objective > 0 && r->exact);
      crpx_tree_representatives_free (r);
    }
  }
  crpx_tree_space_free (space);
}

static void
check_agreement (void)
{
  crpx_tree_space *space = collection (false);
  crpx_tree_representatives *r;
  OK (crpx_tree_space_find_mast (space, NULL, &r));
  assert (r->exact && r->count == 4 && r->scores[0] == 3);
  for (size_t i = 0; i < r->count; ++i) assert (crpx_tree_leaf_count (r->trees[i]) == 3);
  crpx_tree_representatives_free (r);
  crpx_representative_options limited_results = {.max_results = 1};
  OK (crpx_tree_space_find_mast (space, &limited_results, &r));
  assert (r->count == 1 && r->truncated && r->exact);
  crpx_tree_representatives_free (r);
  OK (crpx_tree_space_find_kast (space, &limited_results, &r));
  assert (r->count == 1 && r->exact && r->scores[0] == 0 && crpx_tree_node_count (r->trees[0]) == 0);
  crpx_tree_representatives_free (r);
  crpx_representative_options budget = {.max_evaluations = 2};
  OK (crpx_tree_space_find_mast (space, &budget, &r));
  assert (!r->exact && r->count == 1);
  crpx_tree_representatives_free (r);
  assert (crpx_tree_space_find_kast (space, &budget, &r) == CRPX_ERROR_CONVERGENCE && !r);
  crpx_tree_space_free (space);
  space = collection (true);
  OK (crpx_tree_space_find_mast (space, NULL, &r));
  assert (r->exact && r->count == 6 && r->scores[0] == 2);
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
}

static void
check_mapminer (void)
{
  crpx_tree_space *space = collection (false);
  crpx_tree_representatives *r;
  OK (crpx_tree_space_find_mapminer_subtrees (space, .95, 2, NULL, NULL, NULL, &r));
  assert (r->exact && r->count == 4 && r->objective == 1);
  for (size_t i = 0; i < r->count; ++i) assert (crpx_tree_leaf_count (r->trees[i]) == 3);
  crpx_tree_representatives_free (r);
  crpx_representative_options heuristic = {.max_exact_subsets = 1, .search_restarts = 4};
  OK (crpx_tree_space_find_mapminer_subtrees (space, .95, 2, NULL, NULL, &heuristic, &r));
  assert (!r->exact && r->converged && r->count >= 1 && r->objective == 1);
  crpx_tree_representatives_free (r);
  bool protected_taxa[] = {true, true, true, false};
  OK (crpx_tree_space_find_mapminer_subtrees (space, .95, 2, protected_taxa, NULL, NULL, &r));
  assert (r->count == 1 && !r->retained[3] && r->objective == 1);
  crpx_tree_representatives_free (r);
  crpx_representative_options budget = {.max_evaluations = 1};
  OK (crpx_tree_space_find_mapminer_subtrees (space, .95, 2, NULL, NULL, &budget, &r));
  assert (!r->exact && r->count == 1 && r->scores[0] == .8);
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
}

static void
check_credible_and_reroot (void)
{
  crpx_tree_space *space = collection (false);
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U] (A,(B,(C,D)));", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 10));
  crpx_tree_free (tree);
  crpx_tree_representatives *r;
  OK (crpx_tree_space_select_credible_set (space, .85, NULL, NULL, &r));
  assert (r->count == 1 && fabs (r->scores[0] - .9) < 1e-14);
  assert (r->source_indices[0] == 0);
  crpx_tree_representatives_free (r);
  OK (crpx_tree_space_select_credible_set (space, .95, NULL, NULL, &r));
  assert (r->count == 2 && fabs (r->coverage - 1) < 1e-14);
  crpx_tree_representatives_free (r);
  crpx_representative_options cap = {.max_results = 1};
  OK (crpx_tree_space_select_credible_set (space, .95, NULL, &cap, &r));
  assert (r->count == 1 && r->truncated && fabs (r->coverage - .9) < 1e-14);
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
}

/* The paper's rooted example has three alternative size-three MASTs but only A in their intersection. */
static void
check_kernel_example (void)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_set_rooted (space, true));
  const char *newicks[] = {"[&U] (A,(B,(C,D)));", "(A,((B,C),D));"};
  for (size_t i = 0; i < 2; ++i) {
    crpx_tree *tree;
    OK (crpx_tree_new_from_newick (newicks[i], &tree, NULL));
    OK (crpx_tree_set_rooted (tree, true));
    OK (crpx_tree_space_add (space, tree, 1));
    crpx_tree_free (tree);
  }
  crpx_tree_representatives *r;
  OK (crpx_tree_space_find_mast (space, NULL, &r));
  assert (r->count == 3 && r->scores[0] == 3 && r->exact);
  crpx_tree_representatives_free (r);
  OK (crpx_tree_space_find_kast (space, NULL, &r));
  assert (r->count == 1 && r->scores[0] == 1 && r->retained[0]);
  assert (!strcmp (crpx_tree_get_label (r->trees[0], crpx_tree_root (r->trees[0])), "A"));
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
}

/* A split crossing a machine-word boundary must retain exactly the same unrooted signature after a storage-root relocation. */
static void
check_large_bitvectors (void)
{
  crpx_tree_space *space;
  crpx_tree *first, *second;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_new (&first));
  OK (crpx_tree_unroot (first));
  crpx_node_id root, left, right, tip;
  OK (crpx_tree_add_node (first, CRPX_NODE_NONE, &root));
  OK (crpx_tree_add_node (first, root, &left));
  OK (crpx_tree_add_node (first, root, &right));
  for (size_t i = 0; i < 70; ++i) {
    char name[16];
    snprintf (name, sizeof (name), "taxon%03zu", i);
    OK (crpx_tree_add_node (first, i < 35 ? left : right, &tip));
    OK (crpx_tree_set_label (first, tip, name));
  }
  OK (crpx_tree_clone (first, &second));
  OK (crpx_tree_reroot (second, left));
  OK (crpx_tree_set_rooted (second, false));
  OK (crpx_tree_space_add (space, first, 1));
  OK (crpx_tree_space_add (space, second, 1));
  crpx_tree_representatives *r;
  OK (crpx_tree_space_find_mast (space, NULL, &r));
  assert (r->count == 1 && r->scores[0] == 70 && r->evaluations == 1);
  crpx_tree_representatives_free (r);
  OK (crpx_tree_space_find_medoids (space, 0, NULL, NULL, &r));
  assert (r->count == 1 && r->objective == 0);
  crpx_tree_representatives_free (r);
  crpx_tree_free (first);
  crpx_tree_free (second);
  crpx_tree_space_free (space);
}

/* Independently compare polynomial common-triple recurrences against exhaustive retained subsets on varied small trees. */
static void
check_pair_dynamic_programme (void)
{
  const char *trees[] = {"((A,B),(C,(D,E)));", "((A,C),(B,(D,E)));", "(A,(B,(C,(D,E))));", "((A,D),(E,(B,C)));",
                         "(((A,E),B),(C,D));"};
  crpx_representative_options polynomial = {.exhaustive_taxa_limit = 1};
  for (size_t batch = 0; batch < 2; ++batch)
    for (size_t rooted = 0; rooted < 2; ++rooted)
      for (size_t first = 0; first < 5; ++first)
        for (size_t second = first; second < 5; ++second) {
          crpx_tree_space *space;
          OK (crpx_tree_space_new (&space));
          OK (crpx_tree_space_set_rooted (space, rooted != 0));
          size_t sources[] = {first, second, (first + second) % 5};
          for (size_t j = 0; j < 2 + batch; ++j) {
            crpx_tree *tree;
            OK (crpx_tree_new_from_newick (trees[sources[j]], &tree, NULL));
            OK (crpx_tree_set_rooted (tree, rooted != 0));
            OK (crpx_tree_space_add (space, tree, 1));
            crpx_tree_free (tree);
          }
          crpx_tree_representatives *enumerated, *dynamic;
          OK (crpx_tree_space_find_mast (space, NULL, &enumerated));
          OK (crpx_tree_space_find_mast (space, &polynomial, &dynamic));
          assert (enumerated->scores[0] == dynamic->scores[0] && dynamic->exact);
          crpx_tree_representatives_free (enumerated);
          crpx_tree_representatives_free (dynamic);
          OK (crpx_tree_space_find_kast (space, NULL, &enumerated));
          OK (crpx_tree_space_find_kast (space, &polynomial, &dynamic));
          assert (enumerated->scores[0] == dynamic->scores[0] && dynamic->exact);
          assert (!memcmp (enumerated->retained, dynamic->retained, enumerated->taxa));
          crpx_tree_representatives_free (enumerated);
          crpx_tree_representatives_free (dynamic);
          crpx_tree_space_free (space);
        }
}

static void *
representative_worker (void *argument)
{
  const crpx_tree_space *space = argument;
  for (size_t i = 0; i < 20; ++i) {
    crpx_tree_representatives *r;
    OK (crpx_tree_space_find_mast (space, NULL, &r));
    assert (r->count == 4 && r->exact);
    crpx_tree_representatives_free (r);
    OK (crpx_tree_space_find_mapminer_subtrees (space, .95, 2, NULL, NULL, NULL, &r));
    assert (r->count == 4 && r->objective == 1);
    crpx_tree_representatives_free (r);
  }
  return NULL;
}

static void
check_threads (void)
{
  crpx_tree_space *space = collection (false);
  pthread_t threads[4];
  for (size_t i = 0; i < 4; ++i) assert (!pthread_create (threads + i, NULL, representative_worker, space));
  for (size_t i = 0; i < 4; ++i) assert (!pthread_join (threads[i], NULL));
  crpx_tree_space_free (space);
}

static void
check_validation (void)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  crpx_tree_representatives *r;
  assert (crpx_tree_space_find_mast (space, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  OK (crpx_tree_space_add_newick (space, "(A,B);(A,C);", NULL));
  assert (crpx_tree_space_find_mast (space, NULL, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  crpx_tree_space_free (space);
}
int
main (void)
{
  check_medoids ();
  check_medoid_distances ();
  check_agreement ();
  check_mapminer ();
  check_credible_and_reroot ();
  check_validation ();
  check_kernel_example ();
  check_large_bitvectors ();
  check_threads ();
  check_pair_dynamic_programme ();
  return 0;
}
