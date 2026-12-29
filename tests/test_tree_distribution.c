/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#include "tree_distribution.h"
#include "topology_distance.h"
#include "random_stream.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <pthread.h>
#include <stdio.h>
#include <string.h>

#define OK(call) assert ((call) == CRPX_OK)

static double
uniform_draw (void *state)
{
  uint64_t *seed = state;
  *seed = *seed * UINT64_C (6364136223846793005) + UINT64_C (1442695040888963407);
  return (double)(*seed >> 11) * 0x1p-53;
}

static double
bad_draw (void *state)
{
  (void)state;
  return 1;
}

static crpx_tree_space *
make_space (bool rooted)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  const char *text[] = {"(((A,B),C),((D,E),F));", "(((A,C),B),((D,F),E));"};
  for (size_t i = 0; i < 2; i++) {
    crpx_tree *tree;
    OK (crpx_tree_new_from_newick (text[i], &tree, NULL));
    OK (crpx_tree_set_rooted (tree, rooted));
    if (!i) OK (crpx_tree_space_set_rooted (space, rooted));
    OK (crpx_tree_space_add (space, tree, i ? 1 : 3));
    crpx_tree_free (tree);
  }
  return space;
}

static void
check_sampling (bool rooted)
{
  crpx_tree_space *space = make_space (rooted);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  assert (crpx_tree_summary_entries (model) == 2);
  assert (crpx_tree_summary_is_rooted (model) == rooted);
  assert (crpx_tree_summary_has_ccp (model));
  double probability;
  OK (crpx_tree_distribution_entry_probability (model, 0, &probability));
  assert (fabs (probability - .75) < 1e-14);
  uint64_t seed = 91;
  size_t first = 0, unseen = 0;
  for (size_t i = 0; i < 2000; i++) {
    crpx_tree *tree;
    double sampled, evaluated;
    OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_EMPIRICAL, NULL, uniform_draw, &seed, &tree, &sampled));
    assert (crpx_tree_is_rooted (tree) == rooted);
    OK (crpx_tree_distribution_log_probability (model, CRPX_TREE_SAMPLE_EMPIRICAL, tree, &evaluated));
    assert (sampled == evaluated);
    first += fabs (sampled - log (.75)) < 1e-12;
    crpx_tree_free (tree);
  }
  assert (first > 1400 && first < 1600);
  for (size_t i = 0; i < 500; i++) {
    crpx_tree *tree;
    double sampled, evaluated, empirical;
    OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree, &sampled));
    assert (crpx_tree_is_rooted (tree) == rooted);
    OK (crpx_tree_distribution_log_probability (model, CRPX_TREE_SAMPLE_CCP, tree, &evaluated));
    assert (fabs (sampled - evaluated) < 1e-12);
    OK (crpx_tree_distribution_log_probability (model, CRPX_TREE_SAMPLE_EMPIRICAL, tree, &empirical));
    unseen += empirical == -INFINITY;
    crpx_tree_free (tree);
  }
  assert (unseen > 60);
  for (int mode = CRPX_TREE_SAMPLE_SPLITS; mode <= CRPX_TREE_SAMPLE_QUARTETS; mode++) {
    for (size_t i = 0; i < 20; i++) {
      crpx_tree *tree;
      OK (crpx_tree_distribution_sample (model, (crpx_tree_sample_mode)mode, NULL, uniform_draw, &seed, &tree, NULL));
      assert (crpx_tree_leaf_count (tree) == 6 && crpx_tree_is_rooted (tree) == rooted);
      OK (crpx_tree_validate (tree));
      double probability = 17;
      assert (crpx_tree_distribution_log_probability (model, (crpx_tree_sample_mode)mode, tree, &probability) ==
              CRPX_ERROR_UNSUPPORTED);
      assert (probability == 17);
      crpx_tree_free (tree);
    }
  }
  crpx_tree *bad = (crpx_tree *)(uintptr_t)1;
  assert (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, bad_draw, NULL, &bad, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !bad);
  crpx_tree_sampling_options options;
  crpx_tree_sampling_options_init (&options);
  options.max_quartets = 1;
  assert (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_QUARTETS, &options, uniform_draw, &seed, &bad, NULL) ==
              CRPX_ERROR_UNSUPPORTED &&
          !bad);
  crpx_tree_summary_free (model);

  const double logs[] = {10000, 10000 + log (3)};
  OK (crpx_tree_summary_new_from_log_factors (space, logs, &model));
  OK (crpx_tree_distribution_entry_probability (model, 0, &probability));
  assert (fabs (probability - .5) < 1e-12);
  crpx_tree_summary_free (model);
  const double zero[] = {0, 0};
  assert (crpx_tree_summary_new (space, zero, &model) == CRPX_ERROR_INVALID_ARGUMENT && !model);
  crpx_tree_space_free (space);
}

/* Different storage roots of the same unrooted input must fit the same CCP probabilities. */
static void
check_unrooted_orientation (void)
{
  crpx_tree_space *first = make_space (false), *second;
  OK (crpx_tree_space_new (&second));
  for (size_t i = 0; i < 2; i++) {
    crpx_tree *tree;
    OK (crpx_tree_clone (crpx_tree_space_get (first, i), &tree));
    crpx_node_id child = CRPX_NODE_NONE, root;
    for (size_t node = 0; node < crpx_tree_node_count (tree); node++) {
      const char *label = crpx_tree_get_label (tree, (crpx_node_id)node);
      if (label && !strcmp (label, "F")) child = (crpx_node_id)node;
    }
    assert (child != CRPX_NODE_NONE);
    OK (crpx_tree_reroot_edge (tree, child, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
    OK (crpx_tree_set_rooted (tree, false));
    OK (crpx_tree_space_add (second, tree, i ? 1 : 3));
    crpx_tree_free (tree);
  }
  crpx_tree_summary *a, *b;
  OK (crpx_tree_summary_new (first, NULL, &a));
  OK (crpx_tree_summary_new (second, NULL, &b));
  uint64_t seed = 11;
  for (size_t i = 0; i < 50; i++) {
    crpx_tree *tree;
    double pa, pb;
    OK (crpx_tree_distribution_sample (a, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree, &pa));
    OK (crpx_tree_distribution_log_probability (b, CRPX_TREE_SAMPLE_CCP, tree, &pb));
    assert (fabs (pa - pb) < 1e-12);
    crpx_tree_free (tree);
  }
  crpx_tree_summary_free (a);
  crpx_tree_summary_free (b);
  crpx_tree_space_free (first);
  crpx_tree_space_free (second);
}

/* Topology probabilities sum duplicate entries; the fitted model owns its sample snapshot. */
static void
check_duplicates_and_polytomies (void)
{
  crpx_tree_space *space;
  crpx_tree *tree;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_new_from_newick ("[&U] ((A,B),(C,D));", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 2));
  OK (crpx_tree_space_add (space, tree, 7));
  crpx_tree_free (tree);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree_space_free (space);
  uint64_t seed = 7;
  double probability;
  OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_EMPIRICAL, NULL, uniform_draw, &seed, &tree,
                                     &probability));
  assert (fabs (probability) < 1e-14);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);

  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_new_from_newick ("[&U] (A,B,C,D);", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 1));
  crpx_tree_free (tree);
  OK (crpx_tree_summary_new (space, NULL, &model));
  assert (!crpx_tree_summary_has_ccp (model));
  assert (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree, NULL) ==
              CRPX_ERROR_UNSUPPORTED &&
          !tree);
  OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_SPLITS, NULL, uniform_draw, &seed, &tree, NULL));
  assert (crpx_tree_leaf_count (tree) == 4 && !crpx_tree_is_rooted (tree));
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);

  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_new_from_newick ("[&U] A;", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 1));
  crpx_tree_free (tree);
  OK (crpx_tree_summary_new (space, NULL, &model));
  assert (crpx_tree_summary_has_ccp (model));
  OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree, &probability));
  assert (probability == 0 && !crpx_tree_is_rooted (tree) && crpx_tree_leaf_count (tree) == 1);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
}

enum { SAMPLING_WORKERS = 4, PARALLEL_DRAWS = 64 };
struct sampling_worker {
  const crpx_tree_summary *model;
  uint64_t identifier, checksum;
  double log_probability_sum;
};

static double
stream_uniform (void *state)
{ return crpx_rng_stream_double (state); }

/* The fitted graph and sample snapshot are shared; RNG state, candidate trees, probability work and strings belong to the worker. */
static void *
parallel_samples (void *argument)
{
  struct sampling_worker *worker = argument;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 1729, worker->identifier);
  worker->checksum = UINT64_C (14695981039346656037);
  worker->log_probability_sum = 0;
  for (int mode = CRPX_TREE_SAMPLE_EMPIRICAL; mode <= CRPX_TREE_SAMPLE_QUARTETS; mode++) {
    for (size_t draw = 0; draw < PARALLEL_DRAWS; draw++) {
      crpx_tree *tree;
      double sampled = 0, evaluated;
      bool exact = mode <= CRPX_TREE_SAMPLE_CCP;
      OK (crpx_tree_distribution_sample (worker->model, (crpx_tree_sample_mode)mode, NULL, stream_uniform, &stream,
                                         &tree, exact ? &sampled : NULL));
      assert (crpx_tree_is_rooted (tree) == crpx_tree_summary_is_rooted (worker->model));
      if (exact) {
        OK (crpx_tree_distribution_log_probability (worker->model, (crpx_tree_sample_mode)mode, tree, &evaluated));
        assert (isfinite (sampled) && fabs (sampled - evaluated) < 1e-12);
        worker->log_probability_sum += sampled;
      }
      char *newick;
      OK (crpx_tree_to_newick (tree, &newick));
      for (const unsigned char *byte = (const unsigned char *)newick; *byte; byte++)
        worker->checksum = (worker->checksum ^ *byte) * UINT64_C (1099511628211);
      crpx_tree_string_free (newick);
      crpx_tree_free (tree);
    }
  }
  return NULL;
}

static void
check_parallel_sampling (bool rooted)
{
  crpx_tree_space *space = make_space (rooted);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree_space_free (space);
  pthread_t threads[SAMPLING_WORKERS];
  struct sampling_worker serial[SAMPLING_WORKERS], parallel[SAMPLING_WORKERS];
  for (size_t worker = 0; worker < SAMPLING_WORKERS; worker++) {
    serial[worker] = (struct sampling_worker){model, worker, 0, 0};
    parallel[worker] = serial[worker];
    parallel_samples (serial + worker);
  }
  for (size_t worker = 0; worker < SAMPLING_WORKERS; worker++)
    assert (!pthread_create (threads + worker, NULL, parallel_samples, parallel + worker));
  for (size_t worker = 0; worker < SAMPLING_WORKERS; worker++) {
    assert (!pthread_join (threads[worker], NULL));
    assert (parallel[worker].checksum == serial[worker].checksum);
    assert (parallel[worker].log_probability_sum == serial[worker].log_probability_sum);
    if (worker) assert (parallel[worker].checksum != parallel[worker - 1].checksum);
  }
  crpx_tree_summary_free (model);
}

static void
check_bipartitions_only (void)
{
  /* Two opposite encodings of AB|CDE and one conflicting AC|BDE. E remains unresolved. */
  const char *labels[] = {"C", "A", "B", "D", "E"};
  const unsigned rows[] = {6, 25, 3};
  double weights[] = {2, 1, 1};
  crpx_bipartition_t splits[3];
  for (size_t i = 0; i < 3; ++i) {
    OK (crpx_bipartition_new (5, &splits[i]));
    for (size_t t = 0; t < 5; ++t) OK (crpx_bipartition_set (splits[i], t, (rows[i] >> t) & 1));
  }
  crpx_tree_summary *model;
  assert (crpx_tree_summary_new_from_bipartitions (5, labels, splits, weights, 3, 2, &model) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !model);
  OK (crpx_tree_summary_new_from_bipartitions (5, labels, splits, weights, 3, 4, &model));
  for (size_t i = 0; i < 3; ++i) crpx_bipartition_free (splits[i]);
  assert (!crpx_tree_summary_entries (model) && !crpx_tree_summary_has_ccp (model));
  assert (crpx_tree_summary_feature_count (model) == 2);
  assert (crpx_tree_summary_find_label_index (model, "C") == 0);
  double score;
  crpx_tree *tree, *expected;
  OK (crpx_tree_new_from_newick ("[&U]((A,B),C,D,E);", &expected, NULL));
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, &tree, &score));
  size_t rf;
  OK (crpx_tree_rf_distance (tree, expected, false, &rf));
  assert (!rf && score == .75);
  crpx_tree_free (tree);
  uint64_t seed = 31;
  double priorities[2];
  for (size_t i = 0; i < 2; ++i) priorities[i] = -crpx_tree_summary_feature_support (model, i);
  OK (crpx_tree_summary_build_greedy_consensus (model, priorities, &tree, &score));
  assert (score == .25);
  crpx_tree_free (tree);
  priorities[1] = NAN;
  assert (crpx_tree_summary_build_greedy_consensus (model, priorities, &tree, NULL) == CRPX_ERROR_INVALID_ARGUMENT &&
          !tree);
  size_t matches = 0;
  for (size_t i = 0; i < 1000; ++i) {
    OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_SPLITS, NULL, uniform_draw, &seed, &tree, NULL));
    assert (!crpx_tree_is_rooted (tree) && crpx_tree_node_count (tree) == 7);
    OK (crpx_tree_rf_distance (tree, expected, false, &rf));
    matches += rf == 0;
    crpx_tree_free (tree);
  }
  assert (matches > 690 && matches < 810);
  for (int m = CRPX_TREE_SAMPLE_EMPIRICAL; m <= CRPX_TREE_SAMPLE_QUARTETS; ++m)
    if (m != CRPX_TREE_SAMPLE_SPLITS)
      assert (crpx_tree_distribution_sample (model, (crpx_tree_sample_mode)m, NULL, uniform_draw, &seed, &tree, NULL) ==
                  CRPX_ERROR_UNSUPPORTED &&
              !tree);
  for (int m = CRPX_SUMMARY_MCC; m <= CRPX_SUMMARY_CCP_MAP; ++m)
    assert (crpx_tree_summary_build_tree (model, (crpx_tree_summary_method)m, &tree, NULL) == CRPX_ERROR_UNSUPPORTED &&
            !tree);
  crpx_tree_summary_diagnostics stats;
  assert (crpx_tree_summary_diagnose (model, 1, &stats) == CRPX_ERROR_UNSUPPORTED);
  crpx_tree_free (expected);
  crpx_tree_summary_free (model);
}

static void
check_conditional_optimum (void)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "((A,B),(C,D));((A,C),(B,D));", NULL));
  double factors[] = {3, 1};
  for (int rooted = 0; rooted <= 1; ++rooted) {
    OK (crpx_tree_space_set_rooted (space, rooted));
    crpx_tree_summary *model;
    OK (crpx_tree_summary_new (space, factors, &model));
    double score, evaluated;
    crpx_tree *tree;
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_CCP_MAP, &tree, &score));
    OK (crpx_tree_distribution_log_probability (model, CRPX_TREE_SAMPLE_CCP, tree, &evaluated));
    assert (fabs (score - log (.75)) < 1e-12 && fabs (score - evaluated) < 1e-12);
    crpx_tree_free (tree);
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, &score));
    assert (fabs (score - (rooted ? 2 : 1) * log (.75)) < 1e-12);
    crpx_tree_free (tree);
    crpx_tree_summary_free (model);
  }
  crpx_tree_space_free (space);
}

/* Same six marginal clades, different subdivisions of each three-taxon parent. */
static void
check_same_marginals (void)
{
  const char *data[] = {"(((A,B),C),D);(((A,D),B),C);(((A,C),D),B);", "(((A,C),B),D);(((A,B),D),C);(((A,D),C),B);"};
  crpx_tree_summary *models[2];
  for (size_t i = 0; i < 2; ++i) {
    crpx_tree_space *space;
    OK (crpx_tree_space_new (&space));
    OK (crpx_tree_space_add_newick (space, data[i], NULL));
    OK (crpx_tree_summary_new (space, NULL, &models[i]));
    assert (crpx_tree_summary_feature_count (models[i]) == 6);
    crpx_tree_space_free (space);
  }
  for (size_t i = 0; i < 6; ++i) {
    assert (*crpx_tree_summary_feature_words (models[0], i, NULL) ==
            *crpx_tree_summary_feature_words (models[1], i, NULL));
    assert (crpx_tree_summary_feature_support (models[0], i) == 1.0 / 3);
    assert (crpx_tree_summary_feature_support (models[1], i) == 1.0 / 3);
  }
  const crpx_tree *tree = crpx_tree_summary_entry (models[0], 0);
  double log_p;
  OK (crpx_tree_distribution_log_probability (models[0], CRPX_TREE_SAMPLE_CCP, tree, &log_p));
  assert (fabs (log_p + log (3)) < 1e-12);
  OK (crpx_tree_distribution_log_probability (models[1], CRPX_TREE_SAMPLE_CCP, tree, &log_p));
  assert (log_p == -INFINITY);
  crpx_tree_summary_free (models[0]);
  crpx_tree_summary_free (models[1]);
}

int
main (void)
{
  check_bipartitions_only ();
  check_conditional_optimum ();
  check_same_marginals ();
  check_sampling (true);
  check_sampling (false);
  check_unrooted_orientation ();
  check_duplicates_and_polytomies ();
  check_parallel_sampling (true);
  check_parallel_sampling (false);
  return 0;
}
