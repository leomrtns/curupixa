/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#include "treespace_sampling.h"
#include "amalgamation.h"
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
    OK (crpx_tree_from_newick (text[i], &tree, NULL));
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
  crpx_treespace_distribution *model;
  OK (crpx_treespace_distribution_new (space, NULL, false, &model));
  assert (crpx_treespace_distribution_entries (model) == 2);
  assert (crpx_treespace_distribution_is_rooted (model) == rooted);
  assert (crpx_treespace_distribution_has_ccp (model));
  double mass;
  OK (crpx_treespace_distribution_entry_probability (model, 0, &mass));
  assert (fabs (mass - .75) < 1e-14);
  uint64_t seed = 91;
  size_t first = 0, unseen = 0;
  for (size_t i = 0; i < 2000; i++) {
    crpx_tree *tree;
    double sampled, evaluated;
    OK (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_EMPIRICAL, NULL, uniform_draw, &seed, &tree,
                                            &sampled));
    assert (crpx_tree_is_rooted (tree) == rooted);
    OK (crpx_treespace_distribution_log_probability (model, CRPX_TREESPACE_SAMPLE_EMPIRICAL, tree, &evaluated));
    assert (sampled == evaluated);
    first += fabs (sampled - log (.75)) < 1e-12;
    crpx_tree_free (tree);
  }
  assert (first > 1400 && first < 1600);
  for (size_t i = 0; i < 500; i++) {
    crpx_tree *tree;
    double sampled, evaluated, empirical;
    OK (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree,
                                            &sampled));
    assert (crpx_tree_is_rooted (tree) == rooted);
    OK (crpx_treespace_distribution_log_probability (model, CRPX_TREESPACE_SAMPLE_CCP, tree, &evaluated));
    assert (fabs (sampled - evaluated) < 1e-12);
    OK (crpx_treespace_distribution_log_probability (model, CRPX_TREESPACE_SAMPLE_EMPIRICAL, tree, &empirical));
    unseen += empirical == -INFINITY;
    crpx_tree_free (tree);
  }
  assert (unseen > 60);
  for (int mode = CRPX_TREESPACE_SAMPLE_SPLITS; mode <= CRPX_TREESPACE_SAMPLE_QUARTETS; mode++) {
    for (size_t i = 0; i < 20; i++) {
      crpx_tree *tree;
      OK (crpx_treespace_distribution_sample (model, (crpx_treespace_sample_mode)mode, NULL, uniform_draw, &seed, &tree,
                                              NULL));
      assert (crpx_tree_leaf_count (tree) == 6 && crpx_tree_is_rooted (tree) == rooted);
      OK (crpx_tree_validate (tree));
      double probability = 17;
      assert (crpx_treespace_distribution_log_probability (model, (crpx_treespace_sample_mode)mode, tree,
                                                           &probability) == CRPX_ERROR_UNSUPPORTED);
      assert (probability == 17);
      crpx_tree_free (tree);
    }
  }
  crpx_tree *bad = (crpx_tree *)(uintptr_t)1;
  assert (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_CCP, NULL, bad_draw, NULL, &bad, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !bad);
  crpx_treespace_sampling_options options;
  crpx_treespace_sampling_options_init (&options);
  options.max_quartets = 1;
  assert (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_QUARTETS, &options, uniform_draw, &seed,
                                              &bad, NULL) == CRPX_ERROR_UNSUPPORTED &&
          !bad);
  crpx_treespace_distribution_free (model);

  const double logs[] = {10000, 10000 + log (3)};
  OK (crpx_treespace_distribution_new (space, logs, true, &model));
  OK (crpx_treespace_distribution_entry_probability (model, 0, &mass));
  assert (fabs (mass - .5) < 1e-12);
  crpx_treespace_distribution_free (model);
  const double zero[] = {0, 0};
  assert (crpx_treespace_distribution_new (space, zero, false, &model) == CRPX_ERROR_INVALID_ARGUMENT && !model);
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
      const char *label = crpx_tree_label (tree, (crpx_node_id)node);
      if (label && !strcmp (label, "F")) child = (crpx_node_id)node;
    }
    assert (child != CRPX_NODE_NONE);
    OK (crpx_tree_reroot_edge (tree, child, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
    OK (crpx_tree_set_rooted (tree, false));
    OK (crpx_tree_space_add (second, tree, i ? 1 : 3));
    crpx_tree_free (tree);
  }
  crpx_treespace_distribution *a, *b;
  OK (crpx_treespace_distribution_new (first, NULL, false, &a));
  OK (crpx_treespace_distribution_new (second, NULL, false, &b));
  uint64_t seed = 11;
  for (size_t i = 0; i < 50; i++) {
    crpx_tree *tree;
    double pa, pb;
    OK (crpx_treespace_distribution_sample (a, CRPX_TREESPACE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree, &pa));
    OK (crpx_treespace_distribution_log_probability (b, CRPX_TREESPACE_SAMPLE_CCP, tree, &pb));
    assert (fabs (pa - pb) < 1e-12);
    crpx_tree_free (tree);
  }
  crpx_treespace_distribution_free (a);
  crpx_treespace_distribution_free (b);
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
  OK (crpx_tree_from_newick ("[&U] ((A,B),(C,D));", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 2));
  OK (crpx_tree_space_add (space, tree, 7));
  crpx_tree_free (tree);
  crpx_treespace_distribution *model;
  OK (crpx_treespace_distribution_new (space, NULL, false, &model));
  crpx_tree_space_free (space);
  uint64_t seed = 7;
  double probability;
  OK (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_EMPIRICAL, NULL, uniform_draw, &seed, &tree,
                                          &probability));
  assert (fabs (probability) < 1e-14);
  crpx_tree_free (tree);
  crpx_treespace_distribution_free (model);

  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_from_newick ("[&U] (A,B,C,D);", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 1));
  crpx_tree_free (tree);
  OK (crpx_treespace_distribution_new (space, NULL, false, &model));
  assert (!crpx_treespace_distribution_has_ccp (model));
  assert (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree,
                                              NULL) == CRPX_ERROR_UNSUPPORTED &&
          !tree);
  OK (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_SPLITS, NULL, uniform_draw, &seed, &tree, NULL));
  assert (crpx_tree_leaf_count (tree) == 4 && !crpx_tree_is_rooted (tree));
  crpx_tree_free (tree);
  crpx_treespace_distribution_free (model);
  crpx_tree_space_free (space);

  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_from_newick ("[&U] A;", &tree, NULL));
  OK (crpx_tree_space_add (space, tree, 1));
  crpx_tree_free (tree);
  OK (crpx_treespace_distribution_new (space, NULL, false, &model));
  assert (crpx_treespace_distribution_has_ccp (model));
  OK (crpx_treespace_distribution_sample (model, CRPX_TREESPACE_SAMPLE_CCP, NULL, uniform_draw, &seed, &tree,
                                          &probability));
  assert (probability == 0 && !crpx_tree_is_rooted (tree) && crpx_tree_leaf_count (tree) == 1);
  crpx_tree_free (tree);
  crpx_treespace_distribution_free (model);
  crpx_tree_space_free (space);
}

enum { SAMPLING_WORKERS = 4, PARALLEL_DRAWS = 64 };
struct sampling_worker {
  const crpx_treespace_distribution *model;
  uint64_t identifier, checksum;
  double log_probability_sum;
};

static double
stream_uniform (void *state)
{
  return crpx_rng_stream_double (state);
}

/* The fitted graph and sample snapshot are shared; RNG state, candidate trees, probability work and strings belong to the worker. */
static void *
parallel_samples (void *argument)
{
  struct sampling_worker *worker = argument;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 1729, worker->identifier);
  worker->checksum = UINT64_C (14695981039346656037);
  worker->log_probability_sum = 0;
  for (int mode = CRPX_TREESPACE_SAMPLE_EMPIRICAL; mode <= CRPX_TREESPACE_SAMPLE_QUARTETS; mode++) {
    for (size_t draw = 0; draw < PARALLEL_DRAWS; draw++) {
      crpx_tree *tree;
      double sampled = 0, evaluated;
      bool exact = mode <= CRPX_TREESPACE_SAMPLE_CCP;
      OK (crpx_treespace_distribution_sample (worker->model, (crpx_treespace_sample_mode)mode, NULL, stream_uniform,
                                              &stream, &tree, exact ? &sampled : NULL));
      assert (crpx_tree_is_rooted (tree) == crpx_treespace_distribution_is_rooted (worker->model));
      if (exact) {
        OK (crpx_treespace_distribution_log_probability (worker->model, (crpx_treespace_sample_mode)mode, tree,
                                                         &evaluated));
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
  crpx_treespace_distribution *model;
  OK (crpx_treespace_distribution_new (space, NULL, false, &model));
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
  crpx_treespace_distribution_free (model);
}

int
main (void)
{
  check_sampling (true);
  check_sampling (false);
  check_unrooted_orientation ();
  check_duplicates_and_polytomies ();
  check_parallel_sampling (true);
  check_parallel_sampling (false);
  return 0;
}
