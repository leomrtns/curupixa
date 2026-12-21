/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Independent cross-checks: rearranging sample entries or unrooted storage roots must leave inferred topology probabilities and
   deterministic summaries unchanged. HIPSTR cannot score below the best observed graph member. */
#include "tree_summary.h"
#include "treespace_sampling.h"
#include "topology_randomise.h"
#include "topology_distance.h"
#include "quartet_distance.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static uint64_t
word (void *state)
{
  uint64_t *s = state;
  *s = *s * UINT64_C (6364136223846793005) + 1;
  return *s;
}
static crpx_node_id
named (const crpx_tree *tree, const char *name)
{
  for (crpx_node_id n = 0; n < crpx_tree_node_count (tree); n++)
    if (crpx_tree_label (tree, n) && !strcmp (name, crpx_tree_label (tree, n))) return n;
  assert (0);
  return CRPX_NODE_NONE;
}
static void
check_representations (size_t taxa)
{
  crpx_tree_space *space, *reversed;
  crpx_tree *trees[5];
  uint64_t seed = taxa;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_new (&reversed));
  for (size_t i = 0; i < 5; i++) {
    OK (crpx_tree_random_binary (taxa, NULL, word, &seed, trees + i));
    OK (crpx_tree_unroot (trees[i]));
    OK (crpx_tree_space_add (space, trees[i], i + 1));
  }
  for (size_t i = 5; i-- > 0;) {
    crpx_node_id root;
    OK (crpx_tree_reroot_edge (trees[i], named (trees[i], "3"), .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
    OK (crpx_tree_set_rooted (trees[i], false));
    OK (crpx_tree_space_add (reversed, trees[i], i + 1));
    crpx_tree_free (trees[i]);
  }
  crpx_tree_summary *a, *b;
  OK (crpx_tree_summary_new (space, NULL, &a));
  OK (crpx_tree_summary_new (reversed, NULL, &b));
  for (unsigned method = CRPX_SUMMARY_MAJORITY; method <= CRPX_SUMMARY_MRHIPSTR; method++) {
    crpx_tree *first, *second;
    double x, y;
    OK (crpx_tree_summary_estimate (a, method, &first, &x));
    OK (crpx_tree_summary_estimate (b, method, &second, &y));
    size_t rf;
    OK (crpx_tree_rf_distance (first, second, false, &rf));
    assert (!rf && fabs (x - y) < 1e-11);
    assert (!crpx_tree_is_rooted (first) && crpx_tree_leaf_count (first) == taxa);
    crpx_tree_free (first);
    crpx_tree_free (second);
  }
  crpx_tree *best, *combined;
  double observed, amalgamated;
  OK (crpx_tree_summary_estimate (a, CRPX_SUMMARY_MCC, &best, &observed));
  OK (crpx_tree_summary_estimate (a, CRPX_SUMMARY_HIPSTR, &combined, &amalgamated));
  assert (amalgamated + 1e-11 >= observed);
  crpx_tree_free (best);
  crpx_tree_free (combined);
  crpx_treespace_distribution *da, *db;
  OK (crpx_treespace_distribution_new (space, NULL, false, &da));
  OK (crpx_treespace_distribution_new (reversed, NULL, false, &db));
  for (size_t i = 0; i < 5; i++) {
    const crpx_tree *tree = crpx_tree_space_get (space, i);
    for (unsigned mode = CRPX_TREESPACE_SAMPLE_EMPIRICAL; mode <= CRPX_TREESPACE_SAMPLE_CCP; mode++) {
      double pa, pb;
      OK (crpx_treespace_distribution_log_probability (da, mode, tree, &pa));
      OK (crpx_treespace_distribution_log_probability (db, mode, tree, &pb));
      assert (isfinite (pa) && fabs (pa - pb) < 1e-11);
    }
  }
  crpx_treespace_distribution_free (da);
  crpx_treespace_distribution_free (db);
  crpx_tree_summary_free (a);
  crpx_tree_summary_free (b);
  crpx_tree_space_free (space);
  crpx_tree_space_free (reversed);
}
static void
check_tie_and_overflow (void)
{
  crpx_tree_space *space[2];
  const char *samples[] = {"((A,B),(C,D));((A,C),(B,D));", "((A,C),(B,D));((A,B),(C,D));"};
  crpx_tree *answer[2];
  for (size_t i = 0; i < 2; i++) {
    crpx_tree_summary *model;
    OK (crpx_tree_space_new (space + i));
    OK (crpx_tree_space_add_newick (space[i], samples[i], NULL));
    OK (crpx_tree_summary_new (space[i], NULL, &model));
    OK (crpx_tree_summary_estimate (model, CRPX_SUMMARY_QUARTET_OBSERVED, answer + i, NULL));
    size_t first_feature = 0;
    crpx_tree *bad = (void *)(uintptr_t)1;
    assert (crpx_tree_summary_from_features (model, &first_feature, SIZE_MAX / sizeof (size_t) + 1, &bad) ==
                CRPX_ERROR_OVERFLOW &&
            !bad);
    crpx_tree_summary_free (model);
  }
  size_t rf;
  OK (crpx_tree_rf_distance (answer[0], answer[1], false, &rf));
  assert (!rf);
  for (size_t i = 0; i < 2; i++) { crpx_tree_free (answer[i]); crpx_tree_space_free (space[i]); }
}
/* An NNI search with a quartet objective must also inspect the edge hidden by a degree-two storage root. */
static double
quartet_score (const crpx_tree *tree, crpx_tree *const *samples, size_t count)
{
  crpx_node_id tips[6];
  for (size_t i = 0; i < 6; i++) {
    char name[] = {(char)('0' + i), 0};
    tips[i] = named (tree, name);
  }
  crpx_quartet_index *candidate;
  OK (crpx_quartet_index_new (tree, tips, 6, &candidate));
  double score = 0, total = 0;
  for (size_t i = 0; i < count; i++) {
    for (size_t j = 0; j < 6; j++) {
      char name[] = {(char)('0' + j), 0};
      tips[j] = named (samples[i], name);
    }
    crpx_quartet_index *sample;
    crpx_quartet_counts counts;
    OK (crpx_quartet_index_new (samples[i], tips, 6, &sample));
    OK (crpx_quartet_compare (candidate, sample, &counts));
    score += (i + 1) * counts.resolved_agreement;
    total += i + 1;
    crpx_quartet_index_free (sample);
  }
  crpx_quartet_index_free (candidate);
  return score / total;
}
static void
check_quartet_root_edge (void)
{
  uint64_t seed = 91919;
  for (size_t iteration = 0; iteration < 40; iteration++) {
    crpx_tree_space *space;
    crpx_tree *samples[4];
    OK (crpx_tree_space_new (&space));
    for (size_t i = 0; i < 4; i++) {
      OK (crpx_tree_random_binary (6, NULL, word, &seed, samples + i));
      OK (crpx_tree_set_rooted (samples[i], true));
      OK (crpx_tree_space_add (space, samples[i], i + 1));
    }
    crpx_tree_summary *model;
    OK (crpx_tree_summary_new (space, NULL, &model));
    crpx_tree *answer;
    double score;
    OK (crpx_tree_summary_estimate (model, CRPX_SUMMARY_QUARTET, &answer, &score));
    assert (fabs (score - quartet_score (answer, samples, 4)) < 1e-11);
    crpx_node_id left = crpx_tree_first_child (answer, crpx_tree_root (answer));
    crpx_node_id right = crpx_tree_next_sibling (answer, left);
    crpx_node_id a = crpx_tree_first_child (answer, left);
    crpx_node_id c = right == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_first_child (answer, right);
    if (a != CRPX_NODE_NONE && c != CRPX_NODE_NONE) {
      crpx_node_id d = crpx_tree_next_sibling (answer, c);
      for (size_t alternative = 0; alternative < 2; alternative++) {
        crpx_tree *trial;
        OK (crpx_tree_clone (answer, &trial));
        OK (crpx_tree_swap_subtrees (trial, a, alternative ? d : c));
        assert (quartet_score (trial, samples, 4) <= score + 1e-11);
        crpx_tree_free (trial);
      }
    }
    for (size_t i = 0; i < 4; i++) crpx_tree_free (samples[i]);
    crpx_tree_free (answer);
    crpx_tree_summary_free (model);
    crpx_tree_space_free (space);
  }
}
int
main (void)
{
  check_representations (6);
  check_representations (65);
  check_tie_and_overflow ();
  check_quartet_root_edge ();
  return 0;
}
