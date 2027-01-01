/* SPDX-License-Identifier: MIT */
#include "inference.h"
#include "clock.h"
#include <string.h>
#include "global/random_number.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#define OK(call) assert ((call) == CRPX_OK)
static double
uniform (void *state)
{
  return crpx_rng_stream_double (state);
}
static void
check_age_overflow (void)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("((A:1e308,B:1e308):1e308,(C:1e308,D:1e308):1e308);", &tree, NULL));
  crpx_tree_prior prior = {CRPX_TREE_PRIOR_YULE, 1, 0, 1e308, 1};
  double score = 17;
  assert (crpx_tree_prior_log_density (&prior, tree, &score) == CRPX_ERROR_OVERFLOW && score == 17);
  crpx_tree_free (tree);
}

/* The chronological validity decision must survive a change of time units. */
static void
check_ultrametric_scale (void)
{
  for (int exponent = -400; exponent <= 400; exponent += 400) {
    crpx_tree *tree;
    OK (crpx_tree_new_from_newick ("(A:1,B:2);", &tree, NULL));
    for (crpx_node_id v = 1; v < 3; ++v) {
      double length;
      OK (crpx_tree_get_branch_length (tree, v, &length));
      OK (crpx_tree_set_branch_length (tree, v, ldexp (length, exponent)));
    }
    crpx_tree_prior prior = {CRPX_TREE_PRIOR_COALESCENT, 1, 0, 1, ldexp (1, exponent)};
    double score = 17;
    assert (crpx_tree_prior_log_density (&prior, tree, &score) == CRPX_ERROR_INVALID_ARGUMENT && score == 17);
    crpx_tree_free (tree);
  }
}

int
main (void)
{
  check_age_overflow ();
  check_ultrametric_scale ();
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 42, 0);
  for (unsigned kind = 0; kind < 4; kind++)
    for (size_t leaves = 1; leaves < 16; leaves++) {
      crpx_tree_prior prior = {(crpx_tree_prior_kind)kind, 2, 1, 5, 100};
      crpx_tree *tree;
      OK (crpx_tree_prior_sample (&prior, leaves, NULL, uniform, &stream, &tree));
      assert (crpx_tree_leaf_count (tree) == leaves && crpx_tree_is_rooted (tree));
      OK (crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_BINARY));
      double value;
      OK (crpx_tree_prior_log_density (&prior, tree, &value));
      assert (isfinite (value));
      crpx_tree_free (tree);
    }
  crpx_tree *star, *resolved;
  OK (crpx_tree_new_from_newick ("(A:1,B:1,C:1,D:1,E:1);", &star, NULL));
  for (size_t i = 0; i < 100; i++) {
    OK (crpx_tree_resolve_random (star, uniform, &stream, &resolved));
    OK (crpx_tree_validate_policy (resolved, CRPX_TREE_REQUIRE_BINARY));
    assert (crpx_tree_node_count (resolved) == 9);
    crpx_tree_free (resolved);
  }
  crpx_tree_free (star);
  /* n=2: coalescent density is Exp(1/scale), including its sole labelled history. */
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U] (A:2,B:2);", &tree, NULL));
  crpx_tree_prior prior = {CRPX_TREE_PRIOR_COALESCENT, 1, 0, 5, 10};
  double value = 123;
  assert (crpx_tree_prior_log_density (&prior, tree, &value) == CRPX_ERROR_UNSUPPORTED && value == 123);
  OK (crpx_tree_set_rooted (tree, true));
  OK (crpx_tree_prior_log_density (&prior, tree, &value));
  assert (fabs (value + log (10) + .2) < 1e-12);
  prior.kind = CRPX_TREE_PRIOR_UNIFORM;
  OK (crpx_tree_prior_log_density (&prior, tree, &value));
  assert (value == 0);
  crpx_tree_free (tree);
  /* Distribution checks distinguish PDA from the pair-coalescence topology law. */
  for (unsigned kind = 0; kind < 4; kind++) {
    crpx_tree_prior model = {(crpx_tree_prior_kind)kind, 2, kind == 2 ? 3 : 0, 2, 1};
    size_t balanced = 0;
    for (size_t sample = 0; sample < 4000; sample++) {
      OK (crpx_tree_prior_sample (&model, 4, NULL, uniform, &stream, &tree));
      crpx_node_id root = crpx_tree_root (tree), first = crpx_tree_first_child (tree, root);
      crpx_node_id second = crpx_tree_next_sibling (tree, first);
      balanced += crpx_tree_first_child (tree, first) != CRPX_NODE_NONE &&
                  crpx_tree_first_child (tree, second) != CRPX_NODE_NONE;
      crpx_tree_free (tree);
    }
    double expected = kind == 0 ? .2 : 1.0 / 3;
    assert (fabs ((double)balanced / 4000 - expected) < .035);
  }
  /* Numerically integrate n=2 branching-time densities, including critical and subcritical BD. */
  for (unsigned model = 0; model < 4; model++) {
    crpx_tree_prior distribution = {CRPX_TREE_PRIOR_BIRTH_DEATH, 2, (double)model, 2, 1};
    double integral = 0;
    size_t steps = 2000;
    for (size_t i = 0; i < steps; i++) {
      double age = ((double)i + .5) * 2 / steps;
      OK (crpx_tree_new (&tree));
      crpx_node_id root, a, b;
      OK (crpx_tree_add_node (tree, CRPX_NODE_NONE, &root));
      OK (crpx_tree_add_node (tree, root, &a));
      OK (crpx_tree_add_node (tree, root, &b));
      OK (crpx_tree_set_branch_length (tree, a, age));
      OK (crpx_tree_set_branch_length (tree, b, age));
      OK (crpx_tree_set_rooted (tree, true));
      OK (crpx_tree_prior_log_density (&distribution, tree, &value));
      integral += exp (value) * 2 / steps;
      crpx_tree_free (tree);
    }
    assert (fabs (integral - 1) < 1e-5);
  }
  OK (crpx_tree_new_from_newick ("[&U] (A,B,C,D);", &star, NULL));
  crpx_node_id constraint_tips[] = {1, 2, 3, 4};
  OK (crpx_tree_resolution_sample (star, uniform, &stream, &resolved));
  crpx_node_id candidate_tips[4];
  for (size_t node = 0; node < crpx_tree_node_count (resolved); node++) {
    const char *label = crpx_tree_get_label (resolved, (crpx_node_id)node);
    if (label && label[0] >= 'A' && label[0] <= 'D') candidate_tips[label[0] - 'A'] = (crpx_node_id)node;
  }
  OK (crpx_tree_resolution_log_probability (star, constraint_tips, resolved, candidate_tips, 4, &value));
  assert (!crpx_tree_is_rooted (resolved) && fabs (value + log (3)) < 1e-12);
  /* Equivalent unrooted candidates may be stored at a degree-three vertex. */
  crpx_tree *three_way;
  OK (crpx_tree_new_from_newick ("[&U] (A,B,(C,D));", &three_way, NULL));
  crpx_node_id three_tips[] = {1, 2, 4, 5};
  OK (crpx_tree_resolution_log_probability (star, constraint_tips, three_way, three_tips, 4, &value));
  assert (fabs (value + log (3)) < 1e-12);
  crpx_tree_free (three_way);
  OK (crpx_tree_set_rooted (star, true));
  OK (crpx_tree_set_rooted (resolved, true));
  OK (crpx_tree_resolution_log_probability (star, constraint_tips, resolved, candidate_tips, 4, &value));
  assert (fabs (value + log (15)) < 1e-12);
  crpx_tree_free (star);
  crpx_tree_free (resolved);
  /* Parent import accepts arbitrary indices and rejects disconnected cycles. */
  crpx_node_id parents[] = {2, 2, CRPX_NODE_NONE, 0};
  const char *labels[] = {"internal", "B", "root", "A"};
  double lengths[] = {2, 3, .5, 1};
  OK (crpx_tree_new_from_parents (parents, 4, labels, lengths, &tree));
  assert (crpx_tree_is_rooted (tree));
  OK (crpx_tree_validate (tree));
  assert (crpx_tree_leaf_count (tree) == 2);
  assert (crpx_tree_node_count (tree) == 4);
  double stem;
  OK (crpx_tree_get_branch_length (tree, crpx_tree_root (tree), &stem));
  assert (stem == .5);
  crpx_tree_free (tree);
  crpx_node_id cyclic[] = {CRPX_NODE_NONE, 2, 1};
  assert (crpx_tree_new_from_parents (cyclic, 3, NULL, NULL, &tree) == CRPX_ERROR_TOPOLOGY);
  assert (!tree);
  /* Wide constraints exercise linear construction and preserve their tip count. */
  size_t wide = 4001;
  crpx_node_id *wide_parents = calloc (wide, sizeof (*wide_parents));
  assert (wide_parents);
  wide_parents[0] = CRPX_NODE_NONE;
  OK (crpx_tree_new_from_parents (wide_parents, wide, NULL, NULL, &tree));
  OK (crpx_tree_resolution_sample (tree, uniform, &stream, &resolved));
  assert (crpx_tree_leaf_count (resolved) == wide - 1);
  OK (crpx_tree_validate_policy (resolved, CRPX_TREE_REQUIRE_BINARY));
  crpx_tree_free (resolved);
  crpx_tree_free (tree);
  free (wide_parents);
  /* Conditional root splits have known probabilities; waiting times retain their marginal distribution. */
  const char *split_names[] = {"A", "B", "C", "D"};
  bool split_side[] = {true, true, false, false};
  for (unsigned kind = 0; kind < 4; kind++) {
    crpx_tree_prior prior = {(crpx_tree_prior_kind)kind, 2, .5, 3, 1};
    double singleton, balanced, root_mean = 0;
    OK (crpx_tree_prior_split_log_probability (&prior, 4, 1, &singleton));
    OK (crpx_tree_prior_split_log_probability (&prior, 4, 2, &balanced));
    assert (fabs (4 * exp (singleton) + 3 * exp (balanced) - 1) < 1e-12);
    for (size_t rep = 0; rep < 1000; rep++) {
      OK (crpx_tree_prior_sample_given_root_split (&prior, 4, split_names, split_side, uniform, &stream, &tree));
      crpx_node_id r = crpx_tree_root (tree), first = crpx_tree_first_child (tree, r);
      size_t left = 0, left_a = 0;
      for (crpx_node_id v = 0; v < crpx_tree_node_count (tree); v++)
        if (crpx_tree_first_child (tree, v) == CRPX_NODE_NONE) {
          crpx_node_id top = v;
          while (crpx_tree_parent (tree, top) != r) top = crpx_tree_parent (tree, top);
          if (top == first) {
            left++;
            left_a += !strcmp (crpx_tree_get_label (tree, v), "A") || !strcmp (crpx_tree_get_label (tree, v), "B");
          }
        }
      assert (left == 2 && (left_a == 0 || left_a == 2));
      OK (crpx_tree_prior_log_density (&prior, tree, &value));
      assert (isfinite (value - balanced));
      if (kind == CRPX_TREE_PRIOR_COALESCENT) {
        crpx_tree_workspace *work;
        double ages[7];
        OK (crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &work));
        OK (crpx_clock_compute_ages_from_lengths (tree, NULL, 1e-9, work, ages, 7));
        root_mean += ages[r] / 1000;
        crpx_tree_workspace_free (work);
      }
      crpx_tree_free (tree);
    }
    if (kind == CRPX_TREE_PRIOR_COALESCENT) assert (fabs (root_mean - 1.5) < .12);
  }
  return 0;
}
