/* SPDX-License-Identifier: MIT */
#include "tree_distribution.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static void
map_tips (const crpx_tree *tree, const char *const *names, size_t taxa, crpx_node_id *tips)
{
  for (size_t i = 0; i < taxa; i++) {
    tips[i] = CRPX_NODE_NONE;
    for (size_t j = 0; j < crpx_tree_node_count (tree); j++) {
      const char *label = crpx_tree_get_label (tree, (crpx_node_id)j);
      if (label && !strcmp (label, names[i])) tips[i] = (crpx_node_id)j;
    }
    assert (tips[i] != CRPX_NODE_NONE);
  }
}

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

static void
check_distribution (void)
{
  const char *names[] = {"A", "B", "C", "D", "E", "F"};
  const char *newick[] = {"(((A,B),C),((D,E),F));", "(((A,C),B),((D,F),E));", "(((A,B),C),((D,F),E));",
                          "(((A,C),B),((D,E),F));", "(((B,C),A),((D,E),F));"};
  crpx_tree *trees[5];
  crpx_node_id tips[5][6];
  for (size_t i = 0; i < 5; i++) {
    OK (crpx_tree_new_from_newick (newick[i], trees + i, NULL));
    OK (crpx_tree_set_rooted (trees[i], true));
    map_tips (trees[i], names, 6, tips[i]);
  }
  const crpx_tree *sample[] = {trees[0], trees[1]};
  const crpx_node_id *sample_tips[] = {tips[0], tips[1]};
  crpx_tree_summary *model;
  crpx_tree_ccp_workspace *workspace;
  OK (crpx_tree_summary_new_from_mapped_trees (sample, sample_tips, 2, 6, names, NULL, NULL, &model));
  OK (crpx_tree_ccp_workspace_new (&workspace));
  assert (crpx_tree_summary_taxa (model) == 6 && crpx_tree_summary_sample_count (model) == 2);
  double sum = 0;
  for (size_t i = 0; i < 4; i++) {
    double probability;
    OK (crpx_tree_ccp_log_probability_oriented (model, trees[i], tips[i], workspace, &probability));
    assert (fabs (probability - log (0.25)) < 1e-12);
    sum += exp (probability);
  }
  assert (fabs (sum - 1) < 1e-12);
  double probability;
  OK (crpx_tree_ccp_log_probability_oriented (model, trees[4], tips[4], workspace, &probability));
  assert (probability == -INFINITY);
  uint64_t seed = 1729;
  size_t unseen_samples = 0;
  for (size_t i = 0; i < 100; i++) {
    crpx_tree *generated;
    crpx_node_id generated_tips[6];
    double expected;
    OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &generated,
                                       &probability));
    map_tips (generated, names, 6, generated_tips);
    OK (crpx_tree_ccp_log_probability_oriented (model, generated, generated_tips, workspace, &expected));
    assert (fabs (expected - probability) < 1e-12 && fabs (expected - log (0.25)) < 1e-12);
    /* C and B are root children of the left clade for different input trees; checking the two cherry pairs detects the new combinations. */
    bool ab = crpx_tree_parent (generated, generated_tips[0]) == crpx_tree_parent (generated, generated_tips[1]);
    bool de = crpx_tree_parent (generated, generated_tips[3]) == crpx_tree_parent (generated, generated_tips[4]);
    unseen_samples += ab != de;
    crpx_tree_free (generated);
  }
  assert (unseen_samples > 20);
  crpx_tree *generated = (void *)1;
  assert (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, bad_draw, NULL, &generated, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !generated);
  crpx_tree_summary_free (model);
  uint64_t weights[] = {3, 1};
  OK (crpx_tree_summary_new_from_mapped_trees (sample, sample_tips, 2, 6, names, weights, NULL, &model));
  OK (crpx_tree_ccp_log_probability_oriented (model, trees[0], tips[0], workspace, &probability));
  assert (fabs (probability - log (0.75 * 0.75)) < 1e-12);
  crpx_tree_summary_free (model);
  /* Real weights are not rounded to integer counts, and the public split queries expose a normalised model. */
  const double real_weights[] = {.3, .1};
  OK (crpx_tree_summary_new_from_mapped_trees (sample, sample_tips, 2, 6, names, NULL, real_weights, &model));
  assert (!crpx_tree_summary_sample_count (model));
  assert (fabs (crpx_tree_summary_total_weight (model) - .4) < 1e-14);
  OK (crpx_tree_ccp_log_probability_oriented (model, trees[0], tips[0], workspace, &probability));
  assert (fabs (probability - log (.75 * .75)) < 1e-12);
  for (size_t clade = 0; clade < crpx_tree_summary_component_count (model); clade++) {
    crpx_tree_component parent;
    OK (crpx_tree_summary_component (model, clade, &parent));
    assert (parent.words == 1 && parent.weight > 0);
    assert (crpx_tree_summary_find_component (model, parent.mask, parent.words) == clade);
    double total = 0;
    for (size_t d = parent.first_division; d != SIZE_MAX;) {
      crpx_tree_division division;
      OK (crpx_tree_summary_division (model, d, &division));
      assert (division.parent == clade);
      assert (division.left < crpx_tree_summary_component_count (model));
      assert (division.right < crpx_tree_summary_component_count (model));
      total += division.conditional_probability;
      d = division.next;
    }
    assert (parent.taxa == 1 || fabs (total - 1) < 1e-14);
  }
  crpx_tree_summary_free (model);
  OK (crpx_tree_set_rooted (trees[0], false));
  assert (crpx_tree_summary_new_from_mapped_trees (sample, sample_tips, 2, 6, names, NULL, NULL, &model) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !model);
  OK (crpx_tree_set_rooted (trees[0], true));
  crpx_tree *star;
  OK (crpx_tree_new_from_newick ("(A,B,C,D,E,F);", &star, NULL));
  crpx_node_id star_tips[6];
  OK (crpx_tree_set_rooted (star, true));
  map_tips (star, names, 6, star_tips);
  const crpx_tree *bad_sample[] = {star};
  const crpx_node_id *bad_tips[] = {star_tips};
  OK (crpx_tree_summary_new_from_mapped_trees (bad_sample, bad_tips, 1, 6, names, NULL, NULL, &model));
  assert (!crpx_tree_summary_has_ccp (model));
  assert (crpx_tree_ccp_log_probability_oriented (model, star, star_tips, workspace, &probability) ==
          CRPX_ERROR_UNSUPPORTED);
  crpx_tree_summary_free (model);
  crpx_tree_free (star);
  crpx_tree_ccp_workspace_free (workspace);
  for (size_t i = 0; i < 5; i++) crpx_tree_free (trees[i]);
}

static void
check_large_clade (void)
{
  enum { taxa = 65 };
  crpx_tree *tree, *generated;
  crpx_node_id tips[taxa], parent, next;
  char storage[taxa][12];
  const char *names[taxa];
  OK (crpx_tree_new (&tree));
  OK (crpx_tree_add_node (tree, CRPX_NODE_NONE, &parent));
  for (size_t i = 0; i < taxa; i++) {
    snprintf (storage[i], sizeof (storage[i]), "copy%zu", i);
    names[i] = storage[i];
    OK (crpx_tree_add_node (tree, parent, tips + i));
    OK (crpx_tree_set_label (tree, tips[i], names[i]));
    if (i + 2 < taxa) { OK (crpx_tree_add_node (tree, parent, &next)); parent = next; }
  }
  OK (crpx_tree_set_rooted (tree, true));
  const crpx_tree *sample[] = {tree};
  const crpx_node_id *maps[] = {tips};
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new_from_mapped_trees (sample, maps, 1, taxa, names, NULL, NULL, &model));
  uint64_t seed = 3;
  double probability;
  OK (crpx_tree_distribution_sample (model, CRPX_TREE_SAMPLE_CCP, NULL, uniform_draw, &seed, &generated, &probability));
  assert (probability == 0 && crpx_tree_leaf_count (generated) == taxa);
  crpx_tree_free (generated);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
}

int
main (void)
{
  check_distribution ();
  check_large_clade ();
  return 0;
}
