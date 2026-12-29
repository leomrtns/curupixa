/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "tree_summary.h"
#include "topology_distance.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static crpx_tree_space *
space_from_text (const char *text, bool rooted)
{
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, text, NULL));
  OK (crpx_tree_space_set_rooted (space, rooted));
  return space;
}

static void
check_consensus (void)
{
  crpx_tree_space *space = space_from_text ("((A,B),(C,D));((A,B),(C,D));((A,C),(B,D));", false);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  assert (!crpx_tree_summary_is_rooted (model));
  assert (crpx_tree_summary_taxa (model) == 4 && crpx_tree_summary_feature_count (model) == 2);
  crpx_tree *tree;
  double score;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, &tree, &score));
  assert (fabs (score - 2.0 / 3) < 1e-12 && !crpx_tree_is_rooted (tree));
  size_t rf;
  OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (space, 0), false, &rf));
  assert (!rf);
  crpx_tree_free (tree);
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_MCC, &tree, &score));
  assert (fabs (score - log (2.0 / 3)) < 1e-12);
  crpx_tree_free (tree);
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_QUARTET, &tree, &score));
  assert (fabs (score - 2.0 / 3) < 1e-12);
  crpx_tree_free (tree);
  crpx_tree_summary_diagnostics diagnostics;
  OK (crpx_tree_summary_diagnose (model, .9, &diagnostics));
  assert (diagnostics.unique_topologies == 2 && diagnostics.credible_entries == 2);
  assert (fabs (diagnostics.leading_frequency - 2.0 / 3) < 1e-12);
  assert (diagnostics.effective_topologies > 1 && diagnostics.effective_topologies < 2);
  crpx_tree_summary_free (model);
  double weights[] = {0, 0, 2};
  OK (crpx_tree_summary_new (space, weights, &model));
  size_t entry;
  double log_frequency;
  OK (crpx_tree_summary_find_entry_by_quantile (model, 0, &entry, &log_frequency));
  assert (entry == 2 && !log_frequency);
  assert (crpx_tree_summary_find_entry_by_quantile (model, 1, &entry, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, &tree, &score));
  OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (space, 2), false, &rf));
  assert (!rf && score == 1);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
}

static void
check_unseen_and_orientation (void)
{
  /* The two independent uncertain three-tip components can recombine into four complete topologies. */
  crpx_tree_space *space = space_from_text ("(((A,B),C),((D,E),F));(((A,B),C),((D,F),E));(((A,C),B),((D,E),F));", true);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree *tree;
  double score;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, &score));
  assert (crpx_tree_is_rooted (tree));
  assert (fabs (score - 2 * log (2.0 / 3)) < 1e-12);
  size_t rf;
  OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (space, 0), true, &rf));
  assert (!rf);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  OK (crpx_tree_space_set_rooted (space, false));
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree *before;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &before, &score));
  assert (!crpx_tree_is_rooted (before));
  crpx_tree_summary_free (model);
  /* Equivalent unrooted storage roots and child orders must not change the reconstructed split set. */
  crpx_tree_space *rerooted =
      space_from_text ("(A,(B,(C,((D,E),F))));(B,(A,(C,((D,F),E))));(C,(A,(B,((D,E),F))));", false);
  OK (crpx_tree_summary_new (rerooted, NULL, &model));
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, NULL));
  OK (crpx_tree_rf_distance (tree, before, false, &rf));
  assert (!rf);
  crpx_tree_free (tree);
  crpx_tree_free (before);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
  crpx_tree_space_free (rerooted);
}

static void
check_genuinely_unsampled (void)
{
  const char *text = "((((A,C),B),((D,E),F)),((G,H),I));"
                     "((((A,B),C),((D,F),E)),((G,H),I));"
                     "((((A,B),C),((D,E),F)),((G,I),H));";
  for (unsigned rooted = 0; rooted < 2; rooted++) {
    crpx_tree_space *space = space_from_text (text, rooted != 0);
    crpx_tree_summary *model;
    OK (crpx_tree_summary_new (space, NULL, &model));
    crpx_tree *tree;
    double score;
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, &score));
    assert (fabs (score - 3 * log (2.0 / 3)) < 1e-12);
    for (size_t i = 0; i < 3; i++) {
      size_t distance;
      OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (space, i), rooted != 0, &distance));
      assert (distance > 0);
    }
    crpx_tree *ccp;
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_CCP_MAP, &ccp, &score));
    size_t difference;
    OK (crpx_tree_rf_distance (tree, ccp, rooted, &difference));
    assert (!difference && fabs (score - 3 * log (2.0 / 3)) < 1e-12);
    crpx_tree_free (ccp);
    crpx_tree_free (tree);
    double observed;
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_QUARTET_OBSERVED, &tree, &observed));
    crpx_tree_free (tree);
    bool local_optimum = true;
    OK (crpx_tree_summary_optimise_quartets_nni (model, 1, &local_optimum, &tree, &score));
    assert (!local_optimum && score > observed);
    crpx_tree_free (tree);
    OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_QUARTET, &tree, &score));
    assert (score > observed);
    assert (!crpx_tree_is_rooted (tree));
    for (size_t i = 0; i < 3; i++) {
      size_t distance;
      OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (space, i), false, &distance));
      assert (distance > 0);
    }
    crpx_tree_free (tree);
    crpx_tree_summary_free (model);
    crpx_tree_space_free (space);
  }
}

static void
check_ties_and_interfaces (void)
{
  crpx_tree_space *space = space_from_text ("((A,B),(C,D));((A,C),(B,D));", false);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree *tree;
  double score;
  OK (crpx_tree_summary_build_tree_from_features (model, NULL, 0, &tree));
  assert (crpx_tree_node_count (tree) == 5);
  crpx_tree_free (tree);
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, &tree, &score));
  assert (score == .5);
  crpx_tree *extended = tree;
  size_t conflicting[] = {0, 1};
  assert (crpx_tree_summary_build_tree_from_features (model, conflicting, 2, &tree) == CRPX_ERROR_TOPOLOGY && !tree);
  assert (crpx_tree_summary_build_tree_from_features (model, conflicting, SIZE_MAX, &tree) == CRPX_ERROR_OVERFLOW &&
          !tree);
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_MAP, &tree, &score));
  assert (score == .5);
  crpx_tree_free (tree);
  bool local = false;
  OK (crpx_tree_summary_optimise_quartets_nni (model, 1, &local, &tree, &score));
  assert (local && score == .5);
  crpx_tree_free (tree);
  crpx_tree_space *reverse = space_from_text ("((D,B),(C,A));((D,C),(B,A));", false);
  crpx_tree_summary *other;
  OK (crpx_tree_summary_new (reverse, NULL, &other));
  OK (crpx_tree_summary_build_tree (other, CRPX_SUMMARY_EXTENDED, &tree, NULL));
  size_t rf;
  OK (crpx_tree_rf_distance (tree, extended, false, &rf));
  assert (!rf);
  crpx_tree_free (tree);
  crpx_tree_free (extended);
  crpx_tree_summary_free (other);
  crpx_tree_space_free (reverse);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
}

static void
check_packed_words_and_edge_roots (void)
{
  crpx_tree *large;
  OK (crpx_tree_new (&large));
  OK (crpx_tree_unroot (large));
  crpx_node_id parent;
  OK (crpx_tree_add_node (large, CRPX_NODE_NONE, &parent));
  for (size_t i = 0; i < 70; i++) {
    crpx_node_id tip;
    char label[16];
    snprintf (label, sizeof (label), "T%03zu", i);
    OK (crpx_tree_add_node (large, parent, &tip));
    OK (crpx_tree_set_label (large, tip, label));
    if (i < 68) { crpx_node_id next; OK (crpx_tree_add_node (large, parent, &next)); parent = next; }
  }
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add (space, large, 1));
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  assert (crpx_tree_summary_feature_count (model) == 67);
  size_t words;
  const uint64_t *bits = crpx_tree_summary_feature_words (model, 0, &words);
  assert (words == 2 && !(bits[1] >> 6));
  crpx_tree *tree;
  double score;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, &score));
  size_t distance;
  OK (crpx_tree_rf_distance (tree, large, false, &distance));
  assert (!distance && score == 0);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
  crpx_tree_free (large);
  space = space_from_text ("(((A,B),C),((D,E),F));(((A,C),B),((D,F),E));", false);
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree *baseline;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &baseline, &score));
  double baseline_score = score;
  crpx_tree_summary_free (model);
  crpx_tree_space *alternatives;
  OK (crpx_tree_space_new (&alternatives));
  for (size_t i = 0; i < crpx_tree_space_size (space); i++) {
    const crpx_tree *source = crpx_tree_space_get (space, i);
    for (size_t node = 0; node < crpx_tree_node_count (source); node++) if (node != crpx_tree_root (source)) {
      OK (crpx_tree_clone (source, &tree));
      crpx_node_id root;
      OK (crpx_tree_reroot_edge (tree, (crpx_node_id)node, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
      OK (crpx_tree_set_rooted (tree, false));
      OK (crpx_tree_space_add (alternatives, tree, 1));
      crpx_tree_free (tree);
    }
  }
  OK (crpx_tree_summary_new (alternatives, NULL, &model));
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, &score));
  OK (crpx_tree_rf_distance (tree, baseline, false, &distance));
  assert (!distance && fabs (score - baseline_score) < 1e-12);
  crpx_tree_free (tree);
  crpx_tree_free (baseline);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
  crpx_tree_space_free (alternatives);
}

static void
check_tiny_weights (void)
{
  crpx_tree_space *space = space_from_text ("((A,B),(C,D));((A,C),(B,D));", false);
  double likelihoods[] = {1e300, 1e-300};
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, likelihoods, &model));
  bool tiny = false;
  for (size_t i = 0; i < crpx_tree_summary_feature_count (model); i++) {
    double log_support = crpx_tree_summary_feature_log_support (model, i);
    assert (isfinite (log_support));
    tiny |= log_support < -1000;
  }
  assert (tiny);
  crpx_tree_summary_diagnostics diagnostics;
  OK (crpx_tree_summary_diagnose (model, .95, &diagnostics));
  assert (isfinite (diagnostics.entropy) && isfinite (diagnostics.effective_topologies));
  OK (crpx_tree_summary_diagnose (model, 1, &diagnostics));
  assert (diagnostics.credible_entries == 2 && diagnostics.coverage == 1);
  crpx_tree_summary_free (model);
  likelihoods[0] = likelihoods[1] = 0;
  assert (crpx_tree_summary_new (space, likelihoods, &model) == CRPX_ERROR_INVALID_ARGUMENT && !model);
  crpx_tree_space_free (space);
}

static void
check_cached_topology_counts (void)
{
  crpx_tree_space *templates = space_from_text ("((A,B),(C,D));((A,C),(B,D));", false);
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  uint64_t counts[2] = {0, 0};
  for (size_t i = 0; i < 3000; i++) {
    uint64_t weight = i % 7 + 1;
    size_t topology = i % 3 == 0;
    counts[topology] += weight;
    OK (crpx_tree_space_add (space, crpx_tree_space_get (templates, topology), weight));
  }
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  double first = (double)counts[0] / (double)(counts[0] + counts[1]);
  crpx_tree_summary_diagnostics diagnostics;
  OK (crpx_tree_summary_diagnose (model, .5, &diagnostics));
  assert (diagnostics.entries == 3000 && diagnostics.unique_topologies == 2 && diagnostics.credible_entries == 1);
  assert (fabs (diagnostics.leading_frequency - first) < 1e-12);
  assert (fabs (diagnostics.entropy + first * log (first) + (1 - first) * log (1 - first)) < 1e-12);
  OK (crpx_tree_summary_diagnose (model, .95, &diagnostics));
  assert (diagnostics.credible_entries == 2 && fabs (diagnostics.coverage - 1) < 1e-12);
  crpx_tree *tree;
  double score;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_MAP, &tree, &score));
  size_t rf;
  OK (crpx_tree_rf_distance (tree, crpx_tree_space_get (templates, 0), false, &rf));
  assert (!rf && fabs (score - first) < 1e-12);
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
  crpx_tree_space_free (templates);
}

static void
check_edge_cases (void)
{
  crpx_tree_space *space = space_from_text ("(A,B,C,D);", false);
  crpx_tree_summary *model;
  OK (crpx_tree_summary_new (space, NULL, &model));
  crpx_tree *tree = NULL;
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_EXTENDED, &tree, NULL));
  assert (crpx_tree_leaf_count (tree) == 4);
  crpx_tree_free (tree);
  assert (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, NULL) == CRPX_ERROR_UNSUPPORTED && !tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
  space = space_from_text ("A;", false);
  OK (crpx_tree_summary_new (space, NULL, &model));
  OK (crpx_tree_summary_build_tree (model, CRPX_SUMMARY_HIPSTR, &tree, NULL));
  assert (crpx_tree_leaf_count (tree) == 1 && !strcmp (crpx_tree_get_label (tree, crpx_tree_root (tree)), "A"));
  crpx_tree_free (tree);
  crpx_tree_summary_free (model);
  crpx_tree_space_free (space);
}
int
main (void)
{
  check_consensus ();
  check_unseen_and_orientation ();
  check_genuinely_unsampled ();
  check_ties_and_interfaces ();
  check_packed_words_and_edge_roots ();
  check_tiny_weights ();
  check_cached_topology_counts ();
  check_edge_cases ();
  return 0;
}
