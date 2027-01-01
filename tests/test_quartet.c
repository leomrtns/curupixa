/* SPDX-License-Identifier: MIT */
#include "quartet_distance.h"
#include "tree_comparison.h"
#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

static void
map_tips (const crpx_tree *tree, const char *names, size_t taxa, crpx_node_id *tips)
{
  for (size_t i = 0; i < taxa; i++) {
    tips[i] = CRPX_NODE_NONE;
    for (size_t j = 0; j < crpx_tree_node_count (tree); j++) {
      const char *label = crpx_tree_get_label (tree, (crpx_node_id)j);
      if (label && label[0] == names[i] && !label[1]) tips[i] = (crpx_node_id)j;
    }
    assert (tips[i] != CRPX_NODE_NONE);
  }
}

static crpx_tree *
read_tree (const char *text)
{
  crpx_tree *tree = NULL;
  OK (crpx_tree_new_from_newick (text, &tree, NULL));
  return tree;
}
static void
close_to (double actual, double expected)
{ assert (fabs (actual - expected) <= 1e-10 * fmax (1, fabs (expected))); }

static void
count_length_warnings (void *data, crpx_diagnostic_level level, const char *file, int line,
                       const char *function, const char *message)
{
  (void)file; (void)line; (void)function;
  if (level == CRPX_DIAGNOSTIC_WARNING && strstr (message, "missing branch lengths")) ++*(unsigned *)data;
}
static void
check_quartet_weights (void)
{
  crpx_node_id tips[4];
  const size_t positions[] = {0, 1, 2, 3};
  const char *trees[] = {"((A:2,B:4):1,(C:1,D:3):5);", "(D:3,(B:4,A:2):6,C:1);", "((C:1,A:2):4,B:4,D:3);",
                         "(D:3,A:2,B:4,C:1);",         "(A:0,B:0,(C:0,D:0):1);", "(A:1e20,B:1e20,(C:1e20,D:1e20):1);"};
  crpx_quartet_weight_index *index[6];
  for (size_t i = 0; i < 6; ++i) {
    crpx_tree *tree = read_tree (trees[i]);
    map_tips (tree, "ABCD", 4, tips);
    OK (crpx_quartet_weight_index_new (tree, tips, 4, true, index + i));
    crpx_tree_free (tree);
  }
  const double expected[] = {1, 6, 1.5, 0.375, 16, 6, 2.4, .6, 6.0/7, 12.0/17};
  for (unsigned mode = CRPX_QUARTET_UNIT; mode <= CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT; ++mode) {
    unsigned topology;
    double weight;
    OK (crpx_quartet_get_resolution_weight (index[0], positions, mode, &topology, &weight));
    assert (topology == 1);
    close_to (weight, expected[mode]);
    crpx_quartet_weight_distance s;
    OK (crpx_quartet_compare_resolution_weights (index[0], index[1], mode, &s));
    assert (s.comparisons == 1);
    close_to (s.squared_distance, 0);
    close_to (s.squared_upper_bound, 2 * weight * weight);
  }
  crpx_quartet_weight_distance s;
  OK (crpx_quartet_compare_resolution_weights (index[0], index[2], CRPX_QUARTET_INTERNAL_LENGTH, &s));
  close_to (s.squared_distance, 36 + 16);
  OK (crpx_quartet_compare_resolution_weights (index[0], index[3], CRPX_QUARTET_TOTAL_LENGTH, &s));
  close_to (s.squared_distance, 16 * 16 + 10 * 10);
  unsigned code = 9;
  double weight = -1;
  OK (crpx_quartet_get_resolution_weight (index[4], positions, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT,
                                         &code, &weight));
  assert (code == 1);
  close_to (weight, 1);
  OK (crpx_quartet_compare_resolution_weights (index[4], index[2], CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &s));
  assert (s.comparisons == 1);
  close_to (s.squared_distance, 1 + 1);
  OK (crpx_quartet_get_resolution_weight (index[5], positions, CRPX_QUARTET_INTERNAL_LENGTH, &code, &weight));
  assert (code == 1);
  close_to (weight, 1);
  for (size_t i = 0; i < 6; ++i) crpx_quartet_weight_index_free (index[i]);
  crpx_tree *tree = read_tree ("(A:1,B:2,C:0,D);");
  map_tips (tree, "ABCD", 4, tips);
  unsigned warnings = 0;
  crpx_diagnostic_handler old = crpx_diagnostic_set_handler (count_length_warnings, &warnings);
  OK (crpx_quartet_weight_index_new (tree, tips, 4, true, index));
  assert (warnings == 1);
  crpx_diagnostic_set_handler (old.callback, old.user_data);
  OK (crpx_quartet_get_resolution_weight (index[0], positions, CRPX_QUARTET_TOTAL_LENGTH, &code, &weight));
  assert (code == 0 && weight == 4);
  crpx_quartet_weight_index_free (index[0]);
  OK (crpx_quartet_weight_index_new (tree, tips, 4, false, index));
  OK (crpx_quartet_get_resolution_weight (index[0], positions, CRPX_QUARTET_UNIT, &code, &weight));
  assert (code == 0 && weight == 1);
  assert (crpx_quartet_get_resolution_weight (index[0], positions, CRPX_QUARTET_INTERNAL_LENGTH, &code, &weight) ==
          CRPX_ERROR_NOT_FOUND);
  crpx_quartet_weight_index_free (index[0]);
  crpx_tree_free (tree);
}

/* Hand-computed four-tip paths: unit conversion cannot change a ratio or the observed split. */
static void
check_quartet_length_limits (void)
{
  const char *trees[] = {"(A:0,B:0,(C:0,D:0):0);", "(A,B,(C,D));",
                         "((A,B),(C,D));", "(A:1e-300,B:0,(C:0,D:0):1e-290);",
                         "(A:1e-300,B:0,(C:0,D:0):1e-285);", "(A:1e308,B:1e308,(C:1e308,D:1e308):1e308);", "((A:0,B:0):1e308,(C:0,D:0):1e308);"};
  const double ratios[] = {0, 1, 1, 1e10, 1e15, 1, 1};
  size_t q[] = {0,1,2,3};
  for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i) {
    crpx_node_id tips[4];
    crpx_tree *tree = read_tree (trees[i]);
    map_tips (tree, "ABCD", 4, tips);
    crpx_quartet_weight_index *index;
    OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
    unsigned code;
    double w;
    OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &code, &w));
    assert (code == 1);
    close_to (w, ratios[i]);
    if (i == 5) {
      OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_OVER_TOTAL, &code, &w));
      close_to (w, 0.2);
      assert (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_TOTAL_LENGTH, &code, &w) == CRPX_ERROR_OVERFLOW);
      close_to (w, 0.2);
    }
    crpx_quartet_weight_index_free (index);
    crpx_tree_free (tree);
  }
  /* A distant huge branch must not erase a subnormal central edge on the selected quartet. */
  crpx_tree *tree = read_tree ("(A:0,B:0,((C:0,D:0):1,(E:1e308,F:1e308):1e308):0);");
  crpx_node_id tips[6];
  map_tips (tree, "ABCDEF", 6, tips);
  double tiny = nextafter (0., 1.);
  OK (crpx_tree_set_branch_length (tree, crpx_tree_parent (tree, tips[2]), tiny));
  crpx_quartet_weight_index *index;
  OK (crpx_quartet_weight_index_new (tree, tips, 6, true, &index));
  unsigned code;
  double value;
  OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_LENGTH, &code, &value));
  assert (code == 1 && value == tiny);
  OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &code, &value));
  close_to (value, 1);
  crpx_quartet_weight_index_free (index);
  crpx_tree_free (tree);
  /* The shortest pendant stays zero even when a different pendant requires scaled paths. */
  tree = read_tree ("(A:0,B:0,(C:0,D:1e308):1);");
  map_tips (tree, "ABCD", 4, tips);
  OK (crpx_tree_set_branch_length (tree, crpx_tree_parent (tree, tips[2]), tiny));
  OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
  OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_OVER_SHORTEST_PENDANT, &code, &value));
  assert (value == 1);
  OK (crpx_quartet_get_resolution_weight (index, q, CRPX_QUARTET_INTERNAL_FRACTION_SHORTEST_PENDANT, &code, &value));
  assert (value == 1);
  crpx_quartet_weight_index_free (index);
  crpx_tree_free (tree);
}

/* An independently specified range sweep includes identical pairs and arbitrarily small observations. */
static void
check_pendant_range (void)
{
  const double terminals[] = {0, 0x1p-900, 0x1p-100, .001, .1, 1, 0x1p100, 0x1p900};
  for (size_t i = 0; i < sizeof terminals / sizeof *terminals; ++i) {
    crpx_tree *tree = read_tree ("[&U](A:0,B:0,(C:0,D:0):1);");
    crpx_node_id tips[4];
    map_tips (tree, "ABCD", 4, tips);
    for (size_t j = 0; j < 4; ++j) OK (crpx_tree_set_branch_length (tree, tips[j], terminals[i]));
    crpx_quartet_weight_index *index;
    OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
    size_t positions[] = {0,1,2,3};
    for (int method = CRPX_QUARTET_INTERNAL_FRACTION_LONGEST_PENDANT;
         method <= CRPX_QUARTET_INTERNAL_FRACTION_MEAN_PENDANT; ++method) {
      unsigned resolution;
      double weight;
      OK (crpx_quartet_get_resolution_weight (index, positions, method, &resolution, &weight));
      assert (resolution == 1 && weight >= 0 && weight <= 1);
      close_to (weight, 1 / (1 + terminals[i]));
    }
    crpx_quartet_weight_index_free (index);
    crpx_tree_free (tree);
  }
}

/* An optional normalisation bound must not invalidate a representable distance. */
static void
check_bound_overflow (void)
{
  crpx_tree *tree = read_tree ("[&U](A:1e200,B:1,(C:1,D:1):1e200);");
  crpx_node_id tips[4];
  map_tips (tree, "ABCD", 4, tips);
  crpx_quartet_weight_index *index;
  OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
  crpx_quartet_weight_distance distance;
  OK (crpx_quartet_compare_resolution_weights (index, index, CRPX_QUARTET_INTERNAL_LENGTH, &distance));
  assert (distance.squared_distance == 0 && isinf (distance.squared_upper_bound));
  crpx_quartet_weight_index_free (index);
  crpx_tree_comparison *comparison;
  OK (crpx_tree_comparison_new (tree, tips, 4, false, true, &comparison));
  double score, bound;
  OK (crpx_tree_comparison_split_matching_h_distance (comparison, comparison, 1, CRPX_H_MEAN_TIP_PATH, 0, &score, &bound));
  assert (score == 0 && isinf (bound));
  crpx_tree_comparison_free (comparison);
  crpx_tree_free (tree);
  tree = read_tree ("[&U](A:1e200,B:1,(C:1,(D:2,E:3):2e200):1e200);");
  crpx_node_id five[5];
  map_tips (tree, "ABCDE", 5, five);
  OK (crpx_tree_comparison_new (tree, five, 5, false, true, &comparison));
  for (int method = CRPX_H_SUBTREE_TOTAL_LENGTH; method <= CRPX_H_LONGEST_ADJACENT_BRANCH; ++method) {
    OK (crpx_tree_comparison_split_matching_h_distance (comparison, comparison, 1, method, 1, &score, &bound));
    assert (score == 0 && isinf (bound));
  }
  crpx_tree_comparison_free (comparison);
  crpx_tree_free (tree);
}

/* A predecessor near the subnormal limit must not impose a large relative change of length. */
static void
check_subnormal_units (void)
{
  for (unsigned scale = 1; scale <= 8; scale *= 2) {
    crpx_tree *tree = read_tree ("[&U](A:0,B:0,(C:0,D:0):1,E:1);");
    crpx_node_id all[5], tips[4];
    map_tips (tree, "ABCDE", 5, all);
    for (size_t i = 0; i < 4; ++i) tips[i] = all[i];
    double tiny = nextafter (0., 1.) * scale;
    OK (crpx_tree_set_branch_length (tree, crpx_tree_parent (tree, all[2]), 20*tiny));
    OK (crpx_tree_set_branch_length (tree, all[4], 2*tiny));
    crpx_quartet_weight_index *index;
    OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
    size_t quartet[] = {0,1,2,3};
    unsigned code;
    double weight;
    OK (crpx_quartet_get_resolution_weight (index, quartet, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &code, &weight));
    close_to (weight, 10);
    crpx_quartet_weight_index_free (index);
    crpx_tree_free (tree);
  }
}

/* Subdividing a measured edge or retaining a root prefix cannot change quartet weights. */
static void
check_unary_length_invariance (void)
{
  const char *texts[] = {"[&U](A:0,B:0,(C:0,D:0):1);",
                        "[&U](A:0,B:0,((C:0,D:0):.5):.5);",
                        "[&U]((A:0,B:0,(C:0,D:0):1):.001);"};
  for (size_t i = 0; i < 3; ++i) {
    crpx_tree *tree = read_tree (texts[i]);
    crpx_node_id tips[4];
    map_tips (tree, "ABCD", 4, tips);
    crpx_quartet_weight_index *index;
    OK (crpx_quartet_weight_index_new (tree, tips, 4, true, &index));
    size_t quartet[] = {0,1,2,3};
    unsigned code;
    double weight;
    OK (crpx_quartet_get_resolution_weight (index, quartet, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &code, &weight));
    assert (code == 1);
    close_to (weight, 1);
    crpx_quartet_weight_index_free (index);
    crpx_tree_free (tree);
  }
}

int
main (void)
{
  check_pendant_range ();
  check_subnormal_units ();
  check_unary_length_invariance ();
  check_bound_overflow ();
  crpx_tree *first, *second, *star, *unary;
  crpx_node_id a[5], b[5], c[5], d[5];
  crpx_quartet_counts counts;
  OK (crpx_tree_new_from_newick ("((A:1,B:2),(C:3,D:4));", &first, NULL));
  OK (crpx_tree_new_from_newick ("((A,C),(B,D));", &second, NULL));
  OK (crpx_tree_new_from_newick ("(D,C,B,A);", &star, NULL));
  OK (crpx_tree_new_from_newick ("(((A)),B,(C,D));", &unary, NULL));
  map_tips (first, "ABCD", 4, a);
  map_tips (second, "ABCD", 4, b);
  map_tips (star, "ABCD", 4, c);
  map_tips (unary, "ABCD", 4, d);
  OK (crpx_tree_quartet_distance (first, a, second, b, 4, &counts));
  assert (counts.total == 1 && counts.resolved_conflict == 1 && crpx_quartet_disagreements (&counts) == 1);
  OK (crpx_tree_quartet_distance (first, a, unary, d, 4, &counts));
  assert (counts.total == 1 && counts.resolved_agreement == 1);
  OK (crpx_tree_quartet_distance (first, a, star, c, 4, &counts));
  assert (counts.first_resolved_only == 1 && crpx_quartet_disagreements (&counts) == 1);
  OK (crpx_tree_quartet_distance (star, c, second, b, 4, &counts));
  assert (counts.second_resolved_only == 1);
  OK (crpx_tree_quartet_distance (star, c, star, c, 4, &counts));
  assert (counts.both_unresolved == 1 && crpx_quartet_disagreements (&counts) == 0);
  OK (crpx_tree_quartet_distance (first, a, second, b, 3, &counts));
  assert (!counts.total);
  crpx_quartet_index *index = NULL;
  a[1] = a[0];
  assert (crpx_quartet_index_new (first, a, 4, &index) == CRPX_ERROR_INVALID_ARGUMENT && !index);
  crpx_tree_free (first);
  crpx_tree_free (second);
  crpx_tree_free (star);
  crpx_tree_free (unary);
  OK (crpx_tree_new_from_newick ("(((A,B),C),(D,E));", &first, NULL));
  map_tips (first, "ABCDE", 5, a);
  OK (crpx_quartet_index_new (first, a, 5, &index));
  crpx_tree_free (first);
  OK (crpx_quartet_index_compare (index, index, &counts));
  assert (counts.total == 5 && counts.resolved_agreement == 5);
  crpx_quartet_index_free (index);
  check_quartet_weights ();
  check_quartet_length_limits ();
  puts ("quartet tests passed");
  return 0;
}
