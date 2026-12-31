/* SPDX-License-Identifier: MIT */
#include "quartet_distance.h"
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
  const double expected[] = {1, 6, 1.5, 0.375, 16};
  for (unsigned mode = CRPX_QUARTET_UNIT; mode <= CRPX_QUARTET_TOTAL_LENGTH; ++mode) {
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
  assert (crpx_quartet_get_resolution_weight (index[4], positions, CRPX_QUARTET_INTERNAL_OVER_LONGEST_PENDANT, &code,
                                              &weight) == CRPX_ERROR_OUT_OF_RANGE &&
          code == 9 && weight == -1);
  OK (crpx_quartet_get_resolution_weight (index[5], positions, CRPX_QUARTET_INTERNAL_LENGTH, &code, &weight));
  assert (code == 1 && weight == 1);
  for (size_t i = 0; i < 6; ++i) crpx_quartet_weight_index_free (index[i]);
  crpx_tree *tree = read_tree ("(A:1,B:2,C:0,D);");
  map_tips (tree, "ABCD", 4, tips);
  assert (crpx_quartet_weight_index_new (tree, tips, 4, true, index) == CRPX_ERROR_NOT_FOUND && !index[0]);
  OK (crpx_quartet_weight_index_new (tree, tips, 4, false, index));
  OK (crpx_quartet_get_resolution_weight (index[0], positions, CRPX_QUARTET_UNIT, &code, &weight));
  assert (code == 0 && weight == 1);
  assert (crpx_quartet_get_resolution_weight (index[0], positions, CRPX_QUARTET_INTERNAL_LENGTH, &code, &weight) ==
          CRPX_ERROR_NOT_FOUND);
  crpx_quartet_weight_index_free (index[0]);
  crpx_tree_free (tree);
}

int
main (void)
{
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
  puts ("quartet tests passed");
  return 0;
}
