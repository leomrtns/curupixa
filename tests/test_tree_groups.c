/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <float.h>
#include <math.h>
#define OK(x) assert ((x) == CRPX_OK)

/* Compare all tip-to-group sums and widths against an explicit pair matrix. */
static void
compare_matrix (const crpx_tree *tree, size_t k, const size_t *groups)
{
  size_t n = crpx_tree_leaf_count (tree);
  double sums[64], mean, reference;
  crpx_silhouette items[8], expected[8];
  crpx_distance_matrix_t matrix;
  assert (n <= 8);
  OK (crpx_tree_patristic_matrix (tree, NAN, &matrix, NULL));
  OK (crpx_tree_group_distance_sums (tree, true, groups, n, k, sums));
  OK (crpx_tree_silhouette (tree, true, groups, n, k, items, &mean));
  OK (crpx_partition_silhouette (matrix, groups, k, expected, &reference));
  assert (fabs (mean - reference) < 1e-12);
  for (size_t i = 0; i < n; ++i) {
    assert (items[i].neighbour == expected[i].neighbour);
    assert (fabs (items[i].within - expected[i].within) < 1e-12);
    assert (fabs (items[i].between - expected[i].between) < 1e-12);
    assert (fabs (items[i].width - expected[i].width) < 1e-12);
    double row[8] = {0};
    for (size_t j = 0; j < n; ++j) { double d; OK (crpx_distance_matrix_get (matrix, i, j, &d)); row[groups[j]] += d; }
    for (size_t g = 0; g < k; ++g) assert (fabs (row[g] - sums[i * k + g]) < 1e-12);
  }
  crpx_distance_matrix_free (matrix);
}

/* Independently sum the edges needed by each subset of tips. A rooted edge contributes if it subtends any selected tip. An unrooted edge
   needs both sides. */
static double
subset_length (const crpx_tree *tree, unsigned subset)
{
  unsigned sides[64] = {0}, tip = 1;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (tree); ++i) {
    if (crpx_tree_first_child (tree, i) != CRPX_NODE_NONE) continue;
    if (subset & tip)
      for (crpx_node_id v = i; v != CRPX_NODE_NONE; v = crpx_tree_parent (tree, v)) sides[v] |= tip;
    tip <<= 1;
  }
  double sum = 0;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (tree); ++i) {
    if (i == crpx_tree_root (tree) || !sides[i] || (!crpx_tree_is_rooted (tree) && sides[i] == subset)) continue;
    double length;
    OK (crpx_tree_get_branch_length (tree, i, &length));
    sum += length;
  }
  return sum;
}

static void
check_shares (const crpx_tree *tree)
{
  size_t n = crpx_tree_leaf_count (tree);
  double shares[8], length[256], total = 0;
  const size_t factorial[] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320};
  assert (n <= 8);
  OK (crpx_tree_tip_diversity_shares (tree, true, n, shares));
  for (unsigned s = 0; s < (1u << n); ++s) length[s] = subset_length (tree, s);
  for (size_t i = 0; i < n; ++i) {
    double expected = 0;
    for (unsigned s = 0; s < (1u << n); ++s) {
      if (s & (1u << i)) continue;
      size_t k = 0;
      for (unsigned m = s; m; m &= m - 1) ++k;
      /* k! orders of predecessors, (n-k-1)! orders of successors. */
      expected += (length[s | (1u << i)] - length[s]) * factorial[k] * factorial[n - k - 1];
    }
    assert (fabs (shares[i] - expected / factorial[n]) < 1e-12);
    total += shares[i];
  }
  assert (fabs (total - length[(1u << n) - 1]) < 1e-12);
}

static void
check_storage_root (void)
{
  crpx_tree *a, *b;
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:5):2,(C:3,D:4):7);", &a, NULL));
  OK (crpx_tree_new_from_newick ("[&U](A:1,B:5,(C:3,D:4):9);", &b, NULL));
  const size_t labels[] = {0, 0, 1, 1};
  double x[8], y[8];
  for (int lengths = 0; lengths < 2; ++lengths) {
    OK (crpx_tree_group_distance_sums (a, lengths, labels, 4, 2, x));
    OK (crpx_tree_group_distance_sums (b, lengths, labels, 4, 2, y));
    for (size_t i = 0; i < 8; ++i) assert (x[i] == y[i]);
    assert (x[1] == (lengths ? 27 : 6));
    OK (crpx_tree_tip_diversity_shares (a, lengths, 4, x));
    OK (crpx_tree_tip_diversity_shares (b, lengths, 4, y));
    for (size_t i = 0; i < 4; ++i) assert (fabs (x[i] - y[i]) < 1e-12);
  }
  OK (crpx_tree_set_rooted (a, true));
  OK (crpx_tree_group_distance_sums (a, false, labels, 4, 2, x));
  assert (x[1] == 8);
  crpx_tree_free (a);
  crpx_tree_free (b);
}

int
main (void)
{
  crpx_tree *tree;
  const size_t groups[] = {0, 1, 2, 1, 0, 1, 3};
  OK (crpx_tree_new_from_newick ("[&R]((((A:1,B:2,C:1):2):5,D:4):6,(E:7,F:8,G:9):10):-1;", &tree, NULL));
  compare_matrix (tree, 4, groups);
  check_shares (tree);
  OK (crpx_tree_unroot (tree));
  compare_matrix (tree, 4, groups);
  check_shares (tree);
  crpx_tree_free (tree);
  check_storage_root ();

  double sums[16], mean;
  crpx_silhouette items[4];
  OK (crpx_tree_new_from_newick ("[&U](A:0,B:0,C:0,D:0);", &tree, NULL));
  compare_matrix (tree, 3, groups);
  OK (crpx_tree_silhouette (tree, true, groups, 4, 3, items, &mean));
  assert (mean == 0 && items[0].neighbour == 1 && items[1].neighbour == 0);
  assert (crpx_tree_silhouette (tree, true, groups, 4, 2, items, NULL) == CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_tree_silhouette (tree, true, groups, 4, 4, items, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_silhouette (tree, false, groups, 4, 1, items, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_silhouette (tree, true, groups, 3, 3, items, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_free (tree);

  /* Retain short distances below a branch longer than 2^53. */
  const size_t pairs[] = {0, 0, 1, 1};
  OK (crpx_tree_new_from_newick ("[&R]((A:1,B:1):1e30,C:1,D:1);", &tree, NULL));
  OK (crpx_tree_silhouette (tree, true, pairs, 4, 2, items, NULL));
  for (size_t i = 0; i < 4; ++i) assert (items[i].within == 2);
  crpx_node_id v = crpx_tree_first_child (tree, crpx_tree_root (tree));
  OK (crpx_tree_set_branch_length (tree, v, DBL_MAX));
  assert (crpx_tree_group_distance_sums (tree, true, pairs, 4, 2, sums) == CRPX_ERROR_OVERFLOW);
  OK (crpx_tree_set_branch_length (tree, v, -1));
  assert (crpx_tree_tip_diversity_shares (tree, true, 4, sums) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_tree_clear_branch_length (tree, v));
  OK (crpx_tree_silhouette (tree, true, pairs, 4, 2, items, NULL));
  for (size_t i = 0; i < 4; ++i) assert (fabs (items[i].width - 1.0/3) < 1e-12);
  OK (crpx_tree_silhouette (tree, false, pairs, 4, 2, items, NULL));
  crpx_tree_free (tree);

  OK (crpx_tree_new_from_newick ("[&U]A;", &tree, NULL));
  check_shares (tree);
  OK (crpx_tree_group_distance_sums (tree, true, pairs, 1, 1, sums));
  assert (sums[0] == 0);
  crpx_tree_free (tree);
  return 0;
}
