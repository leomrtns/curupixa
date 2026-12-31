/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)

/* Independent definition of PD. An edge is used if the selected set spans it. */
static double
pd (const crpx_tree *tree, const crpx_node_id *tips, size_t n, unsigned mask)
{
  unsigned below[64] = {0};
  for (size_t i = 0; i < n; ++i)
    if ((mask >> i) & 1)
      for (crpx_node_id v = tips[i]; v != CRPX_NODE_NONE; v = crpx_tree_parent (tree, v)) below[v] |= 1u << i;
  double sum = 0;
  for (size_t v = 0; v < crpx_tree_node_count (tree); ++v)
    if (v != crpx_tree_root (tree) && below[v] && (crpx_tree_is_rooted (tree) || below[v] != mask)) {
      double length;
      OK (crpx_tree_get_branch_length (tree, v, &length));
      sum += length;
    }
  return sum;
}

static void
check_diversity (const char *text)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick (text, &tree, NULL));
  crpx_node_id tips[10];
  size_t n = 0;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (tree); ++i)
    if (crpx_tree_first_child (tree, i) == CRPX_NODE_NONE) tips[n++] = i;
  for (int rooted = 0; rooted < 2; ++rooted) {
    OK (crpx_tree_set_rooted (tree, rooted));
    crpx_tree_diversity *index;
    OK (crpx_tree_diversity_new (tree, CRPX_LENGTHS_REQUIRE, &index));
    for (unsigned trial = 0; trial < 25; ++trial) {
      unsigned forced = trial ? (trial * 17) % (1u << n) : 0;
      unsigned excluded = ((trial * 13) % (1u << n)) & ~forced;
      int8_t rule[64] = {0};
      size_t min = 0, max = n;
      for (size_t i = 0; i < n; ++i) {
        rule[tips[i]] = ((forced >> i) & 1) ? 1 : ((excluded >> i) & 1) ? -1 : 0;
        min += rule[tips[i]] > 0;
        max -= rule[tips[i]] < 0;
      }
      if (!max) continue;
      crpx_diversity_step steps[10];
      size_t used;
      OK (crpx_tree_diversity_order (index, trial ? rule : NULL, steps, 10, &used));
      assert (used == max);
      unsigned selected = 0;
      double sum = 0;
      for (size_t k = 1; k <= max; ++k) {
        for (size_t i = 0; i < n; ++i)
          if (tips[i] == steps[k - 1].tip) {
            assert (!(selected & (1u << i)));
            selected |= 1u << i;
          }
        sum += steps[k - 1].gain;
        assert (sum == steps[k - 1].diversity && sum == pd (tree, tips, n, selected));
        if (k < min) continue;
        assert ((selected & forced) == forced && !(selected & excluded));
        unsigned any = 0, all = ~0u;
        double best = -1;
        for (unsigned mask = 1; mask < (1u << n); ++mask) {
          if ((mask & forced) != forced || (mask & excluded)) continue;
          size_t count = 0;
          for (unsigned copy = mask; copy; copy &= copy - 1) ++count;
          if (count != k) continue;
          double value = pd (tree, tips, n, mask);
          if (value > best) {
            best = value;
            any = 0;
            all = ~0u;
          }
          if (value == best) {
            any |= mask;
            all &= mask;
          }
        }
        assert (best == sum);
        crpx_diversity_membership membership[64];
        OK (crpx_tree_diversity_membership (index, rule, k, 0, membership, 64));
        for (size_t i = 0; i < n; ++i)
          assert (membership[tips[i]] == ((all >> i) & 1   ? CRPX_PD_ALWAYS
                                          : (any >> i) & 1 ? CRPX_PD_SOMETIMES
                                                           : CRPX_PD_NEVER));
      }
    }
    crpx_tree_diversity_free (index);
  }
  crpx_tree_free (tree);
}

/* Rebuild both induced splitsets independently for every possible deletion. */
static void
check_rf (const crpx_tree *a, const crpx_tree *b, const crpx_node_id *x, const crpx_node_id *y, size_t n)
{
  crpx_splitset *left, *right;
  OK (crpx_splitset_new_from_tree (a, x, n, &left));
  OK (crpx_splitset_new_from_tree (b, y, n, &right));
  double scores[132];
  size_t rf, expected;
  uint64_t cost, value;
  OK (crpx_splitset_compare (left, right, &expected, &cost));
  OK (crpx_splitset_assignment_scores (left, right, scores, n, &value));
  double sum = 0;
  for (size_t i = 0; i < n; i++) sum += scores[i];
  assert (cost == value && sum == value);
  OK (crpx_splitset_rf_removal_scores (left, right, scores, n, &rf));
  assert (rf == expected);
  crpx_splitset_free (left);
  crpx_splitset_free (right);
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id u[132], v[132];
    for (size_t j = 0; j < n; ++j)
      if (j != i) {
        u[j - (j > i)] = x[j];
        v[j - (j > i)] = y[j];
      }
    OK (crpx_splitset_new_from_tree (a, u, n - 1, &left));
    OK (crpx_splitset_new_from_tree (b, v, n - 1, &right));
    OK (crpx_splitset_compare (left, right, &expected, NULL));
    assert (scores[i] + expected == rf);
    crpx_splitset_free (left);
    crpx_splitset_free (right);
  }
}

static void
test_pairs (void)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 537, 0);
  for (size_t n = 3; n <= 130; n++) {
    if (n > 18 && n % 64 > 2 && n % 64 < 62) continue;
    size_t history[262], ids[132];
    crpx_node_id x[132], y[132];
    for (size_t i = 0; i < n; i++) ids[i] = i;
    for (size_t k = n; k > 1; --k) {
      uint64_t pick;
      OK (crpx_rng_stream_range (&rng, k, &pick));
      history[2 * (n - k)] = ids[pick];
      ids[pick] = ids[k - 1];
      OK (crpx_rng_stream_range (&rng, k - 1, &pick));
      history[2 * (n - k) + 1] = ids[pick];
      ids[pick] = 2 * n - k;
    }
    crpx_tree *a;
    OK (crpx_tree_new_from_binary_history (n, history, 2 * n - 2, NULL, NULL, &a));
    size_t t = 0;
    for (crpx_node_id i = 0; i < crpx_tree_node_count (a); ++i)
      if (crpx_tree_first_child (a, i) == CRPX_NODE_NONE) x[t++] = i;
    memcpy (y, x, n * sizeof (*y));
    y[0] = x[n - 1];
    y[n - 1] = x[0];
    check_rf (a, a, x, y, n);
    for (size_t i = 0; i < n; ++i) y[i] = x[n - 1 - i];
    check_rf (a, a, x, y, n);
    if (n == 7) { y[0] = y[1]; check_rf (a, a, x, y, n); }
    crpx_tree_free (a);
  }
}

static void
test_space (void)
{
  crpx_tree *a, *b;
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):2,(C:3,D:1):4);", &a, NULL));
  OK (crpx_tree_new_from_newick ("[&U]((C:1,A:1):1,(D:2,B:3):2);", &b, NULL));
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add (space, a, 2));
  OK (crpx_tree_space_add (space, b, 1));
  double scores[4], against[4];
  crpx_node_id tips[4];
  for (int method = CRPX_ROGUE_RF; method <= CRPX_ROGUE_PATRISTIC; ++method) {
    OK (crpx_tree_space_rogue_scores (space, a, method, against, tips, 4));
    OK (crpx_tree_space_rogue_scores (space, NULL, method, scores, NULL, 4));
    for (size_t i = 0; i < 4; ++i) {
      assert (scores[i] == 2 * against[i] && (!i || tips[i] > tips[i - 1]));
      if (method == CRPX_ROGUE_RF) assert (scores[i] == 4.0 / 3);
      if (method == CRPX_ROGUE_ASSIGNMENT) assert (scores[i] == 1.0 / 3);
    }
  }
  crpx_tree_representatives *result;
  OK (crpx_tree_space_find_mast (space, NULL, &result));
  bool complete;
  OK (crpx_mast_exclusion_scores (result, scores, 4, &complete));
  assert (complete && result->count == 4);
  for (size_t i = 0; i < 4; ++i) assert (scores[i] == 0.25);
  crpx_tree_representatives_free (result);
  crpx_representative_options opt = {.max_results = 1};
  OK (crpx_tree_space_find_mast (space, &opt, &result));
  OK (crpx_mast_exclusion_scores (result, scores, 4, &complete));
  assert (!complete);
  crpx_tree_representatives_free (result);
  size_t ranks[4];
  OK (crpx_taxon_ranks ((double[]){1, 2, 2, 0}, 4, ranks));
  assert (ranks[0] == 3 && ranks[1] == 1 && ranks[2] == 1 && ranks[3] == 4);
  crpx_tree_space_free (space);
  crpx_tree_free (a);
  crpx_tree_free (b);
}
static void
test_policies (void)
{
  crpx_tree *tree;
  crpx_tree_diversity *p;
  OK (crpx_tree_new_from_newick ("[&U]((A,B),C);", &tree, NULL));
  assert (crpx_tree_diversity_new (tree, CRPX_LENGTHS_REQUIRE, &p) == CRPX_ERROR_NOT_FOUND && !p);
  OK (crpx_tree_diversity_new (tree, CRPX_LENGTHS_UNIT_IF_ABSENT, &p));
  crpx_tree_free (tree);
  size_t used;
  crpx_diversity_step steps[3];
  assert (crpx_tree_diversity_order (p, NULL, steps, 2, &used) == CRPX_ERROR_OUT_OF_RANGE);
  OK (crpx_tree_diversity_order (p, NULL, steps, 3, &used));
  assert (used == 3 && steps[0].diversity == 0 && steps[1].diversity == 2 && steps[2].diversity == 3);
  crpx_diversity_membership flags[5];
  assert (crpx_tree_diversity_membership (p, NULL, 4, 0, flags, 5) == CRPX_ERROR_OUT_OF_RANGE);
  crpx_tree_diversity_free (p);
  OK (crpx_tree_new_from_newick ("(A:1,B,C);", &tree, NULL));
  assert (crpx_tree_diversity_new (tree, CRPX_LENGTHS_UNIT_IF_ABSENT, &p) == CRPX_ERROR_NOT_FOUND);
  crpx_tree_space *space;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add (space, tree, 2));
  double scores[3];
  OK (crpx_tree_space_rogue_scores (space, NULL, CRPX_ROGUE_PATRISTIC, scores, NULL, 3));
  assert (!scores[0] && !scores[1] && !scores[2]);
  OK (crpx_tree_space_rogue_scores (space, NULL, CRPX_ROGUE_PATH_EDGES, scores, NULL, 3));
  assert (!scores[0] && !scores[1] && !scores[2]);
  crpx_tree_free (tree);
  crpx_tree_space_free (space);
}

int
main (void)
{
  check_diversity ("((A:1,B:1):9,((C:1,D:1,E:2):1,F:0):4,G:3):100;");
  check_diversity ("(((A:0):8,B:0):0,(C:0,D:0):0);");
  check_diversity ("(A:2,B:2,C:2,D:2,E:2);");
  check_diversity ("(A:0,B:0);");
  test_pairs ();
  test_space ();
  test_policies ();
  return 0;
}
