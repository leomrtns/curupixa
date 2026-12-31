/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define OK(x) assert ((x) == CRPX_OK)
static crpx_node_id
tip (const crpx_tree *t, const char *label)
{
  for (crpx_node_id v = 0; v < crpx_tree_node_count (t); v++)
    if (crpx_tree_get_label (t, v) && !strcmp (crpx_tree_get_label (t, v), label)) return v;
  assert (0);
  return CRPX_NODE_NONE;
}
static double
distance (const crpx_tree *t, const char *a, const char *b)
{
  double d;
  OK (crpx_tree_patristic_distance (t, tip (t, a), tip (t, b), NAN, &d));
  return d;
}
static void
near (double a, double b)
{ assert (fabs (a - b) < 1e-10 * fmax (1, fabs (b))); }
static int errors;
static void
error (void *state, crpx_status status, const char *file, int line, const char *function)
{
  (void)state;
  (void)file;
  (void)line;
  (void)function;
  if (status != CRPX_OK) errors++;
}
static void
check_missing_and_zero_scales (void)
{
  crpx_tree *tree, *copy;
  crpx_branch_length_range r;
  double original;
  OK (crpx_tree_new_from_newick ("[&U]((A:0,B):0,C,D):999;", &tree, NULL));
  OK (crpx_tree_get_branch_length_range (tree, &r));
  assert (r.present == 2 && r.missing == 3 && r.minimum == 0 && r.maximum == 0);
  OK (crpx_tree_lengths_normalise (tree, &copy, &original));
  assert (original == 3);
  near (distance (copy, "A", "B"), 1.0/3);
  OK (crpx_tree_get_branch_length_range (tree, &r));
  assert (r.missing == 3);
  crpx_tree_free (copy);
  OK (crpx_tree_insert_tip (tree, tip (tree, "B"), .5, 2, 0, "E", &copy));
  near (distance (copy, "B", "E"), 2.5);
  near (distance (copy, "B", "C"), 2);
  crpx_tree_free (copy);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("[&U]((A:0,B:0):0,(C:0,D:0):0);", &tree, NULL));
  OK (crpx_tree_lengths_normalise (tree, &copy, &original));
  assert (original == 0);
  near (distance (copy, "A", "C"), 3.0/5);
  crpx_tree_free (copy);
  OK (crpx_tree_lengths_transform (tree, CRPX_SCALE_BOUNDED, 0, CRPX_LENGTHS_REQUIRE, &copy, &original));
  assert (original == 1 && distance (copy, "A", "C") == 0);
  crpx_tree_free (copy);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("(A:1e308,B:1e308,C:1e308);", &tree, NULL));
  OK (crpx_tree_lengths_normalise (tree, &copy, NULL));
  near (distance (copy, "A", "B"), 2.0/3);
  crpx_tree_free (copy);
  original = 7;
  assert (crpx_tree_lengths_normalise (tree, &copy, &original) == CRPX_ERROR_OVERFLOW && !copy && original == 7);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("[&U](A:1e308,B:1e308);", &tree, NULL));
  OK (crpx_tree_lengths_transform (tree, CRPX_SCALE_BOUNDED, 0, CRPX_LENGTHS_REQUIRE, &copy, NULL));
  near (distance (copy, "A", "B"), 1);
  crpx_tree_free (copy);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("A:9;", &tree, NULL));
  OK (crpx_tree_get_branch_length_range (tree, &r));
  assert (!r.present && !r.missing && isnan (r.minimum) && isnan (r.maximum));
  assert (crpx_tree_lengths_normalise (tree, &copy, NULL) == CRPX_ERROR_TOPOLOGY && !copy);
  crpx_tree_free (tree);
}

static void
evolution (void)
{
  crpx_tree *truth, *t, *u;
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):3,C:4,D:5);", &truth, NULL));
  crpx_distance_matrix_t d;
  OK (crpx_tree_patristic_matrix (truth, NAN, &d, NULL));
  const char *names[] = {"A", "B", "C", "D"};
  const char *forms[] = {"((A,C),(B,D));", "[&U](A,B,(C,D));", "[&U]((A,C),B,D);", "[&U](D,((A,C),B));"};
  for (int i = 0; i < 4; i++) {
    OK (crpx_tree_new_from_newick (forms[i], &t, NULL));
    crpx_node_id tips[4];
    for (int j = 0; j < 4; j++) tips[j] = tip (t, names[j]);
    crpx_bme_result result;
    double score;
    OK (crpx_bme_score (t, tips, d, &score));
    near (score, i == 1 ? 15 : 16.5);
    OK (crpx_bme_optimise_nni (t, tips, d, 10, &u, &result));
    near (result.score, 15);
    assert (result.local_optimum && !crpx_tree_is_rooted (u));
    size_t rf;
    OK (crpx_tree_rf_distance (u, truth, false, &rf));
    assert (!rf);
    crpx_tree_free (u);
    crpx_tree_free (t);
  }
  OK (crpx_distance_matrix_set (d, 0, 2, NAN));
  size_t left;
  double v;
  for (int i = 0; i < 3; i++) {
    crpx_distance_matrix_t completed;
    OK (crpx_distance_matrix_complete (d, i, 2, &completed, &left));
    assert (!left);
    OK (crpx_distance_matrix_get (completed, 0, 2, &v));
    near (v, i == 0 ? 9 : i == 1 ? 8 : 12);
    crpx_distance_matrix_free (completed);
  }
  for (int i = 1; i <= 2; i++) {
    crpx_tree_length_model *m;
    OK (crpx_tree_length_model_new_from_incomplete_distances (d, names, i, &m));
    OK (crpx_tree_length_model_assign (m, truth, &u));
    near (distance (u, "A", "C"), 8);
    crpx_tree_free (u);
    crpx_tree_length_model_free (m);
  }
  crpx_distance_matrix_free (d);
  crpx_tree_free (truth);
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):1,(C:4,D:5):2);", &t, NULL));
  double expected[] = {8, 3, 8.0 / 3, 8.0 / 6, 8.0 / 15, 8};
  for (int i = 0; i <= 5; i++) {
    OK (crpx_tree_lengths_transform (t, i, 0, CRPX_LENGTHS_REQUIRE, &u, &v));
    near (distance (u, "A", "C"), expected[i]);
    crpx_tree_free (u);
  }
  crpx_tree_free (t);
}

/* Independent Pauplin weights for a degree-three storage root. */
static double
direct_bme (const crpx_tree *tree, const crpx_node_id *tips, crpx_distance_matrix_t d)
{
  double score = 0;
  for (size_t i = 1; i < 6; i++)
    for (size_t j = 0; j < i; j++) {
      double length, distance;
      OK (crpx_tree_patristic_distance (tree, tips[i], tips[j], 1, &length));
      OK (crpx_distance_matrix_get (d, i, j, &distance));
      score += ldexp (distance, 1 - (int)length);
    }
  return score;
}
static void
check_bme_moves (void)
{
  const char *names[] = {"A", "B", "C", "D", "E", "F"};
  /* Each adjacent interchange of (A,B,(C,(D,(E,F)))) represented by one
   * neighbour. */
  const char *forms[] = {"(A,B,(C,(D,(E,F))));", "(C,B,(A,(D,(E,F))));", "(A,C,(B,(D,(E,F))));", "(A,B,(D,(C,(E,F))));",
                         "(A,B,((E,F),(D,C)));", "(A,B,(C,(E,(D,F))));", "(A,B,(C,(F,(D,E))));"};
  crpx_tree *trees[7];
  crpx_node_id tips[7][6];
  for (int i = 0; i < 7; i++) {
    OK (crpx_tree_new_from_newick (forms[i], trees + i, NULL));
    OK (crpx_tree_unroot (trees[i]));
    for (int j = 0; j < 6; j++) tips[i][j] = tip (trees[i], names[j]);
  }
  crpx_distance_matrix_t d;
  OK (crpx_distance_matrix_new (6, &d));
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 11, 4);
  for (int r = 0; r < 128; r++) {
    for (size_t i = 1; i < 6; i++)
      for (size_t j = 0; j < i; j++) OK (crpx_distance_matrix_set (d, i, j, crpx_rng_stream_double (&rng)));
    double best = INFINITY;
    for (int i = 0; i < 7; i++) {
      double score;
      OK (crpx_bme_score (trees[i], tips[i], d, &score));
      near (score, direct_bme (trees[i], tips[i], d));
      best = fmin (best, score);
    }
    crpx_bme_result result;
    crpx_tree *chosen;
    OK (crpx_bme_optimise_nni (trees[0], tips[0], d, 1, &chosen, &result));
    near (result.score, best);
    near (direct_bme (chosen, tips[0], d), best);
    crpx_tree_free (chosen);
  }
  for (int i = 0; i < 7; i++) crpx_tree_free (trees[i]);
  crpx_distance_matrix_free (d);
}

static void
diversity (void)
{
  crpx_tree *tree;
  double loss[12];
  OK (crpx_tree_new_from_newick ("[&R](((A:2):1,B:3):4,C:5):900;", &tree, NULL));
  OK (crpx_tree_tip_diversity_loss (tree, CRPX_LENGTHS_REQUIRE, loss, 12));
  near (loss[tip (tree, "A")], 3);
  near (loss[tip (tree, "C")], 5);
  OK (crpx_tree_unroot (tree));
  OK (crpx_tree_tip_diversity_loss (tree, CRPX_LENGTHS_REQUIRE, loss, 12));
  near (loss[tip (tree, "A")], 3);
  near (loss[tip (tree, "C")], 9);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("[&U](A,B);", &tree, NULL));
  assert (crpx_tree_tip_diversity_loss (tree, CRPX_LENGTHS_REQUIRE, loss, 12) == CRPX_ERROR_NOT_FOUND);
  OK (crpx_tree_tip_diversity_loss (tree, CRPX_LENGTHS_UNIT_IF_ABSENT, loss, 12));
  near (loss[tip (tree, "A")], 1);
  near (loss[tip (tree, "B")], 1);
  crpx_tree_free (tree);
}

int
main (void)
{
  diversity ();
  check_bme_moves ();
  check_missing_and_zero_scales ();
  evolution ();
  crpx_tree *t = NULL, *scaled = NULL, *fitted = NULL;
  double original = -1, v;
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):3,(C:4,D:5):6):99;", &t, NULL));
  OK (crpx_tree_lengths_normalise (t, &scaled, &original));
  near (original, 21);
  near (distance (scaled, "A", "C"), distance (t, "A", "C") / 21);
  OK (crpx_tree_get_branch_length (scaled, crpx_tree_root (scaled), &v));
  near (v, 99);
  OK (crpx_tree_lengths_uniform (t, 1, &fitted));
  near (distance (fitted, "A", "B"), 2);
  OK (crpx_tree_get_branch_length (fitted, crpx_tree_root (fitted), &v));
  near (v, 99);
  crpx_tree_free (fitted);
  crpx_tree_space *space = NULL;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add (space, t, 1));
  crpx_tree_length_options o;
  crpx_tree_length_options_init (&o);
  o.normalise_inputs = false;
  for (int method = 0; method <= CRPX_LENGTHS_NNLS; method++) {
    crpx_tree_length_model *model = NULL;
    errors = 0;
    crpx_status_handler old = crpx_status_set_handler (error, NULL);
    OK (crpx_tree_length_model_new (space, NULL, (crpx_tree_length_method)method, &o, &model));
    /* Change computational root and retain the same unrooted metric. */
    crpx_tree *target = NULL;
    OK (crpx_tree_clone (t, &target));
    crpx_node_id root;
    OK (crpx_tree_reroot_edge (target, tip (target, "A"), .2, CRPX_TREE_REUSE_BINARY_ROOT, &root));
    OK (crpx_tree_unroot (target));
    OK (crpx_tree_length_model_assign (model, target, &fitted));
    near (distance (fitted, "A", "C"), distance (t, "A", "C"));
    near (distance (fitted, "A", "B"), 3);
    near (distance (fitted, "C", "D"), 9);
    assert (!errors);
    crpx_status_set_handler (old.callback, old.user_data);
    crpx_tree_free (fitted);
    crpx_tree_free (target);
    crpx_tree_length_model_free (model);
  }
  /* Weighted means normalise each input before pooling, rather than normalising a pooled raw tree. */
  crpx_tree *large = NULL;
  OK (crpx_tree_clone (t, &large));
  for (crpx_node_id n = 0; n < crpx_tree_node_count (large); n++)
    if (n != crpx_tree_root (large)) {
      OK (crpx_tree_get_branch_length (large, n, &v));
      OK (crpx_tree_set_branch_length (large, n, 10 * v));
    }
  OK (crpx_tree_space_add (space, large, 3));
  for (int method = 0; method <= CRPX_LENGTHS_NNLS; method++) {
    crpx_tree_length_model *raw = NULL;
    OK (crpx_tree_length_model_new (space, NULL, (crpx_tree_length_method)method, &o, &raw));
    OK (crpx_tree_length_model_assign (raw, t, &fitted));
    near (distance (fitted, "A", "C"), distance (t, "A", "C") * 7.75);
    crpx_tree_free (fitted);
    crpx_tree_length_model_free (raw);
  }
  o.normalise_inputs = true;
  crpx_tree_length_model *model = NULL;
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  near (distance (fitted, "A", "C"), distance (t, "A", "C") / 21);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  /* Medoids and credible observations retain lengths, stem and internal labels. */
  crpx_tree_representatives *r = NULL;
  OK (crpx_tree_space_find_medoids (space, 1, NULL, NULL, &r));
  near (distance (r->trees[0], "A", "C"), distance (t, "A", "C"));
  OK (crpx_tree_get_branch_length (r->trees[0], crpx_tree_root (r->trees[0]), &v));
  near (v, 99);
  crpx_tree_representatives_free (r);
  /* Ordinary insertion preserves the root's stem annotation. */
  OK (crpx_tree_insert_tip (t, tip (t, "A"), .5, 2, 0, "E", &fitted));
  OK (crpx_tree_get_branch_length (fitted, crpx_tree_root (fitted), &v));
  near (v, 99);
  crpx_tree_free (fitted);
  crpx_tree_free (large);
  crpx_tree_space_free (space);
  crpx_tree_free (t);
  crpx_tree_free (scaled);
  /* Pruning preserves pairwise distances among surviving tips, without inventing estimates. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "((A:1,B:2):3,(C:4,D:5):6):7;((A:1,C:2):3,(B:4,D:5):6):7;", NULL));
  OK (crpx_tree_space_find_mast (space, NULL, &r));
  for (size_t k = 0; k < r->count; k++) {
    const crpx_tree *witness = r->trees[k];
    for (crpx_node_id a = 0; a < crpx_tree_node_count (witness); a++)
      if (crpx_tree_first_child (witness, a) == CRPX_NODE_NONE)
        for (crpx_node_id b = 0; b < a; b++)
          if (crpx_tree_first_child (witness, b) == CRPX_NODE_NONE) {
            const char *x = crpx_tree_get_label (witness, a), *y = crpx_tree_get_label (witness, b);
            near (distance (witness, x, y), distance (crpx_tree_space_get (space, 0), x, y));
          }
  }
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
  /* Strict, wholly absent and per-edge fallbacks are distinct policies. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "(A,B,C);", NULL));
  crpx_tree_length_options_init (&o);
  o.missing = CRPX_LENGTHS_REQUIRE;
  assert (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model) == CRPX_ERROR_NOT_FOUND && !model);
  o.missing = CRPX_LENGTHS_UNIT_IF_ABSENT;
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model));
  OK (crpx_tree_length_model_assign (model, crpx_tree_space_get (space, 0), &fitted));
  near (distance (fitted, "A", "B"), 2.0 / 3);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  crpx_tree_space_free (space);
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "(A:1,B,C);", NULL));
  assert (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model) == CRPX_ERROR_NOT_FOUND && !model);
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, NULL, &model));
  OK (crpx_tree_length_model_assign (model, crpx_tree_space_get (space, 0), &fitted));
  near (distance (fitted, "A", "B"), 2.0 / 3);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  crpx_tree_space_free (space);
  /* Incompatible topology has unseen splits: absence is explicit, never copied from the target. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "[&U]((A:1,B:1):1,(C:1,D:1):1);", NULL));
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_FEATURE_MEAN, NULL, &model));
  OK (crpx_tree_new_from_newick ("[&U]((A:20,C:20):20,(B:20,D:20):20);", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  crpx_node_id inner = crpx_tree_first_child (fitted, crpx_tree_root (fitted));
  assert (crpx_tree_get_branch_length (fitted, inner, &v) == CRPX_ERROR_NOT_FOUND);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  /* Unconstrained OLS on an incompatible topology can require a negative internal edge. */
  o.normalise_inputs = false;
  o.missing = CRPX_LENGTHS_REQUIRE;
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  bool negative = false;
  for (crpx_node_id node = 0; node < crpx_tree_node_count (fitted); node++)
    if (node != crpx_tree_root (fitted)) {
      OK (crpx_tree_get_branch_length (fitted, node, &v));
      if (v < 0) negative = true;
    }
  assert (negative);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  /* Constraining the incompatible split to zero refits the pendant edges.
     The fitted star has pair distances (2 + 4 + 4)/3, not the clipped OLS fit. */
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_NNLS, &o, &model));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  assert (!crpx_tree_is_rooted (fitted));
  for (crpx_node_id n = 0; n < crpx_tree_node_count (fitted); ++n)
    if (n != crpx_tree_root (fitted)) {
      OK (crpx_tree_get_branch_length (fitted, n, &v));
      near (v, crpx_tree_first_child (fitted, n) == CRPX_NODE_NONE ? 5.0 / 3 : 0);
    }
  crpx_tree_free (fitted);
  crpx_tree_free (t);
  crpx_tree_length_model_free (model);
  crpx_tree_space_free (space);
  /* A matrix carries no rooting information. Fit the labelled star in a
     different order after releasing the distance matrix. */
  crpx_distance_matrix_t d = NULL;
  const char *labels[] = {"C", "A", "B"};
  const char *bad[] = {"A", "B", "A"};
  OK (crpx_distance_matrix_new (3, &d));
  assert (crpx_tree_length_model_new_from_distances (d, labels, CRPX_LENGTHS_OLS, &model) != CRPX_OK && !model);
  OK (crpx_distance_matrix_set (d, 1, 0, 4));
  OK (crpx_distance_matrix_set (d, 2, 0, 5));
  OK (crpx_distance_matrix_set (d, 2, 1, 3));
  assert (crpx_tree_length_model_new_from_distances (d, bad, CRPX_LENGTHS_NNLS, &model) != CRPX_OK && !model);
  OK (crpx_tree_length_model_new_from_distances (d, labels, CRPX_LENGTHS_OLS, &model));
  crpx_distance_matrix_free (d);
  OK (crpx_tree_new_from_newick ("[&R](A,B,C):7;", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  assert (crpx_tree_is_rooted (fitted));
  near (distance (fitted, "A", "B"), 3);
  near (distance (fitted, "A", "C"), 4);
  OK (crpx_tree_get_branch_length (fitted, crpx_tree_root (fitted), &v));
  near (v, 7);
  crpx_tree_free (fitted);
  OK (crpx_tree_set_rooted (t, false));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  assert (!crpx_tree_is_rooted (fitted));
  near (distance (fitted, "B", "C"), 5);
  crpx_tree_free (fitted);
  crpx_tree_free (t);
  crpx_tree_length_model_free (model);
  /* The preparation owns statistics/names, so its input collection can be released before repeated assignment. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "((A:1,B:1):2,C:3);", NULL));
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_FEATURE_MEAN, &o, &model));
  crpx_tree_space_free (space);
  OK (crpx_tree_new_from_newick ("((B,A),C);", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  near (distance (fitted, "A", "C"), 6);
  crpx_tree_free (fitted);
  crpx_tree_free (t);
  crpx_tree_length_model_free (model);
  return 0;
}
