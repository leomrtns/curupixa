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
    if (crpx_tree_label (t, v) && !strcmp (crpx_tree_label (t, v), label)) return v;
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
{
  assert (fabs (a - b) < 1e-10 * fmax (1, fabs (b)));
}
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
int
main (void)
{
  crpx_tree *t = NULL, *scaled = NULL, *fitted = NULL;
  double original = -1, v;
  OK (crpx_tree_from_newick ("[&U]((A:1,B:2):3,(C:4,D:5):6):99;", &t, NULL));
  OK (crpx_tree_lengths_normalise (t, &scaled, &original));
  near (original, 21);
  near (distance (scaled, "A", "C"), distance (t, "A", "C") / 21);
  OK (crpx_tree_branch_length (scaled, crpx_tree_root (scaled), &v));
  near (v, 99);
  OK (crpx_tree_lengths_uniform (t, 1, &fitted));
  near (distance (fitted, "A", "B"), 2);
  OK (crpx_tree_branch_length (fitted, crpx_tree_root (fitted), &v));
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
  for (crpx_node_id n = 0; n < crpx_tree_node_count (large); n++) if (n != crpx_tree_root (large)) {
    OK (crpx_tree_branch_length (large, n, &v));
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
  OK (crpx_tree_space_medoids (space, 1, NULL, NULL, &r));
  near (distance (r->trees[0], "A", "C"), distance (t, "A", "C"));
  OK (crpx_tree_branch_length (r->trees[0], crpx_tree_root (r->trees[0]), &v));
  near (v, 99);
  crpx_tree_representatives_free (r);
  /* Ordinary insertion preserves the root's stem annotation. */
  OK (crpx_tree_insert_tip (t, tip (t, "A"), .5, 2, 0, "E", &fitted));
  OK (crpx_tree_branch_length (fitted, crpx_tree_root (fitted), &v));
  near (v, 99);
  crpx_tree_free (fitted);
  crpx_tree_free (large);
  crpx_tree_space_free (space);
  crpx_tree_free (t);
  crpx_tree_free (scaled);
  /* Pruning preserves pairwise distances among surviving tips, without inventing estimates. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "((A:1,B:2):3,(C:4,D:5):6):7;((A:1,C:2):3,(B:4,D:5):6):7;", NULL));
  OK (crpx_tree_space_mast (space, NULL, &r));
  for (size_t k = 0; k < r->count; k++) {
    const crpx_tree *witness = r->trees[k];
    for (crpx_node_id a = 0; a < crpx_tree_node_count (witness); a++)
      if (crpx_tree_first_child (witness, a) == CRPX_NODE_NONE)
        for (crpx_node_id b = 0; b < a; b++) if (crpx_tree_first_child (witness, b) == CRPX_NODE_NONE) {
          const char *x = crpx_tree_label (witness, a), *y = crpx_tree_label (witness, b);
          near (distance (witness, x, y), distance (crpx_tree_space_get (space, 0), x, y));
        }
  }
  crpx_tree_representatives_free (r);
  crpx_tree_space_free (space);
  /* Unit fallback is opt-in and partial lengths still fail. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "(A,B,C);", NULL));
  assert (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, NULL, &model) == CRPX_ERROR_NOT_FOUND && !model);
  crpx_tree_length_options_init (&o);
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
  crpx_tree_space_free (space);
  /* Incompatible topology has unseen splits: absence is explicit, never copied from the target. */
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_newick (space, "[&U]((A:1,B:1):1,(C:1,D:1):1);", NULL));
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_FEATURE_MEAN, NULL, &model));
  OK (crpx_tree_from_newick ("[&U]((A:20,C:20):20,(B:20,D:20):20);", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  crpx_node_id inner = crpx_tree_first_child (fitted, crpx_tree_root (fitted));
  assert (crpx_tree_branch_length (fitted, inner, &v) == CRPX_ERROR_NOT_FOUND);
  crpx_tree_free (fitted);
  crpx_tree_length_model_free (model);
  /* Unconstrained OLS on an incompatible topology can require a negative internal edge. */
  o.normalise_inputs = false;
  o.missing = CRPX_LENGTHS_REQUIRE;
  OK (crpx_tree_length_model_new (space, NULL, CRPX_LENGTHS_OLS, &o, &model));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  bool negative = false;
  for (crpx_node_id node = 0; node < crpx_tree_node_count (fitted); node++) if (node != crpx_tree_root (fitted)) {
    OK (crpx_tree_branch_length (fitted, node, &v));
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
  for (crpx_node_id n = 0; n < crpx_tree_node_count (fitted); ++n) if (n != crpx_tree_root (fitted)) {
    OK (crpx_tree_branch_length (fitted, n, &v));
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
  OK (crpx_tree_from_newick ("[&R](A,B,C):7;", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  assert (crpx_tree_is_rooted (fitted));
  near (distance (fitted, "A", "B"), 3);
  near (distance (fitted, "A", "C"), 4);
  OK (crpx_tree_branch_length (fitted, crpx_tree_root (fitted), &v));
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
  OK (crpx_tree_from_newick ("((B,A),C);", &t, NULL));
  OK (crpx_tree_length_model_assign (model, t, &fitted));
  near (distance (fitted, "A", "C"), 6);
  crpx_tree_free (fitted);
  crpx_tree_free (t);
  crpx_tree_length_model_free (model);
  return 0;
}
