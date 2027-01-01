/* SPDX-License-Identifier: MIT */
/* Check spacing contracts, empirical ranks and interpolation error on a directed CTMC. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "length_grid.h"
#include "phylogenetics.h"
#include "ctmc.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#define OK(x) assert ((x) == CRPX_OK)
#define INVALID(x) assert ((x) == CRPX_ERROR_INVALID_ARGUMENT)

static void
regular (void)
{
  double points[7];
  OK (crpx_length_grid_init_linear (0, 4, 1, 7, points));
  for (size_t i = 0; i < 7; ++i) assert (points[i] == 1 + .5 * (double)i);
  OK (crpx_length_grid_init_logarithmic (0, 1, 1e-6, 7, points));
  for (size_t i = 0; i < 7; ++i) assert (fabs (log10 (points[i]) - ((double)i - 6)) < 1e-12);
  OK (crpx_length_grid_init_logarithmic (0, 0, CRPX_LENGTH_FLOOR, 1, points));
  assert (points[0] == CRPX_LENGTH_FLOOR);
  OK (crpx_length_grid_init_logarithmic (DBL_MIN, DBL_MAX, CRPX_LENGTH_FLOOR, 3, points));
  assert (points[0] == DBL_MIN && points[1] > 1.99 && points[1] < 2.01 && points[2] == DBL_MAX);
  assert (crpx_length_grid_init_linear (1, nextafter (1, 2), 1, 3, points) == CRPX_ERROR_NUMERIC);
  INVALID (crpx_length_grid_init_logarithmic (0, .1, .2, 3, points));
  INVALID (crpx_length_grid_init_linear (1, 2, 0, 3, points));
  INVALID (crpx_length_grid_init_linear (0, 2, 1, 1, points));
  INVALID (crpx_length_grid_init_linear (2, 1, 1, 3, points));
  INVALID (crpx_length_grid_init_linear (1, 2, 1, 0, points));
  INVALID (crpx_length_grid_init_logarithmic (1, 2, 1, 3, NULL));
  assert (crpx_length_grid_init_logarithmic (1, 2, 1, SIZE_MAX, points) == CRPX_ERROR_OVERFLOW);
}

static void
quantiles (void)
{
  double points[10];
  /* For an exponential variable X with mean m, E[X|X>median] = m(1+log 2). */
  OK (crpx_length_grid_init_gamma (.3, 1, CRPX_LENGTH_FLOOR, 2, points));
  assert (fabs (points[0] - .3 * (1 - log (2))) < 1e-12);
  assert (fabs (points[1] - .3 * (1 + log (2))) < 1e-12);
  OK (crpx_length_grid_init_gamma (0, 2, CRPX_LENGTH_FLOOR, 1, points));
  assert (points[0] == CRPX_LENGTH_FLOOR);
  OK (crpx_length_grid_init_gamma (2, .75, CRPX_LENGTH_FLOOR, 10, points));
  double sum = 0;
  for (size_t i = 0; i < 10; ++i) {
    assert (points[i] > (i ? points[i - 1] : 0));
    sum += points[i];
  }
  assert (fabs (sum - 20) < 1e-11);
  INVALID (crpx_length_grid_init_gamma (-1, 1, 1, 1, points));
  INVALID (crpx_length_grid_init_gamma (1, 0, 1, 1, points));
  INVALID (crpx_length_grid_init_gamma (1, 1, 1, 0, points));

  const double values[] = {.1, 0, 2, .1, .1, .1, 1, 3};
  size_t n = sizeof values / sizeof *values, used;
  OK (crpx_length_grid_init_distinct (values, n, .2, points, &used));
  assert (used == 5 && points[0] == .1 && points[1] == .2 && points[4] == 3);
  assert (values[1] == 0);
  OK (crpx_length_grid_init_empirical (values, n, .2, 3, points, &used));
  assert (used == 3 && points[1] == .2);
  OK (crpx_length_grid_init_empirical (values, n, .2, 1, points, &used));
  assert (used == 1 && points[0] == .2);
  OK (crpx_length_grid_init_empirical (values, n, .1, 4, points, &used));
  assert (used == 3 && points[0] == .1 && points[1] == 1 && points[2] == 3);
  OK (crpx_length_grid_init_empirical (values, n, .1, 10, points, &used));
  assert (used == 4);
  double in_place[] = {3, 2, 2, 0, 1};
  OK (crpx_length_grid_init_distinct (in_place, 5, CRPX_LENGTH_FLOOR, in_place, &used));
  assert (used == 4 && in_place[0] == CRPX_LENGTH_FLOOR && in_place[2] == 2);
  INVALID (crpx_length_grid_init_distinct (NULL, n, .1, points, &used));
  INVALID (crpx_length_grid_init_distinct (values, n, 0, points, &used));
  INVALID (crpx_length_grid_init_empirical (values, n, 1, 0, points, &used));
  assert (crpx_length_grid_init_distinct (values, SIZE_MAX, .1, points, &used) == CRPX_ERROR_OVERFLOW);
  in_place[0] = NAN;
  INVALID (crpx_length_grid_init_distinct (in_place, 5, .1, points, &used));
}

static void
adaptive (void)
{
  const double q[] = {-2, 2, 0, 0, -1, 1, 3, 0, -3};
  crpx_markov *chain;
  OK (crpx_markov_new (3, q, &chain));
  size_t n, used;
  double tol = 1e-4;
  OK (crpx_length_grid_init_adaptive (0, 5, CRPX_LENGTH_FLOOR, 3, tol, NULL, 0, &n));
  assert (n > 2 && n < 500);
  double *points = malloc (n * sizeof (*points));
  assert (points);
  assert (crpx_length_grid_init_adaptive (0, 5, CRPX_LENGTH_FLOOR, 3, tol, points, n - 1, &used) ==
          CRPX_ERROR_OUT_OF_RANGE);
  assert (used == n);
  OK (crpx_length_grid_init_adaptive (0, 5, CRPX_LENGTH_FLOOR, 3, tol, points, n, &used));
  assert (used == n && points[0] == CRPX_LENGTH_FLOOR && points[n - 1] == 5);
  double previous = 0;
  for (size_t i = 1; i < n; ++i) {
    double a = points[i - 1], b = points[i], h = b - a, p[9], r[9], exact[9];
    assert (h > previous);
    previous = h;
    assert (h * h * fmin (18, 3 / a) / 8 <= tol);
    OK (crpx_markov_compute_transition_matrix (chain, a, false, p, 9));
    OK (crpx_markov_compute_transition_matrix (chain, b, false, r, 9));
    for (size_t j = 1; j < 4; ++j) {
      double f = (double)j / 4;
      OK (crpx_markov_compute_transition_matrix (chain, a + f * h, false, exact, 9));
      for (size_t s = 0; s < 9; ++s) assert (fabs (p[s] + f * (r[s] - p[s]) - exact[s]) <= tol);
    }
  }
  crpx_markov_free (chain);
  OK (crpx_length_grid_init_adaptive (0, 1, .1, 0, tol, points, n, &used));
  assert (used == 2 && points[0] == .1 && points[1] == 1);
  OK (crpx_length_grid_init_adaptive (1, 1, .1, 1, tol, points, n, &used));
  assert (used == 1 && points[0] == 1);
  /* A positive sub-grid spacing can still be smaller than a double ULP. */
  double adjacent = nextafter (1, 2);
  assert (crpx_length_grid_init_adaptive (1, adjacent, .1, 1, DBL_EPSILON * DBL_EPSILON / 16, points, n, &used) ==
          CRPX_ERROR_NUMERIC);
  INVALID (crpx_length_grid_init_adaptive (0, 1, 0, 1, tol, points, n, &used));
  INVALID (crpx_length_grid_init_adaptive (0, 1, .1, 1, 0, points, n, &used));
  INVALID (crpx_length_grid_init_adaptive (0, 1, .1, -1, tol, points, n, &used));
  INVALID (crpx_length_grid_init_adaptive (0, 1, .1, 1, tol, NULL, n, &used));
  assert (crpx_length_grid_init_adaptive (0, DBL_MAX, .1, DBL_MAX, tol, NULL, 0, &used) == CRPX_ERROR_OVERFLOW);
  free (points);
}

/* Compare a table against an ordinary generator on cumulative scores, marginal
   probabilities and the best joint assignment. The inputs include a hard
   multifurcation, ambiguous tips, weights and one repeated pattern. */
static void
close_value (double a, double b)
{ assert (fabs (a - b) < 2e-11 * fmax (1, fabs (a))); }

static double
draw (void *unused)
{
  (void)unused;
  return .35;
}

static void
check_scores (const crpx_tree *t, const crpx_character_data *data, const crpx_substitution_model *base,
              const crpx_likelihood_options *options, const crpx_substitution_model *grid,
              const crpx_likelihood_options *table_options)
{
  crpx_reconstruction_workspace *rw;
  crpx_likelihood_reconstruction *r, *s;
  OK (crpx_reconstruction_workspace_new (&rw));
  OK (crpx_likelihood_reconstruct_marginals (t, data, base, options, rw, &r));
  OK (crpx_likelihood_reconstruct_marginals (t, data, grid, table_options, rw, &s));
  close_value (crpx_likelihood_reconstruction_get_log_likelihood (r),
               crpx_likelihood_reconstruction_get_log_likelihood (s));
  for (size_t i = 0; i < crpx_character_data_patterns (data); ++i)
    for (crpx_node_id j = 0; j < crpx_tree_node_count (t); ++j) {
      const double *a = crpx_likelihood_reconstruction_probabilities (r, j, i);
      const double *b = crpx_likelihood_reconstruction_probabilities (s, j, i);
      for (size_t x = 0; x < crpx_character_data_states (data); ++x) close_value (a[x], b[x]);
    }
  crpx_likelihood_reconstruction_free (r);
  crpx_likelihood_reconstruction_free (s);
  for (int sample = !crpx_tree_is_rooted (t); sample <= 1; ++sample) {
    crpx_joint_reconstruction *x, *y;
    OK (crpx_likelihood_reconstruct_joint_states (t, data, base, options, sample, draw, NULL, rw, &x));
    OK (crpx_likelihood_reconstruct_joint_states (t, data, grid, table_options, sample, draw, NULL, rw, &y));
    for (size_t i = 0; i < crpx_character_data_patterns (data); ++i)
      close_value (x->pattern_log_joint[i], y->pattern_log_joint[i]);
    crpx_joint_reconstruction_free (x);
    crpx_joint_reconstruction_free (y);
  }
  crpx_reconstruction_workspace_free (rw);
}

static void
grid_models (void)
{
  crpx_substitution_model *base, *exact, *nearest, *linear, *bad, *gamma;
  double q[] = {-1, 1, 0, 0, -2, 2, .5, 0, -.5}, pi[] = {0, 1, 2};
  OK (crpx_substitution_model_new_from_rate_matrix (3, q, pi, &base));
  close_value (crpx_substitution_model_max_exit_rate (base), 2);
  double points[] = {0, .125, .375};
  INVALID (crpx_substitution_model_new_length_grid (base, points, 3, CRPX_LENGTH_EXACT, .25, &bad));
  assert (!bad);
  INVALID (crpx_substitution_model_new_gamma_lengths (base, 1, 0, &bad));
  INVALID (crpx_substitution_model_new_gamma_grid (base, points, 3, NAN, CRPX_LENGTH_EXACT, .01, &bad));
  OK (crpx_substitution_model_new_length_grid (base, points, 3, CRPX_LENGTH_EXACT, .0625, &exact));
  OK (crpx_substitution_model_new_length_grid (base, points, 3, CRPX_LENGTH_NEAREST, .0625, &nearest));
  OK (crpx_substitution_model_new_length_grid (base, points, 3, CRPX_LENGTH_INTERPOLATE, .0625, &linear));
  OK (crpx_substitution_model_new_gamma_grid (base, points, 3, 1, CRPX_LENGTH_EXACT, .0625, &gamma));
  points[1] = -2;
  size_t n;
  const double *keys = crpx_substitution_model_grid_points (exact, &n);
  assert (n == 3 && keys[0] == .0625 && keys[1] == .125);
  assert (!crpx_substitution_model_is_reversible (exact));
  assert (crpx_substitution_model_grid_storage_size (linear) >= 27 * sizeof (double));
  assert (crpx_substitution_model_grid_matrix (exact, 3) == NULL);
  double matrix[9] = {9}, v[] = {1, .25, 0}, product[3];
  assert (crpx_substitution_model_compute_transition_matrix (exact, .15, CRPX_BRANCH_FIXED, matrix, 9) ==
          CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_substitution_model_compute_transition_matrix (linear, 5, CRPX_BRANCH_FIXED, matrix, 9) ==
          CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_substitution_model_copy_rate_matrix (exact, matrix, 9) == CRPX_ERROR_UNSUPPORTED && matrix[0] == 9);
  assert (crpx_substitution_model_compute_transition_matrix (exact, 0, CRPX_BRANCH_SITEWISE_EXPONENTIAL, matrix, 9) ==
          CRPX_ERROR_UNSUPPORTED);
  assert (crpx_substitution_model_compute_transition_matrix (exact, 0, CRPX_BRANCH_FIXED_LOG, matrix, 9) ==
          CRPX_ERROR_UNSUPPORTED);
  assert (crpx_substitution_model_apply_transition (exact, 0, CRPX_BRANCH_FIXED_LOG, v, product, 3) ==
          CRPX_ERROR_UNSUPPORTED);
  OK (crpx_substitution_model_compute_transition_matrix (nearest, .25, CRPX_BRANCH_FIXED, matrix, 9));
  for (size_t i = 0; i < 9; ++i) close_value (matrix[i], crpx_substitution_model_grid_matrix (exact, 1)[i]);
  OK (crpx_substitution_model_compute_transition_matrix (linear, .25, CRPX_BRANCH_FIXED, matrix, 9));
  OK (crpx_substitution_model_apply_transition (linear, .25, CRPX_BRANCH_FIXED, v, product, 3));
  for (size_t i = 0; i < 9; ++i)
    close_value (matrix[i], .5 * (crpx_substitution_model_grid_matrix (exact, 1)[i] +
                                  crpx_substitution_model_grid_matrix (exact, 2)[i]));
  for (size_t i = 0; i < 3; ++i) close_value (product[i], matrix[i * 3] + .25 * matrix[i * 3 + 1]);

  crpx_tree *tree;
  crpx_character_data *data;
  const char *labels[] = {"A", "B", "C", "D"};
  double values[] = {1, 0, 0, 0, .75, .25, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0, .75, .25, 0, 1, 0, 1, 1, 1};
  OK (crpx_character_data_new_from_tip_likelihoods (labels, 4, 2, 3, values, NULL, true, &data));
  OK (crpx_tree_new_from_newick ("((A:0,B:0.125):0.125,C:0.375,D:0.125);", &tree, NULL));
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  double lengths[6] = {0};
  for (crpx_node_id i = 0; i < 6; ++i)
    if (i != crpx_tree_root (tree)) {
      OK (crpx_tree_get_branch_length (tree, i, lengths + i));
      if (!lengths[i]) lengths[i] = .0625;
    }
  o.edge_values = lengths;
  o.edge_count = 6;
  check_scores (tree, data, base, &o, exact, NULL);
  o.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  check_scores (tree, data, base, &o, gamma, NULL);
  OK (crpx_tree_set_rooted (tree, false));
  crpx_likelihood_workspace *w;
  OK (crpx_likelihood_workspace_new (&w));
  double score;
  assert (crpx_likelihood_evaluate (tree, data, exact, NULL, w, &score) == CRPX_ERROR_UNSUPPORTED);
  crpx_likelihood_workspace_free (w);
  crpx_tree_free (tree);
  crpx_character_data_free (data);
  crpx_substitution_model_free (base);
  crpx_substitution_model_free (exact);
  crpx_substitution_model_free (nearest);
  crpx_substitution_model_free (linear);
  crpx_substitution_model_free (gamma);
}

static void
independent_lengths (void)
{
  const double means[] = {.001, .01, .1}, weights[] = {1, 2, 3};
  crpx_substitution_model *base, *grid, *mix, *gamma, *bad;
  OK (crpx_substitution_model_new_poisson (2, &base));
  OK (crpx_substitution_model_new_length_grid (base, means, 3, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, &grid));
  INVALID (crpx_substitution_model_new_length_mixture (grid, (double[]){0, 0, 0}, 3, &bad));
  OK (crpx_substitution_model_new_length_mixture (grid, weights, 3, &mix));
  OK (crpx_substitution_model_new_gamma_lengths (base, .5, .4, &gamma));
  crpx_tree *tree;
  crpx_character_data *data;
  OK (crpx_tree_new_from_newick ("(A,B);", &tree, NULL));
  OK (crpx_character_data_new_from_states ((const char *[]){"A", "B"}, 2, 3, 2, (size_t[]){0, 0, 1, 0, 0, 0}, NULL,
                                           true, &data));
  crpx_likelihood_workspace *w;
  OK (crpx_likelihood_workspace_new (&w));
  double score;
  assert (crpx_likelihood_evaluate (tree, data, grid, NULL, w, &score) == CRPX_ERROR_OUT_OF_RANGE);
  /* Missing durations use unit edges; check against the independently supplied completion. */
  double missing_score, supplied_score;
  OK (crpx_likelihood_evaluate (tree, data, base, NULL, w, &missing_score));
  for (crpx_node_id i = 0; i < crpx_tree_node_count (tree); ++i)
    if (i != crpx_tree_root (tree)) OK (crpx_tree_set_branch_length (tree, i, 1));
  OK (crpx_likelihood_evaluate (tree, data, base, NULL, w, &supplied_score));
  assert (missing_score == supplied_score);
  for (crpx_node_id i = 0; i < crpx_tree_node_count (tree); ++i)
    if (i != crpx_tree_root (tree)) OK (crpx_tree_clear_branch_length (tree, i));
  for (int i = 0; i < 2; ++i) {
    /* Each edge independently damps the binary contrast by E[exp(-2T)].
       Multiplicity two squares the averaged pattern probability. */
    double f = i ? pow (1 + 1 / .4, -.4) : 0;
    if (!i)
      for (size_t j = 0; j < 3; ++j) f += weights[j] * exp (-2 * means[j]) / 6;
    OK (crpx_likelihood_evaluate (tree, data, i ? gamma : mix, NULL, w, &score));
    close_value (score, 2 * log ((1 + f * f) / 4) + log ((1 - f * f) / 4));
  }
  crpx_reconstruction_workspace *rw;
  crpx_likelihood_directions *d;
  OK (crpx_reconstruction_workspace_new (&rw));
  OK (crpx_likelihood_directions_new (tree, data, &(crpx_branch_models){mix, NULL, 0}, NULL, rw, &d));
  crpx_node_id a = crpx_tree_first_child (tree, crpx_tree_root (tree));
  double total = 0, logs[3], posterior[3], integral;
  for (size_t pattern = 0; pattern < 2; ++pattern) {
    OK (crpx_likelihood_evaluate_branch_grid (d, a, grid, pattern, weights, 3, logs, posterior, &integral));
    close_value (exp (posterior[0]) + exp (posterior[1]) + exp (posterior[2]), 1);
    total += integral * (pattern ? 1 : 2);
    for (size_t i = 0; i < 3; ++i) close_value (posterior[i], logs[i] + log (weights[i] / 6) - integral);
  }
  OK (crpx_likelihood_evaluate (tree, data, mix, NULL, w, &score));
  close_value (total, score);
  OK (crpx_likelihood_evaluate_branch_grid (d, a, grid, SIZE_MAX, weights, 3, logs, posterior, &integral));
  assert (fabs (integral - total) > 1e-6);
  /* Whole-data conditional scores match three independent full traversals. */
  const crpx_substitution_model *edge[3] = {0};
  edge[a] = base;
  double lengths[3] = {0};
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.edge_values = lengths;
  o.edge_count = 3;
  for (size_t i = 0; i < 3; ++i) {
    lengths[a] = means[i];
    OK (crpx_likelihood_evaluate_branch_models (tree, data, &(crpx_branch_models){mix, edge, 3}, &o, w, &score));
    close_value (logs[i], score);
  }
  crpx_branch_score result;
  assert (crpx_likelihood_evaluate_branch_length (d, a, .1, &result) == CRPX_ERROR_UNSUPPORTED);
  crpx_likelihood_directions_free (d);
  crpx_reconstruction_workspace_free (rw);
  /* Incremental sessions own enough table state for rejection and promotion even
     after the caller releases the model wrapper. */
  crpx_likelihood_session *s;
  OK (crpx_likelihood_session_new (tree, data, &(crpx_likelihood_session_options){true}, &s));
  OK (crpx_likelihood_session_evaluate (s, mix, NULL, NULL, &score));
  OK (crpx_likelihood_session_evaluate (s, mix, NULL, NULL, &score));
  assert (!crpx_likelihood_session_recomputed_nodes (s));
  OK (crpx_likelihood_session_commit (s));
  crpx_substitution_model_free (mix);
  OK (crpx_likelihood_session_evaluate (s, gamma, NULL, NULL, &score));
  OK (crpx_likelihood_session_reject (s));
  OK (crpx_likelihood_session_evaluate (s, gamma, NULL, NULL, &score));
  crpx_substitution_model_free (gamma);
  OK (crpx_likelihood_session_commit (s));
  crpx_likelihood_session_free (s);
  OK (crpx_tree_set_rooted (tree, false));
  o.edge_values = NULL;
  o.edge_count = 0;
  assert (crpx_likelihood_evaluate (tree, data, grid, &o, w, &score) == CRPX_ERROR_UNSUPPORTED);
  o.collapse_binary_root = true;
  o.root_edge_value = .1;
  check_scores (tree, data, base, &o, grid, &o);
  crpx_likelihood_workspace_free (w);
  crpx_tree_free (tree);
  crpx_character_data_free (data);
  crpx_substitution_model_free (base);
  crpx_substitution_model_free (grid);
}

/* Interpolation at the midpoint equals an independent fair choice between endpoints.
   Include rate scaling of a real zero, alongside the identity at an artificial root. */
static void
interpolated_models (void)
{
  crpx_substitution_model *base, *linear, *mix, *gamma;
  OK (crpx_substitution_model_new_hky ((double[]){.4, .1, .3, .2}, 2.5, &base));
  const double p[] = {.125, .375};
  OK (crpx_substitution_model_new_length_grid (base, p, 2, CRPX_LENGTH_INTERPOLATE, .125, &linear));
  OK (crpx_substitution_model_new_length_mixture (linear, (double[]){1, 1}, 2, &mix));
  OK (crpx_substitution_model_new_gamma_lengths (base, .25, 1, &gamma));
  crpx_tree *tree;
  crpx_character_data *data;
  OK (crpx_tree_new_from_newick ("((A:0,B:0):0,C:0);", &tree, NULL));
  OK (crpx_character_data_new_from_states ((const char *[]){"A", "B", "C"}, 3, 2, 4, (size_t[]){0, 1, 2, 3, 3, 0}, NULL,
                                           true, &data));
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  o.mean_branch_length = .25;
  check_scores (tree, data, base, &o, gamma, NULL);
  o.branch_mode = CRPX_BRANCH_FIXED;
  o.edge_values = (double[]){.25, .25, .25, .25, .25};
  o.edge_count = 5;
  check_scores (tree, data, mix, NULL, linear, &o);
  crpx_site_likelihood_workspace *w;
  OK (crpx_site_likelihood_workspace_new (&w));
  double score, reference;
  for (int collapse = 0; collapse < 2; ++collapse) {
    OK (crpx_tree_set_rooted (tree, !collapse));
    crpx_likelihood_options_init (&o);
    o.collapse_binary_root = collapse;
    o.root_edge_value = 0;
    OK (crpx_site_likelihood_evaluate (tree, data, &(crpx_site_category){linear, 2, 1}, 1, NULL, &o, w, &score));
    OK (crpx_site_likelihood_evaluate (tree, data, &(crpx_site_category){mix, 1, 1}, 1, NULL, &o, w, &reference));
    close_value (score, reference);
    assert (crpx_site_likelihood_evaluate (tree, data, &(crpx_site_category){gamma, 2, 1}, 1, NULL, &o, w, &score) ==
            CRPX_ERROR_UNSUPPORTED);
  }
  crpx_site_likelihood_workspace_free (w);
  crpx_substitution_model_free (gamma);
  crpx_substitution_model_free (mix);
  crpx_substitution_model_free (linear);
  crpx_substitution_model_free (base);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
}

int
main (void)
{
  regular ();
  quantiles ();
  adaptive ();
  grid_models ();
  independent_lengths ();
  interpolated_models ();
  return 0;
}
