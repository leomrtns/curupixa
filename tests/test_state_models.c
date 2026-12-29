/* SPDX-License-Identifier: MIT */
/* Check finite-state likelihoods by independent enumeration and differentiation. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "phylogenetics.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#define OK(x) assert ((x) == CRPX_OK)
#define SAME(x, y) assert (fabs ((x) - (y)) < 1e-10)

static double
uniform (void *unused)
{
  (void)unused;
  return 0.7;
}

static const char *names[] = {"A", "B", "C"};

static void
derivatives (crpx_tree *tree, const crpx_character_data *data, const crpx_branch_models *models,
             crpx_likelihood_workspace *w, crpx_reconstruction_workspace *rw)
{
  crpx_likelihood_directions *d;
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  assert (crpx_likelihood_directions_new (tree, data, models, &o, rw, &d) == CRPX_ERROR_UNSUPPORTED && !d);
  OK (crpx_likelihood_directions_new (tree, data, models, NULL, rw, &d));
  crpx_reconstruction_workspace_clear (rw);
  double lengths[10] = {0};
  size_t n = crpx_tree_node_count (tree);
  assert (n <= 10);
  crpx_node_id root = crpx_tree_root (tree);
  for (crpx_node_id i = 0; i < n; ++i)
    if (i != root) OK (crpx_tree_get_branch_length (tree, i, lengths + i));
  o.branch_mode = CRPX_BRANCH_FIXED;
  o.edge_values = lengths;
  o.edge_count = n;
  crpx_branch_score score = {1, 0, 0};
  assert (crpx_likelihood_evaluate_branch_length (d, root, 1, &score) != CRPX_OK && score.log_likelihood == 1);
  for (crpx_node_id i = 0; i < n; ++i)
    if (i != root) {
      double old = lengths[i], t = .54, h = .0002, ll[3];
      for (int j = 0; j < 3; ++j) {
        lengths[i] = t + (j - 1) * h;
        OK (crpx_likelihood_evaluate_branch_models (tree, data, models, &o, w, &ll[j]));
      }
      lengths[i] = old;
      OK (crpx_likelihood_evaluate_branch_length (d, i, t, &score));
      SAME (score.log_likelihood, ll[1]);
      assert (fabs (score.first_derivative - (ll[2] - ll[0]) / (2 * h)) < 2e-6);
      assert (fabs (score.second_derivative - (ll[2] + ll[0] - 2 * ll[1]) / (h * h)) < 1e-5);
      const double *left, *right;
      double scale;
      OK (crpx_likelihood_directions_vectors (d, i, 0, &left, &right, &scale));
      assert (isfinite (scale) && left[0] >= 0 && right[0] >= 0);
    }
  crpx_likelihood_directions_free (d);
}

static void
by_branch (crpx_likelihood_workspace *w, crpx_reconstruction_workspace *rw)
{
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("(A:0.3,B:0.2,C:0.4);", &t, NULL));
  size_t observations[] = {0, 1, 2, 2, SIZE_MAX, 0}, weights[] = {3, 1};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (names, 3, 2, 3, observations, weights, false, &data));
  crpx_substitution_model *base, *ordered, *other;
  double root[] = {1, 0, 2}, q[] = {-2, 2, 0, 0, -1, 1, 1, 0, -1}, rates[] = {1, .2};
  OK (crpx_substitution_model_new_from_rate_matrix (3, q, root, &base));
  assert (!crpx_substitution_model_is_reversible (base));
  OK (crpx_substitution_model_new_ordered (3, rates, rates, (double[]){1, 1, 1}, &ordered));
  OK (crpx_substitution_model_new_f81 (3, (double[]){2, 3, 5}, &other));
  crpx_node_id tips[3];
  OK (crpx_character_data_map_tips (data, t, tips, 3));
  const crpx_substitution_model *edges[4] = {0};
  edges[tips[0]] = ordered;
  edges[tips[2]] = other;
  crpx_branch_models models = {base, edges, 4};
  double score, exact = 0;
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.branch_mode = CRPX_BRANCH_FIXED_LOG;
  crpx_joint_reconstruction *log_joint;
  OK (crpx_likelihood_reconstruct_joint_states_branch_models (t, data, &models, &o, false, NULL, NULL, rw, &log_joint));
  OK (crpx_likelihood_evaluate_branch_models (t, data, &models, NULL, w, &score));
  crpx_likelihood_reconstruction *r;
  OK (crpx_likelihood_reconstruct_marginals_branch_models (t, data, &models, NULL, rw, &r));
  crpx_joint_reconstruction *joint, *sample;
  OK (crpx_likelihood_reconstruct_joint_states_branch_models (t, data, &models, NULL, false, NULL, NULL, rw, &joint));
  OK (crpx_likelihood_reconstruct_joint_states_branch_models (t, data, &models, NULL, true, uniform, NULL, rw,
                                                              &sample));
  double a[9], b[9], c[9];
  OK (crpx_substitution_model_compute_transition_matrix (ordered, .3, CRPX_BRANCH_FIXED, a, 9));
  OK (crpx_substitution_model_compute_transition_matrix (base, .2, CRPX_BRANCH_FIXED, b, 9));
  OK (crpx_substitution_model_compute_transition_matrix (other, .4, CRPX_BRANCH_FIXED, c, 9));
  for (size_t p = 0; p < 2; ++p) {
    double prob[3] = {0}, tip[3] = {0}, best = 0;
    for (size_t i = 0; i < 3; ++i)
      for (size_t j = 0; j < 3; ++j)
        if (p || j == 1) {
          double value =
              root[i] / 3 * a[3 * i + observations[3 * p]] * b[3 * i + j] * c[3 * i + observations[3 * p + 2]];
          prob[i] += value;
          tip[j] += value;
          best = fmax (best, value);
        }
    double total = prob[0] + prob[1] + prob[2];
    exact += weights[p] * log (total);
    SAME (log (best), joint->pattern_log_joint[p]);
    SAME (log (best), log_joint->pattern_log_joint[p]);
    assert (sample->pattern_log_joint[p] <= log (best) + 1e-12);
    for (size_t i = 0; i < 3; ++i) {
      SAME (prob[i] / total, crpx_likelihood_reconstruction_probabilities (r, crpx_tree_root (t), p)[i]);
      SAME (tip[i] / total, crpx_likelihood_reconstruction_probabilities (r, tips[1], p)[i]);
    }
  }
  SAME (exact, score);
  SAME (exact, crpx_likelihood_reconstruction_get_log_likelihood (r));
  derivatives (t, data, &models, w, rw);
  OK (crpx_tree_set_rooted (t, false));
  assert (crpx_likelihood_evaluate_branch_models (t, data, &models, NULL, w, &score) == CRPX_ERROR_UNSUPPORTED);
  models.baseline = ordered;
  assert (crpx_likelihood_evaluate_branch_models (t, data, &models, NULL, w, &score) == CRPX_ERROR_UNSUPPORTED);
  edges[tips[2]] = NULL;
  derivatives (t, data, &models, w, rw);
  models.count = 3;
  assert (crpx_likelihood_evaluate_branch_models (t, data, &models, NULL, w, &score) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_joint_reconstruction_free (sample);
  crpx_joint_reconstruction_free (joint);
  crpx_joint_reconstruction_free (log_joint);
  crpx_likelihood_reconstruction_free (r);
  crpx_character_data_free (data);
  crpx_substitution_model_free (base);
  crpx_substitution_model_free (other);
  crpx_substitution_model_free (ordered);
  crpx_tree_free (t);
}

static void
hidden_classes (crpx_likelihood_workspace *w, crpx_reconstruction_workspace *rw)
{
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("((A:0.2,B:0.3):0.5,C:0.1);", &t, NULL));
  crpx_character_data *data, *expanded;
  size_t observations[] = {1, 0, 1, 0, 0, 1, 1, 0, 1};
  OK (crpx_character_data_new_from_states (names, 3, 3, 2, observations, NULL, true, &data));
  OK (crpx_character_data_new_with_hidden_classes (data, 2, &expanded));
  assert (crpx_character_data_patterns (expanded) == 2 && crpx_character_data_pattern_weights (expanded)[0] == 2);
  assert (crpx_character_data_site_patterns (expanded)[2] == 0);
  crpx_substitution_model *binary, *joint;
  OK (crpx_substitution_model_new_poisson (2, &binary));
  double classes[] = {-2, 2, 1, -1}, factors[] = {1, 1}, weights[] = {1, 2};
  OK (crpx_substitution_model_new_with_hidden_classes (binary, 2, classes, factors, weights, &joint));
  assert (crpx_substitution_model_is_reversible (joint));
  double a, b;
  OK (crpx_likelihood_evaluate (t, data, binary, NULL, w, &a));
  OK (crpx_likelihood_evaluate (t, expanded, joint, NULL, w, &b));
  SAME (a, b);
  derivatives (t, expanded, &(crpx_branch_models){joint, NULL, 0}, w, rw);
  crpx_likelihood_reconstruction *r, *s;
  OK (crpx_likelihood_reconstruct_marginals (t, data, binary, NULL, rw, &r));
  OK (crpx_likelihood_reconstruct_marginals (t, expanded, joint, NULL, rw, &s));
  for (crpx_node_id i = 0; i < 5; ++i) {
    const double *p = crpx_likelihood_reconstruction_probabilities (s, i, 0);
    SAME (p[0] + p[2], crpx_likelihood_reconstruction_probabilities (r, i, 0)[0]);
  }
  crpx_likelihood_reconstruction_free (r);
  crpx_likelihood_reconstruction_free (s);
  crpx_substitution_model_free (joint);
  crpx_substitution_model_free (binary);
  crpx_character_data_free (expanded);
  crpx_character_data_free (data);
  crpx_tree_free (t);
}

static void
dense_and_incremental (crpx_likelihood_workspace *w)
{
  const double pi[] = {1, 2, 3, 4, 5}, exchange[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  crpx_substitution_model *f81, *general, *copy;
  OK (crpx_substitution_model_new_f81 (5, pi, &f81));
  OK (crpx_substitution_model_new_from_exchangeabilities (5, pi, exchange, &general));
  OK (crpx_substitution_model_new_copy_number (5, .1, .4, .2, pi, &copy));
  assert (crpx_substitution_model_is_reversible (general));
  double q[25];
  OK (crpx_substitution_model_copy_rate_matrix (copy, q, 25));
  SAME (q[1], .2);
  SAME (q[5], .4);
  SAME (q[24], -1.6);
  SAME (q[19], .5);
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("((A:0.2,B:0.3):0.5,C:0.1);", &t, NULL));
  size_t obs[] = {0, 1, 2, 1, 2, 1, 2, 1, 1, 2, 2, 2, 0, 0, 0, 2, 3, 4};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (names, 3, 6, 5, obs, NULL, false, &data));
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  for (int mode = 0; mode < 2; ++mode) {
    o.branch_mode = mode ? CRPX_BRANCH_SITEWISE_EXPONENTIAL : CRPX_BRANCH_FIXED;
    double a, b;
    OK (crpx_likelihood_evaluate (t, data, general, &o, w, &a));
    OK (crpx_likelihood_evaluate (t, data, f81, &o, w, &b));
    SAME (a, b);
  }
  crpx_likelihood_session *session;
  OK (crpx_likelihood_session_new (t, data, &(crpx_likelihood_session_options){true}, &session));
  crpx_substitution_model *models[] = {general, copy, general, copy, copy, f81, general};
  for (size_t i = 0; i < sizeof models / sizeof *models; ++i) {
    double a, b;
    OK (crpx_likelihood_session_evaluate (session, models[i], NULL, NULL, &a));
    OK (crpx_likelihood_evaluate (t, data, models[i], NULL, w, &b));
    SAME (a, b);
    if (i == 1) OK (crpx_likelihood_session_reject (session));
    else OK (crpx_likelihood_session_commit (session));
  }
  crpx_likelihood_session_free (session);
  crpx_substitution_model_free (general);
  crpx_substitution_model_free (f81);
  crpx_substitution_model_free (copy);
  crpx_character_data_free (data);
  crpx_tree_free (t);
}

static void
large_ordered (crpx_likelihood_workspace *w)
{
  size_t k = CRPX_CTMC_MAX_STATES;
  double rates[CRPX_CTMC_MAX_STATES];
  for (size_t i = 0; i < k; ++i) rates[i] = .5;
  crpx_substitution_model *m;
  assert (crpx_substitution_model_new_ordered (k + 1, rates, rates, rates, &m) == CRPX_ERROR_OUT_OF_RANGE && !m);
  OK (crpx_substitution_model_new_ordered (k, rates, rates, rates, &m));
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("(A:0.3,B:0,C:0.1);", &t, NULL));
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (names, 3, 1, k, (size_t[]){k - 2, k - 1, SIZE_MAX}, NULL, true, &data));
  double a, x[CRPX_CTMC_MAX_STATES] = {0}, y[CRPX_CTMC_MAX_STATES];
  x[k - 2] = 1;
  OK (crpx_substitution_model_apply_transition (m, .3, CRPX_BRANCH_FIXED, x, y, k));
  OK (crpx_likelihood_evaluate (t, data, m, NULL, w, &a));
  SAME (log (y[k - 1] / k), a);
  crpx_substitution_model_free (m);
  crpx_character_data_free (data);
  crpx_tree_free (t);
}

/* Allow for rounding when comparing the analytical truncation interval. */
static void
bounded_score (crpx_likelihood_workspace *w)
{
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("((A:0.25,B:0.125):0.3,C:0.5);", &t, NULL));
  crpx_character_data *data;
  const double values[] = {2, 0, 0, 0, 3, 0, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1, 0, 0};
  OK (crpx_character_data_new_from_tip_likelihoods (names, 3, 2, 3, values, (size_t[]){3, 5}, false, &data));
  crpx_likelihood_binding *binding;
  OK (crpx_likelihood_binding_new (t, data, &binding));
  crpx_character_data_free (data);
  crpx_tree_free (t);
  crpx_substitution_model *m;
  double rates[] = {1, 1};
  OK (crpx_substitution_model_new_ordered (3, rates, rates, (double[]){2, 1, 3}, &m));
  double exact;
  OK (crpx_likelihood_evaluate_prepared (binding, m, NULL, w, &exact));
  crpx_log_likelihood_interval coarse, fine;
  OK (crpx_likelihood_evaluate_truncated (binding, m, NULL, .1, w, &coarse));
  OK (crpx_likelihood_evaluate_truncated (binding, m, NULL, 1e-13, w, &fine));
  assert (coarse.lower < exact && coarse.upper > exact);
  assert (coarse.lower <= fine.lower && fine.upper <= coarse.upper);
  assert (fine.lower <= exact + 1e-11 && fine.upper >= exact - 1e-11 && fine.upper - fine.lower < 1e-7);
  assert (crpx_likelihood_evaluate_truncated (binding, m, NULL, 0, w, &fine) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_substitution_model_free (m);
  crpx_likelihood_binding_free (binding);
}

static void
scaled_bands (crpx_likelihood_workspace *w, crpx_reconstruction_workspace *rw)
{
  /* A strongly informative observation below an absorbing edge must survive
     conversion from logs to transition products. */
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("((A:0,B:0):0.3,C:0.2);", &t, NULL));
  crpx_character_data *data;
  OK (crpx_character_data_new_from_tip_likelihoods (names, 3, 1, 2, (double[]){1, 1e-200, 1, 1e-200, 0, 1}, NULL, false,
                                                    &data));
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_from_rate_matrix (2, (double[]){0, 0, 0, 0}, (double[]){0, 1}, &m));
  double score;
  OK (crpx_likelihood_evaluate (t, data, m, NULL, w, &score));
  SAME (score, 2 * log (1e-200));

  /* At the cut above AB, only the state with likelihood 1e-400 can reach
     the root. Every length gives the same likelihood under the identity. */
  crpx_node_id ab = crpx_tree_first_child (t, crpx_tree_root (t));
  crpx_likelihood_directions *d;
  OK (crpx_likelihood_directions_new (t, data, &(crpx_branch_models){m, NULL, 0}, NULL, rw, &d));
  crpx_substitution_model *grid;
  OK (crpx_substitution_model_new_length_grid (m, (double[]){.3, .6}, 2, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR, &grid));
  double scores[2], posterior[2], integral;
  OK (crpx_likelihood_evaluate_branch_grid (d, ab, grid, SIZE_MAX, NULL, 2, scores, posterior, &integral));
  SAME (scores[0], score);
  SAME (scores[1], score);
  SAME (integral, score);
  SAME (posterior[0], log (.5));
  SAME (posterior[1], log (.5));
  crpx_likelihood_directions_free (d);
  crpx_substitution_model_free (grid);
  crpx_character_data_free (data);
  crpx_substitution_model_free (m);

  /* Each factor fits a double here, but P[1,1] times the child weight
     underflows. Only a jump from state 1 to state 2 is possible. */
  OK (crpx_character_data_new_from_tip_likelihoods (names, 3, 1, 3, (double[]){1, 1e-100, 0, 1, 1e-100, 0, 0, 1, 0},
                                                    NULL, false, &data));
  double pi[] = {0, 1, 0};
  OK (crpx_substitution_model_new_from_rate_matrix (3, (double[9]){0}, pi, &m));
  OK (crpx_likelihood_directions_new (t, data, &(crpx_branch_models){m, NULL, 0}, NULL, rw, &d));
  crpx_substitution_model *jump;
  OK (crpx_substitution_model_new_from_rate_matrix (3, (double[]){0, 0, 0, 0, -1, 1, 0, 0, 0}, pi, &jump));
  OK (crpx_substitution_model_new_length_grid (jump, (double[]){.3, 460}, 2, CRPX_LENGTH_EXACT, CRPX_LENGTH_FLOOR,
                                               &grid));
  OK (crpx_likelihood_evaluate_branch_grid (d, ab, grid, 0, NULL, 2, scores, NULL, NULL));
  SAME (scores[0], 2 * log (1e-100) - .3);
  SAME (scores[1], 2 * log (1e-100) - 460);
  crpx_likelihood_directions_free (d);
  crpx_substitution_model_free (jump);
  crpx_substitution_model_free (grid);
  crpx_character_data_free (data);
  crpx_substitution_model_free (m);
  crpx_tree_free (t);
}

/* Exactly 180 jumps at unit rate. The probability is below DBL_TRUE_MIN. */

static void
rare_path (crpx_likelihood_workspace *w, crpx_reconstruction_workspace *rw)
{
  const size_t k = 182;
  double root[182] = {1}, up[181], down[181] = {0};
  for (size_t i = 0; i < k - 1; ++i) up[i] = 1;
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_ordered (k, up, down, root, &m));
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("(A:1,B:0);", &t, NULL));
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (names, 2, 1, k, (size_t[]){180, 0}, NULL, true, &data));
  crpx_likelihood_options o;
  crpx_likelihood_options_init (&o);
  o.branch_mode = CRPX_BRANCH_FIXED_LOG;
  double a;
  OK (crpx_likelihood_evaluate (t, data, m, &o, w, &a));
  double expected = -1;
  for (size_t i = 2; i <= 180; ++i) expected -= log ((double)i);
  SAME (a, expected);
  crpx_likelihood_binding *binding;
  OK (crpx_likelihood_binding_new (t, data, &binding));
  crpx_log_likelihood_interval bounds;
  OK (crpx_likelihood_evaluate_truncated (binding, m, NULL, 1e-8, w, &bounds));
  assert (bounds.lower == -INFINITY && bounds.upper > a && bounds.upper < 0);
  crpx_likelihood_binding_free (binding);
  crpx_likelihood_reconstruction *r;
  OK (crpx_likelihood_reconstruct_marginals (t, data, m, &o, rw, &r));
  SAME (crpx_likelihood_reconstruction_probabilities (r, crpx_tree_root (t), 0)[0], 1);
  crpx_likelihood_reconstruction_free (r);
  crpx_joint_reconstruction *sample;
  OK (crpx_likelihood_reconstruct_joint_states (t, data, m, &o, true, uniform, NULL, rw, &sample));
  SAME (sample->pattern_log_joint[0], a);
  crpx_joint_reconstruction_free (sample);
  crpx_tree_free (t);
  crpx_character_data_free (data);
  crpx_substitution_model_free (m);
}

/* Centring the F81 generator product preserves derivatives for an extremely
   skewed stationary distribution, even when pi[0] rounds to exactly one. */
static void
skewed_frequencies (crpx_reconstruction_workspace *rw)
{
  crpx_tree *tree;
  crpx_character_data *data;
  crpx_substitution_model *model;
  OK (crpx_tree_new_from_newick ("(A:0,B:0);", &tree, NULL));
  OK (crpx_character_data_new_from_states (names, 2, 1, 2, (size_t[]){0, 0}, NULL, false, &data));
  OK (crpx_substitution_model_new_f81 (2, (double[]){1, 1e-30}, &model));
  crpx_likelihood_directions *d;
  OK (crpx_likelihood_directions_new (tree, data, &(crpx_branch_models){model, NULL, 0}, NULL, rw, &d));
  crpx_branch_score score;
  crpx_node_id child = crpx_tree_first_child (tree, crpx_tree_root (tree));
  OK (crpx_likelihood_evaluate_branch_length (d, child, 0, &score));
  SAME (score.first_derivative, -.5);
  crpx_likelihood_directions_free (d);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
}

int
main (void)
{
  crpx_likelihood_workspace *w;
  crpx_reconstruction_workspace *rw;
  OK (crpx_likelihood_workspace_new (&w));
  OK (crpx_reconstruction_workspace_new (&rw));
  by_branch (w, rw);
  hidden_classes (w, rw);
  dense_and_incremental (w);
  large_ordered (w);
  rare_path (w, rw);
  scaled_bands (w, rw);
  bounded_score (w);
  skewed_frequencies (rw);
  crpx_reconstruction_workspace_free (rw);
  crpx_likelihood_workspace_free (w);
  return 0;
}
