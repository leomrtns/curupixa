/* SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "site_models.h"
#include <assert.h>
#include <math.h>
#define OK(call) assert ((call) == CRPX_OK)

static void
near (double a, double b)
{ assert (fabs (a - b) < 5e-11 * (1 + fabs (b))); }

static const char *const taxa[] = {"A", "B", "C"};

/* Enumerate the 16 root-and-tip assignments under each category on a star.
   The filter applies to latent states even if the observations are uncertain. */
static void
enumerate (const crpx_tree *tree, const crpx_character_data *data, const crpx_site_category *categories,
           const unsigned char *exclude, const crpx_likelihood_options *options, crpx_site_likelihood_workspace *w)
{
  crpx_node_id tips[3], root = crpx_tree_root (tree);
  OK (crpx_character_data_map_tips (data, tree, tips, 3));
  double score;
  OK (crpx_site_likelihood_evaluate (tree, data, categories, 2, exclude, options, w, &score));
  assert (!crpx_site_likelihood_node_probabilities (w, root, 0));
  double counted;
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, exclude ? 4 : 0, &counted));
  double asr_score;
  OK (crpx_site_likelihood_reconstruct_marginals (tree, data, categories, 2, exclude, options, w, &asr_score));
  near (score, asr_score);
  size_t count;
  const double *logs = crpx_site_likelihood_get_pattern_log_likelihoods (w, &count);
  assert (count == 3 && logs && !crpx_site_likelihood_category_probabilities (w, count));
  double total = 0, joint = 0, keep = 0;
  for (size_t p = 0; p < count; ++p) {
    keep = 0;
    const double *obs = crpx_character_data_get_tip_likelihoods (data) + p * 6;
    double likelihood = 0, classes[2] = {0}, marginal[4][2] = {{0}};
    for (size_t c = 0; c < 2; ++c) {
      const crpx_site_category *cat = categories + c;
      double matrices[3][4];
      for (size_t t = 0; t < 3; ++t) {
        double length;
        if (options->edge_values) length = options->edge_values[tips[t]];
        else if (options->branch_mode == CRPX_BRANCH_SITEWISE_EXPONENTIAL) length = options->mean_branch_length;
        else OK (crpx_tree_get_branch_length (tree, tips[t], &length));
        OK (crpx_substitution_model_compute_transition_matrix (cat->model, cat->rate * length, options->branch_mode,
                                                               matrices[t], 4));
      }
      for (size_t bits = 0; bits < 16; ++bits) {
        if (exclude && ((!(bits & 7) && exclude[0]) || ((bits & 7) == 7 && exclude[1]))) continue;
        size_t parent = bits >> 3;
        double prob = cat->weight / (categories[0].weight + categories[1].weight) *
                      crpx_substitution_model_frequencies (cat->model)[parent];
        double evidence = 1;
        for (size_t t = 0; t < 3; ++t) {
          size_t x = (bits >> t) & 1;
          prob *= matrices[t][2 * parent + x];
          evidence *= obs[2 * t + x];
        }
        keep += prob;
        likelihood += prob * evidence;
        classes[c] += prob * evidence;
        marginal[root][parent] += prob * evidence;
        for (size_t t = 0; t < 3; ++t) marginal[tips[t]][(bits >> t) & 1] += prob * evidence;
      }
    }
    near (log (keep), crpx_site_likelihood_log_retention (w));
    near (logs[p], log (likelihood / keep));
    total += crpx_character_data_pattern_weights (data)[p] * logs[p];
    joint += crpx_character_data_pattern_weights (data)[p] * log (likelihood);
    const double *post = crpx_site_likelihood_category_probabilities (w, p);
    for (size_t c = 0; c < 2; ++c) near (post[c], classes[c] / likelihood);
    for (crpx_node_id n = 0; n < 4; ++n) {
      const double *states = crpx_site_likelihood_node_probabilities (w, n, p);
      for (size_t x = 0; x < 2; ++x) near (states[x], marginal[n][x] / likelihood);
    }
  }
  near (score, total);
  near (counted, exclude ? joint + 4 * log1p (-keep) : joint);
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 0, &counted));
  near (counted, joint);
  if (exclude) {
    OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 2, &counted));
    near (counted, joint + 2 * log1p (-keep));
  } else {
    assert (crpx_site_likelihood_evaluate_with_omitted_count (w, 2, &counted) == CRPX_ERROR_INVALID_ARGUMENT);
    near (counted, joint);
  }
  assert (logs == crpx_site_likelihood_get_pattern_log_likelihoods (w, NULL));
}

static void
compare (crpx_site_likelihood_workspace *w)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&R] (B:0.1,C:0.4,A:0.3);", &tree, NULL));
  const double tips[] = {1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 2, 3, 1, 4, 1, 0.1, 1, 0, 0, 1, 1, 0};
  const size_t weights[] = {2, 0, 3, 1};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_tip_likelihoods (taxa, 3, 4, 2, tips, weights, true, &data));
  crpx_substitution_model *m, *f;
  const double pi[] = {0.9, 0.1};
  OK (crpx_substitution_model_new_poisson (2, &m));
  OK (crpx_substitution_model_new_f81 (2, pi, &f));
  crpx_site_category categories[] = {{m, 0.25, 1}, {f, 2, 4}};
  const unsigned char variable[] = {1, 1}, present[] = {1, 0}, invalid[] = {0, 2};
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  enumerate (tree, data, categories, NULL, &options, w);
  enumerate (tree, data, categories, variable, &options, w);
  OK (crpx_tree_unroot (tree));
  enumerate (tree, data, categories, present, &options, w);
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  enumerate (tree, data, categories, variable, &options, w);
  double edges[] = {.5, .1, .25, .6};
  edges[crpx_tree_root (tree)] = NAN;
  options.edge_count = 4;
  options.edge_values = edges;
  enumerate (tree, data, categories, present, &options, w);
  options.branch_mode = CRPX_BRANCH_FIXED;
  enumerate (tree, data, categories, variable, &options, w);
  double score = 4;
  options.edge_count = 3;
  assert (crpx_site_likelihood_evaluate (tree, data, categories, 2, NULL, &options, w, &score) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_site_likelihood_evaluate (tree, data, categories, 2, invalid, NULL, w, &score) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  assert (score == 4 && isnan (crpx_site_likelihood_log_retention (w)));
  assert (crpx_site_likelihood_evaluate_with_omitted_count (w, 1, &score) == CRPX_ERROR_INVALID_ARGUMENT && score == 4);
  assert (!crpx_site_likelihood_get_pattern_log_likelihoods (w, NULL));
  categories[0].weight = 0;
  assert (crpx_site_likelihood_evaluate (tree, data, categories, 2, NULL, NULL, w, &score) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_site_categories_init_gamma (m, 1, 2, categories));
  near (categories[0].rate, 1 - log (2.0));
  near (categories[1].rate, 1 + log (2.0));
  near (categories[0].weight, 0.5);
  crpx_likelihood_options_init (&options);
  enumerate (tree, data, categories, variable, &options, w);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  crpx_substitution_model_free (m);
  crpx_substitution_model_free (f);
}

/* With one very short branch, variation requires a flip on that branch.
   This forces the positive fallback in both the numerator and denominator. */
static void
rare (crpx_site_likelihood_workspace *w)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("(A:0,B:1e-16);", &tree, NULL));
  crpx_substitution_model *model;
  OK (crpx_substitution_model_new_poisson (2, &model));
  crpx_site_category category = {model, 1, 1};
  const unsigned char variable[] = {1, 1};
  const size_t states[] = {0, SIZE_MAX};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (taxa, 2, 1, 2, states, NULL, true, &data));
  double score;
  OK (crpx_site_likelihood_reconstruct_marginals (tree, data, &category, 1, variable, NULL, w, &score));
  near (score, -log (2.0));
  near (crpx_site_likelihood_log_retention (w), log (1e-16));
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 1000000000, &score));
  near (score, log (0.5e-16) + 1e9 * log1p (-1e-16));
  crpx_node_id tips[2];
  OK (crpx_character_data_map_tips (data, tree, tips, 2));
  near (crpx_site_likelihood_node_probabilities (w, tips[1], 0)[1], 1);
  OK (crpx_tree_set_branch_length (tree, tips[1], 0));
  assert (crpx_site_likelihood_evaluate (tree, data, &category, 1, variable, NULL, w, &score) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_tree_set_branch_length (tree, tips[1], 0.5));
  crpx_character_data_free (data);
  const size_t constant[] = {0, 0};
  OK (crpx_character_data_new_from_states (taxa, 2, 1, 2, constant, NULL, true, &data));
  OK (crpx_site_likelihood_evaluate (tree, data, &category, 1, variable, NULL, w, &score));
  assert (score == -INFINITY && !crpx_site_likelihood_category_probabilities (w, 0));
  assert (crpx_site_likelihood_reconstruct_marginals (tree, data, &category, 1, variable, NULL, w, &score) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  crpx_character_data_free (data);
  OK (crpx_tree_unroot (tree));
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  OK (crpx_character_data_new_from_states (taxa, 2, 1, 2, states, NULL, true, &data));
  assert (crpx_site_likelihood_evaluate (tree, data, &category, 1, NULL, &options, w, &score) ==
          CRPX_ERROR_UNSUPPORTED);
  options.collapse_binary_root = true;
  category.rate = 3;
  options.root_edge_value = 0.2;
  OK (crpx_site_likelihood_evaluate (tree, data, &category, 1, variable, &options, w, &score));
  near (exp (crpx_site_likelihood_log_retention (w)), 0.6 / (1 + 2 * 0.6));
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  crpx_substitution_model_free (model);
}

/* The first process cannot reach state 2. Observing state 2 rules out that
   category, but the process still contributes to the retention probability. */
static void
impossible_category (crpx_site_likelihood_workspace *w)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&R] (A:0.2,B:0.3,C:0.5);", &tree, NULL));
  const double generator[] = {-1, 1, 0, 0, 0, 0, 0, 0, 0}, root[] = {1, 0, 0};
  crpx_substitution_model *directed, *equal;
  OK (crpx_substitution_model_new_from_rate_matrix (3, generator, root, &directed));
  OK (crpx_substitution_model_new_poisson (3, &equal));
  crpx_site_category categories[] = {{directed, 1, 3}, {equal, 1, 1}};
  const unsigned char variable[] = {1, 1, 1};
  const size_t values[] = {2, 1, 0};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (taxa, 3, 1, 3, values, NULL, true, &data));
  double score, single, expected[3];
  OK (crpx_site_likelihood_reconstruct_marginals (tree, data, categories + 1, 1, variable, NULL, w, &single));
  double keep = exp (crpx_site_likelihood_log_retention (w));
  const double *p = crpx_site_likelihood_node_probabilities (w, crpx_tree_root (tree), 0);
  for (size_t i = 0; i < 3; ++i) expected[i] = p[i];
  double directed_keep = 1 - exp (-1) - (1 - exp (-0.2)) * (1 - exp (-0.3)) * (1 - exp (-0.5));
  double total = (keep + 3 * directed_keep) / 4;
  OK (crpx_site_likelihood_reconstruct_marginals (tree, data, categories, 2, variable, NULL, w, &score));
  near (crpx_site_likelihood_log_retention (w), log (total));
  near (score, single + log (keep / (4 * total)));
  near (crpx_site_likelihood_category_probabilities (w, 0)[0], 0);
  p = crpx_site_likelihood_node_probabilities (w, crpx_tree_root (tree), 0);
  for (size_t i = 0; i < 3; ++i) near (p[i], expected[i]);
  /* An excluded constant in state 2 is impossible under the directed process. */
  const unsigned char only_two[] = {0, 0, 1};
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.branch_mode = CRPX_BRANCH_FIXED_LOG;
  crpx_character_data *empty;
  OK (crpx_character_data_new_from_states (taxa, 3, 0, 3, NULL, NULL, false, &empty));
  OK (crpx_site_likelihood_evaluate (tree, empty, categories, 1, only_two, &options, w, &score));
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 0, &score));
  near (score, 0);
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 1, &score));
  assert (score == -INFINITY);
  crpx_character_data_free (empty);
  OK (crpx_tree_unroot (tree));
  assert (crpx_site_likelihood_evaluate (tree, data, categories, 2, variable, NULL, w, &score) ==
          CRPX_ERROR_UNSUPPORTED);
  crpx_tree_free (tree);
  crpx_character_data_free (data);
  crpx_substitution_model_free (directed);
  crpx_substitution_model_free (equal);
}

/* For a very rare excluded assignment the retention rounds to one. A direct
   log probability distinguishes this case from a structural zero. */
static void
rare_exclusion (crpx_site_likelihood_workspace *w)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("(A:1,B:1,C:1);", &tree, NULL));
  crpx_substitution_model *m;
  OK (crpx_substitution_model_new_f81 (2, (double[]){1e-120, 1}, &m));
  crpx_site_category category = {m, 1, 1};
  const unsigned char exclude[] = {1, 0};
  crpx_character_data *data;
  OK (crpx_character_data_new_from_states (taxa, 3, 1, 2, (size_t[]){1, 1, 1}, NULL, false, &data));
  double score;
  OK (crpx_site_likelihood_evaluate (tree, data, &category, 1, exclude, NULL, w, &score));
  near (score, 0);
  OK (crpx_site_likelihood_evaluate_with_omitted_count (w, 2, &score));
  near (score, 2 * 3 * log (1e-120));
  crpx_tree_free (tree);
  crpx_character_data_free (data);
  crpx_substitution_model_free (m);
}

int
main (void)
{
  crpx_site_likelihood_workspace *w;
  OK (crpx_site_likelihood_workspace_new (&w));
  compare (w);
  rare (w);
  impossible_category (w);
  rare_exclusion (w);
  crpx_site_likelihood_workspace_free (w);
  return 0;
}
