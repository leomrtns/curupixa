/* SPDX-License-Identifier: MIT */
#include "phylogenetics.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define OK(call) assert ((call) == CRPX_OK)
static crpx_node_id
leaf (const crpx_tree *tree, const char *label)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    const char *name = crpx_tree_get_label (tree, (crpx_node_id)i);
    if (name && !strcmp (name, label)) return (crpx_node_id)i;
  }
  assert (0);
  return CRPX_NODE_NONE;
}
static void
map (const crpx_tree *tree, size_t count, crpx_node_id *tips)
{
  for (size_t i = 0; i < count; i++) {
    char name[] = {(char)('A' + i), 0};
    tips[i] = leaf (tree, name);
  }
}
/* Small local paths must survive a long shared root path, including representable paths whose root-distance subtraction overflows. */
static void
check_path_scales (void)
{
  crpx_tree *a, *b;
  double distance;
  OK (crpx_tree_new_from_newick ("((A:1,B:2):1e20,C:1);", &a, NULL));
  OK (crpx_tree_new_from_newick ("((A:2,B:2):1e20,C:1);", &b, NULL));
  OK (crpx_tree_path_difference (a, b, true, &distance));
  assert (distance == 1);
  crpx_tree_free (a);
  crpx_tree_free (b);
  OK (crpx_tree_new_from_newick ("((A:1,B:2):1e308,C:1);", &a, NULL));
  OK (crpx_tree_path_difference (a, a, true, &distance));
  assert (distance == 0);
  OK (crpx_tree_kendall_colijn_distance (a, a, 1, &distance));
  assert (distance == 0);
  crpx_tree_free (a);
  OK (crpx_tree_new_from_newick ("(((A:1,B:2):1e308):1e308);", &a, NULL));
  crpx_distance_matrix_t metric;
  OK (crpx_tree_patristic_matrix (a, NAN, &metric, NULL));
  OK (crpx_distance_matrix_get (metric, 0, 1, &distance));
  assert (distance == 3);
  crpx_distance_matrix_free (metric);
  crpx_tree_free (a);
  /* The same unrooted quartet stored on the internal edge and at its endpoint. */
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):3,(C:4,D:5):6);", &a, NULL));
  OK (crpx_tree_new_from_newick ("[&U](A:1,B:2,(C:4,D:5):9);", &b, NULL));
  OK (crpx_tree_cophenetic_topology_distance (a, b, &distance));
  assert (!distance);
  OK (crpx_tree_cophenetic_length_distance (a, b, &distance));
  assert (!distance);
  OK (crpx_tree_set_rooted (b, true));
  assert (crpx_tree_cophenetic_length_distance (a, b, &distance) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_free (a);
  crpx_tree_free (b);
  /* Ancestors above the selected MRCA do not contribute to its paths. Duplicate selected tips remain invalid. */
  OK (crpx_tree_new_from_newick ("(((A:1,B:2):1e308):1e308,C:1);", &a, NULL));
  crpx_node_id tips[] = {leaf (a, "B"), leaf (a, "A")};
  crpx_tree_comparison *index;
  OK (crpx_tree_comparison_new (a, tips, 2, false, true, &index));
  OK (crpx_tree_comparison_path_difference (index, index, true, &distance));
  assert (distance == 0);
  crpx_tree_comparison_free (index);
  crpx_tree_free (a);
}

static void
check_ou_scales (void)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("[&U]((A:1,B:2):1e20,C:1);", &tree, NULL));
  crpx_node_id tips[] = {leaf (tree, "A"), leaf (tree, "B")};
  crpx_trait_covariance_options options;
  crpx_trait_covariance_options_init (&options);
  options.kind = CRPX_TRAIT_OU_STATIONARY;
  options.alpha = 1;
  crpx_covariance *covariance;
  OK (crpx_phylogenetic_covariance_new (tree, tips, 2, &options, &covariance));
  assert (fabs (covariance->lower[0] * covariance->lower[2] - .5 * exp (-3)) < 1e-14);
  crpx_covariance_free (covariance);
  crpx_gaussian_prediction *prediction;
  OK (crpx_phylogenetic_prediction_new (tree, tips, 2, &options, &prediction));
  size_t nodes = crpx_tree_node_count (tree);
  double *zero = calloc (nodes, sizeof (double)), *means = calloc (nodes, sizeof (double)),
         *variances = calloc (nodes, sizeof (double));
  assert (zero && means && variances);
  double response[] = {1, 3}, observed_zero[] = {0, 0};
  OK (crpx_gaussian_predict (prediction, response, observed_zero, zero, means, variances));
  assert (fabs (means[tips[0]] - 1) < 1e-12 && fabs (means[tips[1]] - 3) < 1e-12 && means[leaf (tree, "C")] == 0);
  free (zero);
  free (means);
  free (variances);
  crpx_gaussian_prediction_free (prediction);
  crpx_tree_free (tree);
  /* Scale alpha and lengths inversely: raw path overflow must not change stationary correlations. */
  OK (crpx_tree_new_from_newick ("(A:1e308,B:1e308);", &tree, NULL));
  tips[0] = leaf (tree, "A");
  tips[1] = leaf (tree, "B");
  options.alpha = 1e-308;
  OK (crpx_phylogenetic_covariance_new (tree, tips, 2, &options, &covariance));
  double diagonal = covariance->lower[0] * covariance->lower[0];
  assert (fabs ((covariance->lower[0] * covariance->lower[2]) / diagonal - exp (-2)) < 1e-12);
  crpx_covariance_free (covariance);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("(A:1,B:1);", &tree, NULL));
  tips[0] = leaf (tree, "A");
  tips[1] = leaf (tree, "B");
  options.alpha = 1e308;
  OK (crpx_phylogenetic_covariance_new (tree, tips, 2, &options, &covariance));
  assert (covariance->lower[0] > 0 && covariance->lower[2] == 0);
  crpx_covariance_free (covariance);
  crpx_tree_free (tree);
  /* A representable covariance can survive exp(-distance) underflow through a large stationary variance. */
  OK (crpx_tree_new (&tree));
  crpx_node_id root, current;
  OK (crpx_tree_add_node (tree, CRPX_NODE_NONE, &root));
  current = root;
  for (size_t i = 0; i < 1000; i++) {
    crpx_node_id next;
    OK (crpx_tree_add_node (tree, current, &next));
    OK (crpx_tree_set_branch_length (tree, next, 1e308));
    current = next;
  }
  tips[0] = current;
  OK (crpx_tree_set_label (tree, current, "A"));
  OK (crpx_tree_add_node (tree, root, tips + 1));
  OK (crpx_tree_set_label (tree, tips[1], "B"));
  OK (crpx_tree_set_branch_length (tree, tips[1], 1e308));
  options.alpha = 1e-308;
  OK (crpx_phylogenetic_covariance_new (tree, tips, 2, &options, &covariance));
  double actual = covariance->lower[0] * covariance->lower[2];
  double expected = exp (log (0.5 / 1e-308) - 1001);
  assert (actual > 0 && fabs (actual / expected - 1) < 1e-11);
  crpx_covariance_free (covariance);
  crpx_tree_free (tree);
}

/* Direct edge walks are independent of the batched coordinate constructor. Exercise shuffled/subset tip orders and both interpretations. */
static double
walk_coordinate (const crpx_tree *tree, crpx_node_id a, crpx_node_id b, bool weighted, bool rooted)
{
  crpx_node_id ancestor;
  OK (crpx_tree_lca (tree, a, b, &ancestor));
  double value = 0;
  for (size_t side = 0; side < 2; side++)
    for (crpx_node_id v = side ? b : a; v != ancestor; v = crpx_tree_parent (tree, v)) {
      double edge = 1;
      if (weighted) OK (crpx_tree_get_branch_length (tree, v, &edge));
      value += edge;
    }
  crpx_node_id first = crpx_tree_first_child (tree, crpx_tree_root (tree));
  crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, first);
  if (!weighted && !rooted && ancestor == crpx_tree_root (tree) && second != CRPX_NODE_NONE &&
      crpx_tree_next_sibling (tree, second) == CRPX_NODE_NONE)
    value--;
  return value;
}
static void
check_coordinate_cases (void)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 715, 0);
  for (size_t trial = 0; trial < 90; trial++) {
    size_t n = 2 + trial % 17, children[34], active[18];
    crpx_node_id tips[18];
    for (size_t i = 0; i < n; i++) active[i] = i;
    for (size_t count = n, next = n; count > 1; count--, next++) {
      uint64_t draw;
      OK (crpx_rng_stream_range (&rng, count, &draw));
      size_t a = active[draw];
      active[draw] = active[count - 1];
      OK (crpx_rng_stream_range (&rng, count - 1, &draw));
      children[2 * (next - n)] = a;
      children[2 * (next - n) + 1] = active[draw];
      active[draw] = next;
    }
    crpx_tree *tree, *peer;
    OK (crpx_tree_new_from_binary_history (n, children, 2 * n - 2, NULL, NULL, &tree));
    size_t at = 0;
    for (crpx_node_id v = 0; v < crpx_tree_node_count (tree); v++) {
      if (v != crpx_tree_root (tree)) OK (crpx_tree_set_branch_length (tree, v, 1 + (v % 7)));
      if (crpx_tree_first_child (tree, v) == CRPX_NODE_NONE) tips[at++] = v;
    }
    for (size_t i = n; i > 1; i--) {
      uint64_t draw;
      OK (crpx_rng_stream_range (&rng, i, &draw));
      crpx_node_id swap = tips[i - 1];
      tips[i - 1] = tips[draw];
      tips[draw] = swap;
    }
    OK (crpx_tree_clone (tree, &peer));
    OK (crpx_tree_swap_subtrees (peer, tips[0], tips[n - 1]));
    OK (crpx_tree_set_branch_length (peer, tips[0], .75));
    size_t count = trial % 2 ? n : (n > 2 ? n - 1 : n);
    for (unsigned rooted = 0; rooted < 2; rooted++)
      for (unsigned weighted = 0; weighted < 2; weighted++) {
        crpx_tree_comparison *x, *y;
        OK (crpx_tree_comparison_new (tree, tips, count, rooted, weighted, &x));
        OK (crpx_tree_comparison_new (peer, tips, count, rooted, weighted, &y));
        long double square = 0;
        for (size_t i = 0; i < count; i++)
          for (size_t j = 0; j < i; j++) {
            double d = walk_coordinate (tree, tips[i], tips[j], weighted, rooted) -
                       walk_coordinate (peer, tips[i], tips[j], weighted, rooted);
            square += (long double)d * d;
          }
        double actual;
        OK (crpx_tree_comparison_path_difference (x, y, weighted, &actual));
        assert (fabs (actual - (double)sqrtl (square)) < 1e-10);
        /* Independent cubic definition for the unrooted extension. */
        double observed;
        crpx_status status = weighted ? crpx_tree_comparison_cophenetic_length (x, y, &observed)
                                      : crpx_tree_comparison_cophenetic_topology (x, y, &observed);
        if (rooted) {
          OK (status);
          OK (crpx_tree_comparison_kendall_colijn (x, y, weighted, &actual));
          assert (observed == actual);
        } else if (count < 3) {
          assert (status == CRPX_ERROR_UNSUPPORTED);
        } else {
          OK (status);
          double delta[18][18] = {{0}};
          for (size_t i = 0; i < count; ++i)
            for (size_t j = 0; j < i; ++j)
              delta[j][i] = delta[i][j] = walk_coordinate (tree, tips[i], tips[j], weighted, false) -
                                          walk_coordinate (peer, tips[i], tips[j], weighted, false);
          double total = 0;
          for (size_t k = 0; k < count; ++k)
            for (size_t i = 0; i < count; ++i)
              for (size_t j = 0; j < i; ++j) if (i != k && j != k) {
                double shared = (delta[i][k] + delta[j][k] - delta[i][j]) / 2;
                total += shared * shared;
              }
          assert (fabs (observed - sqrt (total / count)) < 1e-10);
        }
        crpx_cophenetic_index *u, *v;
        OK (crpx_cophenetic_index_new (tree, tips, count, rooted, weighted, &u));
        OK (crpx_cophenetic_index_new (peer, tips, count, rooted, weighted, &v));
        double streamed;
        assert (crpx_cophenetic_distance (u, v, &streamed) == status);
        if (status == CRPX_OK) assert (fabs (streamed - observed) < 1e-10);
        if (!rooted) {
          double score[18], packed[18];
          OK (crpx_tree_comparison_path_removal_scores (x, y, weighted, packed, count, &streamed));
          assert (fabsl (streamed - sqrtl (square)) < 1e-10);
          OK (crpx_cophenetic_path_removal_scores (u, v, score, count, &streamed));
          assert (fabsl (streamed - sqrtl (square)) < 1e-10);
          for (size_t k = 0; k < count; ++k) {
            long double reduced = 0;
            for (size_t i = 0; i < count; i++)
              for (size_t j = 0; j < i; j++) if (i != k && j != k) {
                double d = walk_coordinate (tree, tips[i], tips[j], weighted, false) -
                           walk_coordinate (peer, tips[i], tips[j], weighted, false);
                reduced += d*d;
              }
            assert (fabs (packed[k] - score[k]) < 1e-10);
            assert (fabs (score[k] - (double)(sqrtl (square)-sqrtl (reduced))) < 1e-10);
          }
        }
        crpx_cophenetic_index_free (u);
        crpx_cophenetic_index_free (v);
        if (count == n) {
          size_t expected;
          crpx_tree_distance_result result;
          OK (crpx_tree_rf_distance (tree, peer, rooted, &expected));
          OK (crpx_tree_comparison_compute_split_distances (x, y, &result));
          assert (result.rf == expected);
        }
        crpx_tree_comparison_free (x);
        crpx_tree_comparison_free (y);
      }
    crpx_tree_free (tree);
    crpx_tree_free (peer);
  }
}

static void
compare_distances (void)
{
  crpx_tree *first, *second, *star;
  OK (crpx_tree_new_from_newick ("((A:1,B:1):1,C:2);", &first, NULL));
  OK (crpx_tree_set_rooted (first, true));
  OK (crpx_tree_new_from_newick ("((A:2,B:1):1,C:2);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  OK (crpx_tree_new_from_newick ("(A:1,B:1,C:1);", &star, NULL));
  OK (crpx_tree_set_rooted (star, true));
  crpx_node_id a[3], b[3], c[3];
  map (first, 3, a);
  map (second, 3, b);
  map (star, 3, c);
  crpx_tree_comparison *x, *y;
  OK (crpx_tree_comparison_new (first, a, 3, true, true, &x));
  OK (crpx_tree_comparison_new (second, b, 3, true, true, &y));
  crpx_tree_distance_result result;
  OK (crpx_tree_comparison_compute_split_distances (x, y, &result));
  assert (!result.rf && result.weighted_rf == 1 && result.branch_score == 1);
  /* Shared preparations, mixed length availability and an incompatible rooting. */
  crpx_tree_comparison *topology, *unrooted;
  OK (crpx_tree_comparison_new (star, c, 3, true, false, &topology));
  OK (crpx_tree_comparison_new (star, c, 3, false, true, &unrooted));
  const crpx_tree_comparison *queries[] = {x, unrooted, y, topology, y};
  crpx_execution_options plan = {.threads = 2, .block_size = 1};
  crpx_status statuses[5];
  crpx_tree_distance_result results[5];
  results[1].rf = 123;
  OK (crpx_tree_comparison_compute_split_distances_batch (NULL, NULL, 0, NULL, NULL, NULL));
  assert (crpx_tree_comparison_compute_split_distances_batch (x, queries, 5, results, &plan, statuses)
          == CRPX_ERROR_INVALID_ARGUMENT);
  assert (statuses[0] == CRPX_OK && !results[0].rf && results[0].weighted_rf == 0);
  assert (statuses[1] == CRPX_ERROR_INVALID_ARGUMENT && results[1].rf == 123);
  assert (statuses[3] == CRPX_OK && results[3].rf == 1 && isnan (results[3].weighted_rf));
  for (size_t i = 2; i <= 4; i += 2)
    assert (statuses[i] == CRPX_OK && results[i].weighted_rf == 1 && results[i].branch_score == 1);
  OK (crpx_tree_comparison_compute_split_distances_batch (x, queries + 2, 3, results, NULL, NULL));
  assert (results[0].branch_score == 1 && isnan (results[1].branch_score));
  crpx_tree_comparison_free (topology);
  crpx_tree_comparison_free (unrooted);
  double value;
  OK (crpx_tree_comparison_kendall_colijn (x, y, 0, &value));
  assert (value == 0);
  OK (crpx_tree_comparison_kendall_colijn (x, y, 1, &value));
  assert (value == 1);
  OK (crpx_tree_comparison_path_difference (x, y, true, &value));
  assert (fabs (value - sqrt (2)) < 1e-12);
  crpx_tree_comparison_free (x);
  crpx_tree_comparison_free (y);
  crpx_triplet_counts counts;
  OK (crpx_tree_triplet_distance (first, a, second, b, 3, &counts));
  assert (counts.resolved_agreement == 1);
  OK (crpx_tree_triplet_distance (first, a, star, c, 3, &counts));
  assert (counts.first_resolved_only == 1);
  crpx_tree_free (first);
  crpx_tree_free (second);
  crpx_tree_free (star);
  /* Equivalent unrooted storage roots combine their incident lengths. */
  OK (crpx_tree_new_from_newick ("((A:1,B:1):2,(C:1,D:1):3);", &first, NULL));
  OK (crpx_tree_set_rooted (first, true));
  OK (crpx_tree_new_from_newick ("(A:1,B:1,(C:1,D:1):5);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  OK (crpx_tree_compute_weighted_split_distances (first, second, false, &result));
  assert (!result.rf && result.weighted_rf == 0 && result.branch_score == 0);
  OK (crpx_tree_path_difference (first, second, false, &value));
  assert (value == 0);
  crpx_tree_free (second);
  OK (crpx_tree_new_from_newick ("((A:1,C:1):2,(B:1,D:1):3);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  OK (crpx_tree_compute_weighted_split_distances (first, second, false, &result));
  assert (result.rf == 2 && result.weighted_rf == 10);
  assert (fabs (result.branch_score - sqrt (50)) < 1e-12);
  size_t rf;
  OK (crpx_tree_rf_distance (first, second, false, &rf));
  assert (rf == result.rf);
  crpx_tree_free (second);
  OK (crpx_tree_new_from_newick ("(A:1,B:1,C:1,E:1);", &second, NULL));
  OK (crpx_tree_set_rooted (second, true));
  assert (crpx_tree_compute_weighted_split_distances (first, second, false, &result) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_free (first);
  crpx_tree_free (second);
}
static void
regression (void)
{
  double identity[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
  double design[] = {1, 0, 1, 1, 1, 2, 1, 3}, response[] = {1, 2, 2, 4};
  crpx_covariance *covariance;
  crpx_regression_workspace *workspace;
  crpx_regression_result *result;
  OK (crpx_covariance_new (identity, 4, &covariance));
  OK (crpx_regression_workspace_new (&workspace));
  OK (crpx_gaussian_regression_fit (covariance, design, 2, response, false, workspace, &result));
  assert (fabs (result->coefficients[0] - .9) < 1e-12 && fabs (result->coefficients[1] - .9) < 1e-12);
  assert (fabs (result->residual_sum_squares - .7) < 1e-12 && fabs (result->variance - .175) < 1e-12);
  assert (fabs (result->coefficient_covariance[0] - .1225) < 1e-12);
  crpx_regression_result_free (result);
  crpx_covariance *correlated;
  double matrix[] = {2, 1, 0, 1, 2, 1, 0, 1, 2}, intercept[] = {1, 1, 1}, observed[] = {1, 2, 4};
  OK (crpx_covariance_new (matrix, 3, &correlated));
  OK (crpx_gaussian_regression_fit (correlated, intercept, 1, observed, false, workspace, &result));
  assert (fabs (result->coefficients[0] - 2.5) < 1e-12);
  assert (fabs (result->residual_sum_squares - 2.5) < 1e-12);
  assert (fabs (result->coefficient_covariance[0] - 5.0 / 6) < 1e-12);
  crpx_regression_result_free (result);
  crpx_covariance_free (correlated);
  crpx_regression_workspace_free (workspace);
  crpx_covariance_free (covariance);
}
static void
gaussian_predictions (void)
{
  crpx_tree *tree;
  crpx_node_id tips[2];
  OK (crpx_tree_new_from_newick ("(A:1,B:1);", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, true));
  map (tree, 2, tips);
  crpx_trait_covariance_options options;
  crpx_trait_covariance_options_init (&options);
  options.kind = CRPX_TRAIT_OU_STATIONARY;
  options.alpha = 1;
  crpx_gaussian_prediction *prediction;
  OK (crpx_phylogenetic_prediction_new (tree, tips, 2, &options, &prediction));
  double response[] = {1, 3}, observed_mean[] = {0, 0}, target_mean[] = {0, 0, 0}, means[3], variances[3];
  OK (crpx_gaussian_predict (prediction, response, observed_mean, target_mean, means, variances));
  double gain = exp (-1) / (1 + exp (-2));
  assert (fabs (means[0] - 4 * gain) < 1e-12 && fabs (variances[0] - (.5 - gain * exp (-1))) < 1e-12);
  assert (fabs (means[tips[0]] - 1) < 1e-12 && fabs (means[tips[1]] - 3) < 1e-12);
  crpx_gaussian_prediction_free (prediction);
  crpx_tree_free (tree);
  double identity[16] = {.1, 0, 0, 0, 0, .1, 0, 0, 0, 0, .1, 0, 0, 0, 0, .1};
  double design[] = {1, 1, 1, 1};
  uint8_t binary[] = {0, 0, 1, 1};
  crpx_covariance *covariance;
  crpx_regression_workspace *workspace;
  crpx_logistic_result *result;
  OK (crpx_covariance_new (identity, 4, &covariance));
  OK (crpx_regression_workspace_new (&workspace));
  OK (crpx_logistic_mixed_fit_pql (covariance, design, 1, binary, 1e-10, 100, workspace, &result));
  assert (fabs (result->coefficients[0]) < 1e-10);
  for (size_t i = 0; i < 4; i++) assert (fabs (binary[i] - result->probabilities[i] - result->latent[i] / .1) < 1e-8);
  crpx_logistic_result_free (result);
  crpx_regression_workspace_free (workspace);
  crpx_covariance_free (covariance);
}
static void
quasi (void)
{
  crpx_quasi_sequence *sequence;
  double point[8];
  OK (crpx_quasi_sequence_new (CRPX_QUASI_SOBOL, 2, &sequence));
  const double expected[4][2] = {{.5, .5}, {.75, .25}, {.25, .75}, {.375, .375}};
  for (size_t i = 0; i < 4; i++) {
    OK (crpx_quasi_sequence_next (sequence, point, 8));
    assert (point[0] == expected[i][0] && point[1] == expected[i][1]);
  }
  OK (crpx_quasi_sequence_seek (sequence, 2));
  OK (crpx_quasi_sequence_next (sequence, point, 8));
  assert (point[0] == .75);
  crpx_quasi_sequence_free (sequence);
  OK (crpx_quasi_sequence_new (CRPX_QUASI_HALTON, 2, &sequence));
  OK (crpx_quasi_sequence_next (sequence, point, 8));
  assert (point[0] == .5 && fabs (point[1] - 1.0 / 3) < 1e-16);
  crpx_quasi_sequence_free (sequence);
  assert (crpx_quasi_sequence_new (CRPX_QUASI_SOBOL, 9, &sequence) == CRPX_ERROR_UNSUPPORTED && !sequence);
}
/* Brute-force all disjoint path pairings on four tips; no dynamic programming. */
static void
enumerate_pairs (const unsigned *states, uint64_t paths[4][4], unsigned remaining, uint64_t used, size_t pairs,
                 size_t support, crpx_pairing_result *best)
{
  if (!remaining) {
    if (pairs > best->pairs) *best = (crpx_pairing_result){pairs, support, support, 4};
    else if (pairs == best->pairs) {
      if (support < best->supporting_minimum) best->supporting_minimum = support;
      if (support > best->supporting_maximum) best->supporting_maximum = support;
    }
    return;
  }
  unsigned first = 0;
  while (!(remaining & (1u << first))) first++;
  remaining &= ~(1u << first);
  enumerate_pairs (states, paths, remaining, used, pairs, support, best);
  for (unsigned second = first + 1; second < 4; second++)
    if ((remaining & (1u << second)) && (states[first] ^ states[second]) == 3 && !(used & paths[first][second]))
      enumerate_pairs (states, paths, remaining & ~(1u << second), used | paths[first][second], pairs + 1,
                       support + (states[first] == 0 || states[first] == 3), best);
}
static void
association (void)
{
  crpx_tree *tree;
  crpx_node_id tips[4];
  crpx_association_workspace *workspace;
  OK (crpx_tree_new_from_newick ("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, true));
  map (tree, 4, tips);
  uint64_t paths[4][4] = {{0}};
  for (size_t i = 0; i < 4; i++)
    for (size_t j = i + 1; j < 4; j++) {
      crpx_node_id ancestor;
      OK (crpx_tree_lca (tree, tips[i], tips[j], &ancestor));
      for (crpx_node_id x = tips[i]; x != ancestor; x = crpx_tree_parent (tree, x)) paths[i][j] |= UINT64_C (1) << x;
      for (crpx_node_id x = tips[j]; x != ancestor; x = crpx_tree_parent (tree, x)) paths[i][j] |= UINT64_C (1) << x;
    }
  OK (crpx_association_workspace_new (&workspace));
  for (unsigned code = 0; code < 256; code++) {
    uint8_t first[4], second[4];
    unsigned states[4];
    for (unsigned i = 0; i < 4; i++) {
      states[i] = (code >> (2 * i)) & 3;
      first[i] = (uint8_t)(states[i] >> 1);
      second[i] = (uint8_t)(states[i] & 1);
    }
    crpx_pairing_result result, oracle = {0, SIZE_MAX, 0, 4};
    enumerate_pairs (states, paths, 15, 0, 0, 0, &oracle);
    OK (crpx_trait_maximise_contrasting_pairs (tree, tips, 4, first, second, workspace, &result));
    assert (result.pairs == oracle.pairs && result.supporting_minimum == oracle.supporting_minimum &&
            result.supporting_maximum == oracle.supporting_maximum);
  }
  uint8_t clumped[] = {0, 0, 1, 1}, dispersed[] = {0, 1, 0, 1};
  double a, b, d;
  OK (crpx_trait_compute_binary_dispersion (tree, tips, 4, clumped, workspace, &a));
  assert (a == 1);
  OK (crpx_trait_compute_binary_dispersion (tree, tips, 4, dispersed, workspace, &b));
  assert (b == 2);
  OK (crpx_trait_compute_d_statistic (a, a, b, &d));
  assert (d == 0);
  OK (crpx_trait_compute_d_statistic (b, a, b, &d));
  assert (d == 1);
  crpx_association_workspace_free (workspace);
  crpx_tree_free (tree);
}
/* A repeated species, a zero terminal edge, a polytomy and a crossed site effect.
   Compare the elimination path against explicit covariance matrices and independent GLS. */
static void
mixed_trees (void)
{
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("((A:0,B:1):2,C:3,D:1):8;", &tree, NULL));
  crpx_node_id ids[4], order[6];
  map (tree, 4, ids);
  size_t observation[] = {0, 0, 1, 2, 2, 3}, site[] = {0, 1, 1, 1, 0, 0};
  crpx_node_id tips[6];
  for (size_t i = 0; i < 6; i++) tips[i] = ids[observation[i]];
  double y[] = {1, 2, 4, 1, 3, 6}, x[] = {1, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1}, scales[] = {.7, .25};
  crpx_regression_data data = {6, 2, x, y, NULL, NULL, NULL};
  crpx_random_term term = {2, site, NULL, NULL};
  crpx_trait_covariance_options trait;
  crpx_trait_covariance_options_init (&trait);
  trait.lambda = .8;
  crpx_regression_workspace *work;
  OK (crpx_regression_workspace_new (&work));
  crpx_mixed_plan *plan = NULL;
  for (int ou = 0; ou < 2; ou++) {
    if (ou) {
      OK (crpx_tree_set_rooted (tree, false));
      assert (crpx_phylogenetic_mixed_plan_new (tree, tips, 6, &trait, NULL, 0, NULL, &plan) ==
                  CRPX_ERROR_UNSUPPORTED &&
              !plan);
      trait.kind = CRPX_TRAIT_OU_STATIONARY;
      trait.alpha = .3;
    }
    OK (crpx_phylogenetic_mixed_plan_new (tree, tips, 6, &trait, &term, 1, order, &plan));
    crpx_covariance *c, *dense;
    OK (crpx_phylogenetic_covariance_new (tree, ids, 4, &trait, &c));
    double matrix[36];
    for (size_t i = 0; i < 6; i++)
      for (size_t j = 0; j < 6; j++) {
        double cov = 0;
        for (size_t k = 0; k < 4; k++) cov += c->lower[4 * observation[i] + k] * c->lower[4 * observation[j] + k];
        matrix[6 * i + j] = (i == j) + scales[0] * scales[0] * cov + scales[1] * scales[1] * (site[i] == site[j]);
      }
    crpx_covariance_free (c);
    OK (crpx_covariance_new (matrix, 6, &dense));
    for (int reml = 0; reml < 2; reml++) {
      crpx_mixed_options opt;
      crpx_mixed_options_init (&opt, CRPX_GLM_GAUSSIAN);
      opt.reml = reml != 0;
      crpx_regression_result *gls;
      crpx_mixed_result *mixed;
      OK (crpx_gaussian_regression_fit (dense, x, 2, y, opt.reml, work, &gls));
      OK (crpx_mixed_score_at_scales (plan, &data, &opt, NULL, scales, &mixed));
      assert (fabs (gls->log_likelihood - mixed->log_likelihood) < 1e-10);
      assert (fabs (gls->variance - mixed->variance) < 1e-10);
      for (size_t i = 0; i < 6; i++) {
        size_t j = 0;
        while (j < 6 && order[j] != tips[i]) j++;
        assert (j < 6);
        assert (fabs (mixed->random_effects[j] + mixed->random_effects[6 + site[i]] - mixed->latent[i]) < 1e-10);
      }
      crpx_mixed_result_free (mixed);
      crpx_regression_result_free (gls);
    }
    crpx_covariance_free (dense);
    crpx_mixed_plan_free (plan);
  }
  crpx_regression_workspace_free (work);
  /* Equivalent OU paths with a different storage root. Plans own all process arrays. */
  crpx_mixed_plan *alternate;
  OK (crpx_phylogenetic_mixed_plan_new (tree, tips, 6, &trait, NULL, 0, NULL, &plan));
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick ("(A:0,B:1,(C:3,D:1):2);", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, false));
  map (tree, 4, ids);
  for (size_t i = 0; i < 6; i++) tips[i] = ids[observation[i]];
  OK (crpx_phylogenetic_mixed_plan_new (tree, tips, 6, &trait, NULL, 0, NULL, &alternate));
  crpx_mixed_plan *invalid;
  OK (crpx_tree_clear_branch_length (tree, ids[2]));
  OK (crpx_phylogenetic_mixed_plan_new (tree, tips, 6, &trait, NULL, 0, NULL, &invalid));
  crpx_mixed_plan_free (invalid);
  crpx_tree_free (tree);
  crpx_mixed_options opt;
  crpx_mixed_options_init (&opt, CRPX_GLM_BINOMIAL);
  double binary[] = {0, 1, 1, 0, 0, 1}, beta[] = {-.1, .4};
  data.response = binary;
  crpx_mixed_result *a, *b;
  OK (crpx_mixed_score_at_scales (plan, &data, &opt, beta, scales, &a));
  OK (crpx_mixed_score_at_scales (alternate, &data, &opt, beta, scales, &b));
  assert (fabs (a->log_likelihood - b->log_likelihood) < 1e-9);
  for (size_t i = 0; i < 6; i++) assert (fabs (a->latent[i] - b->latent[i]) < 1e-9);
  crpx_mixed_result_free (a);
  crpx_mixed_result_free (b);
  crpx_mixed_plan_free (plan);
  crpx_mixed_plan_free (alternate);
}

static void
check_distance_value (double actual, double expected)
{ assert (fabs (actual - expected) <= 1e-10 * fmax (1, fabs (expected))); }
static void
check_h_and_cophenetic (void)
{
  const char *texts[] = {"(A:1,B:3,(C:2,(D:4,E:6):7):5);", "(D:4,B:3,E:6,A:1,C:2);", "(A:1,B:3,(C:2,(D:4,E:6):5):7);",
                         "((E:6,D:4):3,(C:2,(B:3,A:1):5):4);"};
  crpx_tree *trees[4];
  crpx_tree_comparison *prepared[4];
  crpx_node_id tips[5];
  for (size_t i = 0; i < 4; ++i) {
    OK (crpx_tree_new_from_newick (texts[i], trees + i, NULL));
    map (trees[i], 5, tips);
    OK (crpx_tree_comparison_new (trees[i], tips, 5, false, true, prepared + i));
  }
  /* Against a star both internal splits are matched to empty rows. These endpoint
     measurements were enumerated on paper, excluding the focal edge in each case. */
  const double sides[][4] = {
      {4, 19, 10, 11}, {2, 19. / 3, 5, 11. / 3}, {2, 26. / 3, 5, 16. / 3}, {1, 2, 4, 2}, {3, 13, 6, 8}, {1, 2, 4, 2},
      {3, 7, 6, 5}};
  for (unsigned mode = 0; mode <= CRPX_H_LONGEST_ADJACENT_BRANCH; ++mode) {
    double cost, bound, expected = 4 + 74;
    for (size_t i = 0; i < 4; ++i) expected += sides[mode][i] * sides[mode][i];
    OK (crpx_tree_comparison_split_matching_h_distance (prepared[0], prepared[1], 1, mode, 1, &cost, &bound));
    check_distance_value (cost, expected);
    assert (cost <= bound);
    OK (crpx_tree_comparison_split_matching_h_distance (prepared[1], prepared[0], 1, mode, 1, &cost, NULL));
    check_distance_value (cost, expected);
    OK (crpx_tree_comparison_split_matching_h_distance (prepared[0], prepared[3], 1, mode, 1, &cost, NULL));
    check_distance_value (cost, 0);
  }
  /* Both trees have the same two splits. Exchanging their partners costs two membership
     differences, while insisting on identical partners costs eight in squared length. */
  double cost;
  OK (crpx_tree_comparison_split_matching_h_distance (prepared[0], prepared[2], 1, CRPX_H_MEAN_TIP_PATH, 0, &cost,
                                                      NULL));
  check_distance_value (cost, 2);
  for (size_t rooted = 0; rooted <= 1; ++rooted) {
    crpx_tree_comparison *a, *b;
    crpx_cophenetic_endpoints endpoints, bounds;
    map (trees[0], 5, tips);
    OK (crpx_tree_comparison_new (trees[0], tips, 5, rooted, true, &a));
    map (trees[1], 5, tips);
    OK (crpx_tree_comparison_new (trees[1], tips, 5, rooted, true, &b));
    OK (crpx_tree_comparison_cophenetic_endpoints (a, b, &endpoints, &bounds));
    OK (crpx_tree_comparison_cophenetic_topology (a, b, &cost));
    check_distance_value (cost, endpoints.topology);
    OK (crpx_tree_comparison_cophenetic_length (a, b, &cost));
    check_distance_value (cost, endpoints.length);
    assert (bounds.topology >= endpoints.topology && bounds.length >= endpoints.length);
    if (rooted)
      assert (crpx_tree_comparison_split_matching_h_distance (a, b, 0, CRPX_H_MEAN_TIP_PATH, 0, &cost, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT);
    crpx_tree_comparison_free (a);
    crpx_tree_comparison_free (b);
  }
  for (size_t i = 0; i < 4; ++i) {
    crpx_tree_comparison_free (prepared[i]);
    crpx_tree_free (trees[i]);
  }
}

int
main (void)
{
  check_h_and_cophenetic ();
  mixed_trees ();
  compare_distances ();
  check_path_scales ();
  check_ou_scales ();
  check_coordinate_cases ();
  regression ();
  gaussian_predictions ();
  quasi ();
  association ();
  puts ("comparative extensions passed");
  return 0;
}
