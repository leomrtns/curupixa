/* SPDX-License-Identifier: MIT */
#include "inference.h"
#include "clock.h"
#include "random_stream.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <pthread.h>
#include <string.h>

#define OK(call) assert ((call) == CRPX_OK)

static double
uniform (void *state)
{ return crpx_rng_stream_double (state); }

static double
bad_uniform (void *state)
{ return *(double *)state; }

static void
close_value (double observed, double expected, double tolerance)
{ assert (fabs (observed - expected) <= tolerance); }

static double
three_to_one (double time)
{
  double changed = -expm1 (-time);
  return changed * changed * (3 - changed) / 2;
}

static void
check_probabilities (void)
{
  const double durations[] = {0, 1e-8, .01, .2, .999999999, 1, 1.000000001, 2, 40};
  for (size_t t = 0; t < sizeof (durations) / sizeof (*durations); ++t) {
    double time = durations[t], p[65], logs[65];
    OK (crpx_coalescent_compute_lineage_count_probabilities (2, time, 1, false, p, 3));
    close_value (p[0], 0, 0);
    close_value (p[1], -expm1 (-time), 3e-15);
    close_value (p[2], exp (-time), 3e-15);
    OK (crpx_coalescent_compute_lineage_count_probabilities (3, time, 1, false, p, 4));
    close_value (p[1], three_to_one (time), 4e-15);
    close_value (p[2], 1.5 * exp (-time) * -expm1 (-2 * time), 4e-15);
    close_value (p[3], exp (-3 * time), 4e-15);
    for (size_t n = 4; n <= 64; n *= 2) {
      OK (crpx_coalescent_compute_lineage_count_probabilities (n, time, 1, false, p, 65));
      OK (crpx_coalescent_compute_lineage_count_probabilities (n, time, 1, true, logs, 65));
      double total = 0;
      for (size_t k = 0; k <= n; ++k) {
        assert (p[k] >= 0 && p[k] <= 1);
        close_value (p[k], exp (logs[k]), 3e-15);
        total += p[k];
      }
      close_value (total, 1, 5e-14);
      if (time) close_value (logs[n], -(double)(n * (n - 1)) * time / 2, 2e-10);
    }
  }
  double probabilities[513];
  OK (crpx_coalescent_compute_lineage_count_probabilities (512, 1, 1, false, probabilities, 513));
  assert (probabilities[1] > .1 && probabilities[1] < .2);
  OK (crpx_coalescent_compute_lineage_count_probabilities (64, 1e-300, 1, true, probabilities, 65));
  double expected = 63 * log (1e-300);
  for (size_t k = 2; k <= 64; ++k) expected += log ((double)k / 2);
  close_value (probabilities[1], expected, 5e-10);
  assert (isfinite (probabilities[1]) && probabilities[1] < log (DBL_TRUE_MIN));
  /* The ratio of two finite input time units may underflow; its logarithm survives. */
  OK (crpx_coalescent_compute_lineage_count_probabilities (2, DBL_TRUE_MIN, DBL_MAX, true, probabilities, 3));
  close_value (probabilities[1], log (DBL_TRUE_MIN) - log (DBL_MAX), 1e-12);
  OK (crpx_coalescent_compute_lineage_count_probabilities (0, 4, 1, false, probabilities, 1));
  assert (probabilities[0] == 1);
  OK (crpx_coalescent_compute_lineage_count_probabilities (2, DBL_MAX, DBL_TRUE_MIN, false, probabilities, 3));
  assert (probabilities[1] == 1 && probabilities[2] == 0);
}

static void
check_semigroup_and_units (void)
{
  const double times[] = {.003, .6, 1, 2};
  for (size_t n = 2; n <= 9; ++n)
    for (size_t t = 0; t < 4; ++t) {
      double first[10], second[10], direct[10], composed[10] = {0};
      OK (crpx_coalescent_compute_lineage_count_probabilities (n, times[t], 1, false, first, 10));
      OK (crpx_coalescent_compute_lineage_count_probabilities (n, times[t] + .4, 1, false, direct, 10));
      for (size_t k = 1; k <= n; ++k) {
        OK (crpx_coalescent_compute_lineage_count_probabilities (k, .4, 1, false, second, 10));
        for (size_t j = 1; j <= k; ++j) composed[j] += first[k] * second[j];
      }
      for (size_t j = 1; j <= n; ++j) close_value (composed[j], direct[j], 2e-14);
      for (int exponent = -700; exponent <= 700; exponent += 700) {
        OK (crpx_coalescent_compute_lineage_count_probabilities (n, ldexp (times[t], exponent), ldexp (1, exponent), false, second, 10));
        for (size_t j = 1; j <= n; ++j) close_value (first[j], second[j], 2e-14);
      }
    }
}

static void
check_branch_samples (void)
{
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 6195, 0);
  double expected[7], times[6], observed[7] = {0};
  OK (crpx_coalescent_compute_lineage_count_probabilities (6, .7, 1, false, expected, 7));
  const size_t replicates = 16000;
  for (size_t r = 0; r < replicates; ++r) {
    size_t remaining;
    OK (crpx_coalescent_sample_branch_merger_times (6, .7, 1, uniform, &stream, times, 5, &remaining));
    assert (remaining >= 1 && remaining <= 6);
    observed[remaining] += 1.0 / replicates;
    for (size_t i = 0; i < 6 - remaining; ++i)
      assert (times[i] > (i ? times[i - 1] : 0) && times[i] < .7);
  }
  for (size_t j = 1; j <= 6; ++j) close_value (observed[j], expected[j], .018);
  size_t remaining = 99;
  OK (crpx_coalescent_sample_branch_merger_times (6, 0, 1, NULL, NULL, NULL, 0, &remaining));
  assert (remaining == 6);
  OK (crpx_coalescent_sample_branch_merger_times (0, 3, 1, NULL, NULL, NULL, 0, &remaining));
  assert (remaining == 0);
}

static void
check_conditioned_samples (void)
{
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 9175, 3);
  const double bounds[] = {1e-80, .2, 2, 30};
  for (size_t b = 0; b < 4; ++b) {
    double time = bounds[b], mean = 0, draws[2];
    size_t first_before_half = 0, last_before_half = 0;
    const size_t replicates = 6000;
    for (size_t r = 0; r < replicates; ++r) {
      OK (crpx_coalescent_sample_branch_merger_times_given_final_count (3, 1, time, 1, uniform, &stream, draws, 2));
      assert (draws[0] > 0 && draws[1] > draws[0] && draws[1] < time);
      first_before_half += draws[0] < time / 2;
      last_before_half += draws[1] < time / 2;
      /* 3->2 conditions exactly one jump: a truncated Exp(3-1). */
      OK (crpx_coalescent_sample_branch_merger_times_given_final_count (3, 2, time, 1, uniform, &stream, draws, 1));
      mean += draws[0] / time / replicates;
    }
    double last_cdf = b ? three_to_one (time / 2) / three_to_one (time) : .25;
    double first_cdf = 1 - exp (-3 * time / 2) * (b ? three_to_one (time / 2) / three_to_one (time) : .25);
    close_value ((double)first_before_half / replicates, first_cdf, .025);
    close_value ((double)last_before_half / replicates, last_cdf, .025);
    double expected_mean = b ? 1 / (2 * time) - 1 / expm1 (2 * time) : .5;
    close_value (mean, expected_mean, .02);
  }
  /* A very rare 128->1 endpoint has nearly uniform ordered merger times.
     Direct rejection from the ordinary coalescent cannot reach this case. */
  double mean_first = 0, mean_last = 0, draws[127];
  for (size_t r = 0; r < 800; ++r) {
    OK (crpx_coalescent_sample_branch_merger_times_given_final_count (128, 1, 1e-40, 1, uniform, &stream, draws, 127));
    mean_first += draws[0] / 1e-40 / 800;
    mean_last += draws[126] / 1e-40 / 800;
  }
  close_value (mean_first, 1.0 / 128, .0015);
  close_value (mean_last, 127.0 / 128, .0015);
  /* Equal seeds in different time units produce the same normalised history. */
  for (int exponent = -700; exponent <= 700; exponent += 700) {
    double scaled[6], ordinary[6];
    crpx_rng_stream first, second;
    crpx_rng_stream_init (&first, 31, 0);
    crpx_rng_stream_init (&second, 31, 0);
    OK (crpx_coalescent_sample_branch_merger_times_given_final_count (7, 1, .2, 1, uniform, &first, ordinary, 6));
    OK (crpx_coalescent_sample_branch_merger_times_given_final_count (7, 1, ldexp (.2, exponent), ldexp (1, exponent), uniform, &second, scaled, 6));
    for (size_t i = 0; i < 6; ++i) close_value (ldexp (scaled[i], -exponent), ordinary[i], 5e-13);
  }
}

static void
check_bounded_prior (void)
{
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 81, 9);
  const crpx_tree_prior bounded = {.kind = CRPX_TREE_PRIOR_BOUNDED_COALESCENT, .origin_age = .1, .coalescent_scale = 1};
  const crpx_tree_prior ordinary = {.kind = CRPX_TREE_PRIOR_COALESCENT, .coalescent_scale = 1};
  crpx_tree_workspace *work;
  OK (crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &work));
  for (size_t n = 1; n <= 8; ++n) {
    crpx_tree *tree = NULL;
    OK (crpx_tree_prior_sample (&bounded, n, NULL, uniform, &stream, &tree));
    assert (crpx_tree_is_rooted (tree));
    OK (crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_BINARY));
    double conditional, unconditional, probabilities[9], ages[15];
    OK (crpx_tree_prior_log_density (&bounded, tree, &conditional));
    OK (crpx_tree_prior_log_density (&ordinary, tree, &unconditional));
    OK (crpx_coalescent_compute_lineage_count_probabilities (n, .1, 1, true, probabilities, 9));
    close_value (conditional, unconditional - probabilities[1], 3e-13);
    OK (crpx_clock_compute_ages_from_lengths (tree, NULL, 1e-12, work, ages, 2 * n - 1));
    assert (ages[crpx_tree_root (tree)] < .1);
    OK (crpx_tree_set_rooted (tree, false));
    assert (crpx_tree_prior_log_density (&bounded, tree, &conditional) == CRPX_ERROR_UNSUPPORTED);
    crpx_tree_free (tree);
  }
  crpx_tree *tree;
  OK (crpx_tree_new_from_newick ("(A:.2,B:.2);", &tree, NULL));
  double density;
  OK (crpx_tree_prior_log_density (&bounded, tree, &density));
  assert (density == -INFINITY);
  crpx_tree_free (tree);
  /* The conditional two-tip density integrates to one over the deadline. */
  double integral = 0;
  for (size_t step = 0; step < 1000; ++step) {
    double age = .1 * (step + .5) / 1000;
    size_t children[] = {0, 1};
    double ages[] = {0, 0, age};
    OK (crpx_tree_new_from_binary_history (2, children, 2, ages, NULL, &tree));
    OK (crpx_tree_prior_log_density (&bounded, tree, &density));
    integral += exp (density) * .1 / 1000;
    crpx_tree_free (tree);
  }
  close_value (integral, 1, 1e-9);
  bool side[] = {true, true, false, false};
  OK (crpx_tree_prior_sample_given_root_split (&bounded, 4, NULL, side, uniform, &stream, &tree));
  OK (crpx_tree_prior_log_density (&bounded, tree, &density));
  assert (isfinite (density));
  crpx_tree_free (tree);
  /* Unused tail log probabilities may overflow, but the normaliser is one. */
  crpx_tree_prior wide_bound = bounded;
  wide_bound.origin_age = DBL_MAX;
  wide_bound.coalescent_scale = 1e-100;
  OK (crpx_tree_new_from_newick ("(A:1e-100,B:1e-100);", &tree, NULL));
  OK (crpx_tree_prior_log_density (&wide_bound, tree, &density));
  close_value (density, -log (1e-100) - 1, 1e-12);
  crpx_tree_free (tree);
  crpx_tree_workspace_free (work);
}

typedef struct {
  uint64_t identifier;
  double checksum;
  crpx_rng_stream final_stream;
} coalescent_worker;

static void *
run_worker (void *argument)
{
  coalescent_worker *worker = argument;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 6195, worker->identifier);
  double checksum = 0, times[15], probabilities[17];
  for (size_t repeat = 0; repeat < 40; ++repeat) {
    OK (crpx_coalescent_sample_branch_merger_times_given_final_count (16, 3, .1, 1, uniform, &stream, times, 15));
    OK (crpx_coalescent_compute_lineage_count_probabilities (16, .1, 1, true, probabilities, 17));
    checksum += times[12] + probabilities[3];
  }
  worker->checksum = checksum;
  worker->final_stream = stream;
  return NULL;
}

static void
check_concurrent_calls (void)
{
  coalescent_worker serial[4], concurrent[4];
  pthread_t threads[4];
  for (size_t i = 0; i < 4; ++i) {
    serial[i].identifier = concurrent[i].identifier = i;
    run_worker (serial + i);
  }
  for (size_t i = 0; i < 4; ++i) assert (!pthread_create (threads + i, NULL, run_worker, concurrent + i));
  for (size_t i = 0; i < 4; ++i) {
    assert (!pthread_join (threads[i], NULL));
    assert (serial[i].checksum == concurrent[i].checksum);
    assert (!memcmp (&serial[i].final_stream, &concurrent[i].final_stream, sizeof (serial[i].final_stream)));
  }
}

static void
record_diagnostic (void *state, crpx_diagnostic_level level, const char *file, int line, const char *function,
                   const char *message)
{
  assert (level == CRPX_DIAGNOSTIC_ERROR && file && line > 0 && function && message && strlen (message) > 20);
  ++*(size_t *)state;
}

static void
check_failures (void)
{
  double out[] = {17, 18, 19}, invalid[] = {-1, 1, NAN, INFINITY};
  size_t messages = 0, remaining = 77;
  crpx_diagnostic_handler saved = crpx_diagnostic_set_handler (record_diagnostic, &messages);
  assert (crpx_coalescent_compute_lineage_count_probabilities (513, 1, 1, true, out, 3) == CRPX_ERROR_OUT_OF_RANGE);
  assert (crpx_coalescent_compute_lineage_count_probabilities (2, 1, 0, true, out, 3) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_coalescent_compute_lineage_count_probabilities (2, -1, 1, true, out, 3) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_coalescent_compute_lineage_count_probabilities (2, 1, 1, true, out, 2) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 0, 1, 1, NULL, NULL, out, 2) == CRPX_ERROR_NOT_FOUND);
  assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 1, 0, 1, NULL, NULL, out, 2) == CRPX_ERROR_NOT_FOUND);
  assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 3, 1, 1, NULL, NULL, out, 2) == CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < 4; ++i) {
    assert (crpx_coalescent_sample_branch_merger_times (2, 1, 1, bad_uniform, invalid + i, out, 1, &remaining) == CRPX_ERROR_INVALID_ARGUMENT);
    assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 1, 1, 1, bad_uniform, invalid + i, out, 1) == CRPX_ERROR_INVALID_ARGUMENT);
  }
  double half = .5;
  assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 1, DBL_TRUE_MIN, 1, bad_uniform, &half, out, 1) == CRPX_ERROR_NUMERIC);
  assert (crpx_coalescent_compute_lineage_count_probabilities (2, DBL_MAX, DBL_TRUE_MIN, true, out, 3) == CRPX_ERROR_OVERFLOW);
  double almost_one = nextafter (1, 0);
  assert (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 1, .1, 1, bad_uniform, &almost_one, out, 1) == CRPX_ERROR_CONVERGENCE);
  assert (remaining == 77 && out[0] == 17 && out[1] == 18 && out[2] == 19 && messages == 18);
  OK (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 2, 0, 1, NULL, NULL, NULL, 0));
  crpx_diagnostic_set_handler (saved.callback, saved.user_data);
  /* A time fraction can underflow while its duration in the original unit survives. */
  double draw = -expm1 (-2);
  OK (crpx_coalescent_sample_branch_merger_times_given_final_count (2, 1, DBL_MAX, DBL_TRUE_MIN, bad_uniform, &draw, out, 1));
  assert (out[0] == 2 * DBL_TRUE_MIN);
}

int
main (void)
{
  check_probabilities ();
  check_semigroup_and_units ();
  check_branch_samples ();
  check_conditioned_samples ();
  check_bounded_prior ();
  check_concurrent_calls ();
  check_failures ();
  return 0;
}
