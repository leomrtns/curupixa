/* SPDX-License-Identifier: MIT */
/* Deterministic single-thread CPU timings. Compile against current headers and libraries.
   With argument "pql", only the original Core ABI is used (including for the baseline). */
#include <curupixa/core.h>
/* The benchmark checks statuses even in release builds. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)
enum { MAX_N = 512 };
static double x[2 * MAX_N], y[MAX_N], matrix[MAX_N * MAX_N];
static uint8_t binary[MAX_N];
static size_t group[MAX_N];

static void
measure (size_t n, const char *method, crpx_covariance *factor, crpx_regression_workspace *ws,
         const crpx_mixed_plan *plan)
{
  double times[7], value = 0;
  size_t reps = !strcmp (method, "pql") ? (n > 200 ? 1 : 8) : !strcmp (method, "dense") ? 1 : 150;
  for (int block = -1; block < 7; block++) {
    clock_t start = clock ();
    for (size_t repeat = 0; repeat < reps; repeat++) {
      if (!strcmp (method, "pql")) {
        crpx_logistic_result *result;
        OK (crpx_logistic_mixed_fit_pql (factor, x, 2, binary, 1e-9, 100, ws, &result));
        value = result->log_penalised_likelihood;
        crpx_logistic_result_free (result);
      } else if (!strcmp (method, "grouped")) {
        crpx_regression_data data = {n, 2, x, y, NULL, NULL, NULL};
        crpx_mixed_options options;
        crpx_mixed_options_init (&options, CRPX_GLM_GAUSSIAN);
        double sd = .6;
        crpx_mixed_result *r = NULL;
        OK (crpx_mixed_score_at_scales (plan, &data, &options, NULL, &sd, &r));
        value = r->log_likelihood;
        crpx_mixed_result_free (r);
      } else {
        crpx_covariance *trial = factor;
        if (!strcmp (method, "dense")) OK (crpx_covariance_new (matrix, n, &trial));
        crpx_regression_result *result;
        OK (crpx_gaussian_regression_fit (trial, x, 2, y, false, ws, &result));
        value = result->log_likelihood;
        crpx_regression_result_free (result);
        if (trial != factor) crpx_covariance_free (trial);
      }
    }
    if (block >= 0) times[block] = 1e6 * (clock () - start) / CLOCKS_PER_SEC / reps;
  }
  for (int i = 0; i < 7; i++)
    for (int j = i + 1; j < 7; j++)
      if (times[i] > times[j]) {
        double swap = times[i];
        times[i] = times[j];
        times[j] = swap;
      }
  printf ("%s\t%zu\t%zu\t%.3f\t%.14g\n", method, n, reps, times[3], value);
}

int
main (int argc, char **argv)
{
  int only_pql = argc == 2 && !strcmp (argv[1], "pql");
  crpx_regression_workspace *ws;
  OK (crpx_regression_workspace_new (&ws));
  for (size_t n = 64; n <= MAX_N; n *= 2) {
    /* Eight observations per group and covariance I + 0.36 ZZ'. */
    for (size_t i = 0; i < n; i++) {
      x[2 * i] = 1;
      x[2 * i + 1] = sin (.37 * i);
      group[i] = i / 8;
      y[i] = 1 + .5 * x[2 * i + 1] + cos (.17 * i);
      binary[i] = (17 * i % 31) < (size_t)(15 + 5 * x[2 * i + 1]);
      for (size_t j = 0; j < n; j++) matrix[i * n + j] = (i == j) + .36 * (i / 8 == j / 8);
    }
    crpx_covariance *factor;
    OK (crpx_covariance_new (matrix, n, &factor));
    measure (n, "pql", factor, ws, NULL);
    if (!only_pql) {
      crpx_random_term term = {n / 8, group, NULL, NULL};
      crpx_mixed_plan *plan;
      OK (crpx_mixed_plan_new (n, NULL, &term, 1, &plan));
      measure (n, "dense", factor, ws, NULL);
      measure (n, "prefactored", factor, ws, NULL);
      measure (n, "grouped", factor, ws, plan);
      crpx_mixed_plan_free (plan);
    }
    crpx_covariance_free (factor);
  }
  crpx_regression_workspace_free (ws);
  return 0;
}
