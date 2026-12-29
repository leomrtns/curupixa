/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file test_numerics.c
   \brief Analytic QR/SVD cases, rank, finite bounds and scale regressions. */
#include "numerics.h"
#include "random_stream.h"
#include "global/random_number_generators.h"
#include <assert.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

struct completion_record {
  size_t count;
  crpx_status status;
};

static void
record_completion (void *user_data, crpx_status status, const char *file, int line, const char *function)
{
  struct completion_record *record = user_data;
  record->count++;
  assert (record->count <= 3);
  assert (file && line > 0 && !strcmp (function, "check_completions"));
  record->status = status;
  assert (crpx_status_report_completion (CRPX_ERROR_NUMERIC, __FILE__, __LINE__, __func__) == CRPX_ERROR_NUMERIC);
  errno = EDOM;
}

/* Completion reports share the failure handler without clearing its last error. */
static void
check_completions (void)
{
  struct completion_record record = {0};
  crpx_status_handler previous = crpx_status_set_handler (record_completion, &record);
  crpx_status_clear_error ();
  errno = ERANGE;
  assert (CRPX_REPORT_STATUS (CRPX_OK) == CRPX_OK && !record.count);
  assert (crpx_status_report_completion (CRPX_OK, __FILE__, __LINE__, __func__) == CRPX_OK);
  assert (record.count == 1 && record.status == CRPX_OK && crpx_status_last_error () == CRPX_OK);
  assert (crpx_status_report_completion (CRPX_ERROR_CONVERGENCE, __FILE__, __LINE__, __func__) == CRPX_ERROR_CONVERGENCE);
  assert (record.count == 2 && record.status == CRPX_ERROR_CONVERGENCE);
  assert (crpx_status_report_completion (CRPX_OK, __FILE__, __LINE__, __func__) == CRPX_OK);
  assert (record.count == 3 && record.status == CRPX_OK && crpx_status_last_error () == CRPX_ERROR_CONVERGENCE);
  assert (errno == ERANGE);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_status_clear_error ();
}

/* Check an exactly known least-squares line with orthogonal residuals. */
static void
check_qr (void)
{
  const double a[] = {1, -1, 1, 0, 1, 1};
  const double y[] = {0, 0, 6}; /* 2+3t plus residual (1,-2,1). */
  double x[] = {-17, -17};
  assert (crpx_least_squares_solve (a, 3, 2, y, x) == CRPX_OK);
  assert (fabs (x[0] - 2) < 1e-13 && fabs (x[1] - 3) < 1e-13);
  const double rank_deficient[] = {1, 2, 2, 4, 3, 6};
  x[0] = x[1] = -17;
  assert (crpx_least_squares_solve (rank_deficient, 3, 2, y, x) == CRPX_ERROR_RANK);
  assert (x[0] == -17 && x[1] == -17);
  assert (crpx_least_squares_solve (a, 0, 2, y, x) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_least_squares_solve (a, SIZE_MAX, 2, y, x) == CRPX_ERROR_INVALID_ARGUMENT);
}

/* Compare known singular values and reconstructed entries for tall and wide matrices, and guard against treating tiny units as numerical
   rank loss. */
static void
check_svd (void)
{
  const double a[] = {3, 0, 0, 2, 0, 0};
  double u[6], s[2], vt[4];
  crpx_report report;
  assert (crpx_svd_decompose_array (a, 3, 2, u, s, vt, NULL, &report) == CRPX_OK);
  assert (s[0] == 3 && s[1] == 2 && report.reason == CRPX_STOP_RELATIVE);
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 2; ++j) {
      double value = 0;
      for (size_t k = 0; k < 2; ++k) value += u[i * 2 + k] * s[k] * vt[k * 2 + j];
      assert (fabs (value - a[i * 2 + j]) < 1e-14);
    }
  const double wide[] = {3, 0, 0, 0, 2, 0};
  double wu[4], wvt[6];
  assert (crpx_svd_decompose_array (wide, 2, 3, wu, s, wvt, NULL, NULL) == CRPX_OK);
  assert (s[0] == 3 && s[1] == 2);
  const double tiny[] = {1e-200, 0, 0, 2e-200};
  assert (crpx_svd_decompose_array (tiny, 2, 2, u, s, vt, NULL, NULL) == CRPX_OK);
  assert (fabs (s[0] / 2e-200 - 1) < 1e-14 && fabs (s[1] / 1e-200 - 1) < 1e-14);
  const double correlated[] = {1, 1, 0, 1, 1, 0};
  crpx_control bound = {1, 0, 0};
  assert (crpx_svd_decompose_array (correlated, 3, 2, u, s, vt, &bound, &report) == CRPX_ERROR_CONVERGENCE);
  assert (report.reason == CRPX_STOP_LIMIT && report.iterations == 1);
  assert (crpx_svd_decompose_array (a, 0, 2, u, s, vt, NULL, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
}

/* Rank-deficient round-off/subnormal columns must deflate rather than rotate indefinitely. This was the source of a compiler-dependent
   downstream stall. */
static void
check_null_columns (void)
{
  const double a[] = {1, 0, 0, 0, 1e-310, 1e-310, 0, 1e-310, 2e-310};
  double u[9], s[3], vt[9];
  assert (crpx_svd_decompose_array (a, 3, 3, u, s, vt, NULL, NULL) == CRPX_OK);
  assert (s[0] == 1 && s[1] == 0 && s[2] == 0);
}

/* Known SplitMix64 first output and independent distribution moments, including the nonnegative normal's analytic half-normal mean
   E[X]=sqrt(2/pi). */
static void
check_streams (void)
{
  uint64_t raw = 0, state = 0;
  assert (crpx_rng_splitmix_seed64 (&raw) == UINT64_C (0xe220a8397b1dcdaf));
  double first = crpx_splitmix_uniform (&state);
  assert (first > 0 && first < 1 && state == raw);
  assert (isnan (crpx_splitmix_uniform (NULL)));
  assert (isnan (crpx_splitmix_gamma (&state, 0)));
  assert (isnan (crpx_splitmix_trunc_normal (&state, 0, 0)));
  double normal = 0, square = 0, gamma = 0, half = 0;
  for (size_t i = 0; i < 100000; ++i) {
    double value = crpx_splitmix_normal (&state);
    normal += value;
    square += value * value;
    gamma += crpx_splitmix_gamma (&state, 2);
    half += crpx_splitmix_trunc_normal (&state, 0, 1);
  }
  assert (fabs (normal / 100000) < .02);
  assert (fabs (square / 100000 - 1) < .03);
  assert (fabs (gamma / 100000 - 2) < .03);
  assert (fabs (half / 100000 - sqrt (2 / 3.14159265358979323846)) < .02);
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 0, 1);
  uint64_t selected;
  assert (crpx_rng_stream_range (&stream, 0, &selected) == CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < 10000; ++i) {
#if defined(__SIZEOF_INT128__)
    /* Independent native wide product checks the portable limb reduction, including bounds whose rejection threshold occupies most low
       bits. */
    crpx_rng_stream reference = stream;
    uint64_t bound = i % 2 ? UINT64_C (0x8000000000000001) : UINT64_MAX;
    uint64_t threshold = (uint64_t)(-bound) % bound;
    __uint128_t product;
    do {
      product = (__uint128_t)crpx_rng_stream_next (&reference) * bound;
    } while ((uint64_t)product < threshold);
    assert (crpx_rng_stream_range (&stream, bound, &selected) == CRPX_OK);
    assert (selected == (uint64_t)(product >> 64));
#endif
    assert (crpx_rng_stream_range (&stream, 7, &selected) == CRPX_OK);
    assert (selected < 7);
  }
}

/* Analytic case and optimality on correlated designs. For r=y-Ax,
   positive coefficients require A^T r=0, bound coefficients A^T r<=0. */
static void
check_nnls (void)
{
  const double a[] = {1,0, 1,1, 1,2}, y[] = {3,2,1}, bad[] = {1,1, 2,2, 3,3};
  double fit[2] = {-1,-1};
  assert (crpx_least_squares_solve_nonnegative (bad, 3, 2, y, fit) == CRPX_ERROR_RANK && fit[0] == -1 && fit[1] == -1);
  assert (crpx_least_squares_solve_nonnegative (a, 3, 2, y, fit) == CRPX_OK);
  assert (fabs (fit[0] - 2) < 1e-12 && fit[1] == 0);
  uint32_t state = 74123;
  for (size_t trial = 0; trial < 256; ++trial) {
    double design[48], response[8], x[6], gradient[6] = {0};
    for (size_t i = 0; i < 48; ++i) {
      state = 1664525u * state + 1013904223u;
      design[i] = (double)state / UINT32_MAX + (trial % 2 ? 1 : -0.5);
      if (i < 8) response[i] = sin ((double)(trial + i));
    }
    assert (crpx_least_squares_solve_nonnegative (design, 8, 6, response, x) == CRPX_OK);
    for (size_t i = 0; i < 8; ++i) {
      double residual = response[i];
      for (size_t j = 0; j < 6; ++j) residual -= design[6 * i + j] * x[j];
      for (size_t j = 0; j < 6; ++j) gradient[j] += design[6 * i + j] * residual;
    }
    for (size_t j = 0; j < 6; ++j) {
      assert (x[j] >= 0 && gradient[j] < 1e-10);
      assert (x[j] == 0 || fabs (gradient[j]) < 1e-10);
    }
  }
}

int
main (void)
{
  check_completions ();
  check_qr ();
  check_nnls ();
  check_svd ();
  check_null_columns ();
  check_streams ();
  return 0;
}
