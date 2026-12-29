/* SPDX-License-Identifier: MIT */
/* Direct definitions test signs, scale, ordering and padding independently of round trips. */
#include "transforms.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#define OK(call) assert ((call) == CRPX_OK)

static void
check (double actual, double expected)
{
  if (!(fabs (actual - expected) < 1e-9)) fprintf (stderr, "received %.17g, expected %.17g\n", actual, expected);
  assert (fabs (actual - expected) < 1e-9);
}

static void
spectra (size_t n, crpx_transform_workspace *work)
{
  crpx_complex z[257], f[257], half[129];
  double x[257], y[257], restored[257];
  const double pi = acos (-1.0);
  for (size_t j = 0; j < n; j++) {
    x[j] = sin (.78 * j) + .5;
    z[j] = (crpx_complex){x[j], cos (1.6 * j)};
  }
  OK (crpx_fft (z, n, false, work, f));
  OK (crpx_fft_real (x, n, work, half));
  OK (crpx_dct (x, n, false, work, y));
  assert (half[0].im == 0 && (n % 2 || half[n / 2].im == 0));
  for (size_t k = 0; k < n; k++) {
    double re = 0, im = 0, real_re = 0, real_im = 0, cosine = 0;
    for (size_t j = 0; j < n; j++) {
      double angle = -2 * pi * j * k / n, c = cos (angle), s = sin (angle);
      re += z[j].re * c - z[j].im * s;
      im += z[j].re * s + z[j].im * c;
      real_re += x[j] * c;
      real_im += x[j] * s;
      cosine += x[j] * cos (pi * (j + .5) * k / n);
    }
    check (f[k].re, re);
    check (f[k].im, im);
    if (k <= n / 2) {
      check (half[k].re, real_re);
      check (half[k].im, real_im);
    }
    check (y[k], cosine * sqrt ((k ? 2.0 : 1.0) / n));
  }
  OK (crpx_fft (f, n, true, work, f));
  OK (crpx_fft_real_inverse (half, n, work, restored));
  OK (crpx_dct (y, n, true, work, y));
  for (size_t j = 0; j < n; j++) {
    check (f[j].re, z[j].re);
    check (f[j].im, z[j].im);
    check (restored[j], x[j]);
    check (y[j], x[j]);
  }
}

static void
products (size_t n, size_t m, size_t d, crpx_transform_workspace *work)
{
  double x[256], y[256], direct[128] = {0}, fft[128];
  for (size_t i = 0; i < n * d; i++) x[i] = .3 - cos (i * .81);
  for (size_t j = 0; j < m * d; j++) y[j] = sin (j * .97) - .2;
  for (size_t i = 0; i < n; i++)
    for (size_t j = 0; j < m; j++)
      for (size_t k = 0; k < d; k++) direct[n - 1 - i + j] += x[i * d + k] * y[j * d + k];
  OK (crpx_cross_correlate (x, n, y, m, d, work, fft));
  for (size_t i = 0; i < n + m - 1; i++) check (fft[i], direct[i]);
  /* A single complex FFT packs the two signals, even with very different units. */
  for (size_t i = 0; i < n * d; i++) x[i] *= 1e120;
  for (size_t i = 0; i < m * d; i++) y[i] *= 1e-120;
  OK (crpx_cross_correlate (y, m, x, n, d, work, fft));
  for (size_t i = 0; i < n + m - 1; i++) check (fft[i], direct[n + m - 2 - i]);
  if (d != 1) return;
  double convolution[64] = {0};
  for (size_t i = 0; i < n; i++)
    for (size_t j = 0; j < m; j++) convolution[i + j] += x[i] * y[j];
  OK (crpx_convolve (x, n, y, m, work, fft));
  for (size_t i = 0; i < n + m - 1; i++) check (fft[i], convolution[i]);
}

static void
edges (crpx_transform_workspace *work)
{
  double x[] = {1, 2, 3, 4}, y[7] = {0}, bad = NAN;
  crpx_complex z[] = {{1, 0}, {2, 0}, {3, 1}};
  OK (crpx_walsh_hadamard (x, 4));
  check (x[0], 5);
  check (x[1], -1);
  check (x[2], -2);
  check (x[3], 0);
  OK (crpx_walsh_hadamard (x, 4));
  for (size_t j = 0; j < 4; j++) check (x[j], j + 1);
  double zero[7];
  OK (crpx_cross_correlate (x, 4, y, 4, 1, work, zero));
  for (size_t j = 0; j < 7; j++) check (zero[j], 0);
  assert (crpx_fft (z, 0, false, work, z) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_fft (z, SIZE_MAX, false, work, z) == CRPX_ERROR_OVERFLOW);
  assert (crpx_cross_correlate (x, 2, y, 3, SIZE_MAX, work, zero) == CRPX_ERROR_OVERFLOW);
  assert (crpx_convolve (x, SIZE_MAX / sizeof (crpx_complex), y, 10, work, zero) == CRPX_ERROR_OVERFLOW);
  assert (crpx_fft_real_inverse (z, 4, work, y) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_fft_real (&bad, 1, work, z) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_walsh_hadamard (x, 3) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_dct (NULL, 3, false, work, y) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_convolve (x, 2, &bad, 1, work, y) == CRPX_ERROR_INVALID_ARGUMENT);
}

int
main (void)
{
  crpx_transform_workspace *work = NULL;
  OK (crpx_transform_workspace_new (&work));
  /* Reuse across arbitrary sizes, powers of two, pair products and errors. */
  for (size_t n = 1; n <= 32; n++) spectra (n, work);
  spectra (256, work);
  spectra (257, work);
  products (1, 1, 1, work);
  products (8, 9, 1, work);
  products (11, 7, 5, work);
  products (27, 21, 9, work);
  products (17, 16, 1, work);
  edges (work);
  spectra (257, work);
  spectra (8, NULL);
  products (31, 23, 1, NULL);
  crpx_transform_workspace_free (work);
  crpx_transform_workspace_free (NULL);
  return 0;
}
