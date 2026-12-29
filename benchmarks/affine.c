/* SPDX-License-Identifier: MIT */
/* Compile against installed Core at -O3. Define BASELINE to use only pre-existing operations.
   Single thread, CPU microseconds per call. Reuse all workspace after one warm-up. */
#include <curupixa/core.h>
#ifdef NDEBUG
#error "Build this benchmark with assertions enabled to check all measured operations."
#endif
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <time.h>

enum { N = 256, D = 128, L = 2048, K = 32 };
static double x[N * D], y[N * D];
static unsigned char a[L], b[L];

static crpx_status
pair (void *context, size_t i, size_t j, double *s)
{
  const double *target = context;
  double sum = 0;
  for (size_t k = 0; k < D; ++k) sum += x[i * D + k] * target[j * D + k];
  *s = sum;
  return CRPX_OK;
}

#ifndef BASELINE
/* A custom scorer can fill a row without packing or storing the full matrix. */
static crpx_status
span (void *context, size_t i, size_t j, size_t count, double *out)
{
  for (size_t k = 0; k < count; ++k) pair (context, i, j + k, &out[k]);
  return CRPX_OK;
}
#endif

static double
elapsed (clock_t t, int reps)
{ return (double)(clock () - t) * 1e6 / CLOCKS_PER_SEC / reps; }

static double
score (const char *name, crpx_affine_input *in, crpx_affine_workspace *w)
{
  double s;
  assert (!crpx_affine_score (in, NULL, w, &s));
  clock_t t = clock ();
  for (int i = 0; i < 10; ++i) assert (!crpx_affine_score (in, NULL, w, &s));
  printf ("%s\t%.3f\t%.13g\n", name, elapsed (t, 10), s);
  return s;
}

int
main (void)
{
  for (size_t i = 0; i < L; ++i) {
    a[i] = (unsigned char)(i * 37 + i / 7);
    b[i] = a[i] ^ (i % 101 == 3);
  }
  uint64_t ref;
  clock_t t = clock ();
  for (int i = 0; i < 4; ++i) assert (!crpx_levenshtein_distance (a, L, b, L, 1, 1, false, &ref));
  printf ("edit_full\t%.3f\t%zu\n", elapsed (t, 4), (size_t)ref);
#ifndef BASELINE
  ptrdiff_t scratch[2 * K + 3];
  size_t distance;
  t = clock ();
  for (int i = 0; i < 10000; ++i) assert (!crpx_levenshtein_bounded (a, L, b, L, K, scratch, &distance));
  printf ("edit_bounded\t%.3f\t%zu\n", elapsed (t, 10000), distance);
  assert (distance == ref);
#endif
  for (size_t i = 0; i < N * D; ++i) {
    x[i] = sin (i * .31);
    y[i] = cos (i * .19);
  }
  crpx_affine_input in = {0};
  in.n = in.m = N;
  in.width = D;
  in.x = x;
  in.y = y;
  in.metric = CRPX_AFFINE_COSINE;
  crpx_affine_workspace *w;
  assert (!crpx_affine_workspace_new (&w));
  double expected = score ("cosine", &in, w);
  t = clock ();
#ifdef BASELINE
  for (size_t i = 0; i < N; ++i) {
    double nx = 0, ny = 0;
    for (size_t k = i * D; k < (i + 1) * D; ++k) {
      nx = hypot (nx, x[k]);
      ny = hypot (ny, y[k]);
    }
    for (size_t k = i * D; k < (i + 1) * D; ++k) {
      x[k] /= nx;
      y[k] /= ny;
    }
  }
#else
  assert (!crpx_normalise_rows (x, N, D, x) && !crpx_normalise_rows (y, N, D, y));
#endif
  printf ("normalise_both_once\t%.3f\t-\n", elapsed (t, 1));
  in.metric = CRPX_AFFINE_DOT;
  assert (fabs (score ("dot", &in, w) - expected) < 1e-10);
  in.metric = CRPX_AFFINE_CALLBACK;
  in.pair = pair;
  in.context = y;
  assert (fabs (score ("pair", &in, w) - expected) < 1e-10);
#ifndef BASELINE
  in.metric = CRPX_AFFINE_SPAN;
  in.span = span;
  assert (fabs (score ("span", &in, w) - expected) < 1e-10);
  static double packed[N * D];
  t = clock ();
  assert (!crpx_affine_pack_target (y, N, D, packed));
  printf ("pack_target_once\t%.3f\t-\n", elapsed (t, 1));
  in.metric = CRPX_AFFINE_PACKED_DOT;
  in.y = packed;
  assert (fabs (score ("packed_dot", &in, w) - expected) < 1e-10);
#endif
  crpx_affine_workspace_free (w);
}
