/* SPDX-License-Identifier: MIT */
/* Deterministic overlapping Gaussian groups. See docs/centroids.md for build flags. */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/centroids.h>
#include <curupixa/neighbours.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)

/* Optional GNU ld measurement on a static build. Count only successful allocations
   between entry and release. The routines under test use malloc/calloc/free. */
static size_t calls, live, peak;
#ifdef TRACK_ALLOCATIONS
static struct {
  void *memory;
  size_t bytes;
} blocks[64];
static int tracking;
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void __real_free (void *);
static void *
record (void *memory, size_t bytes)
{
  if (!tracking || !memory) return memory;
  size_t i = 0;
  while (i < 64 && blocks[i].memory) i++;
  assert (i < 64);
  blocks[i].memory = memory;
  blocks[i].bytes = bytes;
  calls++;
  live += bytes;
  if (live > peak) peak = live;
  return memory;
}
void *
__wrap_malloc (size_t bytes)
{ return record (__real_malloc (bytes), bytes); }
void *
__wrap_calloc (size_t n, size_t size)
{ return record (__real_calloc (n, size), n * size); }
void
__wrap_free (void *memory)
{
  if (tracking && memory) {
    size_t i = 0;
    while (i < 64 && blocks[i].memory != memory) i++;
    assert (i < 64);
    live -= blocks[i].bytes;
    blocks[i].memory = NULL;
  }
  __real_free (memory);
}
#endif

static double x[10000 * 24];
static size_t d;
static crpx_status
distance (void *unused, size_t i, size_t j, double bound, double *out)
{
  (void)unused;
  (void)bound;
  double sum = 0;
  for (size_t t = 0; t < d; t++) {
    double a = x[i * d + t] - x[j * d + t];
    sum += a * a;
  }
  *out = sqrt (sum);
  return CRPX_OK;
}

enum method { LEGACY, LLOYD, FIVE, MINI, EMEANS, REFINE, BALANCE };
static const char *names[] = {"kmeans_run", "lloyd", "lloyd5", "mini", "emeans", "emeans_refine", "balanced"};
static crpx_partition *
fit (size_t n, size_t k, const size_t *initial, crpx_rng_stream rng, enum method m)
{
  crpx_partition *p = NULL;
  if (m == LEGACY) OK (crpx_kmeans_run (x, n, d, k, initial, &rng, 50, &p));
  else {
    crpx_centroid_options opt;
    crpx_centroid_options_init (&opt);
    if (m == LLOYD || m == FIVE) opt.method = CRPX_CENTROID_LLOYD;
    if (m == LLOYD) opt.passes = 50;
    if (m == MINI) opt.method = CRPX_CENTROID_MINIBATCH;
    if (m == BALANCE) opt.balance_rate = .1;
    OK (crpx_centroids_fit (x, n, d, k, initial, &rng, &opt, NULL, &p));
    if (m == REFINE) {
      crpx_partition *q = NULL;
      OK (crpx_centroids_refine (x, n, d, k, p->labels, 10, &q));
      assert (q->cost <= p->cost * (1 + 1e-10));
      q->iterations += p->iterations;
      crpx_partition_free (p);
      p = q;
    }
  }
  return p;
}

static void
experiment (size_t n, size_t dimensions, size_t k, size_t repeats)
{
  d = dimensions;
  uint64_t seed = 19 + n;
  /* A third of the rows share one source. The other rows cycle among the
     remaining groups. Every coordinate has independent unit Gaussian noise. */
  for (size_t i = 0; i < n; i++) {
    size_t group = i < n / 3 ? 0 : 1 + (i - n / 3) % (k - 1);
    for (size_t j = 0; j < d; j++) x[i * d + j] = crpx_splitmix_normal (&seed) + (j == group ? 2.5 : 0);
  }
  for (size_t start = 0; start < 7; start++) {
    size_t initial[16];
    crpx_rng_stream rng;
    crpx_rng_stream_init (&rng, 7126, start);
    OK (crpx_landmarks_select (n, k, CRPX_LANDMARK_PLUS_PLUS, &rng, distance, NULL, initial));
    double baseline = 0;
    for (enum method m = LEGACY; m <= BALANCE; m++) {
      calls = live = peak = 0;
#ifdef TRACK_ALLOCATIONS
      tracking = 1;
#endif
      crpx_partition *p = fit (n, k, initial, rng, m);
      double sum = 0, variation = 0;
      for (size_t i = 0; i < n; i++) {
        assert (p->labels[i] < k);
        for (size_t j = 0; j < d; j++) {
          double error = x[i * d + j] - p->centres[p->labels[i] * d + j];
          sum += error * error;
        }
      }
      for (size_t c = 0; c < k; c++) {
        double delta = (double)k * p->sizes[c] / n - 1;
        variation += delta * delta;
      }
      assert (fabs (sum - p->cost) < 1e-10 * sum);
      if (m == LEGACY) baseline = p->cost;
      if (m == LLOYD && p->converged) assert (fabs (baseline - p->cost) < 1e-10 * sum);
      size_t passes = p->iterations;
      crpx_partition_free (p);
      assert (!live);
#ifdef TRACK_ALLOCATIONS
      tracking = 0;
#endif
      /* Sorted block times reduce the impact of CPU frequency changes. */
      double times[5];
      for (size_t block = 0; block < 5; block++) {
        clock_t before = clock ();
        for (size_t rep = 0; rep < repeats; rep++) crpx_partition_free (fit (n, k, initial, rng, m));
        double elapsed = 1e6 * (clock () - before) / CLOCKS_PER_SEC / repeats;
        size_t b = block;
        while (b && times[b - 1] > elapsed) {
          times[b] = times[b - 1];
          b--;
        }
        times[b] = elapsed;
      }
      double us = times[2];
      printf ("%zu\t%zu\t%zu\t%zu\t%s\t%zu\t%.9g\t%.6g\t%zu\t%zu\t%zu\t%.3f\n", n, d, k, start, names[m], passes,
              sum / n, sqrt (variation / k), calls, peak, repeats, us);
    }
  }
}

int
main (void)
{
  printf ("n\td\tk\tstart\tmethod\tpasses\tSSE_per_row\tsize_CV\tallocations\tpeak_bytes\trepeats\tcpu_us\n");
  experiment (50, 8, 4, 100);
  experiment (500, 12, 8, 10);
  experiment (10000, 24, 16, 1);
  return 0;
}
