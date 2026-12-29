/* SPDX-License-Identifier: MIT */
/* Exact examples for transfer gains, streaming state and scheduled e-means. */
#include "centroids.h"
#include "numerics.h"
#include <assert.h>
#include <float.h>
#include <math.h>
#include <string.h>

#define OK(call) assert ((call) == CRPX_OK)
static void
near_value (double x, double y)
{ assert (fabs (x - y) <= 1e-11 * (1 + fabs (y))); }

static void
assignment (void)
{
  double x[] = {1, 1, 0, 0, 3, 2}, centres[] = {0, 0, 2, 2};
  size_t labels[3];
  double loss[3], total;
  OK (crpx_centroids_assign (x, 3, 2, centres, 2, CRPX_CENTROID_EUCLIDEAN, NULL, labels, loss, &total));
  assert (labels[0] == 0 && labels[1] == 0 && labels[2] == 1);
  near_value (loss[0], 2);
  near_value (total, 3);
  double prices[] = {1, -1};
  OK (crpx_centroids_assign (x, 3, 2, centres, 2, CRPX_CENTROID_EUCLIDEAN, prices, labels, NULL, &total));
  assert (labels[0] == 1 && labels[1] == 0 && labels[2] == 1);
  near_value (total, 3); /* Prices affect selection alone. */
  assert (crpx_centroids_assign (x, 3, 2, centres, 2, CRPX_CENTROID_SPHERICAL, NULL, labels, NULL, NULL) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_centroids_assign (x, SIZE_MAX, 2, centres, 2, CRPX_CENTROID_EUCLIDEAN, NULL, labels, NULL, NULL) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  double big[] = {DBL_MAX, 0};
  assert (crpx_centroids_assign (big, 1, 2, centres, 2, CRPX_CENTROID_EUCLIDEAN, NULL, labels, NULL, NULL) ==
          CRPX_ERROR_NUMERIC);
}

static void
streaming (void)
{
  double first[] = {0, 2, 10}, second[] = {4, 8};
  size_t labels[3];
  crpx_centroid_stream *s;
  for (int moving = 0; moving <= 1; moving++) {
    double start[] = {0, 10};
    OK (crpx_centroid_stream_new (start, 2, 1, CRPX_CENTROID_EUCLIDEAN, &s));
    start[0] = -100;
    double step = moving ? .5 : 0;
    OK (crpx_centroid_stream_update (s, first, 3, step, labels));
    assert (labels[0] == 0 && labels[1] == 0 && labels[2] == 1);
    near_value (crpx_centroid_stream_centres (s)[0], 1);
    OK (crpx_centroid_stream_update (s, second, 2, step, NULL));
    const double *centres = crpx_centroid_stream_centres (s);
    near_value (centres[0], moving ? 2.5 : 2);
    near_value (centres[1], moving ? 26. / 3 : 9);
    double sums[2], counts[2];
    OK (crpx_centroid_stream_statistics (s, sums, counts));
    near_value (counts[0], moving ? 1 : 3);
    near_value (counts[1], moving ? .75 : 2);
    near_value (sums[0], moving ? 2.5 : 6);
    near_value (sums[1], moving ? 6.5 : 18);
    assert (crpx_centroid_stream_update (s, second, 2, NAN, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
    crpx_centroid_stream_free (s);
  }
  /* Opposite directions cancel. Retaining the unnormalised mean across
     batches allows the last direction to dominate even at equal weight. */
  double rows[] = {1e-300, 0, -1e300, 0, 0, 1};
  OK (crpx_centroid_stream_new (rows, 1, 2, CRPX_CENTROID_SPHERICAL, &s));
  OK (crpx_centroid_stream_update (s, rows, 2, 0, NULL));
  near_value (crpx_centroid_stream_centres (s)[0], 1);
  OK (crpx_centroid_stream_update (s, rows + 4, 1, 0, NULL));
  near_value (crpx_centroid_stream_centres (s)[1], 1);
  double bad[] = {1, 0, 0, 0};
  assert (crpx_centroid_stream_update (s, bad, 2, 1, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  near_value (crpx_centroid_stream_centres (s)[1], 1);
  crpx_centroid_stream_free (s);
}

/* Reproduce the shuffled rows and use direct sums and counts to test the
   online ratio implementation, including a partial final batch in every pass. */
static void
scheduled (void)
{
  double x[] = {-1, 1, 3, 6, 7};
  size_t start = 0, order[] = {0, 1, 2, 3, 4};
  crpx_rng_stream rng, copy;
  crpx_rng_stream_init (&rng, 22, 5);
  copy = rng;
  crpx_centroid_options o;
  crpx_centroid_options_init (&o);
  o.passes = 2;
  o.batch_size = 2;
  o.initial_step = .4;
  crpx_partition *p;
  OK (crpx_centroids_fit (x, 5, 1, 1, &start, &rng, &o, NULL, &p));
  double count = 1e-10, sum = count * x[start];
  for (size_t pass = 0; pass < 2; pass++) {
    for (size_t i = 5; i > 1; i--) {
      uint64_t j;
      OK (crpx_rng_stream_range (&copy, i, &j));
      size_t temp = order[j];
      order[j] = order[i - 1];
      order[i - 1] = temp;
    }
    for (size_t t = 0; t < 3; t++) {
      double a = .4 * (.55 + .45 * cos (acos (-1.) * (3 * pass + t) / 6.));
      double rows = x[order[2 * t]] + (t == 2 ? 0 : x[order[2 * t + 1]]);
      sum = (1 - a) * sum + a * rows;
      count = (1 - a) * count + a * (t == 2 ? 1 : 2);
    }
  }
  near_value (p->centres[0], sum / count);
  crpx_partition_free (p);
  o.method = CRPX_CENTROID_MINIBATCH;
  o.reassign = false;
  OK (crpx_centroids_fit (x, 5, 1, 1, &start, &rng, &o, NULL, &p));
  near_value (p->centres[0], 3.2);
  crpx_partition_free (p);
}

static void
transfers (void)
{
  /* Row 3 is closer to the first of the two means (1.5 and 5), but
     transferring it decreases SSE by 3 - 8/3 once both means are updated. */
  double x[] = {0, 1, 2, 3, 4, 6}, prices[2];
  size_t initial[] = {1, 5}, labels[6];
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 11, 0);
  crpx_centroid_options o;
  crpx_centroid_options_init (&o);
  o.method = CRPX_CENTROID_LLOYD;
  crpx_partition *fit, *refined;
  OK (crpx_centroids_fit (x, 6, 1, 2, initial, &rng, &o, NULL, &fit));
  assert (fit->converged && fit->sizes[0] == 4);
  near_value (fit->cost, 7);
  OK (crpx_centroids_refine (x, 6, 1, 2, fit->labels, 12, &refined));
  near_value (refined->cost, 20. / 3);
  assert (refined->converged && refined->labels[3] == 1 && fit->labels[3] == 0);
  crpx_partition_free (fit);
  crpx_partition_free (refined);
  /* The last update moves the boundary from 0.5 to 1.6. If the final
     scan is skipped, the old labels still have a well-defined final cost. */
  o.passes = 1;
  size_t adjacent[] = {0, 1};
  for (int scan = 0; scan < 2; scan++) {
    o.reassign = scan != 0;
    OK (crpx_centroids_fit (x, 6, 1, 2, adjacent, &rng, &o, NULL, &fit));
    assert (fit->sizes[0] == 1u + (size_t)scan);
    near_value (fit->cost, scan ? 10.96 : 14.8);
    crpx_partition_free (fit);
  }
  o.balance_rate = .5;
  OK (crpx_centroids_fit (x, 6, 1, 2, initial, &rng, &o, prices, &fit));
  assert (prices[0] > 0 && prices[1] < 0 && fit->sizes[0] == 3);
  double cost;
  OK (crpx_centroids_assign (x, 6, 1, fit->centres, 2, o.metric, prices, labels, NULL, &cost));
  assert (memcmp (labels, fit->labels, sizeof labels) == 0);
  near_value (cost, fit->cost);
  crpx_partition_free (fit);
  memset (labels, 0, sizeof labels);
  OK (crpx_centroids_refine (x, 6, 1, 6, labels, 1, &fit));
  near_value (fit->cost, 0);
  for (size_t j = 0; j < 6; j++) assert (fit->sizes[j] == 1);
  crpx_partition_free (fit);
  labels[0] = 6;
  assert (crpx_centroids_refine (x, 6, 1, 6, labels, 1, &fit) == CRPX_ERROR_INVALID_ARGUMENT && !fit);
}

static void
directions (void)
{
  double x[] = {1, 0, 9, 0, 0, 7, 0, 1};
  crpx_rng_stream rng;
  crpx_centroid_options o;
  crpx_centroid_options_init (&o);
  o.metric = CRPX_CENTROID_SPHERICAL;
  for (unsigned method = 0; method <= CRPX_CENTROID_LLOYD; method++) {
    o.method = (crpx_centroid_method)method;
    crpx_partition *p;
    crpx_rng_stream_init (&rng, 19, 23);
    OK (crpx_centroids_fit (x, 4, 2, 2, NULL, &rng, &o, NULL, &p));
    assert (p->labels[0] == p->labels[1] && p->labels[2] == p->labels[3] && p->labels[0] != p->labels[2]);
    near_value (p->cost, 0);
    crpx_partition_free (p);
  }
  crpx_partition *p;
  size_t duplicate[] = {0, 0};
  assert (crpx_centroids_fit (x, 4, 2, 2, duplicate, &rng, &o, NULL, &p) == CRPX_ERROR_INVALID_ARGUMENT && !p);
  x[0] = 0;
  assert (crpx_centroids_fit (x, 4, 2, 2, NULL, &rng, &o, NULL, &p) == CRPX_ERROR_INVALID_ARGUMENT && !p);
}

int
main (void)
{
  double a[] = {DBL_MAX, DBL_MAX, DBL_MIN, 0}, b[4];
  OK (crpx_normalise_rows (a, 2, 2, b));
  near_value (b[0], sqrt (.5));
  near_value (b[2], 1);
  OK (crpx_normalise_rows (a, 2, 2, a));
  assert (!memcmp (a, b, sizeof a));
  a[0] = 2;
  a[2] = 0;
  assert (crpx_normalise_rows (a, 2, 2, a) == CRPX_ERROR_INVALID_ARGUMENT && a[0] == 2);
  assignment ();
  streaming ();
  scheduled ();
  transfers ();
  directions ();
  return 0;
}
