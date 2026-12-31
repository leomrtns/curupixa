/* SPDX-License-Identifier: MIT
   cc -std=c17 -O3 distance-kernels.c $(pkg-config --cflags --libs --static curupixa-gene-species) -o kernels
   Run without NDEBUG. CPU seconds exclude preparation. All inputs are generated deterministically.
   Allocation counts cover explicit library allocations during the timed loops on the first and subsequent calls.
   Synthetic timings illustrate code paths, not expected speedups for empirical distributions. */
#include <curupixa/gene_species.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)
static void
measure (const char *name, clock_t start, int repetitions, int allocations, double check)
{
  printf ("%s\t%d\t%.6f\t%d\t%.12g\n", name, repetitions, (double)(clock () - start) / CLOCKS_PER_SEC, allocations,
          check);
}
static void
aggregate (void)
{
  enum { n = 256 };
  crpx_distance_matrix_t genes, out;
  OK (crpx_distance_matrix_new (n + 1, &genes));
  OK (crpx_distance_matrix_new (n, &out));
  size_t ids[n + 1];
  for (size_t i = 0; i < n; i++) {
    ids[i] = i;
    for (size_t j = 0; j < i; j++) OK (crpx_distance_matrix_set (genes, i, j, i - j));
  }
  /* The last row has no observations. Map it twice to force the multicopy path on identical data. */
  for (int copies = 0; copies < 2; copies++) {
    ids[n] = copies ? 0 : SIZE_MAX;
    crpx_family_distances *f;
    OK (crpx_family_distances_new (n, &f));
    clock_t start = clock ();
    for (int i = 0; i < 500; i++) OK (crpx_family_distances_add (f, genes, ids, 1, NULL));
    measure (copies ? "family_general" : "family_single", start, 500, copies ? 2 : 0, 0);
    for (int mode = 0; mode < 6; mode++) {
      OK (crpx_family_distances_export (f, mode / 2, mode % 2, out, NULL));
      const double *d = crpx_distance_matrix_data (out, NULL);
      for (size_t i = 1, k = 0; i < n; i++)
        for (size_t j = 0; j < i; j++) assert (d[k++] == i - j);
    }
    crpx_family_distances_free (f);
  }
  crpx_distance_matrix_free (out);
  crpx_distance_matrix_free (genes);
}
enum { length = 4096, rows = 1024 };
static char sequences[rows][length];
static crpx_status
compare (void *data, size_t i, size_t j, double bound, double *value)
{
  crpx_dna_score s;
  crpx_status status =
      crpx_dna_compare (sequences[i], sequences[j], length, CRPX_DNA_COMPATIBLE, false, data ? bound : INFINITY, &s);
  if (!status) *value = s.differences;
  return status;
}
static void
search (void)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 4, 0);
  for (size_t i = 0; i < rows; i++)
    for (size_t j = 0; j < length; j++) sequences[i][j] = crpx_rng_stream_next (&rng) % rows < i ? 'C' : 'A';
  size_t ids[10];
  crpx_queue *q;
  OK (crpx_queue_new (10, NULL, NULL, &q));
  for (int bounded = 0; bounded < 2; bounded++) {
    clock_t start = clock ();
    for (int r = 0; r < 20; r++) {
      crpx_queue_clear (q);
      OK (crpx_neighbours_scan (q, 0, 1, rows - 1, INFINITY, false, compare, bounded ? &rng : NULL, NULL, NULL));
    }
    measure (bounded ? "dna_bounded" : "dna_full", start, 20, 0, 0);
    for (int i = 0; i < 10; i++) {
      crpx_neighbour hit;
      OK (crpx_queue_pop (q, &hit));
      if (bounded) assert (ids[i] == hit.id);
      else ids[i] = hit.id;
    }
  }
  crpx_queue_free (q);
}
/* Additive distances on a line with variable pendant lengths. Hold out every pair individually. */
static void
recover (void)
{
  enum { n = 20 };
  crpx_distance_matrix_t matrix;
  OK (crpx_distance_matrix_new (n, &matrix));
  for (int i = 1; i < n; i++)
    for (int j = 0; j < i; j++) OK (crpx_distance_matrix_set (matrix, i, j, (i - j) + 2 + i % 4 + j % 4));
  const char *names[] = {"ultrametric", "four_point", "path"};
  for (int rule = 0; rule < 3; rule++) {
    double error = 0;
    clock_t start = clock ();
    for (int i = 1; i < n; i++)
      for (int j = 0; j < i; j++) {
        double observed, predicted;
        size_t remaining;
        crpx_distance_matrix_t copy;
        OK (crpx_distance_matrix_get (matrix, i, j, &observed));
        OK (crpx_distance_matrix_set (matrix, i, j, NAN));
        OK (crpx_distance_matrix_complete (matrix, rule, 1, &copy, &remaining));
        assert (!remaining);
        OK (crpx_distance_matrix_get (copy, i, j, &predicted));
        error += fabs (predicted - observed);
        OK (crpx_distance_matrix_set (matrix, i, j, observed));
        crpx_distance_matrix_free (copy);
      }
    measure (names[rule], start, n * (n - 1) / 2, 3 * n * (n - 1) / 2, error / (n * (n - 1) / 2));
  }
  crpx_distance_matrix_free (matrix);
}
int
main (void)
{
  printf ("case\trepetitions\tcpu_seconds\texplicit_allocations\tmean_absolute_error\n");
  aggregate ();
  search ();
  recover ();
  return 0;
}
