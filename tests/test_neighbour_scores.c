/* SPDX-License-Identifier: MIT */
/* Direct distances, tied observations, held-out predictions and a dense graph oracle. */
#include <curupixa/core.h>
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

#define OK(call) assert ((call) == CRPX_OK)
#define INVALID(call) assert ((call) == CRPX_ERROR_INVALID_ARGUMENT)

static void
close_to (double x, double y)
{ assert (x == y || fabs (x - y) < 1e-12 * fmax (1, fabs (y))); }

static crpx_status
line (void *data, size_t i, size_t j, double bound, double *out)
{
  const double *x = data;
  double d = fabs (x[i] - x[j]);
  *out = d > bound ? INFINITY : d;
  return CRPX_OK;
}

static crpx_status
fail (void *data, size_t i, size_t j, double bound, double *out)
{
  if (!i && j == 2) return CRPX_ERROR_IO;
  return line (data, i, j, bound, out);
}

static void
example (void)
{
  double x[] = {0, 1, 2, 10, 0, 11};
  crpx_neighbour rows[12], query[4];
  /* Retain three neighbours and reuse the first two at each reference. */
  OK (crpx_knn_find_training_neighbours (4, 3, line, x, rows));
  crpx_knn_reference *ref;
  OK (crpx_knn_reference_new (4, 3, 2, rows, &ref));
  crpx_knn_scores s;
  OK (crpx_knn_score (ref, rows + 9, &s));
  assert (s.nearest == 8 && s.kth == 9 && s.mean == 8.5 && s.median == 8.5);
  close_to (s.rms, sqrt (72.5));
  close_to (s.lof, 8.5 * (1 / 1.5 + 1 / 2.0) / 2);
  close_to (s.simplified_lof, 8.5 * (1 / 1.5 + 1) / 2);
  close_to (s.radius_ratio, 9 * (1 / 2.0 + 1) / 2);
  close_to (s.dimension, 1 / log (9.0 / 8));
  double a = sqrt (2.5), b = sqrt (72.5), plof = 2 * b / (1 + a) - 1;
  close_to (s.plof, plof);
  double p = 2 * a / (1 + a) - 1, q = 1 / a - 1, loop;
  OK (crpx_knn_loop_score (ref, plof, 3, &loop));
  close_to (loop, erf (plof / (3 * sqrt ((2 * p * p + q * q + plof * plof) / 2))));
  INVALID (crpx_knn_loop_score (ref, plof, 0, &loop));

  size_t mutual, degree, shared;
  const size_t *incoming;
  double inflo, similarity;
  OK (crpx_knn_incoming (ref, 3, &incoming, &degree));
  assert (degree == 0);
  OK (crpx_knn_connectivity (ref, 2, &mutual, &inflo));
  assert (mutual == 2);
  close_to (inflo, (2 + 1 + 2.0 / 9) / 3);
  OK (crpx_knn_shared (ref, 0, 1, &shared, &similarity));
  assert (shared == 1);
  close_to (similarity, 1.0 / 3);

  double scratch[2], ldof, chain[4], cof;
  for (size_t i = 0; i < 4; ++i) OK (crpx_knn_geometry (4, 2, rows + 3 * i, line, x, scratch, &ldof, chain + i));
  close_to (ldof, 8.5);
  close_to (chain[3], 17.0 / 3);
  OK (crpx_knn_cof (4, 2, rows + 9, chain, chain[3], &cof));
  close_to (cof, 17.0 / 3);
  assert (crpx_knn_geometry (4, 2, rows + 3, fail, x, scratch, &ldof, &cof) == CRPX_ERROR_IO);
  assert (crpx_knn_find_training_neighbours (4, 2, fail, x, rows) == CRPX_ERROR_IO);

  /* A new point at the first location retains the exact match. The graph stays fixed. */
  OK (crpx_knn_find_query_neighbours (4, 2, 4, 2, line, x, query));
  OK (crpx_knn_score (ref, query, &s));
  assert (s.nearest == 0 && isnan (s.dimension));
  close_to (s.lof, 0.875);
  size_t labels[] = {1, 0, 0, 1}, counts[2], winner;
  double entropy, mean;
  OK (crpx_knn_classify (4, 2, query + 2, labels, 2, counts, &winner, &entropy));
  assert (winner == 0 && counts[0] == 1 && counts[1] == 1);
  close_to (entropy, log (2));
  OK (crpx_knn_regress (4, 2, query + 2, x, &mean));
  close_to (mean, 6);
  INVALID (crpx_knn_classify (4, 2, query, labels, 1, counts, &winner, &entropy));
  INVALID (crpx_knn_incoming (ref, 4, &incoming, &degree));
  crpx_knn_reference_free (ref);
}

static void
duplicates (void)
{
  double x[] = {2, 2, 2, 3};
  crpx_neighbour rows[8];
  OK (crpx_knn_find_training_neighbours (4, 2, line, x, rows));
  assert (rows[0].id == 1 && rows[1].id == 2 && rows[2].id == 0 && rows[3].id == 2);
  crpx_knn_reference *ref;
  crpx_knn_scores s;
  OK (crpx_knn_reference_new (4, 2, 2, rows, &ref));
  OK (crpx_knn_score (ref, rows, &s));
  assert (s.lof == 1 && s.simplified_lof == 1 && s.plof == 0 && isnan (s.dimension));
  OK (crpx_knn_score (ref, rows + 6, &s));
  assert (s.lof == INFINITY && s.simplified_lof == INFINITY && s.plof == INFINITY);
  double value;
  assert (crpx_knn_loop_score (ref, s.plof, 3, &value) == CRPX_ERROR_NUMERIC);
  crpx_knn_reference_free (ref);
  OK (crpx_knn_reference_new (3, 2, 2, rows, &ref));
  OK (crpx_knn_score (ref, rows + 6, &s));
  OK (crpx_knn_loop_score (ref, s.plof, 3, &value));
  assert (value == 1);
  OK (crpx_knn_loop_score (ref, 0, 3, &value));
  assert (value == 0);
  crpx_knn_reference_free (ref);

  rows[1] = (crpx_neighbour){1, 1}; /* repeated ID, different distance */
  INVALID (crpx_knn_reference_new (3, 2, 2, rows, &ref));
  assert (!ref);
  rows[1] = (crpx_neighbour){0, 1};
  INVALID (crpx_knn_reference_new (3, 2, 2, rows, &ref));
  rows[1] = (crpx_neighbour){2, NAN};
  INVALID (crpx_knn_reference_new (3, 2, 2, rows, &ref));
  INVALID (crpx_knn_reference_new (3, 1, 2, rows, &ref));
  INVALID (crpx_knn_find_training_neighbours (3, 3, line, x, rows));
  assert (crpx_knn_find_query_neighbours (3, 2, SIZE_MAX, 2, line, x, rows) == CRPX_ERROR_OVERFLOW);
  assert (crpx_knn_reference_new (SIZE_MAX, 2, 2, rows, &ref) == CRPX_ERROR_OVERFLOW);

  crpx_neighbour row[] = {{1, DBL_MAX / 2}, {0, DBL_MAX}};
  double extreme[] = {DBL_MAX, -DBL_MAX};
  OK (crpx_knn_regress (2, 2, row, extreme, &value));
  assert (value == 0);
}

/* Check every k against dense membership, counting candidates ahead of each observation directly. The callback can return infinity above
   the current bound. Equal distances still need exact IDs. */
static void
dense_oracle (void)
{
  enum { N = 19, K = N - 1 };
  double x[N];
  for (size_t i = 0; i < N; ++i) x[i] = (i * i + 3 * i) % 37;
  crpx_neighbour rows[N * K];
  OK (crpx_knn_find_training_neighbours (N, K, line, x, rows));
  for (size_t k = 1; k <= K; ++k) {
    crpx_knn_reference *ref;
    crpx_neighbour partial[N * K];
    OK (crpx_knn_find_training_neighbours (N, k, line, x, partial));
    OK (crpx_knn_reference_new (N, K, k, rows, &ref));
    bool adjacency[N][N] = {{0}};
    double radius[N] = {0}, reach[N] = {0};
    for (size_t i = 0; i < N; ++i)
      for (size_t j = 0; j < N; ++j) {
        if (j == i) continue;
        double d = fabs (x[i] - x[j]);
        size_t rank = 0;
        for (size_t t = 0; t < N; ++t) {
          double other = fabs (x[i] - x[t]);
          rank += t != i && (other < d || (other == d && t < j));
        }
        adjacency[i][j] = rank < k;
        if (rank < k) {
          radius[i] = fmax (radius[i], d);
          assert (partial[i * k + rank].id == j && rows[i * K + rank].id == j);
        }
      }
    for (size_t i = 0; i < N; ++i)
      for (size_t j = 0; j < N; ++j) if (adjacency[i][j]) reach[i] += fmax (fabs (x[i] - x[j]), radius[j]) / k;
    for (size_t i = 0; i < N; ++i) {
      size_t degree, mutual, expected = 0, both = 0;
      const size_t *incoming;
      double inflo, lof = 0;
      OK (crpx_knn_incoming (ref, i, &incoming, &degree));
      OK (crpx_knn_connectivity (ref, i, &mutual, &inflo));
      for (size_t j = 0; j < N; ++j) {
        if (adjacency[j][i]) {
          assert (expected < degree && incoming[expected] == j);
          ++expected;
          both += adjacency[i][j];
        }
        if (adjacency[i][j]) lof += (reach[i] == reach[j] ? 1 : reach[j] ? reach[i] / reach[j] : INFINITY) / k;
        size_t common = 0, shared;
        double jaccard;
        for (size_t t = 0; t < N; ++t) common += adjacency[i][t] && adjacency[j][t];
        OK (crpx_knn_shared (ref, i, j, &shared, &jaccard));
        assert (shared == common);
        close_to (jaccard, (double)common / (2 * k - common));
      }
      assert (degree == expected && mutual == both);
      crpx_knn_scores scores;
      OK (crpx_knn_score (ref, rows + i * K, &scores));
      close_to (scores.lof, lof);
    }
    crpx_knn_reference_free (ref);
  }
}

int
main (void)
{
  example ();
  duplicates ();
  dense_oracle ();
  return 0;
}
