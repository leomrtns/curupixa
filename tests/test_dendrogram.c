/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* This test links only Core. Compare all pairwise merge dissimilarities,
   allowing different binary resolutions of tied single-linkage joins. */
#include "core.h"
#include <assert.h>
#include <math.h>
#include <float.h>

#define OK(call) assert ((call) == CRPX_OK)

static crpx_status
weight (void *data, size_t i, size_t j, double *value)
{ return crpx_distance_matrix_get (data, i, j, value); }

static void
check_merges (const crpx_dendrogram *d, const double expected[6])
{
  assert (crpx_dendrogram_size (d) == 4);
  const crpx_merge *rows = crpx_dendrogram_merges (d);
  double heights[7] = {0};
  unsigned sets[7] = {1, 2, 4, 8};
  for (size_t k = 0; k < 3; ++k) {
    size_t i = rows[k].first, j = rows[k].second;
    assert (i < 4 + k && j < 4 + k && !(sets[i] & sets[j]));
    assert (rows[k].first_length >= 0 && rows[k].second_length >= 0);
    sets[4 + k] = sets[i] | sets[j];
    heights[4 + k] = heights[i] + rows[k].first_length;
    assert (fabs (heights[4 + k] - heights[j] - rows[k].second_length) < 1e-12);
    for (size_t a = 1; a < 4; ++a)
      for (size_t b = 0; b < a; ++b) {
        unsigned pair = (1u << a) | (1u << b);
        if ((sets[i] & pair) && (sets[j] & pair))
          assert (fabs (2 * heights[4 + k] - expected[a * (a - 1) / 2 + b]) < 1e-12);
      }
  }
  assert (sets[6] == 15);
}

static crpx_status
line_distance (void *data, size_t a, size_t b, double bound, double *d)
{
  (void)data;
  *d = fabs ((double)a - (double)b);
  if (*d > bound) *d = INFINITY;
  return CRPX_OK;
}
static void
neighbours (void)
{
  crpx_queue *q;
  OK (crpx_queue_new (3, NULL, NULL, &q));
  OK (crpx_neighbours_scan (q, 8, 0, 20, INFINITY, true, line_distance, NULL, NULL, NULL));
  crpx_neighbour item;
  size_t ids[] = {6, 9, 7};
  for (size_t i = 0; i < 3; i++) {
    OK (crpx_queue_pop (q, &item));
    assert (item.id == ids[i]);
  }
  crpx_queue_free (q);
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 0, 1);
  for (int mode = 0; mode < 3; mode++) {
    size_t ref[5];
    double row[5];
    OK (crpx_landmarks_select (5, 5, mode, &rng, line_distance, NULL, ref));
    OK (crpx_landmark_row (10, ref, 5, line_distance, NULL, row));
    for (int i = 0; i < 5; i++) {
      assert (row[i] == 10 - ref[i]);
      for (int j = 0; j < i; j++) assert (ref[i] != ref[j]);
    }
  }
}

static void
partitions (void)
{
  double x[] = {0, 1, 2, 10, 11, 12};
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 99, 0);
  crpx_partition *p;
  OK (crpx_kmeans_fit (x, 6, 1, 2, NULL, &rng, 100, &p));
  assert (p->k == 2 && p->cost == 4 && p->converged);
  crpx_partition_free (p);
  crpx_bisection o = {6, 3, 1, SIZE_MAX, 100, 0};
  OK (crpx_kmeans_bisect (x, 6, 1, &o, &rng, &p));
  assert (p->k == 2 && p->cost == 4);
  crpx_partition_free (p);
  crpx_distance_matrix_t m;
  OK (crpx_distance_matrix_new (6, &m));
  double pref[6];
  size_t offsets[7], ids[18];
  for (size_t i = 0; i < 6; i++) {
    pref[i] = -5;
    for (size_t j = 0; j < i; j++) OK (crpx_distance_matrix_set (m, i, j, x[i] - x[j]));
    offsets[i] = i * 3;
    for (size_t j = 0; j < 3; j++) ids[3 * i + j] = 3 * (i / 3) + j;
  }
  offsets[6] = 18;
  for (int sparse = 0; sparse < 2; sparse++) {
    OK (crpx_affinity_propagation_fit (m, pref, sparse ? offsets : NULL, sparse ? ids : NULL, 0.6, 15, 200, &p));
    assert (p->k == 2 && p->converged && p->exemplars[0] == 1 && p->exemplars[1] == 4 && p->cost == 4);
    crpx_partition_free (p);
  }
  crpx_distance_matrix_free (m);
  crpx_sketch *a, *b;
  OK (crpx_sketch_new (3, UINT64_MAX, &a));
  OK (crpx_sketch_new (3, UINT64_MAX, &b));
  for (int i = 6; i >= 1; i--) {
    OK (crpx_sketch_add (a, i, 1));
    OK (crpx_sketch_add (b, i + 1, 2));
  }
  crpx_sketch_overlap overlap;
  OK (crpx_sketch_compare (a, b, &overlap));
  assert (overlap.common == 2 && overlap.sampled_union == 3 && overlap.weighted_jaccard == 0.4);
  crpx_sketch_free (a);
  crpx_sketch_free (b);
  crpx_minhash *u, *v;
  OK (crpx_minhash_new (2048, 11, &u));
  OK (crpx_minhash_new (2048, 11, &v));
  OK (crpx_minhash_add (u, 1, 1));
  OK (crpx_minhash_add (u, 2, 1));
  OK (crpx_minhash_add (v, 2, 2));
  double sim;
  OK (crpx_minhash_similarity (u, v, &sim));
  assert (fabs (sim - 0.5) < 0.06);
  /* Every coordinate must agree after reordering and globally rescaling the same stream. */
  OK (crpx_minhash_add (v, 1, 2));
  for (size_t k = 3; k < 200; ++k) {
    OK (crpx_minhash_add (u, k, (double)k));
    OK (crpx_minhash_add (v, 202 - k, 2.0 * (202 - k)));
  }
  OK (crpx_minhash_similarity (u, v, &sim));
  assert (sim == 1);
  crpx_minhash_free (u);
  crpx_minhash_free (v);
  crpx_count_min *cms;
  OK (crpx_count_min_new (16, 4, 12, &cms));
  OK (crpx_count_min_add (cms, 44, UINT64_MAX));
  assert (crpx_count_min_add (cms, 44, 1) == CRPX_ERROR_OVERFLOW);
  uint64_t count;
  OK (crpx_count_min_get (cms, 44, &count));
  assert (count == UINT64_MAX);
  crpx_count_min_free (cms);
}

/* Identical observations and changes of distance units must not create positive rounding artefacts. */
static void
estimated_zeros (void)
{
  const double scales[] = {1, 0x1p-700, 0x1p700};
  for (size_t k = 0; k < 3; ++k) {
    crpx_distance_matrix_t matrix;
    OK (crpx_distance_matrix_new (4, &matrix));
    const double lengths[] = {0, 0, .1, .2};
    for (size_t i = 1; i < 4; ++i) for (size_t j = 0; j < i; ++j)
      OK (crpx_distance_matrix_set (matrix, i, j, scales[k] * (lengths[i] + lengths[j])));
    for (crpx_join_method method = CRPX_JOIN_NJ; method <= CRPX_JOIN_BIONJ; ++method) {
      crpx_dendrogram *d;
      OK (crpx_dendrogram_new (matrix, method, false, &d));
      const crpx_merge *rows = crpx_dendrogram_merges (d);
      double total[7] = {0};
      for (size_t i = 0; i < 3; ++i) {
        assert (rows[i].first_length >= 0 && rows[i].second_length >= 0);
        /* Both observations at the origin must have a zero path to their first common merge. */
        if (rows[i].first < 2) assert (rows[i].first_length == 0);
        if (rows[i].second < 2) assert (rows[i].second_length == 0);
        total[4+i] = total[rows[i].first] + total[rows[i].second] + rows[i].first_length + rows[i].second_length;
      }
      assert (fabs (total[6] / scales[k] - .3) < 32 * DBL_EPSILON);
      crpx_dendrogram_free (d);
    }
    crpx_distance_matrix_free (matrix);
  }
}

/* A small observed pair distance must survive a much larger distance elsewhere. */
static void
retain_small_observation (void)
{
  crpx_distance_matrix_t matrix;
  OK (crpx_distance_matrix_new (5, &matrix));
  double tiny = 0x1p-60;
  double values[] = {tiny, 1, 1, 1, 1, 1, 1, 1, 1, 1};
  for (size_t i = 1; i < 5; ++i) for (size_t j = 0; j < i; ++j)
    OK (crpx_distance_matrix_set (matrix, i, j, values[i * (i-1)/2 + j]));
  for (crpx_join_method method = CRPX_JOIN_NJ; method <= CRPX_JOIN_BIONJ; ++method) {
    crpx_dendrogram *d;
    OK (crpx_dendrogram_new (matrix, method, false, &d));
    const crpx_merge *first = crpx_dendrogram_merges (d);
    assert (first->first < 2 && first->second < 2);
    assert (first->first_length > 0 && first->second_length > 0);
    assert (first->first_length + first->second_length == tiny);
    crpx_dendrogram_free (d);
  }
  crpx_distance_matrix_free (matrix);
}

int
main (void)
{
  estimated_zeros ();
  retain_small_observation ();
  partitions ();
  neighbours ();
  /* Points at 0,1,3,7. The final average is (7+6+4)/3. */
  const double distances[] = {1, 3, 2, 7, 6, 4};
  const double single[] = {1, 2, 2, 4, 4, 4};
  const double complete[] = {1, 3, 3, 7, 7, 7};
  const double average[] = {1, 2.5, 2.5, 17.0 / 3, 17.0 / 3, 17.0 / 3};
  const double *expected[] = {single, complete, average};
  crpx_distance_matrix_t m = NULL;
  crpx_dendrogram *d = NULL;
  OK (crpx_distance_matrix_new (4, &m));
  assert (crpx_dendrogram_new (m, CRPX_LINKAGE_AVERAGE, false, &d) == CRPX_ERROR_INVALID_ARGUMENT && !d);
  size_t k = 0;
  for (size_t i = 0; i < 4; ++i)
    for (size_t j = 0; j < i; ++j) OK (crpx_distance_matrix_set (m, i, j, distances[k++]));
  for (int i = CRPX_LINKAGE_SINGLE; i <= CRPX_JOIN_BIONJ; ++i) {
    OK (crpx_dendrogram_new (m, (crpx_join_method)i, true, &d));
    assert (crpx_dendrogram_method (d) == (crpx_join_method)i);
    if (i <= CRPX_LINKAGE_AVERAGE) check_merges (d, expected[i]);
    crpx_dendrogram_free (d);
  }
  for (int i = CRPX_LINKAGE_WPGMA; i <= CRPX_LINKAGE_MEDIAN; i++) {
    double h = i == CRPX_LINKAGE_WARD ? 2.5 * sqrt (4.0 / 3) : 2.5;
    double last = i == CRPX_LINKAGE_WARD ? 17.0 / 3 * sqrt (1.5) : i == CRPX_LINKAGE_CENTROID ? 17.0 / 3 : 5.25;
    double heights[] = {1, h, h, last, last, last};
    OK (crpx_dendrogram_new (m, i, false, &d));
    check_merges (d, heights);
    crpx_dendrogram_free (d);
  }
  crpx_spanning_forest *mst = NULL;
  OK (crpx_graph_find_minimum_spanning_forest_prim_dense (4, weight, m, &mst));
  crpx_distance_matrix_free (m);
  OK (crpx_dendrogram_new_from_mst (mst, &d));
  crpx_spanning_forest_free (mst);
  check_merges (d, single);
  crpx_dendrogram_free (d);

  crpx_graph_edge cyclic[] = {{0, 1, 1}, {1, 2, 1}, {2, 0, 1}};
  crpx_spanning_forest invalid = {4, 3, 1, cyclic, 3};
  assert (crpx_dendrogram_new_from_mst (&invalid, &d) == CRPX_ERROR_TOPOLOGY && !d);
  invalid.components = 2;
  assert (crpx_dendrogram_new_from_mst (&invalid, &d) == CRPX_ERROR_INVALID_ARGUMENT && !d);
  OK (crpx_distance_matrix_new (1, &m));
  OK (crpx_dendrogram_new (m, CRPX_JOIN_NJ, false, &d));
  assert (crpx_dendrogram_size (d) == 1 && !crpx_dendrogram_merges (d));
  crpx_dendrogram_free (d);
  crpx_distance_matrix_free (m);

  /* Verify that both hash primitives and key storage link in Core alone. */
  assert (crpx_mumhash64_mixer (UINT64_MAX, UINT64_MAX) == UINT64_MAX);
  assert (crpx_wyhash64_mixer (UINT64_MAX, UINT64_MAX) == UINT64_MAX);
  crpx_hashtable_t table = NULL;
  OK (crpx_hashtable_new (4, 1, &table));
  uint64_t key = crpx_fnv_hash64 ("abc", 3), value;
  OK (crpx_hashtable_put_string (table, "abc", key, NULL));
  OK (crpx_hashtable_get_string (table, "abc", &value));
  assert (value == key);
  crpx_hashtable_free (table);
  return 0;
}
