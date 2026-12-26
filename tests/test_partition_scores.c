/* SPDX-License-Identifier: MIT */
/* Compare contingency scores with explicit pairs, pointwise counts and exhaustive small matchings. */
#include <curupixa/core.h>
#include <assert.h>
#include <math.h>
#include <stdint.h>
#define OK(call) assert ((call) == CRPX_OK)
#define CLOSE(x, y) assert (fabs ((x) - (y)) < 1e-12)

static void
test_intersections (void)
{
  const size_t first[] = {9, 9, 4000, 4000}, second[] = {SIZE_MAX, SIZE_MAX, SIZE_MAX, 1};
  crpx_partition_cell cells[4];
  crpx_partition_comparison s;
  OK (crpx_partition_compare (first, second, 4, &s, cells));
  assert (s.first_clusters == 2 && s.second_clusters == 2 && s.intersections == 3);
  assert (cells[0].first == 9 && cells[0].second == SIZE_MAX && cells[0].count == 2);
  assert (cells[1].first == 4000 && cells[1].second == 1 && cells[1].count == 1);
  assert (cells[2].first_size == 2 && cells[2].second_size == 3 && cells[2].count == 1);
  assert (s.first_pairs == 2 && s.second_pairs == 3 && s.shared_pairs == 1);
  CLOSE (s.rand_index, 0.5);
  CLOSE (s.adjusted_rand, 0);
  CLOSE (s.wallace_first_to_second, 0.5);
  CLOSE (s.wallace_second_to_first, 1.0 / 3);
  CLOSE (s.adjusted_wallace_first_to_second, 0);
  CLOSE (s.adjusted_wallace_second_to_first, 0);
  CLOSE (s.fowlkes_mallows, sqrt (1.0 / 6));
  CLOSE (s.jaccard, 0.25);
  CLOSE (s.dice, 0.4);
  CLOSE (s.bcubed_precision, 0.75);
  CLOSE (s.bcubed_recall, 2.0 / 3);
  CLOSE (s.bcubed_f1, 12.0 / 17);
  double h = log (4.0) - 0.75 * log (3.0), mi = h - 0.5 * log (2.0);
  CLOSE (s.first_entropy, log (2.0));
  CLOSE (s.second_entropy, h);
  CLOSE (s.mutual_information, mi);
  CLOSE (s.variation_of_information, h + log (2.0) - 2 * mi);
  CLOSE (s.homogeneity, mi / h);
  CLOSE (s.completeness, mi / log (2.0));
  CLOSE (s.v_measure, 2 * mi / (h + log (2.0)));

  const size_t constant[] = {0, 0, 0}, unique[] = {0, 2, 1};
  OK (crpx_partition_compare (constant, constant, 3, &s, NULL));
  assert (s.adjusted_rand == 1 && s.v_measure == 1 && isnan (s.adjusted_wallace_first_to_second));
  OK (crpx_partition_compare (unique, unique, 3, &s, NULL));
  assert (s.adjusted_rand == 1 && s.v_measure == 1 && isnan (s.dice) && isnan (s.wallace_first_to_second));
  OK (crpx_partition_compare (unique, constant, 3, &s, NULL));
  assert (s.homogeneity == 1 && s.completeness == 0 && s.v_measure == 0 && s.adjusted_rand == 0);
  assert (crpx_partition_compare (first, second, 1, &s, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_partition_compare (first, second, SIZE_MAX, &s, NULL) == CRPX_ERROR_OVERFLOW);
}

/* Enumerate all distinct labellings of four observations with up to three groups. Compact IDs by order of first occurrence. */
static size_t
decode (size_t code, size_t *labels)
{
  size_t count = 0;
  for (size_t i = 0; i < 4; ++i, code /= 3) {
    labels[i] = code % 3;
    if (labels[i] > count) return 0;
    if (labels[i] == count) ++count;
  }
  return count;
}

static void
test_comparison (void)
{
  const size_t permutations[][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  for (size_t i = 0; i < 81; ++i) {
    size_t first[4], ka = decode (i, first);
    if (!ka) continue;
    for (size_t j = 0; j < 81; ++j) {
      size_t second[4], kb = decode (j, second);
      if (!kb) continue;
      crpx_partition_comparison s;
      OK (crpx_partition_compare (first, second, 4, &s, NULL));
      assert (s.first_clusters == ka && s.second_clusters == kb);
      size_t pa = 0, pb = 0, both = 0;
      double precision = 0, recall = 0;
      for (size_t p = 0; p < 4; ++p) {
        size_t a = 0, b = 0, c = 0;
        for (size_t q = 0; q < 4; ++q) {
          bool same_a = first[p] == first[q], same_b = second[p] == second[q];
          a += same_a;
          b += same_b;
          c += same_a && same_b;
          if (q >= p) continue;
          pa += same_a;
          pb += same_b;
          both += same_a && same_b;
        }
        precision += (double)c / a;
        recall += (double)c / b;
      }
      assert (s.first_pairs == pa && s.second_pairs == pb && s.shared_pairs == both);
      CLOSE (s.bcubed_precision, precision / 4);
      CLOSE (s.bcubed_recall, recall / 4);
      double expected = pa * pb / 6.0, limit = (pa + pb) / 2.0;
      if (expected != limit) CLOSE (s.adjusted_rand, (both - expected) / (limit - expected));
      else CLOSE (s.adjusted_rand, 1);
      CLOSE (s.variation_of_information, s.first_entropy + s.second_entropy - 2 * s.mutual_information);

      size_t mapping[3], matched = 0, optimum = 0;
      OK (crpx_partition_match (first, ka, second, kb, 4, mapping, &matched));
      /* Padding both sides with empty groups leaves the best overlap unchanged. */
      for (size_t perm = 0; perm < 6; ++perm) {
        size_t score = 0;
        for (size_t p = 0; p < 4; ++p) score += permutations[perm][first[p]] == second[p];
        if (score > optimum) optimum = score;
      }
      size_t check = 0, mapped = 0;
      for (size_t p = 0; p < 4; ++p) check += mapping[first[p]] == second[p];
      for (size_t p = 0; p < ka; ++p) {
        if (mapping[p] == SIZE_MAX) continue;
        ++mapped;
        assert (mapping[p] < kb);
        for (size_t q = 0; q < p; ++q) assert (mapping[p] != mapping[q]);
      }
      assert (mapped == (ka < kb ? ka : kb) && matched == check && matched == optimum);
    }
  }
}

static void
test_coassociation (void)
{
  const size_t labels[] = {1, 1, 2, 9, 9, 9, 0, 1, 1};
  double weights[] = {1, 0, 3}, value;
  crpx_distance_matrix_t m;
  OK (crpx_partition_coassociation_distances (labels, 3, 3, weights, &m));
  OK (crpx_distance_matrix_get (m, 0, 1, &value));
  CLOSE (value, 0.75);
  OK (crpx_distance_matrix_get (m, 0, 2, &value));
  CLOSE (value, 1);
  OK (crpx_distance_matrix_get (m, 1, 2, &value));
  CLOSE (value, 0.25);
  crpx_distance_matrix_free (m);
  OK (crpx_partition_coassociation_distances (labels, 3, 3, NULL, &m));
  OK (crpx_distance_matrix_get (m, 0, 2, &value));
  CLOSE (value, 2.0 / 3);
  crpx_distance_matrix_free (m);
  weights[1] = -1;
  assert (crpx_partition_coassociation_distances (labels, 3, 3, weights, &m) == CRPX_ERROR_INVALID_ARGUMENT && !m);
}

static void
test_internal (void)
{
  const double x[] = {0, 2, 8, 10};
  const size_t groups[] = {0, 0, 1, 1}, medoids[] = {0, 3}, split[] = {0, 1, 2, 2};
  crpx_distance_matrix_t m;
  OK (crpx_distance_matrix_new (4, &m));
  for (size_t i = 1; i < 4; ++i)
    for (size_t j = 0; j < i; ++j) OK (crpx_distance_matrix_set (m, i, j, fabs (x[i] - x[j])));
  crpx_silhouette items[4];
  double mean, dunn;
  OK (crpx_partition_silhouette (m, groups, 2, items, &mean));
  assert (items[0].neighbour == 1 && items[0].within == 2 && items[0].between == 9);
  assert (items[2].neighbour == 0 && items[2].between == 7);
  CLOSE (mean, 47.0 / 63);
  OK (crpx_partition_silhouette (m, split, 3, items, NULL));
  assert (items[0].neighbour == 1 && items[0].width == 0 && items[1].within == 0);
  OK (crpx_partition_dunn (m, groups, 2, &dunn));
  CLOSE (dunn, 3);
  assert (crpx_partition_silhouette (m, groups, 3, items, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_partition_dunn (m, split, 2, &dunn) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_distance_matrix_set (m, 1, 2, NAN));
  assert (crpx_partition_silhouette (m, groups, 2, items, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_partition_dunn (m, groups, 2, &dunn) == CRPX_ERROR_INVALID_ARGUMENT);
  /* Neither endpoint of the missing pair is a medoid. */
  OK (crpx_medoid_silhouette (m, medoids, 2, items, &mean));
  assert (items[2].neighbour == 0 && items[2].between == 8 && items[2].within == 2);
  CLOSE (mean, 0.875);
  assert (crpx_medoid_silhouette (m, groups, 2, items, &mean) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_distance_matrix_fill (m, 0));
  OK (crpx_medoid_silhouette (m, medoids, 2, items, &mean));
  assert (mean == 0 && items[0].neighbour == 1);
  OK (crpx_partition_silhouette (m, split, 3, items, &mean));
  assert (mean == 0 && items[2].neighbour == 0);
  OK (crpx_partition_dunn (m, groups, 2, &dunn));
  assert (isnan (dunn));
  crpx_distance_matrix_free (m);

  crpx_centroid_scores s;
  OK (crpx_partition_centroid_scores (x, 4, 1, groups, 2, &s));
  CLOSE (s.within_ss, 4);
  CLOSE (s.between_ss, 64);
  CLOSE (s.calinski_harabasz, 32);
  CLOSE (s.davies_bouldin, 0.25);
  double y[] = {0, 1, 0, 1, 2, 3, 2, 3};
  OK (crpx_partition_centroid_scores (y, 4, 2, groups, 2, &s));
  assert (isinf (s.calinski_harabasz) && s.davies_bouldin == 0);
  const size_t mixed[] = {0, 1, 0, 1};
  OK (crpx_partition_centroid_scores (y, 4, 2, mixed, 2, &s));
  assert (s.calinski_harabasz == 0 && isinf (s.davies_bouldin));
  y[7] = NAN;
  assert (crpx_partition_centroid_scores (y, 4, 2, groups, 2, &s) == CRPX_ERROR_INVALID_ARGUMENT);
}

int
main (void)
{
  test_intersections ();
  test_comparison ();
  test_coassociation ();
  test_internal ();
  return 0;
}
