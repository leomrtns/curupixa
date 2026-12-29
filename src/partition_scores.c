/* SPDX-License-Identifier: MIT */
/* Partition comparisons count occupied intersections. Internal indices use the supplied dissimilarities or coordinates, independently of
   how the labels were estimated. */
#include "partition.h"
#include "assignment.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static int
by_first (const void *left, const void *right)
{
  const crpx_partition_cell *a = left, *b = right;
  if (a->first != b->first) return a->first < b->first ? -1 : 1;
  return (a->second > b->second) - (a->second < b->second);
}

static int
by_second (const void *left, const void *right)
{
  const crpx_partition_cell *a = left, *b = right;
  if (a->second != b->second) return a->second < b->second ? -1 : 1;
  return (a->first > b->first) - (a->first < b->first);
}

/* Divide the even factor before multiplying to keep all pair counts exact. */
static uint64_t
pairs (uint64_t n)
{ return n % 2 ? n * ((n - 1) / 2) : (n / 2) * (n - 1); }

/* The first sort groups observations by their reference label. Collapse equal label pairs in place and sort just these occupied cells to
   recover the other margin. */
static void
contingency (const size_t *first, const size_t *second, size_t n, crpx_partition_cell *cell,
             crpx_partition_comparison *result)
{
  for (size_t i = 0; i < n; ++i) cell[i] = (crpx_partition_cell){first[i], second[i], 1, 0, 0};
  qsort (cell, n, sizeof *cell, by_second);
  size_t used = 0;
  for (size_t i = 0; i < n;) {
    size_t end = i + 1;
    while (end < n && cell[end].second == cell[i].second) ++end;
    size_t size = end - i;
    ++result->second_clusters;
    result->second_pairs += pairs (size);
    while (i < end) {
      size_t next = i + 1;
      while (next < end && cell[next].first == cell[i].first) ++next;
      cell[used++] = (crpx_partition_cell){cell[i].first, cell[i].second, next - i, 0, size};
      i = next;
    }
  }
  result->intersections = used;
  qsort (cell, used, sizeof *cell, by_first);
  for (size_t i = 0; i < used;) {
    size_t end = i + 1, size = cell[i].count;
    while (end < used && cell[end].first == cell[i].first) size += cell[end++].count;
    ++result->first_clusters;
    result->first_pairs += pairs (size);
    while (i < end) cell[i++].first_size = size;
  }
}

static void
pair_scores (uint64_t total, crpx_partition_comparison *result)
{
  uint64_t first = result->first_pairs, second = result->second_pairs, common = result->shared_pairs;
  uint64_t only_first = first - common, only_second = second - common;
  /* The adjusted indices compare observed disagreements with their expectation under random permutations preserving both sets of cluster
     sizes. */
  long double expected_first = (long double)first * (total - second) / total;
  long double expected_second = (long double)second * (total - first) / total;
  long double different = only_first + only_second, expected = expected_first + expected_second;
  result->rand_index = 1 - different / total;
  result->adjusted_rand = expected ? 1 - different / expected : 1;
  result->jaccard = first || second ? (double)common / (first + only_second) : NAN;
  result->dice = first || second ? 2.0 * common / ((double)first + second) : NAN;
  result->wallace_first_to_second = first ? (double)common / first : NAN;
  result->wallace_second_to_first = second ? (double)common / second : NAN;
  result->adjusted_wallace_first_to_second = expected_first ? 1 - only_first / expected_first : NAN;
  result->adjusted_wallace_second_to_first = expected_second ? 1 - only_second / expected_second : NAN;
  result->fowlkes_mallows =
      first && second ? sqrt (result->wallace_first_to_second * result->wallace_second_to_first) : NAN;
}

crpx_status
crpx_partition_compare (const size_t *first, const size_t *second, size_t n, crpx_partition_comparison *out,
                        crpx_partition_cell *cells)
{
  if (!first || !second || n < 2 || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Largest n for which n(n-1)/2 fits uint64_t. */
  if (n > UINT64_C (6074001000) || n > SIZE_MAX / sizeof *cells) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_partition_cell *cell = cells ? cells : malloc (n * sizeof *cell);
  if (!cell) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_partition_comparison result = {0};
  contingency (first, second, n, cell, &result);
  long double precision = 0, recall = 0, ha = 0, hb = 0, mi = 0, vi = 0;
  for (size_t i = 0; i < result.intersections; ++i) {
    long double a = cell[i].first_size, b = cell[i].second_size, c = cell[i].count, p = c / n;
    result.shared_pairs += pairs (cell[i].count);
    precision += p * c / a;
    recall += p * c / b;
    ha += p * logl (n / a);
    hb += p * logl (n / b);
    mi += p * logl ((c * n) / (a * b));
    /* Direct conditional entropies retain precision for nearly identical labels. */
    vi += p * logl ((a * b) / (c * c));
  }
  if (!cells) free (cell);
  pair_scores (pairs (n), &result);
  result.bcubed_precision = precision;
  result.bcubed_recall = recall;
  result.bcubed_f1 = 2 * precision * recall / (precision + recall);
  result.first_entropy = ha;
  result.second_entropy = hb;
  result.variation_of_information = vi;
  mi = fmaxl (0, fminl (mi, fminl (ha, hb)));
  result.mutual_information = mi;
  result.homogeneity = hb ? mi / hb : 1;
  result.completeness = ha ? mi / ha : 1;
  result.v_measure = ha + hb ? 2 * mi / (ha + hb) : 1;
  *out = result;
  return CRPX_OK;
}

/* Dense indices give direct access to group totals for distance and centroid scores. Reject empty groups to avoid substituting a distance
   for a missing competitor. */
static crpx_status
group_sizes (const size_t *labels, size_t n, size_t k, size_t **out)
{
  if (!labels || !k || k > n) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof *labels) return CRPX_ERROR_OVERFLOW;
  size_t *sizes = calloc (k, sizeof *sizes);
  if (!sizes) return CRPX_ERROR_ALLOCATION;
  size_t seen = 0, i = 0;
  for (; i < n && labels[i] < k; ++i) {
    if (sizes[labels[i]] == 0) ++seen;
    ++sizes[labels[i]];
  }
  if (i == n && seen == k) { *out = sizes; return CRPX_OK; }
  free (sizes);
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                           "Partition labels must cover every integer from zero to k minus one.");
  return CRPX_ERROR_INVALID_ARGUMENT;
}

crpx_status
crpx_partition_match (const size_t *first, size_t first_k, const size_t *second, size_t second_k, size_t n,
                      size_t *mapping, size_t *matched)
{
  if (!mapping || !matched || !first_k || !second_k) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (first_k > SIZE_MAX / sizeof (double) / second_k) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *sizes = NULL;
  crpx_status status = group_sizes (first, n, first_k, &sizes);
  if (status) return CRPX_REPORT_STATUS (status);
  free (sizes);
  status = group_sizes (second, n, second_k, &sizes);
  if (status) return CRPX_REPORT_STATUS (status);
  free (sizes);

  /* Assign the smaller label set to distinct members of the larger label set. Subtract each count from a common maximum to convert rewards
     into costs. */
  bool transpose = first_k > second_k;
  size_t rows = transpose ? second_k : first_k, cols = transpose ? first_k : second_k;
  double *cost = calloc (rows * cols, sizeof *cost);
  size_t *assignment = malloc (rows * sizeof *assignment);
  if (!cost || !assignment) status = CRPX_ERROR_ALLOCATION;
  else {
    double largest = 0, total;
    for (size_t i = 0; i < n; ++i) {
      size_t index = transpose ? second[i] * cols + first[i] : first[i] * cols + second[i];
      if (++cost[index] > largest) largest = cost[index];
    }
    for (size_t i = 0; i < rows * cols; ++i) cost[i] = largest - cost[i];
    status = crpx_assignment_solve_jv (cost, rows, cols, assignment, &total);
    if (!status) {
      for (size_t i = 0; i < first_k; ++i) mapping[i] = SIZE_MAX;
      for (size_t i = 0; i < rows; ++i) {
        if (transpose) mapping[assignment[i]] = i;
        else mapping[i] = assignment[i];
      }
      *matched = 0;
      for (size_t i = 0; i < n; ++i) *matched += mapping[first[i]] == second[i];
    }
  }
  free (cost);
  free (assignment);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_partition_coassociation_distances (const size_t *labels, size_t runs, size_t n, const double *weights,
                                        crpx_distance_matrix_t *out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!labels || !runs || !n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (runs > SIZE_MAX / sizeof *labels / n || runs > SIZE_MAX / sizeof (double))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  double total = 0;
  for (size_t r = 0; r < runs; ++r) {
    double weight = weights ? weights[r] : 1;
    if (!(weight >= 0) || !isfinite (weight)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    total += weight;
  }
  if (!isfinite (total) || total <= 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_distance_matrix_new (n, out);
  if (status) return status;
  /* Counting disagreement directly avoids losing tiny distances when most runs agree. */
  for (size_t i = 1; i < n; ++i) {
    for (size_t j = 0; j < i; ++j) {
      double separate = 0;
      for (size_t r = 0; r < runs; ++r)
        if (labels[r * n + i] != labels[r * n + j]) separate += weights ? weights[r] : 1;
      crpx_distance_matrix_set (*out, i, j, separate / total);
    }
  }
  return CRPX_OK;
}

static crpx_status
missing_distance (void)
{
  crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                           "Partition score requires a finite distance for each pair it uses.");
  return CRPX_ERROR_INVALID_ARGUMENT;
}

/* Matrix allocation already bounded n(n-1)/2 doubles, so the product fits size_t. */
static inline double
distance (const double *packed, size_t i, size_t j)
{
  if (i > j) return packed[i * (i - 1) / 2 + j];
  return i == j ? 0 : packed[j * (j - 1) / 2 + i];
}

crpx_status
crpx_partition_silhouette (const struct crpx_distance_matrix_struct *matrix, const size_t *labels, size_t k,
                           crpx_silhouette *items, double *mean)
{
  size_t n = crpx_distance_matrix_size (matrix), *sizes = NULL;
  if (!items || k < 2) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = group_sizes (labels, n, k, &sizes);
  if (status) return CRPX_REPORT_STATUS (status);
  const double *packed = crpx_distance_matrix_data (matrix, NULL);
  long double *sums = calloc (k, sizeof *sums);
  if (!sums) { free (sizes); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }

  /* Re-read pairs to keep just one row of group sums, even when k approaches n. */
  long double total = 0;
  for (size_t i = 0; i < n; ++i) {
    memset (sums, 0, k * sizeof *sums);
    for (size_t j = 0; j < n; ++j) sums[labels[j]] += distance (packed, i, j);
    size_t group = labels[i], neighbour = SIZE_MAX;
    double a = 0, b = INFINITY;
    for (size_t j = 0; j < k; ++j) {
      if (!isfinite (sums[j])) { status = isnan (sums[j]) ? missing_distance () : CRPX_ERROR_NUMERIC; goto done; }
      if (j == group) {
        if (sizes[j] > 1) a = (double)(sums[j] / (sizes[j] - 1));
      } else {
        double average = (double)(sums[j] / sizes[j]);
        if (average < b) { b = average; neighbour = j; }
      }
    }
    double width = sizes[group] == 1 || a == b ? 0 : (b - a) / fmax (a, b);
    items[i] = (crpx_silhouette){a, b, width, neighbour};
    total += width;
  }
  if (mean) *mean = (double)(total / n);
done:
  free (sums);
  free (sizes);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_medoid_silhouette (const struct crpx_distance_matrix_struct *matrix, const size_t *medoids, size_t k,
                        crpx_silhouette *items, double *mean)
{
  size_t n = crpx_distance_matrix_size (matrix);
  if (!items || !medoids || k < 2 || k > n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < k; ++i) {
    if (medoids[i] >= n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
    for (size_t j = 0; j < i; ++j)
      if (medoids[i] == medoids[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  const double *packed = crpx_distance_matrix_data (matrix, NULL);
  long double total = 0;
  for (size_t i = 0; i < n; ++i) {
    size_t nearest = SIZE_MAX, neighbour = SIZE_MAX;
    double a = INFINITY, b = INFINITY;
    for (size_t j = 0; j < k; ++j) {
      double d = distance (packed, i, medoids[j]);
      if (!isfinite (d)) return CRPX_REPORT_STATUS (missing_distance ());
      if (d < a) {
        b = a;
        neighbour = nearest;
        a = d;
        nearest = j;
      } else if (d < b) {
        b = d;
        neighbour = j;
      }
    }
    double width = b == 0 ? 0 : (b - a) / b;
    items[i] = (crpx_silhouette){a, b, width, neighbour};
    total += width;
  }
  if (mean) *mean = (double)(total / n);
  return CRPX_OK;
}

static double
ratio (double numerator, double denominator)
{
  if (denominator == 0) return numerator > 0 ? INFINITY : NAN;
  return numerator / denominator;
}

crpx_status
crpx_partition_dunn (const struct crpx_distance_matrix_struct *matrix, const size_t *labels, size_t k, double *index)
{
  size_t n = crpx_distance_matrix_size (matrix), *sizes = NULL;
  if (!index || k < 2) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = group_sizes (labels, n, k, &sizes);
  if (status) return CRPX_REPORT_STATUS (status);
  free (sizes);
  const double *packed = crpx_distance_matrix_data (matrix, NULL);
  double separation = INFINITY, diameter = 0;
  for (size_t i = 1, pair = 0; i < n; ++i) {
    for (size_t j = 0; j < i; ++j) {
      double d = packed[pair++];
      if (!isfinite (d)) return CRPX_REPORT_STATUS (missing_distance ());
      if (labels[i] == labels[j]) diameter = fmax (d, diameter);
      else separation = fmin (d, separation);
    }
  }
  *index = ratio (separation, diameter);
  return CRPX_OK;
}

static double
squared_norm (const double *x, const double *y, size_t dimensions)
{
  double sum = 0;
  for (size_t i = 0; i < dimensions; ++i) { double delta = x[i] - y[i]; sum += delta * delta; }
  return sum;
}

static double
davies_bouldin (const double *centres, const double *scatter, size_t k, size_t d)
{
  double total = 0;
  for (size_t i = 0; i < k; ++i) {
    double worst = 0;
    for (size_t j = 0; j < k; ++j) {
      if (i == j) continue;
      const double *a = centres + i * d, *b = centres + j * d;
      double separation = sqrt (squared_norm (a, b, d));
      /* Squaring a centroid gap can overflow even with finite between-group scatter. */
      if (!isfinite (separation)) {
        separation = 0;
        for (size_t h = 0; h < d; ++h) separation = hypot (separation, a[h] - b[h]);
      }
      double score = ratio (scatter[i] + scatter[j], separation);
      if (isnan (score)) return NAN;
      if (score > worst) worst = score;
    }
    total += worst;
  }
  return total / k;
}

crpx_status
crpx_partition_centroid_scores (const double *x, size_t n, size_t d, const size_t *labels, size_t k,
                                crpx_centroid_scores *out)
{
  if (!out || !x || k < 2 || k >= n || !d) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof *x / d) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t *sizes = NULL;
  crpx_status status = group_sizes (labels, n, k, &sizes);
  if (status) return CRPX_REPORT_STATUS (status);
  double *centres = calloc ((k + 1) * d, sizeof *centres), *scatter = calloc (k, sizeof *scatter);
  if (!centres || !scatter) { status = CRPX_ERROR_ALLOCATION; goto done; }

  /* Compute within and between sums separately. Subtracting one from the total could lose almost all precision for nearly coincident group
     centroids. */
  double *grand = centres + k * d;
  memset (sizes, 0, k * sizeof *sizes);
  for (size_t i = 0; i < n; ++i) {
    double *centre = centres + labels[i] * d;
    size_t count = ++sizes[labels[i]];
    for (size_t j = 0; j < d; ++j) {
      double value = x[i * d + j];
      if (!isfinite (value)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      centre[j] += (value - centre[j]) / count;
      grand[j] += (value - grand[j]) / (i + 1);
    }
  }
  double within = 0, between = 0;
  for (size_t i = 0; i < n; ++i) {
    size_t c = labels[i];
    double squared = squared_norm (x + i * d, centres + c * d, d);
    within += squared;
    scatter[c] += sqrt (squared);
  }
  for (size_t i = 0; i < k; ++i) {
    between += sizes[i] * squared_norm (centres + i * d, grand, d);
    scatter[i] /= sizes[i];
  }
  if (!isfinite (within) || !isfinite (between)) status = CRPX_ERROR_NUMERIC;
  else {
    out->within_ss = within;
    out->between_ss = between;
    out->calinski_harabasz = ratio (between / (k - 1), within / (n - k));
    out->davies_bouldin = davies_bouldin (centres, scatter, k, d);
  }
done:
  free (sizes);
  free (centres);
  free (scatter);
  return CRPX_REPORT_STATUS (status);
}
