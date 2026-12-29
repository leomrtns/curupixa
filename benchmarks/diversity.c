/* SPDX-License-Identifier: MIT */
/* Reproduce diversity.tsv using the instructions in docs/selection-methods.md.
   One process, generated inputs, no I/O or scoring of the final IDs inside the timed region. */
#define _POSIX_C_SOURCE 200809L
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/diversity.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)

enum { N = 512, D = 12, K = 8, F = 512, BLOCKS = 5, PROJECTIONS = 256 };
static size_t calls, bytes;
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void *
__wrap_malloc (size_t n)
{
  ++calls;
  bytes += n;
  return __real_malloc (n);
}
void *
__wrap_calloc (size_t n, size_t width)
{
  ++calls;
  bytes += n * width;
  return __real_calloc (n, width);
}
static double
now (void)
{
  struct timespec t;
  assert (!clock_gettime (CLOCK_PROCESS_CPUTIME_ID, &t));
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
static int
compare (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

static double x[N * D], projected[N * (K - 1)], similarities[N * N], weights[F];
static uint64_t sets[N * (F / 64)];
static size_t initial[K], ids[K], counts[N];
static crpx_distance_matrix_t matrix;
static crpx_geometry features, plane;
static crpx_kdpp *model;
static crpx_rng_stream rng;

/* Use the same observations for distances, similarities and geometry. Occasional distant points
   test the effect of trimming. The coverage experiment has independent sparse incidence data. */
static void
prepare (size_t n)
{
  crpx_rng_stream_init (&rng, 7713, n);
  OK (crpx_distance_matrix_new (n, &matrix));
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < D; ++j)
      x[i * D + j] = (i % K == j) + crpx_rng_stream_double (&rng) * (i >= n - n / 32 ? 10 : .25);
    memcpy (projected + i * (K - 1), x + i * D, (K - 1) * sizeof (double));
    for (size_t j = 0; j <= i; ++j) {
      double sum = 0;
      for (size_t l = 0; l < D; ++l) {
        double d = x[i * D + l] - x[j * D + l];
        sum += d * d;
      }
      if (i != j) OK (crpx_distance_matrix_set (matrix, i, j, sqrt (sum)));
      similarities[i * n + j] = similarities[j * n + i] = 1 / (1 + sum);
    }
    for (size_t j = 0; j < F / 64; ++j) {
      uint64_t word = UINT64_MAX;
      for (size_t b = 0; b < 4; ++b) word &= crpx_rng_stream_next (&rng);
      sets[i * (F / 64) + j] = word;
    }
  }
  for (size_t i = 0; i < F; ++i) weights[i] = 1 + i % 5;
  for (size_t i = 0; i < K; ++i) initial[i] = i;
  features = (crpx_geometry){CRPX_FEATURES, n, D, x, NULL};
  plane = (crpx_geometry){CRPX_FEATURES, n, K - 1, projected, NULL};
  OK (crpx_kdpp_new (&features, K, &model));
}

static bool
contains (size_t k, size_t id)
{
  for (size_t i = 0; i < k; ++i)
    if (ids[i] == id) return true;
  return false;
}

/* Baseline recomputes the minimum to the entire prefix for each candidate. */
static void
rescan (size_t n)
{
  ids[0] = 0;
  for (size_t t = 1; t < K; ++t) {
    double best = -1;
    for (size_t i = 0; i < n; ++i) {
      if (contains (t, i)) continue;
      double min = INFINITY;
      for (size_t j = 0; j < t; ++j) {
        double d;
        OK (crpx_matrix_distance (matrix, i, ids[j], INFINITY, &d));
        min = fmin (min, d);
      }
      if (min > best) {
        ids[t] = i;
        best = min;
      }
    }
  }
}

/* Independent pivoted elimination on an edge matrix or Gram minor. No allocation per determinant. */
static double
direct (size_t k, bool simplex)
{
  double a[K][K], result = 0;
  size_t r = k - simplex;
  for (size_t i = 0; i < r; ++i)
    for (size_t j = 0; j < r; ++j) {
      if (simplex) a[i][j] = projected[ids[i + 1] * (K - 1) + j] - projected[ids[0] * (K - 1) + j];
      else {
        double dot = 0;
        for (size_t l = 0; l < D; ++l) dot += x[ids[i] * D + l] * x[ids[j] * D + l];
        a[i][j] = dot;
      }
    }
  for (size_t i = 0; i < r; ++i) {
    size_t pivot = i;
    for (size_t j = i + 1; j < r; ++j)
      if (fabs (a[j][i]) > fabs (a[pivot][i])) pivot = j;
    if (!a[pivot][i]) return -INFINITY;
    for (size_t j = i; j < r; ++j) {
      double t = a[i][j];
      a[i][j] = a[pivot][j];
      a[pivot][j] = t;
    }
    result += log (fabs (a[i][i]));
    for (size_t j = i + 1; j < r; ++j) {
      double ratio = a[j][i] / a[i][i];
      for (size_t l = i + 1; l < r; ++l) a[j][l] -= ratio * a[i][l];
    }
  }
  return simplex ? result - lgamma ((double)k) : result;
}

static double
refit (size_t n, bool simplex)
{
  memcpy (ids, initial, sizeof ids);
  double score = simplex ? direct (K, true) : -INFINITY;
  size_t winner = 0, slot = 0;
  for (size_t t = 0; t < K; ++t) {
    if (!simplex) score = -INFINITY;
    for (size_t i = 0; i < n; ++i) {
      if (contains (simplex ? K : t, i)) continue;
      size_t old = ids[t];
      ids[t] = i;
      double value = direct (simplex ? K : t + 1, simplex);
      ids[t] = old;
      if (value > score) {
        score = value;
        winner = i;
        slot = t;
      }
    }
    if (!simplex) ids[t] = winner;
  }
  if (simplex) ids[slot] = winner;
  return score;
}

enum method {
  RESCAN,
  MAXIMIN,
  SUM,
  ROBUST,
  COVER_FULL,
  COVER_LAZY,
  COVER_SAMPLE,
  FAC_FULL,
  FAC_LAZY,
  FAC_SAMPLE,
  GRAM,
  PIVOT,
  DIRECT,
  SWAP,
  SEARCH,
  EXTREMES,
  PREPARE,
  DRAW,
  METHODS
};
static const char *names[] = {"rescan",          "maximin",         "max_sum",        "robust",
                              "cover_full",      "cover_lazy",      "cover_sample",   "facility_full",
                              "facility_lazy",   "facility_sample", "gram_rebuild",   "logdet",
                              "simplex_rebuild", "simplex_swap",    "simplex_search", "projection_counts",
                              "kdpp_prepare",    "kdpp_draw"};
static double
run (size_t n, enum method m)
{
  crpx_selection_step step[K];
  crpx_report report;
  crpx_kdpp *temp;
  double score;
  if (m >= COVER_FULL && m <= FAC_SAMPLE) {
    const crpx_greedy_method modes[] = {CRPX_GREEDY_FULL, CRPX_GREEDY_LAZY, CRPX_GREEDY_STOCHASTIC};
    crpx_greedy_options options = {modes[(m - COVER_FULL) % 3], .1, &rng};
    if (m < FAC_FULL) OK (crpx_coverage_select (sets, n, F, weights, K, &options, ids, step));
    else OK (crpx_facility_select (similarities, n, n, NULL, K, &options, ids, step));
    return step[K - 1].objective;
  }
  switch (m) {
  case RESCAN:
    rescan (n);
    break;
  case MAXIMIN:
  case SUM:
    OK (crpx_distance_select_subset (n, K, 0, m == SUM ? CRPX_MAX_SUM : CRPX_MAXIMIN, crpx_matrix_distance, matrix, ids,
                                     NULL));
    break;
  case ROBUST:
    OK (crpx_robust_kcenter_select (matrix, K, n / 32, ids, &score, NULL));
    return score;
  case GRAM:
  case DIRECT:
    return refit (n, m == DIRECT);
  case PIVOT:
    OK (crpx_logdet_select (&features, K, ids, step));
    return step[K - 1].objective;
  case SWAP:
  case SEARCH:
    OK (crpx_simplex_volume_select (&plane, K, m == SWAP ? initial : NULL, m == SWAP ? 1 : 100, ids, &report));
    assert (m == SWAP || report.reason == CRPX_STOP_RELATIVE);
    return report.objective;
  case EXTREMES:
    OK (crpx_projection_extreme_counts (&features, PROJECTIONS, &rng, counts));
    break;
  case PREPARE:
    OK (crpx_kdpp_new (&features, K, &temp));
    score = crpx_kdpp_log_normaliser (temp);
    crpx_kdpp_free (temp);
    return score;
  case DRAW:
    OK (crpx_kdpp_sample (model, &rng, ids));
    break;
  default:
    assert (0);
  }
  return 0;
}

static void
measure (size_t n, enum method m)
{
  size_t repeats = m == ROBUST ? 1 : (m == RESCAN || m == MAXIMIN || m == SUM || m == DRAW ? 100 : 8);
  double times[BLOCKS], score = 0;
  size_t alloc = 0, requested = 0;
  for (size_t b = 0; b < BLOCKS; ++b) {
    crpx_rng_stream_init (&rng, 981, n);
    calls = bytes = 0;
    double start = now ();
    for (size_t t = 0; t < repeats; ++t) score = run (n, m);
    times[b] = (now () - start) * 1e6 / repeats;
    alloc = calls / repeats;
    requested = bytes / repeats;
  }
  qsort (times, BLOCKS, sizeof (double), compare);
  static size_t baseline[K];
  static double target;
  const char *unit;
  if (m <= ROBUST) {
    crpx_distance_scores s;
    OK (crpx_distance_subset_score (n, K, ids, n / 32, crpx_matrix_distance, matrix, &s, NULL));
    if (m == ROBUST) assert (score == s.radius);
    score = m == SUM ? s.sum : s.radius;
    unit = m == SUM ? "pair_sum" : "trimmed_radius";
  } else if (m <= FAC_SAMPLE) {
    double check;
    if (m < FAC_FULL) OK (crpx_coverage_score (sets, n, F, weights, K, ids, &check));
    else OK (crpx_facility_score (similarities, n, n, NULL, K, ids, &check));
    assert (fabs (score - check) < 1e-8);
    unit = m < FAC_FULL ? "covered_weight" : "similarity_sum";
  } else if (m <= SEARCH || m == DRAW) {
    bool simplex = m >= DIRECT && m <= SEARCH;
    double check = direct (K, simplex);
    if (m == DRAW) score = check;
    assert (isfinite (score) && fabs (score - check) < 1e-7);
    unit = simplex ? "log_volume" : "log_det";
  } else if (m == EXTREMES) {
    size_t total = 0;
    for (size_t i = 0; i < n; ++i) {
      total += counts[i];
      score += counts[i] > 0;
    }
    assert (total == 2 * PROJECTIONS);
    unit = "rows_hit";
  } else {
    assert (score == crpx_kdpp_log_normaliser (model));
    unit = "log_normaliser";
  }
  if (m == RESCAN || m == COVER_FULL || m == FAC_FULL || m == GRAM || m == DIRECT) {
    memcpy (baseline, ids, sizeof ids);
    target = score;
  }
  if (m == MAXIMIN || m == COVER_LAZY || m == FAC_LAZY || m == PIVOT || m == SWAP)
    assert (!memcmp (baseline, ids, sizeof ids) && fabs (score - target) < 1e-7);
  printf ("%zu\t%d\t%s\t%zu\t%.3f\t%zu\t%zu\t%s\t%.12g\n", n, K, names[m], repeats, times[BLOCKS / 2], alloc, requested,
          unit, score);
}

int
main (void)
{
  printf ("n\tk\tmethod\tcalls_per_block\tmedian_cpu_us\tallocations\tbytes_requested\tmeasure\tlast_value\n");
  for (size_t n = 128; n <= N; n *= 4) {
    prepare (n);
    for (int m = 0; m < METHODS; ++m) measure (n, m);
    crpx_kdpp_free (model);
    crpx_distance_matrix_free (matrix);
  }
  return 0;
}
