/* SPDX-License-Identifier: MIT */
/* Fixed workloads for serial calls and batched execution. Commands and limitations in docs/performance.md. */
#define _POSIX_C_SOURCE 200809L
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <curupixa/gene_species.h>
#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define OK(call) assert ((call) == CRPX_OK)
enum { WORKERS = 8, MAX = 512, ROWS = 256, WIDTH = 4096, PATTERNS = 8 };
static atomic_size_t allocations, bytes;
static bool tracking;
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void *__real_realloc (void *, size_t);
static void
track (size_t size)
{
  if (!tracking) return;
  atomic_fetch_add_explicit (&allocations, 1, memory_order_relaxed);
  atomic_fetch_add_explicit (&bytes, size, memory_order_relaxed);
}
void *
__wrap_malloc (size_t size)
{
  track (size);
  return __real_malloc (size);
}
void *
__wrap_calloc (size_t n, size_t size)
{
  track (n * size);
  return __real_calloc (n, size);
}
void *
__wrap_realloc (void *p, size_t size)
{
  track (size);
  return __real_realloc (p, size);
}

static double
now (void)
{
  struct timespec t;
  assert (!clock_gettime (CLOCK_MONOTONIC, &t));
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
static int
compare (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

/* A small cyclic pool keeps the input footprint independent of the requested worker budget.
   Families have two copies per represented species. Each query differs by a label swap. */
enum { POOL = 6 };
static crpx_tree *ref, *queries[POOL];
static crpx_tree_comparison *index_ref, *indices[POOL];
static crpx_node_id mappings[POOL][2 * MAX];
static crpx_dli_species *species;
static crpx_character_data *data;
static crpx_substitution_model *model;
static crpx_dli_workspace *dl[WORKERS];
static crpx_spr_workspace *spr[WORKERS];
static crpx_character_analysis *analysis[WORKERS];
static const crpx_tree *trees[ROWS];
static const crpx_tree_comparison *comparisons[ROWS];
static const crpx_node_id *maps[ROWS];
static crpx_rng_stream rng;

static size_t
draw (size_t n)
{
  uint64_t result;
  OK (crpx_rng_stream_range (&rng, n, &result));
  return result;
}

static void
prepare (size_t n)
{
  crpx_rng_stream_init (&rng, 923, n);
  size_t ids[MAX], history[2 * MAX], states[MAX * PATTERNS];
  for (size_t i = 0; i < n; ++i) ids[i] = i;
  for (size_t left = n; left > 1; --left) {
    size_t j = draw (left);
    history[2 * (n - left)] = ids[j];
    ids[j] = ids[left - 1];
    j = draw (left - 1);
    history[2 * (n - left) + 1] = ids[j];
    ids[j] = 2 * n - left;
  }
  OK (crpx_tree_new_from_binary_history (n, history, 2 * n - 2, NULL, NULL, &ref));
  OK (crpx_tree_set_rooted (ref, true));
  crpx_node_id tips[MAX];
  const char *names[MAX];
  size_t t = 0;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (ref); ++i) {
    if (i != crpx_tree_root (ref)) OK (crpx_tree_set_branch_length (ref, i, 0.125));
    if (crpx_tree_first_child (ref, i) != CRPX_NODE_NONE) continue;
    char name[32];
    snprintf (name, sizeof name, "leaf%zu", t);
    OK (crpx_tree_set_label (ref, i, name));
    names[t] = crpx_tree_get_label (ref, i);
    tips[t++] = i;
  }
  assert (t == n);
  OK (crpx_dli_species_new (ref, &species));
  OK (crpx_tree_comparison_new (ref, tips, n, false, false, &index_ref));
  for (size_t i = 0; i < n * PATTERNS; ++i) states[i] = draw (4);
  OK (crpx_character_data_new_from_states (names, n, PATTERNS, 4, states, NULL, true, &data));
  OK (crpx_substitution_model_new_poisson (4, &model));
  for (size_t j = 0; j < POOL; ++j) {
    OK (crpx_tree_clone (ref, &queries[j]));
    size_t a = j, b = n - 1 - j;
    OK (crpx_tree_set_label (queries[j], tips[a], names[b]));
    OK (crpx_tree_set_label (queries[j], tips[b], names[a]));
    crpx_node_id order[MAX];
    memcpy (order, tips, n * sizeof (*tips));
    order[a] = tips[b];
    order[b] = tips[a];
    OK (crpx_tree_comparison_new (queries[j], order, n, false, false, &indices[j]));
    for (size_t i = 0; i < n; ++i) mappings[j][tips[i]] = tips[(i + j) % (n / 2)];
  }
  for (size_t i = 0; i < ROWS; ++i) {
    trees[i] = queries[i % POOL];
    comparisons[i] = indices[i % POOL];
    maps[i] = mappings[i % POOL];
  }
  for (size_t i = 0; i < WORKERS; ++i) {
    OK (crpx_dli_workspace_new (dl + i));
    OK (crpx_spr_workspace_new (spr + i));
    OK (crpx_character_analysis_new (analysis + i));
  }
}

static void
release (void)
{
  for (size_t i = 0; i < WORKERS; ++i) {
    crpx_dli_workspace_free (dl[i]);
    crpx_spr_workspace_free (spr[i]);
    crpx_character_analysis_free (analysis[i]);
  }
  for (size_t i = 0; i < POOL; ++i) {
    crpx_tree_free (queries[i]);
    crpx_tree_comparison_free (indices[i]);
  }
  crpx_tree_free (ref);
  crpx_tree_comparison_free (index_ref);
  crpx_dli_species_free (species);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
}

static char storage[ROWS][WIDTH];
static const char *rows[ROWS];
static double features[512 * 12];
static crpx_kdpp *dpp;
static crpx_tree_distance_result rf[ROWS];
static crpx_spr_result distances[ROWS];
static crpx_dli_result events[ROWS];
static crpx_dna_score dna[ROWS];
static double scores[ROWS];
static size_t sample[ROWS * 8];
static crpx_partition *part[ROWS];
enum method { DLI, UNROOTED, SPR, RF, LIKELIHOOD, PARSIMONY, DNA, KMEANS, DPP, HOST };
static const char *names[] = {"dli_rooted", "dli_unrooted", "dspr",   "rf",   "likelihood",
                              "parsimony",  "dna",          "kmeans", "kdpp", "host_dna"};

static void
execute (enum method method, size_t n, size_t count, unsigned threads, size_t grain)
{
  crpx_execution_options plan = {threads, grain};
  if (threads) {
    switch (method) {
    case DLI:
    case UNROOTED:
      OK (crpx_dli_reconcile_batch (species, trees, maps, count, CRPX_DLI_REPRESENTED_SPECIES, dl, WORKERS, events,
                                    &plan, NULL));
      break;
    case SPR:
      OK (crpx_tree_spr_distance_batch (ref, trees, count, spr, WORKERS, distances, &plan, NULL));
      break;
    case RF:
      OK (crpx_tree_comparison_compute_split_distances_batch (index_ref, comparisons, count, rf, &plan, NULL));
      break;
    case LIKELIHOOD:
      OK (crpx_character_analysis_evaluate_likelihood_batch (trees, count, data, model, NULL, analysis, WORKERS, scores,
                                                             &plan, NULL));
      break;
    case PARSIMONY:
      OK (crpx_character_analysis_score_parsimony_batch (trees, count, data, NULL, 0, analysis, WORKERS, scores, &plan,
                                                         NULL));
      break;
    case HOST:
      /* An outer parallel loop owns the cores. Each iteration passes a disjoint slice. */
#pragma omp parallel for num_threads(4)
      for (int j = 0; j < 4; ++j) {
        size_t start = (size_t)j * (count / 4);
        OK (crpx_dna_compare_batch (rows[0], rows + start, count / 4, n, CRPX_DNA_COMPATIBLE, false, INFINITY,
                                    dna + start, &plan, NULL));
      }
      break;
    case DNA:
      OK (crpx_dna_compare_batch (rows[0], rows, count, n, CRPX_DNA_COMPATIBLE, false, INFINITY, dna, &plan, NULL));
      break;
    case KMEANS:
      OK (crpx_kmeans_fit_batch (features, n, 12, 8, 12, 11, 17, count, part, &plan, NULL));
      break;
    case DPP:
      OK (crpx_kdpp_sample_batch (dpp, 11, 17, count, sample, &plan, NULL));
      break;
    }
  } else {
    for (size_t i = 0; i < count; ++i) {
      crpx_rng_stream stream;
      switch (method) {
      case DLI:
      case UNROOTED:
        OK (crpx_dli_reconcile (trees[i], species, maps[i], CRPX_DLI_REPRESENTED_SPECIES, dl[0], events + i));
        break;
      case SPR:
        OK (crpx_tree_spr_distance (ref, trees[i], spr[0], distances + i));
        break;
      case RF:
        OK (crpx_tree_comparison_compute_split_distances (index_ref, comparisons[i], rf + i));
        break;
      case LIKELIHOOD:
        OK (crpx_character_analysis_evaluate_likelihood (trees[i], data, model, NULL, analysis[0], scores + i));
        break;
      case PARSIMONY:
        OK (crpx_character_analysis_score_parsimony (trees[i], data, NULL, 0, analysis[0], scores + i));
        break;
      case HOST:
      case DNA:
        OK (crpx_dna_compare (rows[0], rows[i], n, CRPX_DNA_COMPATIBLE, false, INFINITY, dna + i));
        break;
      case KMEANS:
        crpx_rng_stream_init (&stream, 11, 17 + i);
        OK (crpx_kmeans_fit (features, n, 12, 8, NULL, &stream, 12, part + i));
        break;
      case DPP:
        crpx_rng_stream_init (&stream, 11, 17 + i);
        OK (crpx_kdpp_sample (dpp, &stream, sample + 8 * i));
        break;
      }
    }
  }
  if (method == KMEANS)
    for (size_t i = 0; i < count; ++i) {
      scores[i] = part[i]->cost;
      crpx_partition_free (part[i]);
    }
}

static double
item (enum method m, size_t i)
{
  switch (m) {
  case DLI:
  case UNROOTED:
    return events[i].duplication.duplications + 7 * events[i].loss.losses + 31 * events[i].ils.extra_lineages;
  case SPR:
    return distances[i].spr + 7 * distances[i].hdist + 31 * distances[i].rf;
  case RF:
    return rf[i].rf;
  case HOST:
  case DNA:
    return dna[i].differences;
  case DPP: {
    double v = 0;
    for (size_t j = 0; j < 8; ++j) v += (j + 1) * sample[i * 8 + j];
    return v;
  }
  default:
    return scores[i];
  }
}

static void
measure (enum method m, size_t n, size_t count)
{
  double expected[ROWS], checksum = 0;
  execute (m, n, count, 0, 0);
  for (size_t i = 0; i < count; ++i) {
    expected[i] = item (m, i);
    checksum += (1 + i) * expected[i];
  }
  const unsigned budgets[] = {0, 1, 2, 4, 8, 4};
  for (size_t p = 0; p < sizeof budgets / sizeof *budgets; ++p) {
    unsigned w = budgets[p];
    size_t grain = p == 5 ? 1 : 0;
    if (grain && m != DLI && m != UNROOTED && m != DNA && m != RF && m != DPP && m != KMEANS) continue;
    double start = now ();
    execute (m, n, count, w, grain);
    double warm = now () - start;
    size_t reps = warm > 0.001 ? 1 : (size_t)(0.001 / (warm + 1e-7)) + 1;
    if (reps > 1000) reps = 1000;
    double times[7];
    for (size_t b = 0; b < 7; ++b) {
      start = now ();
      for (size_t j = 0; j < reps; ++j) execute (m, n, count, w, grain);
      times[b] = 1e6 * (now () - start) / reps;
    }
    qsort (times, 7, sizeof (*times), compare);
    allocations = bytes = 0;
    tracking = true;
    execute (m, n, count, w, grain);
    tracking = false;
    for (size_t i = 0; i < count; ++i) assert (item (m, i) == expected[i]);
    printf ("%s\t%zu\t%zu\t%u\t%zu\t%zu\t%.3f\t%.3f\t%.3f\t%zu\t%zu\t%.15g\n", names[m], n, count, w, grain, reps,
            times[0], times[3], times[6], (size_t)allocations, (size_t)bytes, checksum);
  }
}

int
main (void)
{
  assert (crpx_openmp_enabled ());
  printf (
      "method\tsize\titems\tbudget_0_scalar\tblock_0_auto\trepeats\tmin_us\tmedian_us\tmax_us\tallocations\tbytes\tchecksum\n");
  const size_t sizes[] = {50, 100, 500};
  for (size_t j = 0; j < 3; ++j) {
    size_t n = sizes[j];
    prepare (n);
    measure (SPR, n, 1);
    measure (SPR, n, n == 500 ? 8 : 32);
    if (n != 100) {
      measure (RF, n, 8);
      measure (RF, n, 128);
      measure (PARSIMONY, n, 16);
      measure (LIKELIHOOD, n, 16);
      measure (DLI, n, 4);
      measure (DLI, n, 128);
      for (size_t i = 0; i < POOL; ++i) OK (crpx_tree_unroot (queries[i]));
      measure (UNROOTED, n, 4);
      measure (UNROOTED, n, 128);
    }
    release ();
  }
  crpx_rng_stream_init (&rng, 223, 1);
  for (size_t i = 0; i < ROWS; ++i) {
    rows[i] = storage[i];
    for (size_t j = 0; j < WIDTH; ++j) storage[i][j] = "ACGTNRY-"[draw (8)];
  }
  measure (DNA, 64, 64);
  measure (DNA, 64, 256);
  measure (DNA, 4096, 8);
  measure (DNA, 4096, 256);
  measure (HOST, 4096, 256);
  for (size_t i = 0; i < 512 * 12; ++i) features[i] = crpx_rng_stream_double (&rng);
  crpx_geometry g = {CRPX_FEATURES, 512, 12, features, NULL};
  crpx_geometry small = {CRPX_FEATURES, 16, 12, features, NULL};
  OK (crpx_kdpp_new (&small, 8, &dpp));
  measure (DPP, 16, 8);
  measure (KMEANS, 16, 4);
  crpx_kdpp_free (dpp);
  OK (crpx_kdpp_new (&g, 8, &dpp));
  measure (DPP, 512, 8);
  measure (DPP, 512, 128);
  measure (KMEANS, 512, 16);
  crpx_kdpp_free (dpp);
  return 0;
}
