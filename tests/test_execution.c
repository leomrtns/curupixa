/* SPDX-License-Identifier: MIT */
/* Exercise caller diagnostics, nested work and reproducible item streams in either backend. */
#include <curupixa/core.h>
#include <assert.h>
#include <string.h>
#include <limits.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
  unsigned visits[127], workers[127];
  uint64_t random[127];
  bool fail;
} state;
static crpx_status
nested (void *data, size_t i, unsigned worker)
{
  assert (!worker);
  ((unsigned *)data)[i]++;
  return CRPX_OK;
}
static void
unexpected (void *data, crpx_status s, const char *file, int line, const char *fn)
{
  (void)data;
  (void)s;
  (void)file;
  (void)line;
  (void)fn;
  assert (0 && "handler leaked from another task");
}

static crpx_status
visit (void *data, size_t i, unsigned worker)
{
  state *s = data;
  assert (crpx_status_last_error () == CRPX_OK);
  s->workers[i] = worker;
  ++s->visits[i];
  assert (!crpx_status_set_handler (NULL, NULL).callback);
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 37, i);
  s->random[i] = crpx_rng_stream_next (&rng);
  if (crpx_openmp_enabled ()) {
    crpx_execution_options options = {3, 1};
    unsigned counts[3] = {0};

    assert (crpx_batch_run (3, nested, counts, &options, NULL) == CRPX_OK);
    assert (counts[0] == 1 && counts[1] == 1 && counts[2] == 1);
  }
  if (s->fail && i == 0) crpx_diagnostic_message (CRPX_DIAGNOSTIC_INFO, __FILE__, __LINE__, __func__, "lower severity");
  if (s->fail && (i == 42 || i == 7)) {
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__, i == 7 ? "first" : "second");
    return CRPX_REPORT_STATUS (i == 7 ? CRPX_ERROR_PARSE : CRPX_ERROR_IO);
  }
  crpx_status_set_handler (unexpected, NULL);
  return CRPX_OK;
}
typedef struct {
  unsigned errors, warnings, first;
} messages;
static void
failure (void *data, crpx_status status, const char *file, int line, const char *fn)
{
  assert (status == CRPX_ERROR_PARSE && file && line && fn);
  ++((messages *)data)->errors;
}
static void
warning (void *data, crpx_diagnostic_level level, const char *file, int line, const char *fn, const char *message)
{
  assert (level == CRPX_DIAGNOSTIC_WARNING && file && line && fn);
  messages *m = data;
  ++m->warnings;
  if (!strcmp (message, "first")) ++m->first;
}

/* The result for a task ID must survive rescheduling, chunking and changes in batch size. */
static void
test_seeded_batches (void)
{
  enum { N = 67, K = 2 };
  const double x[] = {1, 0, 0, 1, 1, 1, 1, 3, 2, 0, 0, 2};
  crpx_geometry g = {CRPX_FEATURES, 6, 2, x, NULL};
  crpx_kdpp *model;
  assert (crpx_kdpp_new (&g, K, &model) == CRPX_OK);
  size_t ids[N * K], other[N * K];
  crpx_status statuses[N];
  crpx_execution_options plan = {4, 3};
  assert (!crpx_kdpp_sample_batch (model, 57, 22, N, ids, &plan, statuses));
  assert (!crpx_kdpp_sample_batch (model, 57, 22, 32, other, NULL, NULL));
  assert (!crpx_kdpp_sample_batch (model, 57, 54, N - 32, other + 32 * K, NULL, NULL));
  assert (!memcmp (ids, other, sizeof ids));
  assert (crpx_kdpp_sample_batch (model, 57, UINT64_MAX, 2, ids, &plan, NULL) == CRPX_ERROR_OVERFLOW);
  crpx_rng_stream rng = {{0}};
  assert (crpx_kdpp_sample (model, &rng, other) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_partition *results[N];
  assert (!crpx_kmeans_run_batch (x, 6, 2, K, 20, 57, 22, N, results, &plan, NULL));
  for (size_t i = 0; i < N; ++i) {
    assert (!statuses[i]);
    crpx_rng_stream_init (&rng, 57, 22 + i);
    assert (!crpx_kdpp_sample (model, &rng, other));
    assert (!memcmp (ids + i * K, other, K * sizeof (*ids)));
    crpx_rng_stream_init (&rng, 57, 22 + i);
    crpx_partition *p;
    assert (!crpx_kmeans_run (x, 6, 2, K, NULL, &rng, 20, &p));
    assert (p->cost == results[i]->cost && p->iterations == results[i]->iterations);
    assert (!memcmp (p->labels, results[i]->labels, 6 * sizeof (size_t)));
    crpx_partition_free (p);
    crpx_partition_free (results[i]);
  }
  crpx_kdpp_free (model);
}

int
main (void)
{
  test_seeded_batches ();
#ifdef _OPENMP
  /* Simulate a host application with active nesting permitted by its own runtime. */
  if (crpx_openmp_enabled ()) {
#pragma omp parallel num_threads(2)
    {
      if (omp_in_parallel ()) {
        unsigned counts[3] = {0};
        crpx_execution_options plan = {3, 1};
        assert (crpx_batch_run (3, nested, counts, &plan, NULL) == CRPX_OK);
        assert (counts[0] == 1 && counts[1] == 1 && counts[2] == 1);
      }
    }
  }
#endif
  state baseline = {0};
  crpx_status statuses[127];
  assert (crpx_batch_run (0, NULL, NULL, NULL, NULL) == CRPX_OK);
  assert (crpx_batch_run (1, NULL, NULL, NULL, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_batch_run (SIZE_MAX, visit, NULL, NULL, statuses) == CRPX_ERROR_OVERFLOW);
  assert (crpx_batch_run (127, visit, &baseline, NULL, NULL) == CRPX_OK);
  assert (crpx_status_last_error () == CRPX_ERROR_OVERFLOW);
  crpx_execution_options options = {UINT_MAX, SIZE_MAX};
  assert (crpx_batch_workers (127, &options) == 1 && !crpx_batch_workers (0, NULL));
  for (unsigned threads = 0; threads <= 8; ++threads) {
    options = (crpx_execution_options){threads, 3};
    state trial = {.fail = true};
    messages log = {0};
    crpx_status_set_handler (failure, &log);
    crpx_diagnostic_set_handler (warning, &log);
    assert (crpx_batch_run (127, visit, &trial, &options, statuses) == CRPX_ERROR_PARSE);
    assert (crpx_status_last_error () == CRPX_ERROR_PARSE);
    assert (log.errors == 1 && log.first == 1);
    assert (log.warnings == 1u + (!crpx_openmp_enabled () && threads > 1));
    crpx_status_set_handler (NULL, NULL);
    crpx_diagnostic_set_handler (NULL, NULL);
    for (size_t i = 0; i < 127; ++i) {
      assert (statuses[i] == (i == 7 ? CRPX_ERROR_PARSE : i == 42 ? CRPX_ERROR_IO : CRPX_OK));
      assert (trial.visits[i] == 1 && trial.random[i] == baseline.random[i]);
      assert (trial.workers[i] < crpx_batch_workers (127, &options));
    }
  }
  return 0;
}
