/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "global/global_variable.h"
#include "likelihood.h"
#include "tanglegram.h"
#include "tree_lengths.h"
#include "tree_comparison.h"
#include "splitset_distances.h"
#include "random_stream.h"
#include "stochastic_mapping.h"
#include <assert.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <string.h>

#define OK(call) assert ((call) == CRPX_OK)
enum { WORKERS = 4, ITERATIONS = 200 };
struct worker {
  const crpx_tree *tree;
  const crpx_character_data *data;
  const crpx_substitution_model *model;
  const crpx_likelihood_binding *binding;
  uint64_t identifier, history_hash;
  double score;
};

struct error_worker {
  crpx_status failure;
  size_t calls;
  pthread_t thread;
  atomic_uint *arrived;
  atomic_bool *release;
};

static void
record_error (void *data, crpx_status status, const char *file, int line, const char *function)
{
  struct error_worker *worker = data;
  assert (pthread_equal (worker->thread, pthread_self ()));
  assert (status == worker->failure && file && line > 0 && function);
  worker->calls++;
  /* A diagnostic callback may itself use the library without recursive error delivery. */
  assert (CRPX_REPORT_STATUS (CRPX_ERROR_IO) == CRPX_ERROR_IO);
  crpx_status_clear_error ();
  assert (crpx_status_last_error () == worker->failure);
}

static void *
report_errors (void *argument)
{
  struct error_worker *worker = argument;
  worker->thread = pthread_self ();
  assert (crpx_status_last_error () == CRPX_OK);
  crpx_status_handler previous = crpx_status_set_handler (record_error, worker);
  assert (!previous.callback && !previous.user_data);
  for (size_t i = 0; i < ITERATIONS; i++) {
    assert (CRPX_REPORT_STATUS (worker->failure) == worker->failure);
    assert (crpx_status_last_error () == worker->failure);
    assert (CRPX_REPORT_STATUS (CRPX_OK) == CRPX_OK);
  }
  atomic_fetch_add (worker->arrived, 1);
  while (!atomic_load (worker->release)) {}
  assert (crpx_status_last_error () == worker->failure && worker->calls == ITERATIONS);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_status_clear_error ();
  assert (crpx_status_last_error () == CRPX_OK);
  return NULL;
}

static void
test_error_isolation (void)
{
  atomic_uint arrived = 0;
  atomic_bool release = false;
  struct error_worker workers[WORKERS];
  pthread_t threads[WORKERS];
  crpx_status_clear_error ();
  assert (CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED) == CRPX_ERROR_UNSUPPORTED);
  for (size_t i = 0; i < WORKERS; i++) {
    workers[i] = (struct error_worker){.failure = (crpx_status)(i + 1), .arrived = &arrived, .release = &release};
    assert (!pthread_create (threads + i, NULL, report_errors, workers + i));
  }
  while (atomic_load (&arrived) < WORKERS) {}
  assert (crpx_status_last_error () == CRPX_ERROR_UNSUPPORTED);
  atomic_store (&release, true);
  for (size_t i = 0; i < WORKERS; i++) assert (!pthread_join (threads[i], NULL));
  crpx_status_clear_error ();
}

/* Exercise the runtime adapter concurrently, including its sticky-flag accessor and shared destination. */
static void *
log_errors (void *argument)
{
  crpx_global_t context = argument;
  crpx_status_handler previous = crpx_status_set_handler (crpx_logger_status_callback, context);
  for (size_t i = 0; i < ITERATIONS; i++) {
    uint64_t output = UINT64_MAX;
    assert (crpx_random_range_checked (context, 0, &output) == CRPX_ERROR_INVALID_ARGUMENT);
    assert (output == UINT64_MAX && crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
    assert (crpx_logger_get_error (context) == 1);
    crpx_logger_set_level (context, CRPX_LOGLEVEL_FATAL);
  }
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_global_free (context);
  return NULL;
}

static void
test_shared_logger (void)
{
  crpx_global_t context = crpx_global_new (123, "fatal");
  assert (context);
  char filename[] = "/tmp/curupixa-concurrency-XXXXXX";
  int descriptor = mkstemp (filename);
  assert (descriptor >= 0 && !close (descriptor));
  OK (crpx_logger_set_file_checked (context, filename, "error"));
  pthread_t threads[WORKERS];
  for (size_t i = 0; i < WORKERS; i++)
    assert (!pthread_create (threads + i, NULL, log_errors, crpx_global_retain (context)));
  for (size_t i = 0; i < WORKERS; i++) assert (!pthread_join (threads[i], NULL));
  assert (crpx_logger_get_error (context) == 1);
  crpx_global_free (context);
  FILE *log = fopen (filename, "r");
  assert (log);
  char line[1024];
  size_t count = 0;
  while (fgets (line, sizeof (line), log)) {
    assert (strstr (line, "[ERROR] crpx_random_range_checked: invalid argument"));
    assert (strchr (line, '\n'));
    count++;
  }
  assert (!ferror (log) && count == WORKERS * ITERATIONS);
  assert (!fclose (log) && !remove (filename));
}

static double
uniform (void *state)
{
  return crpx_rng_stream_double (state);
}

static uint64_t
mix (uint64_t hash, uint64_t value)
{
  return (hash ^ value) * UINT64_C (1099511628211);
}

/* Share only immutable inputs. Numerical storage and random state belong to each worker. */
static void *
calculate (void *argument)
{
  struct worker *worker = argument;
  crpx_likelihood_workspace *likelihood;
  crpx_mapping_workspace *mapping;
  crpx_rng_stream stream;
  OK (crpx_likelihood_workspace_new (&likelihood));
  OK (crpx_mapping_workspace_new (&mapping));
  crpx_rng_stream_init (&stream, 12345, worker->identifier);
  worker->history_hash = 0;
  worker->score = 0;
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  options.branch_mode = CRPX_BRANCH_SITEWISE_EXPONENTIAL;
  for (size_t i = 0; i < ITERATIONS; i++) {
    options.mean_branch_length = .1 + .01 * (i + worker->identifier);
    double direct, prepared;
    OK (crpx_likelihood_evaluate (worker->tree, worker->data, worker->model, &options, likelihood, &direct));
    OK (crpx_likelihood_evaluate_prepared (worker->binding, worker->model, &options, likelihood, &prepared));
    assert (isfinite (direct) && fabs (direct - prepared) < 1e-12);
    worker->score += direct;
    crpx_branch_history *history;
    OK (crpx_substitution_bridge_sample (worker->model, .5 + .01 * worker->identifier, 0, 3, 1e-9, 100, uniform,
                                         &stream, mapping, &history));
    assert (history->states[0] == 0 && history->states[history->count] == 3);
    worker->history_hash = mix (worker->history_hash, history->count);
    for (size_t j = 0; j < history->count; j++) {
      uint64_t bits;
      memcpy (&bits, history->times + j, sizeof (bits));
      worker->history_hash = mix (worker->history_hash, bits);
      worker->history_hash = mix (worker->history_hash, history->states[j + 1]);
    }
    crpx_branch_history_free (history);
  }
  crpx_mapping_workspace_free (mapping);
  crpx_likelihood_workspace_free (likelihood);
  return NULL;
}

/* Exercise the immutable preparations after releasing the original tree. */
typedef struct {
  crpx_tanglegram_tree *drawing;
  crpx_tree_diversity *diversity;
  crpx_cophenetic_index *paths;
  crpx_splitset *splits;
} shared_indices;

static void *
compare_orders (void *data)
{
  const shared_indices *shared = data;
  crpx_tanglegram_workspace *w = NULL;
  crpx_tanglegram_link links[] = {{2,2},{3,5},{5,3},{6,6}};
  for (size_t i = 0; i < ITERATIONS; ++i) {
    crpx_tanglegram_result r;
    OK (crpx_tanglegram_workspace_bind (&w, shared->drawing, shared->drawing, links, 4));
    OK (crpx_tanglegram_search (w, &(crpx_tanglegram_options){.method = CRPX_TANGLEGRAM_CERTIFY}, &r));
    assert (r.exact && r.crossings == 1);
    crpx_diversity_step steps[4];
    size_t used, rf;
    double scores[4], distance;
    OK (crpx_tree_diversity_order (shared->diversity, NULL, steps, 4, &used));
    assert (used == 4 && steps[3].diversity == 6);
    OK (crpx_cophenetic_distance (shared->paths, shared->paths, &distance));
    assert (distance == 0);
    OK (crpx_splitset_rf_removal_scores (shared->splits, shared->splits, scores, 4, &rf));
    assert (rf == 0 && scores[0] == 0 && scores[3] == 0);
  }
  crpx_tanglegram_workspace_free (w);
  return NULL;
}

static void
test_shared_tree (void)
{
  crpx_tree *tree;
  shared_indices shared;
  const crpx_node_id tips[] = {2, 3, 5, 6};
  OK (crpx_tree_from_newick ("[&R]((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL));
  OK (crpx_tanglegram_tree_new (tree, &shared.drawing));
  OK (crpx_tree_diversity_new (tree, CRPX_LENGTHS_REQUIRE, &shared.diversity));
  OK (crpx_cophenetic_index_new (tree, tips, 4, false, true, &shared.paths));
  OK (crpx_splitset_from_tree (tree, tips, 4, &shared.splits));
  crpx_tree_free (tree);
  pthread_t threads[WORKERS];
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_create (threads + i, NULL, compare_orders, &shared));
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_join (threads[i], NULL));
  crpx_tanglegram_tree_free (shared.drawing);
  crpx_tree_diversity_free (shared.diversity);
  crpx_cophenetic_index_free (shared.paths);
  crpx_splitset_free (shared.splits);
}

int
main (void)
{
  test_shared_tree ();
  test_error_isolation ();
  test_shared_logger ();
  crpx_tree *tree;
  crpx_character_data *data;
  crpx_substitution_model *model;
  crpx_likelihood_binding *binding;
  const char *names[] = {"A", "B", "C"};
  const size_t observations[] = {0, 1, 2, 2, 2, 1, 3, 0, 3};
  const double rates[] = {1, 2, 3, 1, .5, 1.5, 2, 1}, root[] = {.1, .2, .3, .4};
  OK (crpx_tree_from_newick ("((A:.2,B:.3):.1,C:.5);", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, true));
  OK (crpx_character_data_from_states (names, 3, 3, 4, observations, NULL, false, &data));
  OK (crpx_substitution_model_binary_pair (rates, root, &model));
  OK (crpx_likelihood_binding_new (tree, data, &binding));
  struct worker parallel[WORKERS], serial[WORKERS];
  pthread_t threads[WORKERS];
  for (uint64_t i = 0; i < WORKERS; i++) {
    parallel[i] = (struct worker){tree, data, model, binding, i, 0, 0};
    serial[i] = parallel[i];
    calculate (&serial[i]);
  }
  for (size_t i = 0; i < WORKERS; i++) assert (!pthread_create (threads + i, NULL, calculate, parallel + i));
  for (size_t i = 0; i < WORKERS; i++) {
    assert (!pthread_join (threads[i], NULL));
    assert (parallel[i].score == serial[i].score);
    assert (parallel[i].history_hash == serial[i].history_hash);
    if (i) assert (parallel[i].history_hash != parallel[i - 1].history_hash);
  }
  crpx_likelihood_binding_free (binding);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  return 0;
}
