/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "global/global_variable.h"
#include "likelihood.h"
#include "likelihood_session.h"
#include "diversity.h"
#include "execution.h"
#include "distance_generator.h"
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
  const crpx_substitution_model *model, *grid;
  const crpx_likelihood_binding *binding;
  const crpx_kdpp *selection;
  uint64_t identifier, history_hash;
  double score;
};

typedef struct {
  crpx_distance_generator_t next;
  size_t calls;
} distance_source;

/* Counters need no external lock. The generator serialises the callback even without a cache. */
static crpx_status
distance_pair (void *data, size_t i, size_t j, double *out, size_t components)
{
  distance_source *source = data;
  assert (components == 2 && i < j);
  ++source->calls;
  if (i == 0) {
    if (!source->next) return CRPX_ERROR_NOT_FOUND;
    return crpx_distance_generator_get_all (source->next, i, j, out, components);
  }
  out[0] = i;
  out[1] = j;
  return CRPX_OK;
}

/* A failed lookup can be reported to a handler that consults an already cached pair.
   The outer operation must have released the generator before dispatching this report. */
static void
check_cached_pair (void *context, crpx_status status, const char *file, int line, const char *function)
{
  assert (status == CRPX_ERROR_NOT_FOUND && file && line > 0 && function);
  double distance;
  OK (crpx_distance_generator_get (context, 1, 2, 1, &distance));
  assert (distance == 2);
}

static void *
query_pairs (void *data)
{
  crpx_distance_generator_t g = data;
  for (size_t k = 0; k < ITERATIONS; ++k) {
    size_t i = 1 + k % 8, j = 9 + k % 3;
    double values[2];
    OK (crpx_distance_generator_get_all (g, j, i, values, 2));
    assert (values[0] == i && values[1] == j);
  }
  return NULL;
}

static void
test_generator (void)
{
  distance_source a = {0}, b = {0};
  crpx_distance_generator_t g, h;
  double values[] = {-1, -1};
  OK (crpx_distance_generator_new (12, 2, distance_pair, &a, true, &g));
  OK (crpx_distance_generator_new (12, 2, distance_pair, &b, false, &h));
  OK (crpx_distance_generator_get_all (g, 1, 2, values, 2));
  crpx_status_handler old = crpx_status_set_handler (check_cached_pair, g);
  assert (crpx_distance_generator_get_all (g, 0, 1, values, 2) == CRPX_ERROR_NOT_FOUND);
  crpx_status_set_handler (old.callback, old.user_data);
  assert (values[0] == 1 && values[1] == 2);

  /* Refuse a callback cycle g -> h -> g, then query both generators again. */
  a.next = h;
  b.next = g;
  assert (crpx_distance_generator_get_all (g, 0, 1, values, 2) == CRPX_ERROR_INVALID_ARGUMENT);
  a.next = b.next = NULL;
  a.calls = b.calls = 0;
  pthread_t threads[WORKERS];
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_create (threads + i, NULL, query_pairs, g));
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_join (threads[i], NULL));
  assert (a.calls == 24);
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_create (threads + i, NULL, query_pairs, h));
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_join (threads[i], NULL));
  assert (b.calls == WORKERS * ITERATIONS);

  /* Exercise freeing and replacing the cached vectors between queries. */
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_create (threads + i, NULL, query_pairs, g));
  for (size_t i = 0; i < ITERATIONS; ++i) {
    OK (crpx_distance_generator_reset (g));
    OK (crpx_distance_generator_set_callback (g, distance_pair, i % 2 ? &a : &b));
  }
  for (size_t i = 0; i < WORKERS; ++i) assert (!pthread_join (threads[i], NULL));
  crpx_distance_generator_free (g);
  crpx_distance_generator_free (h);
}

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

/* A caller's handler must never be invoked on another team's worker. */
static crpx_status
batch_error (void *data, size_t i, unsigned slot)
{
  (void)slot;
  const struct error_worker *worker = data;
  assert (crpx_status_last_error () == CRPX_OK);
  return CRPX_REPORT_STATUS (i % 2 ? CRPX_OK : worker->failure);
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
  /* Start independent batches concurrently, with a distinct error code per caller. */
  crpx_execution_options options = {2, 4};
  crpx_status outcomes[ITERATIONS];
  assert (crpx_batch_run (ITERATIONS, batch_error, worker, &options, outcomes) == worker->failure);
  for (size_t i = 0; i < ITERATIONS; ++i) assert (outcomes[i] == (i % 2 ? CRPX_OK : worker->failure));
  assert (crpx_status_last_error () == worker->failure && worker->calls == ITERATIONS + 1);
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
    /* Hold a second reference across a draw while another worker can replace the generator. */
    crpx_global_t temporary = crpx_global_retain (context);
    assert (temporary == context);
    uint64_t output;
    OK (crpx_random_64bits_checked (temporary, &output));
    crpx_global_free (temporary);
    output = UINT64_MAX;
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
  for (size_t i = 0; i < ITERATIONS; ++i)
    OK (crpx_set_random_generator_checked (context, i % 2 ? 16 : 20, i + 1));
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
  /* Construct a private binding alongside the shared one. Both retain the same immutable observations. */
  crpx_likelihood_binding *private_binding;
  OK (crpx_likelihood_binding_new (worker->tree, worker->data, &private_binding));
  /* Alternate a shared gamma table and a generator. Session commit and rejection
     must release only this worker's reference to the table. */
  crpx_tree *copy;
  crpx_likelihood_session *session;
  OK (crpx_tree_clone (worker->tree, &copy));
  OK (crpx_likelihood_session_new (copy, worker->data, &(crpx_likelihood_session_options){true}, &session));
  crpx_likelihood_options options;
  crpx_likelihood_options_init (&options);
  for (size_t i = 0; i < ITERATIONS; i++) {
    const crpx_substitution_model *model = i % 4 < 2 ? worker->grid : worker->model;
    options.branch_mode = model == worker->grid ? CRPX_BRANCH_FIXED : CRPX_BRANCH_SITEWISE_EXPONENTIAL;
    options.mean_branch_length = .1 + .01 * (i + worker->identifier);
    double direct, prepared;
    OK (crpx_likelihood_evaluate (worker->tree, worker->data, model, &options, likelihood, &direct));
    const crpx_likelihood_binding *binding = i % 2 ? worker->binding : private_binding;
    OK (crpx_likelihood_evaluate_prepared (binding, model, &options, likelihood, &prepared));
    assert (isfinite (direct) && fabs (direct - prepared) < 1e-12);
    double incremental;
    OK (crpx_likelihood_session_evaluate (session, model, &options, NULL, &incremental));
    assert (fabs (direct - incremental) < 1e-12);
    if (i % 3) OK (crpx_likelihood_session_commit (session));
    else OK (crpx_likelihood_session_reject (session));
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
    size_t ids[2];
    OK (crpx_kdpp_sample (worker->selection, &stream, ids));
    assert (ids[0] != ids[1] && ids[0] < 4 && ids[1] < 4);
    worker->history_hash = mix (worker->history_hash, ids[0] * 4 + ids[1]);
  }
  crpx_likelihood_session_free (session);
  crpx_tree_free (copy);
  crpx_likelihood_binding_free (private_binding);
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
  OK (crpx_tree_new_from_newick ("[&R]((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL));
  OK (crpx_tanglegram_tree_new (tree, &shared.drawing));
  OK (crpx_tree_diversity_new (tree, CRPX_LENGTHS_REQUIRE, &shared.diversity));
  OK (crpx_cophenetic_index_new (tree, tips, 4, false, true, &shared.paths));
  OK (crpx_splitset_new_from_tree (tree, tips, 4, &shared.splits));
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
  test_generator ();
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
  OK (crpx_tree_new_from_newick ("((A:.2,B:.3):.1,C:.5);", &tree, NULL));
  OK (crpx_tree_set_rooted (tree, true));
  OK (crpx_character_data_new_from_states (names, 3, 3, 4, observations, NULL, false, &data));
  OK (crpx_substitution_model_new_binary_pair (rates, root, &model));
  crpx_substitution_model *grid;
  OK (crpx_substitution_model_new_gamma_grid (model, (double[]){.1, .25, .5}, 3, .7, CRPX_LENGTH_INTERPOLATE,
                                              CRPX_LENGTH_FLOOR, &grid));
  OK (crpx_likelihood_binding_new (tree, data, &binding));
  const double xy[] = {1, 0, 0, 1, 1, 1, 1, 2};
  const crpx_geometry points = {CRPX_FEATURES, 4, 2, xy, NULL};
  crpx_kdpp *selection;
  OK (crpx_kdpp_new (&points, 2, &selection));
  struct worker parallel[WORKERS], serial[WORKERS];
  pthread_t threads[WORKERS];
  for (uint64_t i = 0; i < WORKERS; i++) {
    parallel[i] = (struct worker){tree, data, model, grid, binding, selection, i, 0, 0};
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
  crpx_kdpp_free (selection);
  crpx_likelihood_binding_free (binding);
  crpx_substitution_model_free (grid);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  crpx_tree_free (tree);
  return 0;
}
