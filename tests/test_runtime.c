/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
#include "global/global_variable.h"
#include "index_arrangement.h"
#include "quasi_random.h"
#include <pthread.h>

#define CHECK(expression)                                                                                              \
  do {                                                                                                                 \
    if (!(expression)) {                                                                                               \
      fprintf (stderr, "%s:%d: %s\n", __FILE__, __LINE__, #expression);                                                \
      return 1;                                                                                                        \
    }                                                                                                                  \
  } while (0)

enum { WORKERS = 4, DRAWS = 10000 };
struct worker {
  crpx_global_t context;
  uint64_t checksum;
  uint64_t identifier;
};

static void *
shared_draws (void *argument)
{
  struct worker *worker = argument;
  worker->checksum = 0;
  for (int i = 0; i < DRAWS; i++) worker->checksum ^= crpx_random_64bits (worker->context);
  crpx_global_free (worker->context);
  return NULL;
}

static void *
stream_draws (void *argument)
{
  struct worker *worker = argument;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 0, worker->identifier);
  worker->checksum = 0;
  for (int i = 0; i < DRAWS; i++) worker->checksum ^= crpx_rng_stream_next (&stream);
  return NULL;
}

static int
test_random (void)
{
  uint64_t star_state[4] = {1, 2, 3, 4}, plus_state[4] = {1, 2, 3, 4};
  CHECK (crpx_rng_xoshiro256_starstar (star_state) == UINT64_C (11520));
  CHECK (crpx_rng_xoshiro256_plusplus (plus_state) == UINT64_C (41943041));
  /* The historical names contain "xoroshiro" but advance four-word xoshiro states. */
  uint64_t old_star[4] = {1, 2, 3, 4}, old_plus[4] = {1, 2, 3, 4};
  CHECK (crpx_xoroshiro_star_seed256 (old_star) == UINT64_C (11520));
  CHECK (crpx_xoroshiro_pp_seed256 (old_plus) == UINT64_C (41943041));
  for (unsigned draw = 0; draw < 64; ++draw) {
    CHECK (crpx_rng_xoshiro256_starstar (star_state) == crpx_xoroshiro_star_seed256 (old_star));
    CHECK (crpx_rng_xoshiro256_plusplus (plus_state) == crpx_xoroshiro_pp_seed256 (old_plus));
  }
  crpx_global_t a = crpx_global_new (123456789, NULL);
  crpx_global_t b = crpx_global_new (123456789, "fatal");
  CHECK (a && b);
  for (unsigned generator = 0; generator <= 21; generator++) {
    if (generator == 2 || generator == 13 || generator == 19) continue;
    CHECK (crpx_set_random_generator_checked (a, generator, 123456789) == CRPX_OK);
    CHECK (crpx_set_random_generator_checked (b, generator, 123456789) == CRPX_OK);
    for (int i = 0; i < 500; i++) CHECK (crpx_random_64bits (a) == crpx_random_64bits (b));
  }
  CHECK (crpx_set_random_generator_checked (a, 2, 123) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_set_random_generator_checked (a, 13, 123) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_set_random_generator_checked (a, 19, 123) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_set_random_generator_checked (a, 255, 123) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_set_random_generator_checked (a, 0, 123) == CRPX_OK);
  CHECK (crpx_set_random_generator_checked (b, 0, 124) == CRPX_OK);
  CHECK (crpx_random_64bits (a) != crpx_random_64bits (b));
  uint64_t output = UINT64_MAX;
  CHECK (crpx_random_range_checked (a, 0, &output) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (output == UINT64_MAX);
  CHECK (crpx_random_range_checked (a, 1, &output) == CRPX_OK && output == 0);
  for (int i = 0; i < 10000; i++) {
    CHECK (crpx_random_range_checked (a, UINT64_MAX, &output) == CRPX_OK && output < UINT64_MAX);
    CHECK (crpx_random_range_checked (a, 7, &output) == CRPX_OK && output < 7);
    double x = crpx_random_double (a);
    CHECK (x >= 0 && x < 1);
    CHECK (isfinite (crpx_random_normal_polar53 (a, NULL)));
  }
  crpx_logger_set_level (a, CRPX_LOGLEVEL_FATAL);
  crpx_logger_error (a, "suppressed error still records failure");
  CHECK (a->error == 1);
  crpx_logger_message (255, __FILE__, __LINE__, a, "invalid level");
  CHECK (crpx_reallocarray (a, NULL, SIZE_MAX, 2) == NULL);
  crpx_global_free (a);
  crpx_global_free (b);
  return 0;
}

static int
test_threads (void)
{
  crpx_global_t parallel = crpx_global_new (777, "fatal");
  crpx_global_t serial = crpx_global_new (777, "fatal");
  CHECK (parallel && serial);
  pthread_t threads[WORKERS];
  struct worker workers[WORKERS];
  for (uint64_t i = 0; i < WORKERS; i++) {
    workers[i].context = crpx_global_retain (parallel);
    workers[i].identifier = i;
    CHECK (pthread_create (&threads[i], NULL, shared_draws, &workers[i]) == 0);
  }
  uint64_t actual = 0, expected = 0;
  for (int i = 0; i < WORKERS; i++) { CHECK (pthread_join (threads[i], NULL) == 0); actual ^= workers[i].checksum; }
  for (int i = 0; i < WORKERS * DRAWS; i++) expected ^= crpx_random_64bits (serial);
  CHECK (actual == expected);
  for (int i = 0; i < WORKERS; i++) CHECK (pthread_create (&threads[i], NULL, stream_draws, &workers[i]) == 0);
  for (int i = 0; i < WORKERS; i++) {
    CHECK (pthread_join (threads[i], NULL) == 0);
    struct worker reference = {NULL, 0, (uint64_t)i};
    stream_draws (&reference);
    CHECK (reference.checksum == workers[i].checksum);
  }
  crpx_rng_stream a, b;
  crpx_rng_stream_init (&a, 0, 0);
  crpx_rng_stream_init (&b, 0, 1);
  CHECK (crpx_rng_stream_next (&a) != crpx_rng_stream_next (&b));
  uint64_t value = 99;
  CHECK (crpx_rng_stream_range (&a, 0, &value) == CRPX_ERROR_INVALID_ARGUMENT && value == 99);
  CHECK (crpx_rng_stream_range (&a, 1, &value) == CRPX_OK && value == 0);
  crpx_global_free (parallel);
  crpx_global_free (serial);
  return 0;
}

static int
test_error_reporting (void)
{
  crpx_global_t context = crpx_global_new (123, "fatal");
  CHECK (context);
  char filename[] = "/tmp/curupixa-runtime-XXXXXX";
  int descriptor = mkstemp (filename);
  CHECK (descriptor >= 0);
  CHECK (close (descriptor) == 0);
  CHECK (crpx_logger_set_file_checked (context, filename, "debug") == CRPX_OK);
  crpx_status_handler previous = crpx_status_set_handler (crpx_logger_status_callback, context);
  crpx_status_clear_error ();
  CHECK (crpx_status_report_completion (CRPX_OK, __FILE__, __LINE__, "completed") == CRPX_OK);
  CHECK (crpx_status_report_completion (CRPX_ERROR_CONVERGENCE, __FILE__, __LINE__, "limited") ==
         CRPX_ERROR_CONVERGENCE);
  CHECK (crpx_status_report_completion (CRPX_ERROR_INCREASE, __FILE__, __LINE__, "increased") == CRPX_ERROR_INCREASE);
  CHECK (crpx_logger_get_error (context) == 0);
  uint64_t output = UINT64_MAX;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 0, 0);
  CHECK (crpx_rng_stream_range (&stream, 0, &output) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (output == UINT64_MAX);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_logger_get_error (context) == 1);
  /* Successful calls must not erase the diagnostic before the caller inspects it. */
  CHECK (crpx_rng_stream_range (&stream, 1, &output) == CRPX_OK && output == 0);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  char missing[sizeof (filename) + 16];
  snprintf (missing, sizeof (missing), "%s/missing", filename);
  CHECK (crpx_logger_set_file_checked (context, missing, "debug") == CRPX_ERROR_IO);
  CHECK (crpx_status_last_error () == CRPX_ERROR_IO);
  crpx_logger_error (context, "previous destination remains active");
  crpx_logger_fatal (context, "fatal severity returns control to the caller");
  CHECK (crpx_logger_get_error (context) == 2);
  crpx_logger_clear_error (context);
  CHECK (crpx_logger_get_error (context) == 0);
  FILE *log = fopen (filename, "r");
  CHECK (log);
  char messages[4096];
  size_t length = fread (messages, 1, sizeof (messages) - 1, log);
  CHECK (!ferror (log));
  messages[length] = '\0';
  CHECK (fclose (log) == 0);
  CHECK (strstr (messages, "[INFO] completed: success"));
  CHECK (strstr (messages, "[WARNING] limited: numerical iteration did not converge"));
  CHECK (strstr (messages, "[WARNING] increased: optimisation objective increased"));
  CHECK (strstr (messages, "[ERROR] crpx_rng_stream_range: invalid argument"));
  CHECK (strstr (messages, "previous destination remains active"));
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_global_free (context);
  CHECK (remove (filename) == 0);
  return 0;
}

static int
test_legacy_failures (void)
{
  crpx_global_t context = crpx_global_new (123, "fatal");
  CHECK (context);
  crpx_status_clear_error ();
  CHECK (!crpx_index_combination_new (context, 1, 2));
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_logger_get_error (context) == 1);
  crpx_logger_clear_error (context);
  crpx_status_clear_error ();
  crpx_index_permutation_t p = crpx_index_permutation_new (context, 2);
  CHECK (p);
  CHECK (crpx_index_permutation_next (p));
  CHECK (!crpx_index_permutation_next (p));
  CHECK (crpx_status_last_error () == CRPX_OK && !crpx_logger_get_error (context));
  CHECK (!crpx_index_permutation_swap (p, 0, 2));
  CHECK (crpx_status_last_error () == CRPX_ERROR_OUT_OF_RANGE && crpx_logger_get_error (context) == 1);
  crpx_index_permutation_free (p);
  crpx_logger_clear_error (context);
  crpx_status_clear_error ();
  crpx_quasi_random_t q = crpx_quasi_random_new (context, 2);
  CHECK (q);
  q->iteration = SIZE_MAX;
  CHECK (crpx_quasi_random_next_reverse_halton (q) == CRPX_ERROR_OVERFLOW);
  CHECK (q->iteration == SIZE_MAX && isnan (q->r[0]) && isnan (q->r[1]));
  crpx_quasi_random_next_halton_reversed_coordinates (q);
  CHECK (crpx_logger_get_error (context) == 1);
  CHECK (crpx_quasi_random_randomise (q) == CRPX_OK);
  CHECK (crpx_quasi_random_next_reverse_halton (q) == CRPX_OK);
  CHECK (q->r[0] >= 0 && q->r[0] < 1);
  crpx_quasi_random_free (q);
  uint64_t value = 99;
  CHECK (crpx_random_64bits_checked (NULL, &value) == CRPX_ERROR_INVALID_ARGUMENT && value == 99);
  CHECK (isnan (crpx_random_double (NULL)));
  CHECK (isnan (crpx_random_double_include_one (NULL)));
  CHECK (isnan (crpx_random_double_positive (NULL)));
  CHECK (isnan (crpx_random_double_positive_include_one (NULL)));
  CHECK (isnan (crpx_random_normal_polar53 (NULL, NULL)));
  CHECK (isnan (crpx_random_normal_polar32 (NULL, NULL)));
  /* A failed/unconfigured generator must fail rather than enter an infinite rejection loop. */
  uint64_t (*generator) (void *) = context->rng_get;
  context->rng_get = NULL;
  CHECK (crpx_random_range_checked (context, 7, &value) == CRPX_ERROR_INVALID_ARGUMENT && value == 99);
  CHECK (isnan (crpx_random_double_positive (context)));
  CHECK (isnan (crpx_random_normal_polar53 (context, NULL)));
  CHECK (isnan (crpx_random_normal_polar32 (context, NULL)));
  context->rng_get = generator;
  CHECK (crpx_random_64bits_checked (context, &value) == CRPX_OK);
  crpx_global_free (context);
  crpx_status_clear_error ();
  return 0;
}

static int
test_time_and_entropy (void)
{
  uint64_t timestamp[2];
  CHECK (crpx_get_time_128bits_checked (timestamp) == CRPX_OK);
  double elapsed = -1;
  CHECK (crpx_update_elapsed_time_128bits_checked (timestamp, &elapsed) == CRPX_OK);
  CHECK (isfinite (elapsed));
  uint64_t saved[2] = {timestamp[0], timestamp[1]};
  CHECK (crpx_update_elapsed_time_128bits_checked (timestamp, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (timestamp[0] == saved[0] && timestamp[1] == saved[1]);
  elapsed = -1;
  CHECK (crpx_update_elapsed_time_128bits_checked (NULL, &elapsed) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (elapsed == -1);
  CHECK (crpx_get_time_128bits_checked (NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (isnan (crpx_update_elapsed_time_128bits (NULL)));
  crpx_get_time_128bits (NULL);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status_clear_error ();
  CHECK (crpx_generate_bytesized_random_seeds_from_cpu (NULL, NULL, 0) == 0);
  crpx_generate_bytesized_random_seeds_from_seed (NULL, NULL, 0, 123);
  CHECK (crpx_status_last_error () == CRPX_OK);
  CHECK (crpx_generate_bytesized_random_seeds_from_cpu (NULL, NULL, 1) == 0);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status_clear_error ();
  crpx_generate_bytesized_random_seeds_from_seed (NULL, NULL, 1, 123);
  CHECK (crpx_status_last_error () == CRPX_ERROR_INVALID_ARGUMENT);
  unsigned char entropy[16];
  crpx_status_clear_error ();
  CHECK (crpx_generate_bytesized_random_seeds_from_cpu (NULL, entropy, sizeof (entropy)) == sizeof (entropy));
  CHECK (crpx_status_last_error () == CRPX_OK);
  return 0;
}

static int
test_arrangements (void)
{
  crpx_global_t context = crpx_global_new (123, "fatal");
  CHECK (context);
  crpx_index_permutation_t permutation = crpx_index_permutation_new (context, 4);
  crpx_index_combination_t combination = crpx_index_combination_new (context, 5, 3);
  CHECK (permutation && combination);
  CHECK (crpx_index_combination_new (context, 2, 3) == NULL);
  CHECK (crpx_index_permutation_new (context, SIZE_MAX) == NULL);
  crpx_global_free (context);
  size_t count = 1;
  while (crpx_index_permutation_next (permutation)) { CHECK (crpx_index_permutation_is_valid (permutation)); count++; }
  CHECK (count == 24);
  while (crpx_index_permutation_prev (permutation)) count--;
  CHECK (count == 1);
  CHECK (crpx_index_permutation_swap (permutation, 0, 2));
  CHECK (crpx_index_permutation_inverse (permutation, permutation));
  CHECK (permutation->idx[0] == 2 && permutation->idx[2] == 0);
  CHECK (crpx_index_permutation_combine (permutation, permutation, permutation));
  for (size_t i = 0; i < 4; i++) CHECK (permutation->idx[i] == i);
  count = 1;
  while (crpx_index_combination_next (combination)) { CHECK (crpx_index_combination_is_valid (combination)); count++; }
  CHECK (count == 10);
  while (crpx_index_combination_prev (combination)) count--;
  CHECK (count == 1);
  crpx_index_combination_free (combination);
  crpx_index_permutation_free (permutation);
  crpx_index_permutation_t empty = crpx_index_permutation_new (NULL, 0);
  crpx_index_combination_t empty_combination = crpx_index_combination_new (NULL, 0, 0);
  CHECK (empty && empty_combination);
  CHECK (crpx_index_permutation_is_valid (empty));
  CHECK (crpx_index_combination_is_valid (empty_combination));
  crpx_index_permutation_free (empty);
  crpx_index_combination_free (empty_combination);
  return 0;
}

static int
test_quasi_and_bits (void)
{
  crpx_global_t context = crpx_global_new (321, "fatal");
  CHECK (context);
  CHECK (crpx_quasi_random_new (context, 0) == NULL);
  for (size_t dimension = 1; dimension <= 1230; dimension += dimension < 3 ? 1 : 1227) {
    crpx_quasi_random_t q = crpx_quasi_random_new (context, dimension);
    CHECK (q);
    for (int i = 0; i < 20; i++) {
      crpx_quasi_random_next_reverse_halton (q);
      for (size_t j = 0; j < dimension; j++) CHECK (q->r[j] >= 0 && q->r[j] < 1);
      crpx_quasi_random_next_halton_reversed_coordinates (q);
      for (size_t j = 0; j < dimension; j++) CHECK (q->r[j] >= 0 && q->r[j] < 1);
    }
    crpx_quasi_random_free (q);
  }
  crpx_quasi_random_t retained = crpx_quasi_random_new (context, 3);
  CHECK (retained);
  crpx_global_free (context);
  crpx_quasi_random_next_additive (retained);
  crpx_quasi_random_free (retained);
  const uint64_t values[] = {0, 1, UINT64_MAX, UINT64_C (0x12345678abcdef90)};
  for (size_t i = 0; i < sizeof (values) / sizeof (values[0]); i++)
    CHECK (crpx_deinterleave_64bits (crpx_interleave_64bits (values[i])) == values[i]);
  CHECK (crpx_choose_n_k (7, 3) == 35);
  CHECK (crpx_choose_n_k (100000, 2) == 0);
  CHECK (crpx_choose_n_k (-1, 1) == 0);
  int combination[3] = {0};
  crpx_ordered_combination_n_k (combination, 5, 1, 4);
  CHECK (combination[0] == 5);
  crpx_ordered_combination_n_k (combination, 5, 3, 9);
  CHECK (combination[0] == 3 && combination[1] == 4 && combination[2] == 5);
  return 0;
}

int
main (void)
{
  CHECK (test_random () == 0);
  CHECK (test_threads () == 0);
  CHECK (test_error_reporting () == 0);
  CHECK (test_legacy_failures () == 0);
  CHECK (test_time_and_entropy () == 0);
  CHECK (test_arrangements () == 0);
  CHECK (test_quasi_and_bits () == 0);
  return 0;
}
