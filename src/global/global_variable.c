/*
 * This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file global_variable.c
   \brief high-level functions handling the global variables. */

/* Create and release contexts used by logging, allocation helpers and context-based random generators. */
#include "global_variable.h"
#include "runtime_internal.h"

crpx_global_t
crpx_global_new (uint64_t seed, const char *level_string)
{
  crpx_global_t cglob = calloc (1, sizeof (*cglob));
  if (!cglob) { (void)CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); return NULL; }
  cglob->runtime_state = malloc (sizeof (*cglob->runtime_state));
  if (!cglob->runtime_state) { free (cglob); (void)CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); return NULL; }
  atomic_flag_clear (&cglob->runtime_state->rng_lock);
  atomic_flag_clear (&cglob->runtime_state->logger_lock);
  atomic_init (&cglob->runtime_state->references, 1);
  cglob->nthreads = 1;
  cglob->loglevel_file = CRPX_LOGLEVEL_ERROR;
  cglob->loglevel_stderr = crpx_get_logger_level_number (level_string, NULL);
#if defined(__SSE4_2__) && (defined(__GNUC__) || defined(__clang__))
  cglob->sse = (__builtin_cpu_supports ("sse4.2") > 0);
#endif
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
  cglob->avx = (__builtin_cpu_supports ("avx2") > 0);
#endif
  crpx_status status = crpx_get_time_128bits_checked (cglob->elapsed_time);
  if (status == CRPX_OK) status = crpx_set_random_generator_checked (cglob, 17, seed);
  if (status != CRPX_OK) {
    crpx_logger_error (cglob, "Could not initialise context: %s", crpx_status_string (status));
    crpx_global_free (cglob);
    return NULL;
  }
  return cglob;
}

crpx_global_t
crpx_global_retain (crpx_global_t cglob)
{
  if (!cglob) return NULL;
  /* Every caller already owns a live reference. Check and increment in one atomic update so
     concurrent retains cannot wrap the count and allow a premature final release. */
  atomic_uint *references = &cglob->runtime_state->references;
  unsigned count = atomic_load_explicit (references, memory_order_relaxed);
  do {
    if (count == UINT_MAX) { (void)CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW); return NULL; }
  } while (!atomic_compare_exchange_weak_explicit (references, &count, count + 1, memory_order_relaxed,
                                                   memory_order_relaxed));
  return cglob;
}

void
crpx_global_free (crpx_global_t cglob)
{
  if (!cglob) return;
  if (atomic_fetch_sub_explicit (&cglob->runtime_state->references, 1, memory_order_acq_rel) != 1) return;
  if (cglob->logfile) fclose (cglob->logfile);
  free (cglob->rng_seed_vector);
  free (cglob->runtime_state);
  free (cglob);
}
