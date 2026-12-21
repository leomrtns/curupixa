/* This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file hash_functions.h
   \brief Hash scientific data using deterministic keys and explicit context where required. */
#ifndef _global_hash_functions_h_
#define _global_hash_functions_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include "context_types.h"
#include "../status.h"
#include "hash_functions_generators.h"

/* A zero-length request is a no-op even with NULL output. Nonempty requests require storage; the context is optional and used for logging
   failures. Entropy returns the byte count (short counts report IO); deterministic expansion reports invalid output pointers. */
size_t crpx_generate_bytesized_random_seeds_from_cpu (crpx_global_t cglob, void *seed, size_t seed_size);
void crpx_generate_bytesized_random_seeds_from_seed (crpx_global_t cglob, void *seed, size_t seed_size,
                                                     uint64_t initial_seed);

/* The timestamp is seconds plus backend ticks (monotonic nanoseconds when available, otherwise gettimeofday microseconds). Checked calls
   leave all outputs unchanged on failure. The legacy timestamp wrapper reports failure via status diagnostics; the legacy elapsed wrapper
   also returns NAN. Each worker owns its mutable timestamp. */
crpx_status crpx_get_time_128bits_checked (uint64_t time[2]);
crpx_status crpx_update_elapsed_time_128bits_checked (uint64_t past[2], double *elapsed);
void crpx_get_time_128bits (uint64_t time[2]);
double crpx_update_elapsed_time_128bits (uint64_t past[2]);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
