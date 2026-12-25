/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file random_stream.h
   \brief Portable caller-owned random streams, without a logging context or OS entropy.

   Include this header for numerical sampling; global/random_number.h adds the historical context interface. Every stream belongs to one
   worker at a time. Neither family is cryptographic. All seeds, including zero, are reproducible. The routines allocate no memory
   and report errors through thread-local status diagnostics. */
#ifndef CURUPIXA_RANDOM_STREAM_H
#define CURUPIXA_RANDOM_STREAM_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/*! Independently owned xoshiro256++ state. Initialise rather than editing fields. */
typedef struct {
  uint64_t state[4];
} crpx_rng_stream;
/*! Initialise with a fixed seed and a stable task identifier. Different identifiers give distinct starting
   states for a fixed seed, without guaranteeing disjoint blocks. NULL reports INVALID_ARGUMENT. */
void crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id);
/*! True for a non-NULL stream with at least one nonzero state word. The all-zero state is absorbing.
   Always initialise before use. This check cannot detect uninitialised memory. */
bool crpx_rng_stream_valid (const crpx_rng_stream *stream);
/*! Advance a seeded stream by 2^128 draws. Copy then jump to allocate disjoint worker blocks, each consuming
   fewer than 2^128 draws. Both jump operations report INVALID_ARGUMENT for NULL or all-zero streams. */
void crpx_rng_stream_jump (crpx_rng_stream *stream);
/*! Advance by 2^192 draws. A group may subdivide its block with up to 2^64-1 ordinary jumps. */
void crpx_rng_stream_long_jump (crpx_rng_stream *stream);
/*! Advance seeded stream and return 64 random bits. Invalid streams report INVALID_ARGUMENT and return zero. */
uint64_t crpx_rng_stream_next (crpx_rng_stream *stream);
/*! Draw an unbiased integer in [0,bound). Requires non-NULL stream/out and bound>0. Rejection has no deterministic iteration bound; invalid
   arguments return INVALID_ARGUMENT. */
crpx_status crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *out);
/*! Draw in [0,1), advancing stream. Invalid streams report INVALID_ARGUMENT and return NaN. */
double crpx_rng_stream_double (crpx_rng_stream *stream);

/*! Fill count slots in scalar draw order. Each call advances only the supplied stream. Output must be disjoint
   from the state and may be NULL only for zero count. Range requires bound>0. On argument errors the stream
   and output remain unchanged. O(count) expected work, O(1) scratch. */
crpx_status crpx_rng_stream_fill (crpx_rng_stream *stream, size_t count, uint64_t *out);
crpx_status crpx_rng_stream_fill_double (crpx_rng_stream *stream, size_t count, double *out);
crpx_status crpx_rng_stream_fill_range (crpx_rng_stream *stream, uint64_t bound, size_t count, uint64_t *out);

/*! Advance one caller-owned SplitMix64 word and draw strictly inside (0,1). Set *state=seed before first use. NULL returns NaN. No cached
   second value. */
double crpx_splitmix_uniform (uint64_t *state);
/*! Standard normal using Box-Muller; consumes two fresh uniforms. NULL returns NaN. */
double crpx_splitmix_normal (uint64_t *state);
/*! Unit-scale gamma with finite shape>0. Marsaglia-Tsang rejection is bounded at 1000000 attempts; invalid arguments or failure return NaN. */
double crpx_splitmix_gamma (uint64_t *state, double shape);
/*! N(mean,sd^2) truncated to [0,infinity), with finite mean and sd>0. Robert exponential proposals handle positive standardised lower tails.
   Invalid arguments, arithmetic or 1000000 failed attempts return NaN. */
double crpx_splitmix_trunc_normal (uint64_t *state, double mean, double sd);

#ifdef __cplusplus
}
#endif
#endif
