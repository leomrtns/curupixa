/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file random_stream.h
    \brief Portable caller-owned random streams, without a logging context or OS entropy.

    Include this header for numerical sampling; global/random_number.h adds the
    historical context interface. Every stream belongs to one worker at a time.
    Neither family is cryptographic. All seeds, including zero, are reproducible.
    Functions allocate nothing, never log, and never terminate the process.
 */
#ifndef CURUPIXA_RANDOM_STREAM_H
#define CURUPIXA_RANDOM_STREAM_H
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/*! Independently owned xoshiro256++ state. Initialise rather than editing fields. */
typedef struct { uint64_t state[4]; } crpx_rng_stream;
/*! Initialise stream from seed and explicit worker identifier. NULL is a no-op.
    Different identifiers give distinct starting states, not guaranteed disjoint blocks. */
void crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id);
/*! Advance a seeded stream by 2^128 draws. NULL is a no-op. Copy then jump to
    allocate disjoint worker blocks, each consuming fewer than 2^128 draws. */
void crpx_rng_stream_jump (crpx_rng_stream *stream);
/*! Advance seeded stream and return 64 random bits; NULL returns zero. */
uint64_t crpx_rng_stream_next (crpx_rng_stream *stream);
/*! Draw an unbiased integer in [0,bound). Requires non-NULL stream/out and bound>0.
    Rejection has no deterministic iteration bound; invalid arguments return INVALID_ARGUMENT. */
crpx_status crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *out);
/*! Draw in [0,1), advancing stream. NULL returns NaN. */
double crpx_rng_stream_double (crpx_rng_stream *stream);

/*! Advance one caller-owned SplitMix64 word and draw strictly inside (0,1).
    Set *state=seed before first use. NULL returns NaN. No cached second value. */
double crpx_splitmix_uniform (uint64_t *state);
/*! Standard normal using Box-Muller; consumes two fresh uniforms. NULL returns NaN. */
double crpx_splitmix_normal (uint64_t *state);
/*! Unit-scale gamma with finite shape>0. Marsaglia-Tsang rejection is bounded
    at 1000000 attempts; invalid arguments or failure return NaN. */
double crpx_splitmix_gamma (uint64_t *state, double shape);
/*! N(mean,sd^2) truncated to [0,infinity), with finite mean and sd>0.
    Robert exponential proposals handle positive standardised lower tails.
    Invalid arguments, arithmetic or 1000000 failed attempts return NaN. */
double crpx_splitmix_trunc_normal (uint64_t *state, double mean, double sd);

#ifdef __cplusplus
}
#endif
#endif
