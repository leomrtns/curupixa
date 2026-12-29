/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT AND Apache-2.0
 * Xoshiro jump polynomial: Blackman and Vigna; see LICENSES/Blackman-Vigna.txt.
 * SplitMix and bounded samplers originally implemented for Itauba, now maintained here. */
/*! \file random_stream.c
   \brief Portable explicit streams; no context, allocation, OS dependency or hidden cache. */
#include "random_stream.h"
#include "global/hash_bytes_internal.h"
#include "global/random_number_generators.h"
#include <stddef.h>
#include <math.h>
#include <string.h>
#define ROTL64(x, k) (((x) << (k)) | ((x) >> (64 - (k))))

/* Advance the public historical one-word primitive, shared with runtime IDs. */
uint64_t
crpx_rng_splitmix_seed64 (void *vstate)
{
  uint64_t *state = (uint64_t *)vstate;
  uint64_t z = (*state += UINT64_C (0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C (0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C (0x94D049BB133111EB);
  return z ^ (z >> 31);
}

/* Preserve the historical xoshiro256++ bit sequence without OS dependencies. */
static inline uint64_t
next_word (uint64_t v[4])
{
  uint64_t t = v[1] << 17;
  uint64_t result = ROTL64 (v[0] + v[3], 23) + v[0];
  v[2] ^= v[0];
  v[3] ^= v[1];
  v[1] ^= v[2];
  v[0] ^= v[3];
  v[2] ^= t;
  v[3] = ROTL64 (v[3], 45);
  return result;
}

uint64_t
crpx_rng_xoshiro256_plusplus (void *vstate)
{ return next_word (vstate); }

/* Apply either Blackman–Vigna polynomial to the same linear state transition. */
static void
jump (uint64_t state[4], const uint64_t polynomial[4])
{
  uint64_t jumped[4] = {0};
  for (size_t word = 0; word < 4; word++)
    for (unsigned bit = 0; bit < 64; bit++) {
      if (polynomial[word] & (UINT64_C (1) << bit))
        for (size_t i = 0; i < 4; i++) jumped[i] ^= state[i];
      next_word (state);
    }
  memcpy (state, jumped, sizeof (jumped));
}

void
crpx_rng_xoshiro_jump_seed256 (void *vstate)
{
  static const uint64_t polynomial[4] = {UINT64_C (0x180ec6d33cfd0aba), UINT64_C (0xd5a61266f0c9392c),
                                         UINT64_C (0xa9582618e03fc9aa), UINT64_C (0x39abdc4529b1661c)};
  jump (vstate, polynomial);
}

/* Derive a deterministic worker state without process-global mutable storage. */
void
crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id)
{
  if (!stream) {
    CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return;
  }
  /* Hash the worker/rank identifier before combining it with the user seed. */
  uint64_t identifier = stream_id;
  uint64_t initial = seed ^ crpx_rng_splitmix_seed64 (&identifier);
  for (size_t i = 0; i < 4; i++) stream->state[i] = crpx_rng_splitmix_seed64 (&initial);
}

/* A zero-initialised stream produces only zeros, so rejection loops might never terminate. */
static inline bool
valid (const crpx_rng_stream *stream)
{ return stream && (stream->state[0] | stream->state[1] | stream->state[2] | stream->state[3]); }

bool
crpx_rng_stream_valid (const crpx_rng_stream *stream)
{ return valid (stream); }

uint64_t
crpx_rng_stream_next (crpx_rng_stream *stream)
{
  if (!valid (stream)) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), 0);
  return next_word (stream->state);
}

/* Lemire multiply-high reduction. Reject the extra occurrences in the low, incomplete interval.
   Compute the division only if the low half could fall below the threshold, which is always < bound. */
crpx_status
crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *result)
{
  if (!valid (stream) || !bound || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  uint64_t x = next_word (stream->state);
  if (x * bound < bound) {
    uint64_t threshold = -bound % bound;
    while (x * bound < threshold) x = next_word (stream->state);
  }
  *result = crpx_product_high (x, bound);
  return CRPX_OK;
}

static inline double
unit_double (uint64_t x)
{ return (double)(x >> 11) * 0x1.0p-53; }

double
crpx_rng_stream_double (crpx_rng_stream *stream)
{
  if (!valid (stream)) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  return unit_double (next_word (stream->state));
}

/* Validate once per buffer. The private state copy keeps words in registers across successive draws. */
crpx_status
crpx_rng_stream_fill (crpx_rng_stream *stream, size_t count, uint64_t *out)
{
  if (!valid (stream) || (!out && count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*out)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_rng_stream s = *stream;
  for (size_t i = 0; i < count; ++i) out[i] = next_word (s.state);
  *stream = s;
  return CRPX_OK;
}

crpx_status
crpx_rng_stream_fill_double (crpx_rng_stream *stream, size_t count, double *out)
{
  if (!valid (stream) || (!out && count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*out)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_rng_stream s = *stream;
  for (size_t i = 0; i < count; ++i) out[i] = unit_double (next_word (s.state));
  *stream = s;
  return CRPX_OK;
}

crpx_status
crpx_rng_stream_fill_range (crpx_rng_stream *stream, uint64_t bound, size_t count, uint64_t *out)
{
  if (!valid (stream) || !bound || (!out && count)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*out)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_rng_stream s = *stream;
  uint64_t threshold = -bound % bound;
  for (size_t i = 0; i < count; ++i) {
    uint64_t x;
    do x = next_word (s.state);
    while (x * bound < threshold);
    out[i] = crpx_product_high (x, bound);
  }
  *stream = s;
  return CRPX_OK;
}

void
crpx_rng_stream_jump (crpx_rng_stream *stream)
{
  if (!valid (stream)) {
    CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return;
  }
  crpx_rng_xoshiro_jump_seed256 (stream->state);
}

void
crpx_rng_stream_long_jump (crpx_rng_stream *stream)
{
  static const uint64_t polynomial[4] = {UINT64_C (0x76e15d3efefdcbbf), UINT64_C (0xc5004e441c522fb3),
                                         UINT64_C (0x77710069854ee241), UINT64_C (0x39109bb02acbe635)};
  if (!valid (stream)) {
    CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return;
  }
  jump (stream->state, polynomial);
}

/* Draw an open-interval uniform variate and advance local state. */
double
crpx_splitmix_uniform (uint64_t *state)
{
  if (!state) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  uint64_t value = crpx_rng_splitmix_seed64 (state);
  return ((double)(value >> 12) + 0.5) * 0x1p-52;
}
/* Draw a standard normal variate and advance local state. */
double
crpx_splitmix_normal (uint64_t *state)
{
  /* C leaves the order of operands of a product unspecified. Draw the radius first on every compiler. */
  if (!state) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  double radial = crpx_splitmix_uniform (state);
  double angular = crpx_splitmix_uniform (state);
  return sqrt (-2 * log (radial)) * cos (6.2831853071795864769 * angular);
}

/* Use shape augmentation and bounded Marsaglia-Tsang rejection; NaN signals unusable arithmetic. */
double
crpx_splitmix_gamma (uint64_t *state, double shape)
{
  if (!state || !isfinite (shape) || shape <= 0) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  if (shape < 1) {
    double draw = crpx_splitmix_gamma (state, shape + 1);
    return draw * pow (crpx_splitmix_uniform (state), 1 / shape);
  }
  double d = shape - 1.0 / 3, c = 1 / sqrt (9 * d);
  for (size_t i = 0; i < 1000000; ++i) {
    double z = crpx_splitmix_normal (state), v = 1 + c * z;
    if (v <= 0) continue;
    v = v * v * v;
    double u = crpx_splitmix_uniform (state);
    if (u < 1 - 0.0331 * z * z * z * z || log (u) < 0.5 * z * z + d * (1 - v + log (v))) return d * v;
  }
  return (CRPX_REPORT_STATUS (CRPX_ERROR_CONVERGENCE), NAN);
}

/* Sample a normal restricted to nonnegative values; switch to exponential proposals in the far tail. */
double
crpx_splitmix_trunc_normal (uint64_t *state, double mean, double sd)
{
  if (!state || !isfinite (mean) || !isfinite (sd) || sd <= 0)
    return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  double a = -mean / sd;
  if (!isfinite (a)) return (CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC), NAN);
  if (a <= 0) {
    for (size_t i = 0; i < 1000000; ++i) {
      double z = crpx_splitmix_normal (state);
      if (z >= a) return mean + sd * z;
    }
  } else {
    double alpha = a / 2 + hypot (a, 2) / 2;
    for (size_t i = 0; i < 1000000; ++i) {
      double excess = -log (crpx_splitmix_uniform (state)) / alpha, delta = excess + a - alpha;
      if (-log (crpx_splitmix_uniform (state)) >= delta * delta / 2) return sd * excess;
    }
  }
  return (CRPX_REPORT_STATUS (CRPX_ERROR_CONVERGENCE), NAN);
}

/* Forward the original ABI to the same implementation as the public names above. */
uint64_t
crpx_xoroshiro_pp_seed256 (void *vstate)
{ return crpx_rng_xoshiro256_plusplus (vstate); }
