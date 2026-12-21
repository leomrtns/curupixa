/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT AND Apache-2.0
 * Xoshiro jump polynomial: Blackman and Vigna; see LICENSES/Blackman-Vigna.txt.
 * SplitMix and bounded samplers originally implemented for Itauba, now maintained here. */
/*! \file random_stream.c
   \brief Portable explicit streams; no context, allocation, OS dependency or hidden cache. */
#include "random_stream.h"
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
uint64_t
crpx_xoroshiro_pp_seed256 (void *vstate)
{
  uint64_t *v = (uint64_t *)vstate;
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

/* Apply the published jump polynomial to caller-owned xoshiro state. */
void
crpx_rng_xoshiro_jump_seed256 (void *vstate)
{ // Advance by 2^128 draws, using Blackman and Vigna's published jump polynomial.
  static const uint64_t polynomial[4] = {UINT64_C (0x180ec6d33cfd0aba), UINT64_C (0xd5a61266f0c9392c),
                                         UINT64_C (0xa9582618e03fc9aa), UINT64_C (0x39abdc4529b1661c)};
  uint64_t *state = vstate, jumped[4] = {0};
  for (size_t word = 0; word < 4; word++)
    for (unsigned bit = 0; bit < 64; bit++) {
      if (polynomial[word] & (UINT64_C (1) << bit))
        for (size_t i = 0; i < 4; i++) jumped[i] ^= state[i];
      crpx_xoroshiro_pp_seed256 (state);
    }
  memcpy (state, jumped, sizeof (jumped));
}
/* Derive a deterministic worker state without process-global mutable storage. */
void
crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id)
{
  if (!stream) { CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return; }
  /* Hash the worker/rank identifier before combining it with the user seed. */
  uint64_t identifier = stream_id;
  uint64_t initial = seed ^ crpx_rng_splitmix_seed64 (&identifier);
  for (size_t i = 0; i < 4; i++) stream->state[i] = crpx_rng_splitmix_seed64 (&initial);
}

/* Return fresh xoshiro bits from this worker only. */
uint64_t
crpx_rng_stream_next (crpx_rng_stream *stream)
{
  if (!stream) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), 0);
  return crpx_xoroshiro_pp_seed256 (stream->state);
}

/* Reduce without modulo bias or compiler-specific wide integer requirements. */
crpx_status
crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *result)
{
  if (!stream || !bound || !result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Lemire multiply-high rejection, expressed with 32-bit limbs so the core also builds on compilers without uint128. Keep historical
     integer draws. */
  uint64_t low, high, threshold = (uint64_t)(-bound) % bound;
  do {
    uint64_t value = crpx_rng_stream_next (stream);
    uint64_t a = value >> 32, b = (uint32_t)value;
    uint64_t c = bound >> 32, d = (uint32_t)bound;
    uint64_t product = b * d, low_word = (uint32_t)product;
    uint64_t middle = a * d + (product >> 32);
    uint64_t carry = middle >> 32;
    middle = b * c + (uint32_t)middle;
    low = (middle << 32) | low_word;
    high = a * c + carry + (middle >> 32);
  } while (low < threshold);
  *result = high;
  return CRPX_OK;
}

/* Convert high random bits to the historical half-open unit interval. */
double
crpx_rng_stream_double (crpx_rng_stream *stream)
{
  if (!stream) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  return (double)(crpx_rng_stream_next (stream) >> 11) * 0x1.0p-53;
}

/* Assign a later non-overlapping block to a separately retained stream. */
void
crpx_rng_stream_jump (crpx_rng_stream *stream)
{ // Copy a seeded stream before jumping it to assign successive non-overlapping blocks to workers.
  if (!stream) { CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return; }
  crpx_rng_xoshiro_jump_seed256 (stream->state);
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
  return sqrt (-2 * log (crpx_splitmix_uniform (state))) * cos (6.2831853071795864769 * crpx_splitmix_uniform (state));
}

/* Use shape augmentation and bounded Marsaglia-Tsang rejection; NaN signals unusable arithmetic. */
double
crpx_splitmix_gamma (uint64_t *state, double shape)
{
  if (!state || !isfinite (shape) || shape <= 0) return (CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT), NAN);
  if (shape < 1) return crpx_splitmix_gamma (state, shape + 1) * pow (crpx_splitmix_uniform (state), 1 / shape);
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
