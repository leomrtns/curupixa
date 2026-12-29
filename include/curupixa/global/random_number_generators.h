/* This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file random_number_generators.h
   \brief Implement individual random-number generators independently of the context interface. */
#ifndef _global_random_number_generators_h_
#define _global_random_number_generators_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include <stdint.h>

/* Each draw advances the supplied state in place. Each worker needs its own state.
   The two xoroshiro128+ versions differ in the rotations used to update the state.
   Supply two uint64_t words for xoroshiro128 and four for xoshiro256, with at least
   one nonzero word. The suffixes plus, plusplus and starstar describe the output function. */
uint64_t crpx_rng_wyhash_state64 (void *vstate);
uint64_t crpx_rng_splitmix_seed64 (void *vstate);
uint64_t crpx_rng_lehmer_seed128 (void *vstate);
uint64_t crpx_rng_wyrand_seed64 (void *vstate);
uint64_t crpx_rng_jenkins13_seed256 (void *vstate); // 13 bits of avalanche
uint64_t crpx_rng_jenkins19_seed256 (void *vstate); // 18.4 bits of avalanche (preferred to 13 bits)

uint64_t crpx_rng_romu_seed256 (void *vstate); // romu_quad: 4 x uint64_t
uint64_t crpx_rng_romu_seed192 (void *vstate); // romu_trio: 3 x uint64_t
uint64_t crpx_rng_romu_seed128 (void *vstate); // romu_duo: 2 x uint64_t

uint64_t crpx_rng_xoroshiro128_plus_2016 (void *vstate);  // 128+ V 2016
uint64_t crpx_rng_xoroshiro128_plus_2018 (void *vstate);  // 128+ V 2018
uint64_t crpx_rng_xoroshiro128_plusplus (void *vstate);   // 128++
uint64_t crpx_rng_xoshiro256_plusplus (void *vstate);   // xoshiro256++
uint64_t crpx_rng_xoshiro256_starstar (void *vstate); // xoshiro256**

/* Blackman and Vigna's xoroshiro128** and xoroshiro64**. Supply two uint64_t or two uint32_t words,
   respectively, with at least one nonzero word. Each draw updates both words in place.
   NULL or the all-zero state reports INVALID_ARGUMENT and returns zero. */
uint64_t crpx_rng_xoroshiro128_starstar (void *state);
uint32_t crpx_rng_xoroshiro64_starstar (void *state);

uint64_t crpx_rng_xorshift_star_seed64 (void *vstate);
uint64_t crpx_rng_xorshift_p_seed128 (void *vstate);
uint64_t crpx_rng_pcg_seed256 (void *vstate);
uint64_t crpx_rng_mt19937_seed2504 (void *state); // needs 312 uint64_t for random state and last one is a counter

/* Jump the four-word xoshiro state ahead by 2^128 draws. */
void crpx_rng_xoshiro_jump_seed256 (void *vstate);

/* 32 bits */
uint32_t crpx_rng_widynski_seed192 (void *vstate);
uint32_t crpx_rng_jenkins8_seed128 (void *vstate);  // 8 bits of avalanche (careful with similarly named 64 bits)
uint32_t crpx_rng_jenkins13_seed128 (void *vstate); // 13 bits of avalanche (careful with similarly named 64 bits)

/* seed generation */
void crpx_rng_pcg_set_seed256 (void *vstate, uint64_t seed);
void crpx_rng_mt19937_set_seed2504 (void *state, uint64_t seed);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
uint64_t crpx_xoroshiro_pv6_seed128 (void *vstate);
uint64_t crpx_xoroshiro_pv8_seed128 (void *vstate);
uint64_t crpx_xoroshiro_pp_seed128 (void *vstate);
uint64_t crpx_xoroshiro_pp_seed256 (void *vstate);
uint64_t crpx_xoroshiro_star_seed256 (void *vstate);
uint32_t crps_rng_widynski_seed192 (void *vstate);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
