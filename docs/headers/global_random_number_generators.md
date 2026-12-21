# `<curupixa/global/random_number_generators.h>`
Implement individual random-number generators independently of the context interface.

Include `<curupixa/global/random_number_generators.h>` and link `curupixa::runtime`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number_generators.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [runtime and hashing](../runtime-and-hashing.md), [random hashing](../random-hashing.md).
## Included public interfaces
This header uses standard C types or declares its own public types. System-library includes are omitted from the repository graph.
## Public functions
[`crpx_rng_jenkins13_seed128()`](#crpx_rng_jenkins13_seed128), [`crpx_rng_jenkins13_seed256()`](#crpx_rng_jenkins13_seed256), [`crpx_rng_jenkins19_seed256()`](#crpx_rng_jenkins19_seed256), [`crpx_rng_jenkins8_seed128()`](#crpx_rng_jenkins8_seed128), [`crpx_rng_lehmer_seed128()`](#crpx_rng_lehmer_seed128), [`crpx_rng_mt19937_seed2504()`](#crpx_rng_mt19937_seed2504), [`crpx_rng_mt19937_set_seed2504()`](#crpx_rng_mt19937_set_seed2504), [`crpx_rng_pcg_seed256()`](#crpx_rng_pcg_seed256), [`crpx_rng_pcg_set_seed256()`](#crpx_rng_pcg_set_seed256), [`crpx_rng_romu_seed128()`](#crpx_rng_romu_seed128), [`crpx_rng_romu_seed192()`](#crpx_rng_romu_seed192), [`crpx_rng_romu_seed256()`](#crpx_rng_romu_seed256), [`crpx_rng_splitmix_seed64()`](#crpx_rng_splitmix_seed64), [`crpx_rng_wyhash_state64()`](#crpx_rng_wyhash_state64), [`crpx_rng_wyrand_seed64()`](#crpx_rng_wyrand_seed64), [`crpx_rng_xorshift_p_seed128()`](#crpx_rng_xorshift_p_seed128), [`crpx_rng_xorshift_star_seed64()`](#crpx_rng_xorshift_star_seed64), [`crpx_rng_xoshiro_jump_seed256()`](#crpx_rng_xoshiro_jump_seed256), [`crpx_xoroshiro_pp_seed128()`](#crpx_xoroshiro_pp_seed128), [`crpx_xoroshiro_pp_seed256()`](#crpx_xoroshiro_pp_seed256), [`crpx_xoroshiro_pv6_seed128()`](#crpx_xoroshiro_pv6_seed128), [`crpx_xoroshiro_pv8_seed128()`](#crpx_xoroshiro_pv8_seed128), [`crpx_xoroshiro_star_seed256()`](#crpx_xoroshiro_star_seed256).
### crpx_rng_jenkins13_seed128
```c
uint32_t crpx_rng_jenkins13_seed128 (void *vstate);
```
### crpx_rng_jenkins13_seed256
```c
uint64_t crpx_rng_jenkins13_seed256 (void *vstate);
```
### crpx_rng_jenkins19_seed256
```c
uint64_t crpx_rng_jenkins19_seed256 (void *vstate);
```
### crpx_rng_jenkins8_seed128
```c
uint32_t crpx_rng_jenkins8_seed128 (void *vstate);
```
### crpx_rng_lehmer_seed128
```c
uint64_t crpx_rng_lehmer_seed128 (void *vstate);
```
### crpx_rng_mt19937_seed2504
```c
uint64_t crpx_rng_mt19937_seed2504 (void *state);
```
### crpx_rng_mt19937_set_seed2504
```c
void crpx_rng_mt19937_set_seed2504 (void *state, uint64_t seed);
```
### crpx_rng_pcg_seed256
```c
uint64_t crpx_rng_pcg_seed256 (void *vstate);
```
### crpx_rng_pcg_set_seed256
seed generation

```c
void crpx_rng_pcg_set_seed256 (void *vstate, uint64_t seed);
```
### crpx_rng_romu_seed128
```c
uint64_t crpx_rng_romu_seed128 (void *vstate);
```
### crpx_rng_romu_seed192
```c
uint64_t crpx_rng_romu_seed192 (void *vstate);
```
### crpx_rng_romu_seed256
```c
uint64_t crpx_rng_romu_seed256 (void *vstate);
```
### crpx_rng_splitmix_seed64
```c
uint64_t crpx_rng_splitmix_seed64 (void *vstate);
```
### crpx_rng_wyhash_state64
random numbers (depend on a state which is updated as new numbers are generated)

```c
uint64_t crpx_rng_wyhash_state64 (void *vstate);
```
### crpx_rng_wyrand_seed64
```c
uint64_t crpx_rng_wyrand_seed64 (void *vstate);
```
### crpx_rng_xorshift_p_seed128
```c
uint64_t crpx_rng_xorshift_p_seed128 (void *vstate);
```
### crpx_rng_xorshift_star_seed64
```c
uint64_t crpx_rng_xorshift_star_seed64 (void *vstate);
```
### crpx_rng_xoshiro_jump_seed256
Jump the four-word xoshiro state ahead by 2^128 draws.

```c
void crpx_rng_xoshiro_jump_seed256 (void *vstate);
```
### crpx_xoroshiro_pp_seed128
```c
uint64_t crpx_xoroshiro_pp_seed128 (void *vstate);
```
### crpx_xoroshiro_pp_seed256
```c
uint64_t crpx_xoroshiro_pp_seed256 (void *vstate);
```
### crpx_xoroshiro_pv6_seed128
```c
uint64_t crpx_xoroshiro_pv6_seed128 (void *vstate);
```
### crpx_xoroshiro_pv8_seed128
```c
uint64_t crpx_xoroshiro_pv8_seed128 (void *vstate);
```
### crpx_xoroshiro_star_seed256
```c
uint64_t crpx_xoroshiro_star_seed256 (void *vstate);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef _global_random_number_generators_h_
#define _global_random_number_generators_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include <stdint.h>

/* random numbers (depend on a state which is updated as new numbers are generated) */
uint64_t crpx_rng_wyhash_state64 (void *vstate);
uint64_t crpx_rng_splitmix_seed64 (void *vstate);
uint64_t crpx_rng_lehmer_seed128 (void *vstate);
uint64_t crpx_rng_wyrand_seed64 (void *vstate);
uint64_t crpx_rng_jenkins13_seed256 (void *vstate); // 13 bits of avalanche
uint64_t crpx_rng_jenkins19_seed256 (void *vstate); // 18.4 bits of avalanche (preferred to 13 bits)

uint64_t crpx_rng_romu_seed256 (void *vstate); // romu_quad: 4 x uint64_t
uint64_t crpx_rng_romu_seed192 (void *vstate); // romu_trio: 3 x uint64_t
uint64_t crpx_rng_romu_seed128 (void *vstate); // romu_duo: 2 x uint64_t

uint64_t crpx_xoroshiro_pv6_seed128 (void *vstate);  // 128+ V 2016
uint64_t crpx_xoroshiro_pv8_seed128 (void *vstate);  // 128+ V 2018
uint64_t crpx_xoroshiro_pp_seed128 (void *vstate);   // 128++
uint64_t crpx_xoroshiro_pp_seed256 (void *vstate);   // xoshiro256++ (historical function name)
uint64_t crpx_xoroshiro_star_seed256 (void *vstate); // xoshiro256** (historical function name)

uint64_t crpx_rng_xorshift_star_seed64 (void *vstate);
uint64_t crpx_rng_xorshift_p_seed128 (void *vstate);
uint64_t crpx_rng_pcg_seed256 (void *vstate);
uint64_t crpx_rng_mt19937_seed2504 (void *state); // needs 312 uint64_t for random state and last one is a counter

/* Jump the four-word xoshiro state ahead by 2^128 draws. */
void crpx_rng_xoshiro_jump_seed256 (void *vstate);

/* 32 bits */
uint32_t crps_rng_widynski_seed192 (void *vstate);
uint32_t crpx_rng_jenkins8_seed128 (void *vstate);  // 8 bits of avalanche (careful with similarly named 64 bits)
uint32_t crpx_rng_jenkins13_seed128 (void *vstate); // 13 bits of avalanche (careful with similarly named 64 bits)

/* seed generation */
void crpx_rng_pcg_set_seed256 (void *vstate, uint64_t seed);
void crpx_rng_mt19937_set_seed2504 (void *state, uint64_t seed);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
