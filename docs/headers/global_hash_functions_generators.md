# `<curupixa/global/hash_functions_generators.h>`
Provide individual hash transformations for use by higher-level hashing functions.

Include `<curupixa/global/hash_functions_generators.h>` and link `curupixa::runtime`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions_generators.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [runtime and hashing](../runtime-and-hashing.md), [random hashing](../random-hashing.md).
## Included public interfaces
This header uses standard C types or declares its own public types. System-library includes are omitted from the repository graph.
## Public functions
[`crpx_fasthash64_seed64()`](#crpx_fasthash64_seed64), [`crpx_fnv_hash32()`](#crpx_fnv_hash32), [`crpx_fnv_hash64()`](#crpx_fnv_hash64), [`crpx_hash_64_to_32()`](#crpx_hash_64_to_32), [`crpx_hash_fletcher32()`](#crpx_hash_fletcher32), [`crpx_hash_jenkins()`](#crpx_hash_jenkins), [`crpx_hash_jenkins_mailund_seed32()`](#crpx_hash_jenkins_mailund_seed32), [`crpx_hash_mailund_seed32()`](#crpx_hash_mailund_seed32), [`crpx_hash_pearson_seed2048()`](#crpx_hash_pearson_seed2048), [`crpx_hash_pseudocrc32_seed8192()`](#crpx_hash_pseudocrc32_seed8192), [`crpx_hashint_2xor_16bits()`](#crpx_hashint_2xor_16bits), [`crpx_hashint_3xor_16bits()`](#crpx_hashint_3xor_16bits), [`crpx_hashint_avalanche()`](#crpx_hashint_avalanche), [`crpx_hashint_degski()`](#crpx_hashint_degski), [`crpx_hashint_degski64()`](#crpx_hashint_degski64), [`crpx_hashint_degski64_inverse()`](#crpx_hashint_degski64_inverse), [`crpx_hashint_degski_inverse()`](#crpx_hashint_degski_inverse), [`crpx_hashint_fastmix64()`](#crpx_hashint_fastmix64), [`crpx_hashint_jenkins()`](#crpx_hashint_jenkins), [`crpx_hashint_jenkins_v2()`](#crpx_hashint_jenkins_v2), [`crpx_hashint_murmurmix()`](#crpx_hashint_murmurmix), [`crpx_hashint_murmurmix64()`](#crpx_hashint_murmurmix64), [`crpx_hashint_noxor_16bits()`](#crpx_hashint_noxor_16bits), [`crpx_hashint_pelican64()`](#crpx_hashint_pelican64), [`crpx_hashint_splitmix64()`](#crpx_hashint_splitmix64), [`crpx_hashint_splitmix64_inverse()`](#crpx_hashint_splitmix64_inverse), [`crpx_hashint_staffordmix64()`](#crpx_hashint_staffordmix64), [`crpx_hashint_wellons()`](#crpx_hashint_wellons), [`crpx_hashint_wellons3ple()`](#crpx_hashint_wellons3ple), [`crpx_hashint_wellons3ple_inverse()`](#crpx_hashint_wellons3ple_inverse), [`crpx_hashint_wellons_inverse()`](#crpx_hashint_wellons_inverse), [`crpx_hsieh_hash32_seed32()`](#crpx_hsieh_hash32_seed32), [`crpx_metrohash128_v1_seed64()`](#crpx_metrohash128_v1_seed64), [`crpx_metrohash128_v2_seed64()`](#crpx_metrohash128_v2_seed64), [`crpx_metrohash64_v1_seed64()`](#crpx_metrohash64_v1_seed64), [`crpx_metrohash64_v2_seed64()`](#crpx_metrohash64_v2_seed64), [`crpx_mumhash64_mixer()`](#crpx_mumhash64_mixer), [`crpx_murmurhash3_128bits()`](#crpx_murmurhash3_128bits), [`crpx_murmurhash3_32bits()`](#crpx_murmurhash3_32bits), [`crpx_siphash128_seed128()`](#crpx_siphash128_seed128), [`crpx_siphash64_seed128()`](#crpx_siphash64_seed128), [`crpx_wyhash64_mixer()`](#crpx_wyhash64_mixer).
### crpx_fasthash64_seed64
< \brief good dieharder propeties

```c
uint64_t crpx_fasthash64_seed64 (const void *vkey, size_t len, void *vseed);
```
### crpx_fnv_hash32
< \brief good dieharder propeties

```c
uint32_t crpx_fnv_hash32 (const void *vkey, size_t len);
```
### crpx_fnv_hash64
< \brief _not_for RNG

```c
uint64_t crpx_fnv_hash64 (const void *vkey, size_t len);
```
### crpx_hash_64_to_32
```c
extern uint32_t crpx_hash_64_to_32 (uint64_t key);
```
### crpx_hash_fletcher32
```c
uint32_t crpx_hash_fletcher32 (const void *vkey, size_t len);
```
### crpx_hash_jenkins
```c
uint32_t crpx_hash_jenkins (const void *vkey, size_t len);
```
### crpx_hash_jenkins_mailund_seed32
< \brief good dieharder propeties

```c
uint32_t crpx_hash_jenkins_mailund_seed32 (const void *vkey, size_t len, void *vseed);
```
### crpx_hash_mailund_seed32
< \brief _not_for RNG

```c
uint32_t crpx_hash_mailund_seed32 (const void *vkey, size_t len, void *vseed);
```
### crpx_hash_pearson_seed2048
```c
uint64_t crpx_hash_pearson_seed2048 (const void *vkey, size_t len, const void *vseed);
```
### crpx_hash_pseudocrc32_seed8192
```c
uint32_t crpx_hash_pseudocrc32_seed8192 (const void *vkey, size_t len, const void *vseed,
                                         uint32_t crc);
```
### crpx_hashint_2xor_16bits
```c
extern uint16_t crpx_hashint_2xor_16bits (uint16_t x);
```
### crpx_hashint_3xor_16bits
```c
extern uint16_t crpx_hashint_3xor_16bits (uint16_t x);
```
### crpx_hashint_avalanche
```c
extern uint32_t crpx_hashint_avalanche (uint32_t a);
```
### crpx_hashint_degski
```c
extern uint32_t crpx_hashint_degski (uint32_t x);
```
### crpx_hashint_degski64
```c
extern uint64_t crpx_hashint_degski64 (uint64_t x);
```
### crpx_hashint_degski64_inverse
```c
extern uint64_t crpx_hashint_degski64_inverse (uint64_t x);
```
### crpx_hashint_degski_inverse
```c
extern uint32_t crpx_hashint_degski_inverse (uint32_t x);
```
### crpx_hashint_fastmix64
```c
extern uint64_t crpx_hashint_fastmix64 (uint64_t x);
```
### crpx_hashint_jenkins
< \brief good dieharder/practrand propeties

```c
extern uint32_t crpx_hashint_jenkins (uint32_t a);
```
### crpx_hashint_jenkins_v2
```c
extern uint32_t crpx_hashint_jenkins_v2 (uint32_t a);
```
### crpx_hashint_murmurmix
```c
extern uint32_t crpx_hashint_murmurmix (uint32_t x);
```
### crpx_hashint_murmurmix64
< \brief compression, _not_ for RNG

```c
extern uint64_t crpx_hashint_murmurmix64 (uint64_t k);
```
### crpx_hashint_noxor_16bits
```c
extern uint16_t crpx_hashint_noxor_16bits (uint16_t x);
```
### crpx_hashint_pelican64
```c
extern uint64_t crpx_hashint_pelican64 (uint64_t z);
```
### crpx_hashint_splitmix64
```c
crpx_hashint_splitmix64 (uint64_t x);
```
### crpx_hashint_splitmix64_inverse
```c
extern uint64_t crpx_hashint_splitmix64_inverse (uint64_t x);
```
### crpx_hashint_staffordmix64
```c
crpx_hashint_staffordmix64 (uint64_t z);
```
### crpx_hashint_wellons
```c
extern uint32_t crpx_hashint_wellons (uint32_t x);
```
### crpx_hashint_wellons3ple
```c
extern uint32_t crpx_hashint_wellons3ple (uint32_t x);
```
### crpx_hashint_wellons3ple_inverse
< \brief OK dieharder/practrand propeties (not great)

```c
extern uint32_t crpx_hashint_wellons3ple_inverse (uint32_t x);
```
### crpx_hashint_wellons_inverse
< \brief OK dieharder/practrand propeties (not great)

```c
extern uint32_t crpx_hashint_wellons_inverse (uint32_t x);
```
### crpx_hsieh_hash32_seed32
< \brief _not_for RNG

```c
uint32_t crpx_hsieh_hash32_seed32 (const void *vkey, size_t len,
                                   void *vseed);
```
### crpx_metrohash128_v1_seed64
```c
uint64_t crpx_metrohash128_v1_seed64 (const void *vkey, size_t vlen, const void *seed, void *out);
```
### crpx_metrohash128_v2_seed64
```c
uint64_t crpx_metrohash128_v2_seed64 (const void *vkey, size_t vlen, const void *seed, void *out);
```
### crpx_metrohash64_v1_seed64
MetroHash seeds point to a native uint64_t value; 128-bit output holds two native words.

```c
uint64_t crpx_metrohash64_v1_seed64 (const void *vkey, size_t vlen, const void *seed);
```
### crpx_metrohash64_v2_seed64
```c
uint64_t crpx_metrohash64_v2_seed64 (const void *vkey, size_t vlen, const void *seed);
```
### crpx_mumhash64_mixer
Hash keys are byte strings; NULL is accepted only for zero length. Seeds are native integer values at the supplied addresses (unaligned addresses are accepted). Key words use little-endian order; 128-bit output is two native uint64_t words and may be NULL. These functions allocate no memory.

```c
extern uint64_t crpx_mumhash64_mixer (uint64_t a, uint64_t b);
```
### crpx_murmurhash3_128bits
```c
uint64_t crpx_murmurhash3_128bits (const void *key, const size_t len, const uint32_t seed,
                                   void *out);
```
### crpx_murmurhash3_32bits
```c
uint32_t crpx_murmurhash3_32bits (const void *data, const size_t nbytes, const uint32_t seed);
```
### crpx_siphash128_seed128
```c
crpx_siphash128_seed128 (const void *in, const size_t inlen, const void *seed,
                         void *out);
```
### crpx_siphash64_seed128
```c
uint64_t crpx_siphash64_seed128 (const void *in, const size_t inlen, const void *seed);
```
### crpx_wyhash64_mixer
```c
extern uint64_t crpx_wyhash64_mixer (uint64_t a, uint64_t b);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef _global_hash_functions_generators_h_
#define _global_hash_functions_generators_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include <stddef.h>
#include <stdint.h>

/* Hash keys are byte strings; NULL is accepted only for zero length. Seeds are native integer values at the supplied addresses (unaligned
   addresses are accepted). Key words use little-endian order; 128-bit output is two native uint64_t words and may be NULL. These functions
   allocate no memory. */
extern uint64_t crpx_mumhash64_mixer (uint64_t a, uint64_t b);
extern uint64_t crpx_wyhash64_mixer (uint64_t a, uint64_t b);
extern uint32_t crpx_hash_64_to_32 (uint64_t key);

extern uint64_t
crpx_hashint_staffordmix64 (uint64_t z); // same as hashint_splitmix64 but adds prime number as initial state
extern uint64_t
crpx_hashint_splitmix64 (uint64_t x); // same as rng_splitmix with state=0 and hashint_staffordmix without state
extern uint64_t crpx_hashint_splitmix64_inverse (uint64_t x);
extern uint64_t crpx_hashint_degski64 (uint64_t x);
extern uint64_t crpx_hashint_degski64_inverse (uint64_t x);
extern uint64_t crpx_hashint_fastmix64 (uint64_t x); /*!< \brief compression, _not_ for RNG */
extern uint64_t crpx_hashint_murmurmix64 (uint64_t k);
extern uint64_t crpx_hashint_pelican64 (uint64_t z); /*!< \brief good dieharder/practrand propeties */

extern uint32_t crpx_hashint_jenkins (uint32_t a);
extern uint32_t crpx_hashint_jenkins_v2 (uint32_t a);
extern uint32_t crpx_hashint_avalanche (uint32_t a);
extern uint32_t crpx_hashint_murmurmix (uint32_t x);
extern uint32_t crpx_hashint_wellons3ple (uint32_t x); /*!< \brief OK dieharder/practrand propeties (not great) */
extern uint32_t crpx_hashint_wellons3ple_inverse (uint32_t x); // inverse of crpx_hashint_wellons3ple()
extern uint32_t crpx_hashint_wellons (uint32_t x); /*!< \brief OK dieharder/practrand propeties (not great) */
extern uint32_t crpx_hashint_wellons_inverse (uint32_t x);
extern uint32_t crpx_hashint_degski (uint32_t x);
extern uint32_t crpx_hashint_degski_inverse (uint32_t x);

extern uint16_t crpx_hashint_2xor_16bits (uint16_t x);  // 2-round xorshift-multiply; bias = 0.00859
extern uint16_t crpx_hashint_3xor_16bits (uint16_t x);  // 3-round xorshift-multiply; bias = 0.00459
extern uint16_t crpx_hashint_noxor_16bits (uint16_t x); // No multiplication; bias = 0.02384

uint64_t crpx_hash_pearson_seed2048 (const void *vkey, size_t len, const void *vseed); // seed must have >= 256 bytes
uint32_t crpx_hash_pseudocrc32_seed8192 (const void *vkey, size_t len, const void *vseed,
                                         uint32_t crc);       // seed >= 1024 bytes (256 x 32bits)
uint32_t crpx_hash_fletcher32 (const void *vkey, size_t len); // byte length; zero-pad an odd final byte
uint32_t crpx_hash_jenkins (const void *vkey, size_t len);    /*!< \brief good dieharder propeties */

uint32_t crpx_hash_jenkins_mailund_seed32 (const void *vkey, size_t len, void *vseed); /*!< \brief _not_for RNG */
uint32_t crpx_hash_mailund_seed32 (const void *vkey, size_t len, void *vseed); /*!< \brief good dieharder propeties */

uint64_t crpx_fasthash64_seed64 (const void *vkey, size_t len, void *vseed); /*!< \brief good dieharder propeties */
uint32_t crpx_fnv_hash32 (const void *vkey, size_t len);                     /*!< \brief _not_for RNG */
uint64_t crpx_fnv_hash64 (const void *vkey, size_t len);                     /*!< \brief _not_for RNG */
uint32_t crpx_hsieh_hash32_seed32 (const void *vkey, size_t len,
                                   void *vseed); /*!< \brief _not_for RNG (not terrible) */

/* MetroHash seeds point to a native uint64_t value; 128-bit output holds two native words. */
uint64_t crpx_metrohash64_v1_seed64 (const void *vkey, size_t vlen, const void *seed);
uint64_t crpx_metrohash64_v2_seed64 (const void *vkey, size_t vlen, const void *seed);
uint64_t crpx_metrohash128_v1_seed64 (const void *vkey, size_t vlen, const void *seed, void *out);
uint64_t crpx_metrohash128_v2_seed64 (const void *vkey, size_t vlen, const void *seed, void *out);
uint64_t crpx_murmurhash3_128bits (const void *key, const size_t len, const uint32_t seed,
                                   void *out); // out[] is 128 bits
uint32_t crpx_murmurhash3_32bits (const void *data, const size_t nbytes, const uint32_t seed);
uint64_t
crpx_siphash128_seed128 (const void *in, const size_t inlen, const void *seed,
                         void *out); // return 64 bits is a mixer of the 128bits, for true 64 bits use siphash64
uint64_t crpx_siphash64_seed128 (const void *in, const size_t inlen, const void *seed);

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
