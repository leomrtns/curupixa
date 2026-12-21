# `<curupixa/global/random_number.h>`
Draw random values from a context or a separately seeded stream for each concurrent calculation.

Include `<curupixa/global/random_number.h>` and link `curupixa::runtime`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [runtime and hashing](../runtime-and-hashing.md), [random hashing](../random-hashing.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`global/context_types.h`](global_context_types.md) | Included automatically. |
| [`global/random_number_generators.h`](global_random_number_generators.md) | Included automatically. |
| [`random_stream.h`](random_stream.md) | Included automatically. |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_random_32bits()`](#crpx_random_32bits), [`crpx_random_32bits_extra()`](#crpx_random_32bits_extra), [`crpx_random_64bits()`](#crpx_random_64bits), [`crpx_random_64bits_checked()`](#crpx_random_64bits_checked), [`crpx_random_double()`](#crpx_random_double), [`crpx_random_double_include_one()`](#crpx_random_double_include_one), [`crpx_random_double_positive()`](#crpx_random_double_positive), [`crpx_random_double_positive_include_one()`](#crpx_random_double_positive_include_one), [`crpx_random_normal()`](#crpx_random_normal), [`crpx_random_normal_fast()`](#crpx_random_normal_fast), [`crpx_random_range()`](#crpx_random_range), [`crpx_random_range_checked()`](#crpx_random_range_checked), [`crpx_set_random_generator()`](#crpx_set_random_generator), [`crpx_set_random_generator_checked()`](#crpx_set_random_generator_checked).
### crpx_random_32bits
```c
extern uint32_t crpx_random_32bits (crpx_global_t cglob);
```
### crpx_random_32bits_extra
```c
extern uint32_t crpx_random_32bits_extra (crpx_global_t cglob, uint32_t *extra_result);
```
### crpx_random_64bits
```c
extern uint64_t crpx_random_64bits (crpx_global_t cglob);
```
### crpx_random_64bits_checked
Checked draws leave *result unchanged on failure. Legacy integer draws use zero as their failure sentinel; floating draws use NAN. Prefer checked draws when zero is a valid result. Failures are observable through status diagnostics and legacy wrappers log them.

```c
crpx_status crpx_random_64bits_checked (crpx_global_t context, uint64_t *result);
```
### crpx_random_double
```c
extern double crpx_random_double (crpx_global_t cglob);
```
### crpx_random_double_include_one
```c
extern double crpx_random_double_include_one (crpx_global_t cglob);
```
### crpx_random_double_positive
```c
extern double crpx_random_double_positive (crpx_global_t cglob);
```
### crpx_random_double_positive_include_one
```c
extern double crpx_random_double_positive_include_one (crpx_global_t cglob);
```
### crpx_random_normal
```c
extern double crpx_random_normal (crpx_global_t cglob,
                                  double *extra_result);
```
### crpx_random_normal_fast
```c
crpx_random_normal_fast (crpx_global_t cglob,
                         double *extra_result);
```
### crpx_random_range
```c
extern uint64_t crpx_random_range (crpx_global_t cglob, uint64_t n);
```
### crpx_random_range_checked
```c
crpx_status crpx_random_range_checked (crpx_global_t context, uint64_t bound, uint64_t *result);
```
### crpx_set_random_generator
```c
void crpx_set_random_generator (crpx_global_t cglob, uint8_t rng_id, uint64_t seed);
```
### crpx_set_random_generator_checked
Historical generator IDs 0..20 are retained except retired IDs 2 (Moremur), 13 (RRMixer) and 19 (Xorgens). The context default is ID 17, xoshiro256++. Context draws are serialised across arbitrary host threads. Their assignment to workers depends on scheduling; use worker-owned streams for reproducible parallel work. Seed zero requests entropy.

```c
crpx_status crpx_set_random_generator_checked (crpx_global_t context, uint8_t generator, uint64_t seed);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef _global_random_number_h_
#define _global_random_number_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#include "context_types.h"
#include "random_number_generators.h"
#include "../status.h"

#include "../random_stream.h"

/* Historical generator IDs 0..20 are retained except retired IDs 2 (Moremur), 13 (RRMixer) and 19 (Xorgens). The context default is ID 17,
   xoshiro256++. Context draws are serialised across arbitrary host threads. Their assignment to workers depends on scheduling; use
   worker-owned streams for reproducible parallel work. Seed zero requests entropy. */
crpx_status crpx_set_random_generator_checked (crpx_global_t context, uint8_t generator, uint64_t seed);
/* Checked draws leave *result unchanged on failure. Legacy integer draws use zero as their failure sentinel; floating draws use NAN. Prefer
   checked draws when zero is a valid result. Failures are observable through status diagnostics and legacy wrappers log them. */
crpx_status crpx_random_64bits_checked (crpx_global_t context, uint64_t *result);
crpx_status crpx_random_range_checked (crpx_global_t context, uint64_t bound, uint64_t *result);
void crpx_set_random_generator (crpx_global_t cglob, uint8_t rng_id, uint64_t seed);
extern uint64_t crpx_random_64bits (crpx_global_t cglob);
extern uint32_t crpx_random_32bits (crpx_global_t cglob);
extern uint32_t crpx_random_32bits_extra (crpx_global_t cglob, uint32_t *extra_result);
extern uint64_t crpx_random_range (crpx_global_t cglob, uint64_t n);
extern double crpx_random_double (crpx_global_t cglob);                      // [0,1)
extern double crpx_random_double_include_one (crpx_global_t cglob);          // [0,1]
extern double crpx_random_double_positive (crpx_global_t cglob);             // (0,1)
extern double crpx_random_double_positive_include_one (crpx_global_t cglob); // (0,1]
extern double crpx_random_normal (crpx_global_t cglob,
                                  double *extra_result); // generates _2_ random numbers, one is stored in extra_result
extern double
crpx_random_normal_fast (crpx_global_t cglob,
                         double *extra_result); // generates _2_ random numbers, one is stored in extra_result

#ifdef __cplusplus
}
#endif /* __cplusplus */
#endif /* if header not defined */
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
