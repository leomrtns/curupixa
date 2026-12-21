# `<curupixa/random_stream.h>`
Portable caller-owned random streams, without a logging context or OS entropy.

Include `<curupixa/random_stream.h>` and link `curupixa::core`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [foundation](../foundation.md), [probability numerics](../probability-numerics.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_rng_stream_double()`](#crpx_rng_stream_double), [`crpx_rng_stream_init()`](#crpx_rng_stream_init), [`crpx_rng_stream_jump()`](#crpx_rng_stream_jump), [`crpx_rng_stream_next()`](#crpx_rng_stream_next), [`crpx_rng_stream_range()`](#crpx_rng_stream_range), [`crpx_splitmix_gamma()`](#crpx_splitmix_gamma), [`crpx_splitmix_normal()`](#crpx_splitmix_normal), [`crpx_splitmix_trunc_normal()`](#crpx_splitmix_trunc_normal), [`crpx_splitmix_uniform()`](#crpx_splitmix_uniform).
### crpx_rng_stream_double
Draw in [0,1), advancing stream. NULL returns NaN.

```c
double crpx_rng_stream_double (crpx_rng_stream *stream);
```
### crpx_rng_stream_init
Initialise stream from seed and explicit worker identifier. NULL is a no-op. Different identifiers give distinct starting states, not guaranteed disjoint blocks.

```c
void crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id);
```
### crpx_rng_stream_jump
Advance a seeded stream by 2^128 draws. NULL is a no-op. Copy then jump to allocate disjoint worker blocks, each consuming fewer than 2^128 draws.

```c
void crpx_rng_stream_jump (crpx_rng_stream *stream);
```
### crpx_rng_stream_next
Advance seeded stream and return 64 random bits; NULL returns zero.

```c
uint64_t crpx_rng_stream_next (crpx_rng_stream *stream);
```
### crpx_rng_stream_range
Draw an unbiased integer in [0,bound). Requires non-NULL stream/out and bound>0. Rejection has no deterministic iteration bound; invalid arguments return INVALID_ARGUMENT.

```c
crpx_status crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *out);
```
### crpx_splitmix_gamma
Unit-scale gamma with finite shape>0. Marsaglia-Tsang rejection is bounded at 1000000 attempts; invalid arguments or failure return NaN.

```c
double crpx_splitmix_gamma (uint64_t *state, double shape);
```
### crpx_splitmix_normal
Standard normal using Box-Muller; consumes two fresh uniforms. NULL returns NaN.

```c
double crpx_splitmix_normal (uint64_t *state);
```
### crpx_splitmix_trunc_normal
N(mean,sd^2) truncated to [0,infinity), with finite mean and sd>0. Robert exponential proposals handle positive standardised lower tails. Invalid arguments, arithmetic or 1000000 failed attempts return NaN.

```c
double crpx_splitmix_trunc_normal (uint64_t *state, double mean, double sd);
```
### crpx_splitmix_uniform
Advance one caller-owned SplitMix64 word and draw strictly inside (0,1). Set *state=seed before first use. NULL returns NaN. No cached second value.

```c
double crpx_splitmix_uniform (uint64_t *state);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_RANDOM_STREAM_H
#define CURUPIXA_RANDOM_STREAM_H
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

/*! Independently owned xoshiro256++ state. Initialise rather than editing fields. */
typedef struct {
  uint64_t state[4];
} crpx_rng_stream;
/*! Initialise stream from seed and explicit worker identifier. NULL is a no-op. Different identifiers give distinct starting states, not
   guaranteed disjoint blocks. */
void crpx_rng_stream_init (crpx_rng_stream *stream, uint64_t seed, uint64_t stream_id);
/*! Advance a seeded stream by 2^128 draws. NULL is a no-op. Copy then jump to allocate disjoint worker blocks, each consuming fewer than
   2^128 draws. */
void crpx_rng_stream_jump (crpx_rng_stream *stream);
/*! Advance seeded stream and return 64 random bits; NULL returns zero. */
uint64_t crpx_rng_stream_next (crpx_rng_stream *stream);
/*! Draw an unbiased integer in [0,bound). Requires non-NULL stream/out and bound>0. Rejection has no deterministic iteration bound; invalid
   arguments return INVALID_ARGUMENT. */
crpx_status crpx_rng_stream_range (crpx_rng_stream *stream, uint64_t bound, uint64_t *out);
/*! Draw in [0,1), advancing stream. NULL returns NaN. */
double crpx_rng_stream_double (crpx_rng_stream *stream);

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
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
