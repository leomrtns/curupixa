# Random generators, iterators and bits

[Runtime](runtime.md) · Include `<curupixa/global/global_variable.h>` and link `curupixa::runtime`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Random generators](#generators-and-hashes) | [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h), [global/random_number_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number_generators.h) | `crpx_set_random_generator_checked()`, `crpx_random_range_checked()` |
| [Enumerate subsets](#permutations-and-combinations) | [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()`, `crpx_index_combination_new()` |
| [Randomised sequences](#randomised-sequences) | [quasi_random.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_random.h) | `crpx_quasi_random_new()`, `crpx_quasi_random_randomise()` |
| [Entropy, seeds and timers](#seed-and-time-utilities) | [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` |
| [Bit operations and combinations](#bit-operations) | [global/maths_and_bits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/maths_and_bits.h) | `crpx_reverse_bits32()`, `crpx_choose_n_k()` |

## Generators and hashes

Set the context generator with `crpx_set_random_generator_checked(context, id, seed)`. For example, ID 17 selects xoshiro256++ and ID 20 selects MT19937. Use `crpx_random_range_checked()` for an integer below a positive bound and `crpx_random_double()` for a uniform draw in $[0,1)$. The `_positive` and `_include_one` variants control the endpoints. `crpx_random_normal()` uses 53-bit coordinates and `crpx_random_normal_polar32()` uses 32-bit coordinates. Both can return a second draw.

The context manages state for each selector. For direct use, the last column identifies the corresponding state update. Each function mutates the caller's state and returns one 64-bit draw.

| ID | Generator | State function |
| --- | --- | --- |
| 0 | Wyhash | `crpx_rng_wyhash_state64()` |
| 1 | Lehmer | `crpx_rng_lehmer_seed128()` |
| 3 | SplitMix64 | `crpx_rng_splitmix_seed64()` |
| 4, 8, 11 | Romu Duo, Trio, Quad | `crpx_rng_romu_seed128()`, `crpx_rng_romu_seed192()`, `crpx_rng_romu_seed256()` |
| 5, 6 | Jenkins 13, 19 | `crpx_rng_jenkins13_seed256()`, `crpx_rng_jenkins19_seed256()` |
| 7, 12 | xorshift*, xorshift+ | `crpx_rng_xorshift_star_seed64()`, `crpx_rng_xorshift_p_seed128()` |
| 9, 10 | xoroshiro128+ (2016, 2018) | `crpx_xoroshiro_pv6_seed128()`, `crpx_xoroshiro_pv8_seed128()` |
| 14 | xoroshiro128++ | `crpx_xoroshiro_pp_seed128()` |
| 15, 17 | `xoshiro256**`, xoshiro256++ | `crpx_xoroshiro_star_seed256()`, `crpx_xoroshiro_pp_seed256()` |
| 16 | WyRand | `crpx_rng_wyrand_seed64()` |
| 18 | PCG | `crpx_rng_pcg_seed256()` |
| 20 | MT19937-64 | `crpx_rng_mt19937_seed2504()` |
| 21 | `xoroshiro128**` | `crpx_rng_xoroshiro128_starstar()` |

Direct PCG and MT19937-64 calls use `crpx_rng_pcg_set_seed256()` with four `uint64_t` words and `crpx_rng_mt19937_set_seed2504()` with 313 words including the counter. The suffix `2504` counts bytes here. For 32-bit outputs the header also exposes `crpx_rng_jenkins8_seed128()` and `crpx_rng_jenkins13_seed128()` with four `uint32_t` words, and `crps_rng_widynski_seed192()` with three `uint64_t` words.

The compact `xoroshiro128**` variant uses two `uint64_t` words. For 32-bit output, `crpx_rng_xoroshiro64_starstar()` uses two `uint32_t` words. Both follow Blackman and Vigna's recurrences used in [biomcmc-lib](https://github.com/leomrtns/biomcmc-lib/blob/d3cfbfe/lib/random_number_gen.c). Each step mixes the two words by rotation, shifts and XOR, then stores the updated pair. Two odd multiplications around a rotation scramble the original first word for output. Each draw takes constant work without allocation. Their periods of $2^{128}-1$ and $2^{64}-1$ respectively favour the larger state for long runs. The raw functions accept the same state words as biomcmc-lib. Context seeding includes Curupixá's own initialisation and warm-up.

```c
#include <curupixa/global/random_number_generators.h>

uint32_t first_word (void)
{
  /* Keep both words for subsequent draws. At least one must be nonzero. */
  uint32_t state[] = {1, 2};
  return crpx_rng_xoroshiro64_starstar (state);  /* 0xe2ac153f */
}
```

### Random streams

The default context generator and `crpx_rng_stream` use Blackman and Vigna's xoshiro256++ 1.0. SplitMix64 expands the seed into four 64-bit words. Worker streams occupy 32 bytes, require no allocation or lock, and reproduce the same sequence for the same seed, stream identifier and calls. Seed zero is a reproducible worker-stream seed; the context constructor retains its convention that zero requests operating-system entropy. Context draws are locked when several threads share a context; the assignment of those draws to threads depends on scheduling.

The introduction of xoshiro256++ in earlier releases changed the sequence and enlarged the stream structure. Rebuild applications using that earlier layout. The current buffer and jump extensions preserve the four-word layout and existing stream sequence. Context selectors span IDs 0..21 except 2, 13 and 19. IDs 2 and 13 were retired during the MIT transition (see [integer mixers](#integer-mixers-and-small-state-generators)); ID 19, the GPL-derived Xorgens implementation, is retired and returns `CRPX_ERROR_INVALID_ARGUMENT` from the checked selector. The default is now ID 17. The low-level Abyssinian generator and its seeding helper have also been removed because their permissive provenance was unresolved. No retired name or identifier silently selects another algorithm.

Different stream identifiers give different starting states for a fixed seed, without guaranteeing disjoint sequences. For disjoint blocks, initialise one stream, copy it for a worker, then jump the original before making each further copy:

```c
#include <curupixa/core.h>

void allocate_streams (crpx_rng_stream *workers, size_t worker_count, uint64_t seed)
{
  crpx_rng_stream next;
  crpx_rng_stream_init (&next, seed, 0);
  for (size_t i = 0; i < worker_count; ++i) {
    workers[i] = next;  /* Copy the start of this block before advancing. */
    crpx_rng_stream_jump (&next);
  }
}
```

Each ordinary jump advances by $2^{128}$ draws. For two levels of subdivision, use `crpx_rng_stream_long_jump()` between groups ($2^{192}$ draws) and `crpx_rng_stream_jump()` within each group. A group holds up to $2^{64}$ ordinary blocks. Both operations apply a fixed polynomial in the state transition, requiring 256 transitions and four accumulator words per jump. Each worker must consume fewer than $2^{128}$ raw draws per ordinary block; distribution samplers can consume several draws per result. Jumping does not allocate or draw entropy. The historical `crpx_xoroshiro_pp_seed256` and `crpx_xoroshiro_star_seed256` names refer to `xoshiro256++` and `xoshiro256**` respectively; their names predate this distinction in Curupixa.

Bounded integers use multiply-high reduction with rejection, following [Lemire (2019)](https://doi.org/10.1145/3230636). Both APIs use the same rule. For a raw word $x$ and bound $b$, reject when the low half of $xb$ is smaller than $2^{64} \bmod b$, otherwise return the high half. This removes the excess occurrences in an incomplete interval. Since the threshold is below $b$, a scalar draw can usually skip the division. A buffer computes the threshold once. The 32-bit context draw takes the high 32 bits directly. These are generators for simulation and numerical algorithms; use an operating-system cryptographic generator for secrets.

For scheduling-independent simulation use a stable global replicate ID as illustrated in [Core streams and buffers](probability.md#random-streams-and-reproducibility). For a fixed decomposition into MPI ranks and workers with 32-bit IDs, `((uint64_t)rank << 32) | (uint32_t)worker` is a stable stream identifier. Use `crpx_rng_stream_init()` with that identifier when reproducible starting states suffice.

### Seed and time utilities

`crpx_generate_bytesized_random_seeds_from_cpu()` returns the byte count. Check for a short read. For elapsed times, initialise a two-word timestamp with `crpx_get_time_128bits_checked()` and pass it to `crpx_update_elapsed_time_128bits_checked()`. Keep one mutable timestamp per worker.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h) | `crpx_random_64bits_checked()`, `crpx_random_range_checked()`, `crpx_set_random_generator_checked()` | Shared-context RNG calls serialise state; independent random_stream.h workers give scheduling-independent sequences. Checked forms return statuses; legacy scalar/void wrappers retain their documented fallback values and context logging. No claim of mathematically disjoint streams follows from different seeds. |
| [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` | Deterministic byte-seed expansion is separate from OS entropy. Short entropy reads report IO. Checked time/elapsed queries preserve outputs on error; mutable timestamp arrays belong to the worker. |

### Bit operations

`crpx_prev_power_of_two()` and `crpx_next_power_of_two()` work on 32-bit words. `crpx_reverse_bits32()` reverses the bits. `crpx_interleave_64bits()` interleaves the two halves of a word and `crpx_deinterleave_64bits()` reverses the operation. `crpx_choose_n_k()` returns zero for invalid inputs or results above `INT_MAX`. `crpx_ordered_combination_n_k()` writes one-based elements. For iteration use [index_arrangement.h](#permutations-and-combinations).

For hashing and integer transformations see [Core byte hashes](containers.md#byte-hashes-and-integer-mixers).

### Original sources and licence notices

The MIT distribution includes the following third-party notices in `LICENSES/`. The installer copies these notices with the library.

| Source | Verified version and terms |
| --- | --- |
| [Blackman and Vigna](https://prng.di.unimi.it/) | Authors' xoshiro/xoroshiro and SplitMix sources, retrieved 22 November 2026. Public-domain grants, including the fallback permission notice, are retained in `Blackman-Vigna.txt`. xoshiro256++ source SHA-256: `c60fa97279fea9da87b0ffa047eccb6f85d66102ce559aaed8bb5a7217809919`; SplitMix64: `920282fcf60da413d5d823b4049b4962db16816de59d5cc63507d816f2938742`. |
| [TestingRNG](https://github.com/lemire/testingRNG) | `fad0d619806292ad4afaf9ea9b460a168a0ca099`, Apache-2.0, with original generator notices retained. Sources for the existing Lehmer, Wyhash/Wyrand, PCG and Widynski alternatives were checked here. |
| [PCG](https://github.com/imneme/pcg-c) | `83252d9c23df9c82ecb42210afed61a7b42402d7`, MIT option. Curupixa retains its historical SplitMix seeding. |
| [Romu](https://www.romu-random.org/) | Mark Overton's published RomuQuad/Trio/Duo recurrences (2020); the author's [licence statement](https://www.romu-random.org/blog.html) places the code in the public domain. Curupixa uses explicit state arrays. |
| [MT19937-64](https://www.math.sci.hiroshima-u.ac.jp/m-mat/MT/emt64.html) | Nishimura and Matsumoto's 2004 source, BSD-3-Clause. Source SHA-256: `7a42a33ed3327c5dc2785afa5d3508ebb67343ba2c360767a8f5799e6c3d0cfe`. Curupixa retains its historical SplitMix seeding. |
| [MetroHash](https://github.com/jandrewrogers/MetroHash) | `690a521d9beb2e1050cc8f273fdabc13b31bf8f6`, Apache-2.0. Original four v1/v2 functions adapted to C17; Curupixa's full-width 64-bit seeds are retained, extending the original 32-bit seed parameter. |
| [FastHash](https://github.com/ztanml/fast-hash) | `ae4eca6490866a8a14225c843ea239e912737821`, Zilong Tan's MIT source. Reads were adapted for alignment and byte order. |
| [SuperFastHash in Chromium](https://chromium.googlesource.com/chromium/src/+/main/base/third_party/superfasthash/superfasthash.c) | Paul Hsieh's BSD-3-Clause source, SHA-256 `a7b8bf1fddf565815dfc6804cbb4d874005c9bbd231e388e6f6ca29c49da9305`. Curupixa retains explicit seeds and unsigned-byte tails. |
| [Jenkins](https://burtleburtle.net/bob/hash/doobs.html), [FNV](http://www.isthe.com/chongo/tech/comp/fnv/) | Jenkins lookup2 and one-at-a-time: public domain. FNV reference: CC0; Curupixa's functions implement FNV-1. Jenkins' small-state RNGs are also [public domain](https://burtleburtle.net/bob/rand/smallprng.html). |
| [SMHasher](https://github.com/aappleby/smhasher), [SipHash](https://github.com/veorq/SipHash) | SMHasher `07bb4de10a63e8cc2e1724865454eba635742383`, Austin Appleby's public-domain MurmurHash3. SipHash `32d067603b93b47828700880649198e0bfbbcffa`, CC0. Their existing adaptations were checked and alignment assumptions removed. |
| [Hash-prospector](https://github.com/skeeto/hash-prospector), [Sarong](https://github.com/tommyettinger/sarong) | Hash-prospector `ddb158c3ca12e00baf0fb25b719bf29f236a3c1d`, Unlicense, for the Wellons/Degski permutations and inverses. Sarong `13d64f73d8fd5a6638e7ce4bb31c39e60e837898`, Apache-2.0, for Pelican. Curupixa's existing offsets are retained. |

The [historical provenance audit](history.md#mit-relicensing-feasibility-audit) records the earlier portable-lib, Mailund, Xorgens and mixer permission questions.

### Validation

The dependency-free `test_rng_hash` suite uses upstream hash and jump fixtures, exact-size allocations over input lengths 0..257 and alignment offsets 0..7, checksum identities and bounded-draw checks. Runtime tests exercise every retained context selector and concurrent drawing. Static, shared and sanitizer builds exercise the same tests.

A separate local comparison compiled the original sources and checked 31,440 hash results across lengths, seeds and alignments, plus 30,000 xoshiro, jumped-xoshiro and Mersenne Twister outputs.

Repeated local shared-library runs of ten million draws per case put worker-stream draws around 2.5–3.0 ns and direct xoshiro kernel calls around 2.2–2.6 ns, compared with 2.5–4.2 ns for direct SplitMix calls. Context timings varied substantially (roughly 9–27 ns), and neither the former default nor its replacement was consistently faster.

### Measuring streams

The [saved timings](https://github.com/leomrtns/curupixa/blob/main/benchmarks/random-stream.tsv) compare revision `cda8ab8` with the stream extensions. On an AMD EPYC 9V74 with GCC 14.2 and a static Release build, bounded draws below 1009 took 5.69 ns each previously, 2.90 ns with the scalar update and 1.99 ns in buffers of 1024. Each time is the median CPU time over seven runs of 4,194,304 draws on one pinned logical CPU. The driver excludes setup, samples the last output per block for its checksum and allocates no heap in the draw loops. The 32-bit generator emits half as many bits per call as the 64-bit generators. CPU frequency and contention affect comparisons.

Compile the [optional driver](https://github.com/leomrtns/curupixa/blob/main/tests/dieharder_rng.c) against a static runtime build. To repeat the baseline, use the same driver with `-DCRPX_BASELINE` against that revision's headers and libraries.

```sh
B=build/release
cc -O3 -std=c17 -Iinclude -I"$B/include/curupixa/global" tests/dieharder_rng.c \
  "$B/libcurupixa_runtime.a" "$B/libcurupixa_core.a" -lm -o "$B/rng"
"$B/rng" bench
# Optional statistical check. Use stream, 21 or xoroshiro64ss as the input.
"$B/rng" stream | dieharder -g 200 -d 2 -p 20 -S 777
```

Dieharder 3.31.1 classified all twelve checks as passed. The table gives the reported p-values for twenty samples per test on little-endian Linux. These four diagnostics check selected properties of one sequence per generator. They provide limited evidence about statistical quality and leave correlations between streams untested.

| Driver argument and initial state | Birthdays (0) | Binary rank (2) | Bitstream (4) | Count ones (8) |
| --- | ---: | ---: | ---: | ---: |
| `stream`, seed 17 and ID 42 | 0.296 | 0.697 | 0.877 | 0.327 |
| `21`, context seed 17 | 0.944 | 0.569 | 0.570 | 0.745 |
| `xoroshiro64ss`, words 1 and 2 | 0.525 | 0.535 | 0.192 | 0.137 |

## Integer mixers and small-state generators

Integer mixers permute the bits of a fixed-width word. Multiplication by an odd number and XOR with a shifted copy are individually invertible modulo $2^w$. Composing these operations can disperse changes in the input across the output. A mixer used after incrementing a counter gives a small-state pseudo-random generator; this construction does not establish cryptographic security.

For 64-bit words use `crpx_hashint_splitmix64()`, `crpx_hashint_staffordmix64()`, `crpx_hashint_degski64()` or `crpx_hashint_pelican64()`. For 32-bit words see `crpx_hashint_jenkins()`, `crpx_hashint_murmurmix()`, `crpx_hashint_wellons()` and `crpx_hashint_degski()`. The header pairs reversible variants with their `_inverse` functions. Use `crpx_mumhash64_mixer()` or `crpx_wyhash64_mixer()` to combine two words and `crpx_hash_64_to_32()` to narrow a result.

See the [historical mixer parameters](https://github.com/leomrtns/curupixa/blob/main/docs/local.extra/hash_parameters.txt) for SplitMix/Stafford Mix13 and Murmur constants. `LICENSES/` and [the source notes](#original-sources-and-licence-notices) record the grants for the included implementations.

[Retired generators and their identifiers](history.md#retired-generators-and-mixers) are recorded with the original source and licence evidence.

## Permutations and combinations

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()` / `crpx_index_permutation_free()`; `crpx_index_combination_new()` / `crpx_index_combination_free()` | Worker-owned mutable permutations and k-subsets retain their context. Reset/next/prev traverse deterministic orders; ordinary iterator exhaustion and validity predicates are not errors. Checked mutation functions validate bounds; the explicitly unchecked swap requires caller validation. |

Include `<curupixa/index_arrangement.h>` and create a [context](context.md) for these objects. `crpx_index_permutation_reset()` restores the starting permutation. Use `crpx_index_permutation_next()` to advance and `crpx_index_permutation_inverse()` to undo a reordering. For subsets use `crpx_index_combination_reset_first()` and `crpx_index_combination_next()`. Enumerating all $k$-subsets visits $\binom nk$ combinations.

## Randomised sequences

Include `<curupixa/quasi_random.h>`. Pass a context and dimension to `crpx_quasi_random_new()` and release the sequence with `crpx_quasi_random_free()`. For [deterministic sequences](containers.md#low-discrepancy-numbers) use Core.

The context-based sequence API uses `crpx_quasi_random_next_additive()` for independent random slopes, `crpx_quasi_random_next_reverse_halton()` for the reversed-digit construction, and `crpx_quasi_random_next_halton_reversed_coordinates()` for standard Halton with reversed coordinate order. `crpx_quasi_random_randomise()` draws new slopes and restarts the sequence. Use `crpx_quasi_sequence_seek()` to revisit a deterministic point. Check the returned `crpx_status` for errors and the context log for details.
