# Random generators, iterators and bits

[Runtime](runtime.md) · Include `<curupixa/global/global_variable.h>` and link `curupixa::runtime`.

For a simulation, choose a generator and an initial seed. For exhaustive searches, [iterate over all arrangements](#permutations-and-combinations) of a set of indices. For numerical integration, [quasi-random sequences](#randomised-sequences) place points more evenly across the unit cube than typical independent draws.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Random generators](#generators-and-hashes) | [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h), [global/random_number_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number_generators.h) | `crpx_set_random_generator_checked()`, `crpx_random_range_checked()` |
| [Enumerate subsets](#permutations-and-combinations) | [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()`, `crpx_index_combination_new()` |
| [Randomised sequences](#randomised-sequences) | [quasi_random.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_random.h) | `crpx_quasi_random_new()`, `crpx_quasi_random_randomise()` |
| [Entropy, seeds and timers](#seed-and-time-utilities) | [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` |
| [Bit operations and combinations](#bit-operations) | [global/maths_and_bits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/maths_and_bits.h) | `crpx_reverse_bits32()`, `crpx_choose_n_k()` |

## Generators and hashes

Create a [context](context.md#the-context) with `crpx_global_new()`. The default generator is xoshiro256++. Change it with `crpx_set_random_generator_checked(context, id, seed)`. For example, ID 17 selects xoshiro256++ and ID 20 selects MT19937-64. Use `crpx_random_64bits_checked()` for a full 64-bit word, `crpx_random_range_checked()` for an integer below a positive bound and `crpx_random_double()` for a uniform draw in $[0,1)$. Choose `crpx_random_double_include_one()` for $[0,1]$, `crpx_random_double_positive()` for $(0,1)$ or `crpx_random_double_positive_include_one()` for $(0,1]$. `crpx_random_normal_polar53()` uses 53-bit coordinates and `crpx_random_normal_polar32()` uses 32-bit coordinates. Both can return a second draw.

For 32-bit draws, `crpx_random_32bits()` returns the upper half of a 64-bit word. To use both halves, `crpx_random_32bits_extra(context, &upper)` returns the lower half and writes the upper half to `upper`. The earlier `crpx_set_random_generator()`, `crpx_random_64bits()` and `crpx_random_range()` report failures through diagnostics. Prefer the checked variants when zero is a valid draw.

The context allocates and initialises the state for the chosen generator. For direct calls to the functions in the last column, supply your own initialised state array of the documented size. Each call updates this array and returns one 64-bit draw. For xoroshiro128 use two `uint64_t` words. For xoshiro256 use four. In both cases at least one word must be non-zero.

| ID | Generator | State function |
| --- | --- | --- |
| 0 | Wyhash | `crpx_rng_wyhash_state64()` |
| 1 | Lehmer | `crpx_rng_lehmer_seed128()` |
| 3 | SplitMix64 | `crpx_rng_splitmix_seed64()` |
| 4, 8, 11 | Romu Duo, Trio, Quad | `crpx_rng_romu_seed128()`, `crpx_rng_romu_seed192()`, `crpx_rng_romu_seed256()` |
| 5, 6 | Jenkins 13, 19 | `crpx_rng_jenkins13_seed256()`, `crpx_rng_jenkins19_seed256()` |
| 7, 12 | xorshift*, xorshift+ | `crpx_rng_xorshift_star_seed64()`, `crpx_rng_xorshift_p_seed128()` |
| 9, 10 | xoroshiro128+ (2016, 2018) | `crpx_rng_xoroshiro128_plus_2016()`, `crpx_rng_xoroshiro128_plus_2018()` |
| 14 | xoroshiro128++ | `crpx_rng_xoroshiro128_plusplus()` |
| 15, 17 | `xoshiro256**`, xoshiro256++ | `crpx_rng_xoshiro256_starstar()`, `crpx_rng_xoshiro256_plusplus()` |
| 16 | WyRand | `crpx_rng_wyrand_seed64()` |
| 18 | PCG | `crpx_rng_pcg_seed256()` |
| 20 | MT19937-64 | `crpx_rng_mt19937_seed2504()` |
| 21 | `xoroshiro128**` | `crpx_rng_xoroshiro128_starstar()` |

Direct PCG and MT19937-64 calls use `crpx_rng_pcg_set_seed256()` with four `uint64_t` words and `crpx_rng_mt19937_set_seed2504()` with 313 words including the counter. The suffix `2504` counts bytes here. For 32-bit outputs the header also exposes `crpx_rng_jenkins8_seed128()` and `crpx_rng_jenkins13_seed128()` with four `uint32_t` words, and `crpx_rng_widynski_seed192()` with three `uint64_t` words.

The compact `xoroshiro128**` variant uses two `uint64_t` words. For 32-bit output, `crpx_rng_xoroshiro64_starstar()` uses two `uint32_t` words. For either generator at least one state word must be non-zero. Both follow Blackman and Vigna's recurrences used in [biomcmc-lib](https://github.com/leomrtns/biomcmc-lib/blob/d3cfbfe/lib/random_number_gen.c). Each step mixes the two words by rotation, shifts and bitwise exclusive OR (XOR), then stores the updated pair. Two odd multiplications around a rotation scramble the original first word for output. Each draw takes constant work without allocation. Their periods of $2^{128}-1$ and $2^{64}-1$ respectively favour the larger state for long runs. The raw functions accept the same state words as biomcmc-lib. Context seeding includes Curupixá's own initialisation and warm-up.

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

The default context generator and Core’s `crpx_rng_stream` use Blackman and Vigna's xoshiro256++ 1.0. SplitMix64 expands the seed into four 64-bit words. Worker streams occupy 32 bytes, require no allocation or lock, and reproduce the same sequence for the same seed, stream identifier and calls. Seed zero is reproducible for a Core stream. Passing zero to the context constructor requests entropy from the operating system. When threads share a context, a lock protects each draw and scheduling determines which thread receives it.

The introduction of xoshiro256++ in earlier releases changed the sequence and enlarged the stream structure. Rebuild applications using that earlier layout. The current buffer and jump extensions preserve the four-word layout and existing stream sequence. Valid generator IDs range from 0 to 21 except 2, 13 and 19. IDs 2 and 13 were retired during the MIT transition (see [integer mixers](#integer-mixers-and-small-state-generators)). ID 19, the GPL-derived Xorgens implementation, is retired and returns `CRPX_ERROR_INVALID_ARGUMENT` from the checked selector. The default is now ID 17. The low-level Abyssinian generator and its seeding helper have also been removed because their permissive provenance was unresolved. No retired name or identifier silently selects another algorithm.

Different stream identifiers give different starting states for a fixed seed. To allocate disjoint blocks of a single sequence, copy its state for each worker and advance the original stream by a fixed number of steps between copies.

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

For a raw four-word xoshiro256 state, `crpx_rng_xoshiro_jump_seed256()` applies the same ordinary jump as `crpx_rng_stream_jump()`. Each ordinary jump advances by $2^{128}$ draws. For two levels of subdivision, use `crpx_rng_stream_long_jump()` between groups ($2^{192}$ draws) and `crpx_rng_stream_jump()` within each group. A group holds up to $2^{64}$ ordinary blocks. Both operations apply a fixed polynomial in the state transition, requiring 256 transitions and four accumulator words per jump. Each worker must consume fewer than $2^{128}$ raw draws per ordinary block. Sampling one variate may consume several draws. Jumping does not allocate or draw entropy.

Bounded integers use multiply-high reduction with rejection, following [Lemire (2019)](https://doi.org/10.1145/3230636). Both APIs use the same rule. For a raw word $x$ and bound $b$, reject when the low half of $xb$ is smaller than $2^{64} \bmod b$, otherwise return the high half. This removes the excess occurrences in an incomplete interval. Since the threshold is below $b$, a scalar draw can usually skip the division. When filling a buffer, Curupixá computes the threshold once. The 32-bit context draw uses the high 32 bits directly. Use these generators for simulation and numerical algorithms. For secrets use a cryptographic generator from the operating system.

For scheduling-independent simulation use a stable global replicate ID as illustrated in [Core streams and buffers](probability.md#random-streams-and-reproducibility). If an application uses the Message Passing Interface (MPI) with a fixed number of ranks and workers and 32-bit identifiers for both, `((uint64_t)rank << 32) | (uint32_t)worker` is a stable stream identifier. Use `crpx_rng_stream_init()` with that identifier when reproducible starting states suffice.

### Seed and time utilities

To initialise a buffer from operating-system entropy, compare the byte count from `crpx_generate_bytesized_random_seeds_from_cpu()` with the requested size. A short read indicates an I/O failure. To reproduce the same bytes, supply a seed to `crpx_generate_bytesized_random_seeds_from_seed()`.

For elapsed times, initialise a two-word timestamp with `crpx_get_time_128bits_checked()`. Each successful call to `crpx_update_elapsed_time_128bits_checked()` gives the elapsed seconds and resets the starting point. Keep one mutable timestamp per worker.

Checked calls report a `crpx_status`. The checked time routines leave outputs unchanged on error. The earlier `crpx_get_time_128bits()` reports failure through diagnostics and `crpx_update_elapsed_time_128bits()` also returns `NAN` on failure.

### Bit operations

`crpx_prev_power_of_two()` and `crpx_next_power_of_two()` work on 32-bit words. `crpx_reverse_bits32()` reverses the bits. `crpx_interleave_64bits()` interleaves the two halves of a word and `crpx_deinterleave_64bits()` reverses the operation. `crpx_choose_n_k()` returns zero for invalid inputs or results above `INT_MAX`. `crpx_ordered_combination_n_k()` writes one-based elements. For iteration use [index_arrangement.h](#permutations-and-combinations).

For hashing and integer transformations see [Core byte hashes](containers.md#byte-hashes-and-integer-mixers).

### Original sources and licence notices

The MIT distribution includes the following third-party notices in `LICENSES/`. The installer copies these notices with the library.

| Source | Verified version and terms |
| --- | --- |
| [Blackman and Vigna](https://prng.di.unimi.it/) | Authors' xoshiro/xoroshiro and SplitMix sources, retrieved 22 November 2026. Public-domain grants, including the fallback permission notice, are retained in `Blackman-Vigna.txt`. The SHA-256 digest for xoshiro256++ is `c60fa97279fea9da87b0ffa047eccb6f85d66102ce559aaed8bb5a7217809919` and for SplitMix64 it is `920282fcf60da413d5d823b4049b4962db16816de59d5cc63507d816f2938742`. |
| [TestingRNG](https://github.com/lemire/testingRNG) | `fad0d619806292ad4afaf9ea9b460a168a0ca099`, Apache-2.0, with original generator notices retained. Sources for the existing Lehmer, Wyhash/Wyrand, PCG and Widynski alternatives were checked here. |
| [PCG](https://github.com/imneme/pcg-c) | `83252d9c23df9c82ecb42210afed61a7b42402d7`, MIT option. Curupixa retains its historical SplitMix seeding. |
| [Romu](https://www.romu-random.org/) | Mark Overton's published RomuQuad/Trio/Duo recurrences (2020). The author's [licence statement](https://www.romu-random.org/blog.html) places the code in the public domain. Curupixa uses explicit state arrays. |
| [MT19937-64](https://www.math.sci.hiroshima-u.ac.jp/m-mat/MT/emt64.html) | Nishimura and Matsumoto's 2004 source, BSD-3-Clause. The source SHA-256 digest is `7a42a33ed3327c5dc2785afa5d3508ebb67343ba2c360767a8f5799e6c3d0cfe`. Curupixa retains its historical SplitMix seeding. |
| [MetroHash](https://github.com/jandrewrogers/MetroHash) | `690a521d9beb2e1050cc8f273fdabc13b31bf8f6`, Apache-2.0. Original four v1/v2 functions adapted to C17. Curupixa's full-width 64-bit seeds are retained, extending the original 32-bit seed parameter. |
| [FastHash](https://github.com/ztanml/fast-hash) | `ae4eca6490866a8a14225c843ea239e912737821`, Zilong Tan's MIT source. Reads were adapted for alignment and byte order. |
| [SuperFastHash in Chromium](https://chromium.googlesource.com/chromium/src/+/main/base/third_party/superfasthash/superfasthash.c) | Paul Hsieh's BSD-3-Clause source, SHA-256 `a7b8bf1fddf565815dfc6804cbb4d874005c9bbd231e388e6f6ca29c49da9305`. Curupixa retains explicit seeds and unsigned-byte tails. |
| [Jenkins](https://burtleburtle.net/bob/hash/doobs.html), [FNV](http://www.isthe.com/chongo/tech/comp/fnv/) | Jenkins placed lookup2 and one-at-a-time in the public domain. The FNV reference uses CC0. Curupixa's functions implement FNV-1. Jenkins' small-state RNGs are also [public domain](https://burtleburtle.net/bob/rand/smallprng.html). |
| [SMHasher](https://github.com/aappleby/smhasher), [SipHash](https://github.com/veorq/SipHash) | SMHasher `07bb4de10a63e8cc2e1724865454eba635742383`, Austin Appleby's public-domain MurmurHash3. SipHash `32d067603b93b47828700880649198e0bfbbcffa`, CC0. Their existing adaptations were checked and alignment assumptions removed. |
| [Hash-prospector](https://github.com/skeeto/hash-prospector), [Sarong](https://github.com/tommyettinger/sarong) | Hash-prospector `ddb158c3ca12e00baf0fb25b719bf29f236a3c1d`, Unlicense, for the Wellons/Degski permutations and inverses. Sarong `13d64f73d8fd5a6638e7ce4bb31c39e60e837898`, Apache-2.0, for Pelican. Curupixa's existing offsets are retained. |

The [historical provenance audit](history.md#mit-relicensing-feasibility-audit) records the earlier portable-lib, Mailund, Xorgens and mixer permission questions.

### Validation

The `test_rng_hash` tests compare hashes and jumps against reference results, check checksums and verify draws within bounds. They use exactly sized allocations for lengths from 0 to 257 bytes and alignment offsets from 0 to 7 bytes. Runtime tests exercise every retained context selector and concurrent drawing. Static, shared and sanitizer builds exercise the same tests.

A separate local comparison compiled the original sources and checked 31,440 hash results across lengths, seeds and alignments, plus 30,000 xoshiro, jumped-xoshiro and Mersenne Twister outputs.

Repeated local shared-library runs of ten million draws per case put worker-stream draws around 2.5–3.0 ns and direct xoshiro kernel calls around 2.2–2.6 ns, compared with 2.5–4.2 ns for direct SplitMix calls. Context timings varied substantially (roughly 9–27 ns), and neither the former default nor its replacement was consistently faster.

### Measuring streams

The [saved timings](https://github.com/leomrtns/curupixa/blob/main/tools/benchmarks/random-stream.tsv) compare revision `cda8ab8` with the stream extensions. On an AMD EPYC 9V74 with GCC 14.2 and a static Release build, bounded draws below 1009 took 5.69 ns each previously, 2.90 ns with the scalar update and 1.99 ns in buffers of 1024. Each time is the median CPU time over seven runs of 4,194,304 draws on one pinned logical CPU. The driver excludes setup, samples the last output per block for its checksum and allocates no heap in the draw loops. The 32-bit generator emits half as many bits per call as the 64-bit generators. CPU frequency and contention affect comparisons.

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

Integer mixers spread nearby inputs over the range of a fixed-width word. Reversible mixers permute the possible word values. Multiplication by an odd number and XOR with a shifted copy are individually invertible modulo $2^w$. Applying a mixer to successive counter values gives a small-state pseudo-random generator for simulation.

For 64-bit words use `crpx_hashint_splitmix64()`, `crpx_hashint_staffordmix64()`, `crpx_hashint_degski64()` or `crpx_hashint_pelican64()`. For 32-bit words see `crpx_hashint_jenkins()`, `crpx_hashint_murmurmix()`, `crpx_hashint_wellons()` and `crpx_hashint_degski()`. Other integer mixers include `crpx_hashint_fastmix64()` for compression and the 32-bit `crpx_hashint_jenkins_v2()`, `crpx_hashint_avalanche()` and `crpx_hashint_wellons3ple()`. Use `crpx_mumhash64_mixer()` or `crpx_wyhash64_mixer()` to combine two words and `crpx_hash_64_to_32()` to narrow a result.

When a computation needs to recover the original word, use the matching inverse. The 64-bit routines are `crpx_hashint_splitmix64_inverse()` and `crpx_hashint_degski64_inverse()`. For 32-bit inputs use `crpx_hashint_wellons_inverse()`, `crpx_hashint_wellons3ple_inverse()` or `crpx_hashint_degski_inverse()` with the corresponding forward function.

For 16-bit keys, `crpx_hashint_2xor_16bits()` and `crpx_hashint_3xor_16bits()` mix by shifting and multiplying in two or three rounds. `crpx_hashint_mix_shift_add_xor16()` uses shifts, addition and XOR. When reproducing byte-string hashes, match the MetroHash version and output width as well as the seed. For example, `crpx_metrohash64_v2_seed64()` produces a 64-bit value and `crpx_metrohash128_v1_seed64()` writes two 64-bit words.

See the [historical mixer parameters](https://github.com/leomrtns/curupixa/blob/main/docs/local.extra/hash_parameters.txt) for SplitMix/Stafford Mix13 and Murmur constants. `LICENSES/` and [the source notes](#original-sources-and-licence-notices) record the grants for the included implementations.

[Retired generators and their identifiers](history.md#retired-generators-and-mixers) are recorded with the original source and licence evidence.

## Permutations and combinations

Use `<curupixa/index_arrangement.h>` to visit every ordering of $n$ indices or every subset of $k$ indices. Both iterators retain a reference to the [context](context.md) and store their current indices in `idx`. Each worker needs its own iterator. Read the first arrangement before advancing. A false result from `next` or `prev` at the end of the sequence is normal.

```c
#include <curupixa/index_arrangement.h>
#include <stdio.h>

int main (void)
{
  crpx_global_t context = crpx_global_new (17, "error");
  if (!context) return 1;
  crpx_index_combination_t pair = crpx_index_combination_new (context, 4, 2);
  crpx_global_free (context);  /* A successful constructor retained its own reference. */
  if (!pair) return 1;
  do {
    /* Six pairs, from (0,1) to (2,3), with no repeated or reversed pairs. */
    printf ("%zu %zu\n", pair->idx[0], pair->idx[1]);
  } while (crpx_index_combination_next (pair));
  crpx_index_combination_free (pair);
  return 0;
}
```

Use `crpx_index_combination_reset_first()` to restart enumeration of the $\binom nk$ subsets. For permutations, call `crpx_index_permutation_new()`, `crpx_index_permutation_next()` and `crpx_index_permutation_free()`. Use `crpx_index_permutation_reset()` to restore the starting order and `crpx_index_permutation_inverse()` to compute its inverse. Use `crpx_index_permutation_swap()` to check both indices, or validate them yourself before calling `crpx_index_permutation_swap_unchecked()`.

For reverse enumeration, start with `crpx_index_combination_reset_last()` and step with `crpx_index_combination_prev()`. For permutations, reverse the identity order with `crpx_index_permutation_reverse()` and step with `crpx_index_permutation_prev()`. After editing the indices directly, validate them with `crpx_index_combination_is_valid()` or `crpx_index_permutation_is_valid()`. To compose two permutations, `crpx_index_permutation_combine(out, first, second)` sets `out->idx[i]` to `second->idx[first->idx[i]]`.

## Randomised sequences

To generate points in the unit cube, include `<curupixa/quasi_random.h>`. Pass a context and a dimension from 1 to 2048 to `crpx_quasi_random_new()`. Keep a separate sequence `q` for each worker. After a successful step, `q->r` holds the coordinates of the new point. Copy them before the next step if needed. Release the sequence with `crpx_quasi_random_free()`.

The constructor draws one independent increment (slope) in $(0,1)$ per coordinate. Starting at zero, `crpx_quasi_random_next_additive(q)` adds these increments and keeps the fractional parts. A complete run therefore uses the same increments at every step. Call `crpx_quasi_random_randomise(q)` to draw new slopes and reset the current point and iteration.

For a Halton sequence, `crpx_quasi_random_next_reverse_halton(q)` uses reversed digits and `crpx_quasi_random_next_halton_reversed_coordinates(q)` returns the standard point in reverse coordinate order. Check the returned `crpx_status` before reading `q->r`. The context logger gives details of failures. To revisit a deterministic point by index, use `crpx_quasi_sequence_seek()` with [Core's sequence type](containers.md#low-discrepancy-numbers). Release that object with `crpx_quasi_sequence_free()`.
