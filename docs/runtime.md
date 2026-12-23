# Context, logging and random generators

[Capability map](README.md) · Include `<curupixa/global/global_variable.h>` and link `curupixa::runtime`.

Use `crpx_global_t` to share a logger or use the context generator. The [portable streams](core.md#random-streams-and-reproducibility) keep state in the caller. For storing keys see [hash tables](containers.md#hash-tables).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Context lifetime](#the-context) | [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h), [global/context_types.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/context_types.h) | `crpx_global_new()`, `crpx_global_retain()`, `crpx_global_free()` |
| [Logging and allocation](#recoverable-errors-and-logging) | [global/lowlevel.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/lowlevel.h), [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) | `crpx_logger_set_file_checked()`, `crpx_status_set_handler()` |
| [Random generators](#generators-and-hashes) | [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h), [global/random_number_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number_generators.h) | `crpx_set_random_generator_checked()`, `crpx_random_range_checked()` |
| [Byte and integer hashes](#byte-hashes-and-integer-mixers) | [global/hash_functions_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions_generators.h) | `crpx_fnv_hash64()`, `crpx_hashint_splitmix64()` |
| [Entropy, seeds and timers](#seed-and-time-utilities) | [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` |
| [Bit operations and combinations](#bit-operations) | [global/maths_and_bits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/maths_and_bits.h) | `crpx_reverse_bits32()`, `crpx_choose_n_k()` |

## The context

`crpx_global_t` is a pointer to a reference-counted object. `crpx_global_new(seed, level)` sets up a generator, its mutable state, elapsed-time tracking and logger destinations. Use a nonzero seed for reproducibility. Zero requests operating-system entropy. A null level selects errors. `global/context_types.h` supplies just the forward declaration for code passing a handle.

Record the original seed, generator choice and library version in the application. The state advances as draws are taken. An explicit stream passed to another calculation follows its own seed. A context affects calls that receive the handle, and messages routed through a handler bound to it.

Context construction returns `NULL` on failure. Each context serialises its generator and logger separately using C11 atomics. Retain a reference with `crpx_global_retain()` before handing it to a worker. Each owner calls `crpx_global_free()` once. Direct access to mutable fields requires exclusive ownership.

The context layout and corrected RNG algorithms differ from the old experimental version. Recompile downstream code against this version. Corrected seeding and algorithm defects also change historical random sequences.

The context allocation helpers `crpx_malloc`, `crpx_calloc`, `crpx_realloc`, `crpx_reallocarray` and `crpx_free` add source locations to diagnostics. Keep the original pointer until reallocation succeeds. Objects returned by library constructors have their own destructors.

### Recoverable errors and logging

The application controls error recovery and termination. Check the returned `crpx_status` before using calculation outputs. Scalar compatibility APIs keep their documented sentinels (`NULL`, `NAN`, or false). Predicate results, iterator exhaustion, absent optional values, and ordinary distribution support boundaries are not failures. Raw state-transform primitives retain their documented valid-buffer preconditions.

Failures in status-returning APIs and numerical or legacy error paths pass through `CRPX_REPORT_STATUS`. The macro records a thread-local diagnostic and invokes any installed callback with the status, source file, line and function. Use `crpx_status_report_completion()` to report the final status of a higher-level operation, including success. A successful completion preserves the previous thread-local error. Without a callback, reporting is quiet and needs only the portable core.

Use `crpx_logger_set_level()` to change the console threshold. To add messages from your application call `crpx_logger_info(context, "Read %zu trees", count)`, `crpx_logger_warning()` or `crpx_logger_error()`. These macros pass the source location to `crpx_logger_message()`.

Bind both handlers once in each worker to send status reports and explanatory ERROR/WARNING/INFO messages from all components to the same logging context. Warning and information messages do not overwrite the last failure status. The configured logger level still controls which severities are printed.

This example links `curupixa::phylogenetics` because it reads a tree. The bare Newick input triggers the default-rooting warning. The two bindings direct status reports and explanatory messages to the logger for the duration of the call.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_with_logging (void)
{
  crpx_global_t context = crpx_global_new (123, "info");
  if (!context) return crpx_status_last_error ();
  /* Save both previous bindings so the caller gets them back. */
  crpx_status_handler previous =
    crpx_status_set_handler (crpx_logger_status_callback, context);
  crpx_diagnostic_handler previous_message =
    crpx_diagnostic_set_handler (crpx_logger_diagnostic_callback, context);
  crpx_tree *tree = NULL;
  crpx_status status = crpx_tree_from_newick ("(A,B);", &tree, NULL);
  /* Inspect status before using tree. Failures are logged automatically. */
  crpx_tree_free (tree);
  crpx_status_set_handler (previous.callback, previous.user_data);
  crpx_diagnostic_set_handler (previous_message.callback, previous_message.user_data);
  crpx_global_free (context);
  return status;
}
```

Each thread installs its own handler; bindings do not propagate to newly created threads. A handler borrows its user data. Retain a live context reference for each worker and restore or disable its handler before releasing that reference. A callback may call other library routines on independent objects; recursive reporting is suppressed and cannot replace the original failure. It must not throw, `longjmp`, or mutate objects involved in the interrupted calculation. Reporting preserves `errno` across the callback. These are synchronous diagnostics, not async-signal-safe handlers.

Propagation may produce several diagnostics for one failed operation. Algorithms may also report failed internal attempts that they subsequently recover from. Use the returned status as the authoritative outcome. For a legacy sentinel call, `crpx_status_clear_error()` followed by `crpx_status_last_error()` distinguishes a reported failure on the current thread; success does not clear earlier failures. This diagnostic state is separate from the logger's context-wide sticky flag. Use `crpx_logger_get_error()` / `crpx_logger_clear_error()` to access that flag safely while workers share a context. ERROR and FATAL record it even when output is filtered, and FATAL never terminates the host application.

The runtime status adapter uses INFO for success, WARNING for iteration limits or objective increases, and ERROR for other failures. Its severity thresholds apply to these records in the same way as direct logger calls.

`crpx_logger_set_file_checked()` returns an I/O status and keeps the old destination when opening a replacement fails. The historical void setter remains a wrapper. Checked timestamp helpers return I/O statuses instead of reading a failed clock result. A zero-seed RNG request now fails recoverably if OS entropy is unavailable; it no longer silently uses a fixed seed. Use an explicit nonzero seed for reproducible work. Compatibility allocation and context operations can also log directly to their explicit context; registering the same context as a status handler may therefore produce an additional diagnostic.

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

Direct PCG and MT19937-64 calls use `crpx_rng_pcg_set_seed256()` with four `uint64_t` words and `crpx_rng_mt19937_set_seed2504()` with 313 words including the counter. The suffix `2504` counts bytes here. For 32-bit outputs the header also exposes `crpx_rng_jenkins8_seed128()` and `crpx_rng_jenkins13_seed128()` with four `uint32_t` words, and `crps_rng_widynski_seed192()` with three `uint64_t` words.

### Random streams

The default context generator and `crpx_rng_stream` now use Blackman and Vigna's xoshiro256++ 1.0. SplitMix64 expands the seed into four 64-bit words. Worker streams occupy 32 bytes, require no allocation or lock, and reproduce the same sequence for the same seed, stream identifier and calls. Seed zero is a reproducible worker-stream seed; the context constructor retains its convention that zero requests operating-system entropy. Context draws are locked when several threads share a context; the assignment of those draws to threads depends on scheduling.

The stream structure has grown, so rebuild downstream applications. Existing drawing functions retain their parameters, but sequences have changed. The context's explicit generator selectors retain IDs 0..20 except 2, 13 and 19. IDs 2 and 13 were retired during the MIT transition (see [integer mixers](#integer-mixers-and-small-state-generators)); ID 19, the GPL-derived Xorgens implementation, is retired and returns `CRPX_ERROR_INVALID_ARGUMENT` from the checked selector. The default is now ID 17. The low-level Abyssinian generator and its seeding helper have also been removed because their permissive provenance was unresolved. No retired name or identifier silently selects another algorithm.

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

Each jump advances by $2^{128}$ draws. Each worker must consume fewer than that many raw draws; distribution samplers can consume several draws per result. Jumping does not allocate or draw entropy. The historical `crpx_xoroshiro_pp_seed256` and `crpx_xoroshiro_star_seed256` names refer to `xoshiro256++` and `xoshiro256**` respectively; their names predate this distinction in Curupixa.

Bounded integers now use multiply-high reduction with rejection, following [Lemire (2019)](https://doi.org/10.1145/3230636). Both context and worker APIs call the same reduction helper. The 32-bit context draw now takes the high 32 bits directly. These are generators for simulation and numerical algorithms; use an operating-system cryptographic generator for secrets.

For MPI ranks and workers with 32-bit IDs, `((uint64_t)rank << 32) | (uint32_t)worker` is a stable stream identifier. Use `crpx_rng_stream_init()` with that identifier when reproducible starting states suffice.

### Seed and time utilities

`crpx_generate_bytesized_random_seeds_from_cpu()` returns the byte count. Check for a short read. For elapsed times, initialise a two-word timestamp with `crpx_get_time_128bits_checked()` and pass it to `crpx_update_elapsed_time_128bits_checked()`. Keep one mutable timestamp per worker.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h) | `crpx_random_64bits_checked()`, `crpx_random_range_checked()`, `crpx_set_random_generator_checked()` | Shared-context RNG calls serialise state; independent random_stream.h workers give scheduling-independent sequences. Checked forms return statuses; legacy scalar/void wrappers retain their documented fallback values and context logging. No claim of mathematically disjoint streams follows from different seeds. |
| [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` | Deterministic byte-seed expansion is separate from OS entropy. Short entropy reads report IO. Checked time/elapsed queries preserve outputs on error; mutable timestamp arrays belong to the worker. |

### Bit operations

`crpx_prev_power_of_two()` and `crpx_next_power_of_two()` work on 32-bit words. `crpx_reverse_bits32()` reverses the bits. `crpx_interleave_64bits()` interleaves the two halves of a word and `crpx_deinterleave_64bits()` reverses the operation. `crpx_choose_n_k()` returns zero for invalid inputs or results above `INT_MAX`. `crpx_ordered_combination_n_k()` writes one-based elements. For iteration use [index_arrangement.h](containers.md#permutations-and-combinations).

### Byte hashes and integer mixers

| Input | Examples | How to call |
| --- | --- | --- |
| One integer | `crpx_hashint_splitmix64()`, `crpx_hashint_murmurmix64()`, `crpx_hashint_wellons()` | Pass a word of the indicated width. |
| Unseeded bytes | `crpx_fnv_hash32()`, `crpx_fnv_hash64()`, `crpx_hash_fletcher32()` | Pass the bytes and their length. |
| Seeded bytes | `crpx_fasthash64_seed64()`, `crpx_metrohash64_v1_seed64()` | Pass the bytes, length and address of a 64-bit seed. |
| Wider output | `crpx_metrohash128_v2_seed64()`, `crpx_murmurhash3_128bits()` | Use the seed type and output buffer in the [hash declarations](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions_generators.h). |

Other byte hashes differ in their seed and output conventions.

- `crpx_hash_jenkins()` uses one-at-a-time with a zero initial value. For a pointer to a 32-bit seed use `crpx_hash_mailund_seed32()` for one-at-a-time, `crpx_hash_jenkins_mailund_seed32()` for lookup2 or `crpx_hsieh_hash32_seed32()` for SuperFastHash.
- `crpx_murmurhash3_32bits()` and `crpx_murmurhash3_128bits()` take a 32-bit seed by value. MetroHash v1 and v2 take a pointer to a 64-bit seed. `crpx_siphash64_seed128()` and `crpx_siphash128_seed128()` take a 16-byte key.
- `crpx_hash_pearson_seed2048()` takes a table of 256 bytes. `crpx_hash_pseudocrc32_seed8192()` takes 256 32-bit words and an initial checksum.

Byte hashes take linear work in key length. For fixed-size words the mixers take constant time. When indexing observations retain the original key for collision checks or let the [hash table](containers.md#hash-tables) copy it.

The public declarations remain in `curupixa/global/hash_functions_generators.h`. Integer mixers are implemented in `hash_functions_generators.c`, ordinary byte hashes in `hash_bytes.c`, and MetroHash in `hash_metro.c`. The private byte-reading helpers accept unaligned keys and define little-endian key words. Seeds are native integers at the supplied addresses; they may also be unaligned. For 128-bit hashes, the optional output contains two native `uint64_t` words. Serialise those words explicitly if a persistent file format needs a fixed byte order.

FastHash, the MetroHash variants and SuperFastHash have been replaced from verified permissive sources rather than their previous GPL intermediary. FNV-1 is implemented from its multiply-then-XOR definition. The historical Mailund-named functions now call the original public-domain Jenkins one-at-a-time and lookup2 algorithms. The unused rotating hash has been removed; no verified permissive source was established for that adaptation.

Several corrections change outputs. FastHash now reads `length / 8` complete words rather than `length * 8`. Fletcher treats its argument as a byte count, sums little-endian 16-bit words modulo 65535 and zero-pads an odd final byte. Jenkins lookup2 uses the correct word offsets and total length. Pearson handles an empty key and shifts 64-bit lanes without integer-promotion errors. The two multiplication mixers now fold the full 128-bit product by addition or XOR; this also changes the convenience 64-bit returns from the 128-bit hashes. The underlying MurmurHash, MetroHash and SipHash 128-bit output words retain their specified values on little-endian hosts. Rebuild stored hashes produced by affected functions.

For ordinary table keys, FastHash or MurmurHash3 are available without adding a dependency. SipHash-2-4 accepts a 128-bit key when a keyed hash is required. FNV is retained for compatibility. Checksums, integer permutations and statistical RNGs serve different purposes; the old comments about passing randomness tests should not be interpreted as collision-resistance claims.

### Original sources and licence notices

The repository is now offered under MIT, with retained third-party notices. The replacements below import no third-party GPL implementation. Their notices are shipped in `LICENSES/` and installed with the library; an original algorithm appearing in a GPL repository was not treated as evidence that every implementation is GPL.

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

The [historical provenance audit](history.md#mit-relicensing-feasibility-audit) records the earlier portable-lib, Mailund, Xorgens and mixer permission questions. The following section identifies excluded variants and the retained source notices; a grant for one algorithm does not establish a grant for unrelated helpers.

### Validation

The dependency-free `test_rng_hash` suite uses upstream hash and jump fixtures, exact-size allocations over input lengths 0..257 and alignment offsets 0..7, checksum identities and bounded-draw checks. Runtime tests exercise every retained context selector and concurrent drawing. Static, shared and sanitizer builds exercise the same tests.

A separate local comparison compiled the original sources and checked 31,440 hash results across lengths, seeds and alignments, plus 30,000 xoshiro, jumped-xoshiro and Mersenne Twister outputs. These comparisons establish agreement with those algorithms; they are not a new statistical certification of any RNG family.

Repeated local shared-library runs of ten million draws per case put worker-stream draws around 2.5–3.0 ns and direct xoshiro kernel calls around 2.2–2.6 ns, compared with 2.5–4.2 ns for direct SplitMix calls. Context timings varied substantially (roughly 9–27 ns), and neither the former default nor its replacement was consistently faster. These measurements support no blanket context-speedup claim.

## Integer mixers and small-state generators

Integer mixers permute the bits of a fixed-width word. Multiplication by an odd number and XOR with a shifted copy are individually invertible modulo $2^w$. Composing these operations can disperse changes in the input across the output. A mixer used after incrementing a counter gives a small-state pseudo-random generator; this construction does not establish cryptographic security.

For 64-bit words use `crpx_hashint_splitmix64()`, `crpx_hashint_staffordmix64()`, `crpx_hashint_degski64()` or `crpx_hashint_pelican64()`. For 32-bit words see `crpx_hashint_jenkins()`, `crpx_hashint_murmurmix()`, `crpx_hashint_wellons()` and `crpx_hashint_degski()`. The header pairs reversible variants with their `_inverse` functions. Use `crpx_mumhash64_mixer()` or `crpx_wyhash64_mixer()` to combine two words and `crpx_hash_64_to_32()` to narrow a result.

See the [historical mixer parameters](https://github.com/leomrtns/curupixa/blob/main/docs/local.extra/hash_parameters.txt) for SplitMix/Stafford Mix13 and Murmur constants. `LICENSES/` and [the source notes](#original-sources-and-licence-notices) record the grants for the included implementations.

[Retired generators and their identifiers](history.md#retired-generators-and-mixers) are recorded with the original source and licence evidence.
