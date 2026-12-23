# Hash tables, containers and statistics

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

For [generating permutations and combinations](generators.md#permutations-and-combinations) use the context-based iterators in Runtime. For regression and empirical Bayes see [numerics](numerics.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Compare sets and count observations](#set-and-frequency-sketches) | [sketch.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sketch.h) | `crpx_sketch_new()`, `crpx_minhash_new()`, `crpx_count_min_new()` |
| [Store and retrieve keys](#hash-tables) | [hashtable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hashtable.h) | `crpx_hashtable_new()`, `crpx_hashtable_put_string()`, `crpx_hashtable_find()` |
| [Estimate cardinality](#distinct-values) | [hll.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hll.h) | `crpx_hll_new()`, `crpx_hll_add()`, `crpx_hll_estimate()` |
| [Store strings and bit sets](#strings-and-bit-sets) | [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h), [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_char_vector_new()`, `crpx_bipartition_new()` |
| [Tabulate and rank](#frequencies-and-quantiles) | [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h), [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_empfreq_new()`, `crpx_rank_double()`, `crpx_quantile_double()` |
| [Byte and integer hashes](#byte-hashes-and-integer-mixers) | [global/hash_functions_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions_generators.h) | `crpx_fnv_hash64()`, `crpx_hashint_splitmix64()` |
| [Minimise an objective](#simplex-minimisation) | [minimiser_simplex.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimiser_simplex.h) | `crpx_simplex_new()`, `crpx_simplex_initialise()`, `crpx_simplex_run()` |
| [Quasi-random points](#low-discrepancy-numbers) | [quasi_sequence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_sequence.h) | `crpx_quasi_sequence_new()`, `crpx_quasi_sequence_next()` |

## Hash tables

Declare `crpx_hashtable_t table = NULL`. The type is a pointer. Pass the expected item count, a hash seed and `&table` to `crpx_hashtable_new()`. The table copies keys and stores one `uint64_t` per key. Use the string calls for C strings or the byte calls with an explicit length for binary data, including embedded zeros. This complete example updates a taxon count and looks it up.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  crpx_hashtable_t table = NULL;
  bool replaced = false, found = false;
  uint64_t value = 0;
  crpx_status status = crpx_hashtable_new (16, 123, &table);

  /* Insert a copied key. Writing the same key updates its value. */
  if (status == CRPX_OK) status = crpx_hashtable_put_string (table, "oak", 3, &replaced);
  if (status == CRPX_OK) status = crpx_hashtable_put_string (table, "oak", 5, &replaced);

  /* String keys exclude the terminating zero. A missing key sets found=false. */
  if (status == CRPX_OK) status = crpx_hashtable_find (table, "oak", 3, &found, &value);
  if (status == CRPX_OK && found)
    printf ("oak = %llu, keys = %zu\n", (unsigned long long)value, crpx_hashtable_size (table));
  if (status != CRPX_OK) fprintf (stderr, "%s\n", crpx_status_string (status));
  crpx_hashtable_free (table);
  return status == CRPX_OK && found && replaced && value == 5 ? 0 : 1;
}
```

The output is `oak = 5, keys = 1`. With `crpx_hashtable_get_string()` or `crpx_hashtable_get()`, a missing key returns `CRPX_ERROR_NOT_FOUND`. Use `crpx_hashtable_find()` for an expected miss.

Start a `size_t cursor` at zero for `crpx_hashtable_next()`. Each successful step borrows the key until the next mutation. `CRPX_ERROR_NOT_FOUND` marks the end. Remove one entry with `crpx_hashtable_remove(table, "oak", 3)` or empty the table with `crpx_hashtable_clear()`.

Open addressing uses the hash to choose a probe sequence and compares keys to distinguish collisions. Expected lookup time after hashing is constant under well-distributed hashes, with a linear worst case in table capacity. Concurrent readers can share the table between mutations.

## Byte hashes and integer mixers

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

Byte hashes take linear work in key length. For fixed-size words the mixers take constant time. When indexing observations retain the original key for collision checks or let the [hash table](#hash-tables) copy it.

Integer mixers are implemented in `hash_functions_generators.c`, ordinary byte hashes in `hash_bytes.c`, and MetroHash in `hash_metro.c`. The private byte-reading helpers accept unaligned keys and define little-endian key words. Seeds are native integers at the supplied addresses; they may also be unaligned. For 128-bit hashes, the optional output contains two native `uint64_t` words. Serialise those words explicitly if a persistent file format needs a fixed byte order.

FastHash, MetroHash and SuperFastHash now use the permissively licensed [sources listed in the licence notes](generators.md#original-sources-and-licence-notices). Earlier versions came through a GPL intermediary. FNV-1 follows the multiply-then-XOR definition. The Mailund-named functions use the public-domain Jenkins one-at-a-time and lookup2 algorithms. The rotating hash was removed because the licence of the adaptation could not be verified.

Several corrections change outputs. FastHash now reads `length / 8` complete words rather than `length * 8`. Fletcher treats its argument as a byte count, sums little-endian 16-bit words modulo 65535 and zero-pads an odd final byte. Jenkins lookup2 uses the correct word offsets and total length. Pearson handles an empty key and shifts 64-bit lanes without integer-promotion errors. The two multiplication mixers now fold the full 128-bit product by addition or XOR; this also changes the convenience 64-bit returns from the 128-bit hashes. The underlying MurmurHash, MetroHash and SipHash 128-bit output words retain their specified values on little-endian hosts. Rebuild stored hashes produced by affected functions.

For ordinary table keys use FastHash or MurmurHash3. SipHash-2-4 accepts a 128-bit key for keyed hashing. FNV supports compatibility with existing tables. Tests of statistical randomness do not establish collision resistance.

## Distinct values

Use `crpx_hll_new()` with precision $p$ from 4 to 18 and a seed. Build a sketch per worker and merge after synchronisation. Use the same hash, seed and precision in each worker. `crpx_hll_estimate()` includes linear counting at small cardinalities. `crpx_hll_serialize()` and `crpx_hll_deserialize()` use a little-endian format. Reuse with `crpx_hll_reset()` or release with `crpx_hll_free()`.

Use `crpx_hll_add()` for bytes or `crpx_hll_add_hash()` for uniformly distributed 64-bit hashes. Retain a table when you need exact keys or counts. HyperLogLog uses $m=2^p$ registers and has typical relative standard error about $1.04/\sqrt{m}$ in its main range. `crpx_hll_merge()` combines compatible sketches by register maxima. [Flajolet et al. (2007)](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf) derive the estimator.

## Strings and bit sets

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_bipartition_new()`, `crpx_bipartition_combine()`, `crpx_bipartition_canonicalise()`, `crpx_bipartition_words()` | Sets use packed `uint64_t` words with zero padding. Input and output may alias. An unrooted split equals its complement; compatibility requires one empty intersection. Canonicalisation chooses the smaller side and clears bit zero on ties. Borrowed words last until resize/free. |
| [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h) | `crpx_char_vector_new()`, `crpx_char_vector_set()`, `crpx_char_vector_select()`, `crpx_char_vector_sort()`, `crpx_char_vector_deduplicate()` | Owns strings; empty slots read as empty strings. Selection copies strings and permits repeated indices. Sort ties preserve input order and can return old indices. Borrowed strings require no mutation until the reader finishes. |

Use `crpx_char_vector_push()` to append a copied string and `crpx_char_vector_get()` to borrow one. Free the vector with `crpx_char_vector_free()`.

A bipartition stores membership by taxon index. Give both sets the same index order, then use `crpx_bipartition_set()`, `crpx_bipartition_same_split()` or `crpx_bipartition_compatible()`. Operations across all words cost $O(\lceil n/64\rceil)$. Release with `crpx_bipartition_free()`.

`crpx_char_vector_find()` looks up a string. `crpx_char_vector_remove_empty()` and `crpx_char_vector_deduplicate()` remove gaps and repeated entries.

For bit sets, `crpx_bipartition_equal()` tests literal equality. `crpx_bipartition_same_split()` also accepts complements. Use `crpx_bipartition_indices()` to export members and `crpx_bipartition_count()` for their number.

## Frequencies and quantiles

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h) | `crpx_empfreq_new()`, `crpx_empfreq_merge()`, `crpx_empfreq_mode()`; `crpx_rank_double()` | Owns weighted histograms, omits zero weights and permits empty input. Frequency ties choose the smaller value; ranks break ties by original index. Count overflow is reported; an empty mode has no result. |
| [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_select_double()`, `crpx_quantile_double()`, `crpx_quantile_vector_double()` | Selection rearranges the input. Quantile calls copy it and return the value at zero-based rank $\min(\lfloor np\rfloor,n-1)$. The input may contain infinities. A NaN causes an error. |

```c
#include <curupixa/core.h>

crpx_status upper_median (double *out)
{
  const double values[] = {7, 1, 5, 3};
  /* Zero-based rank 2 gives 5. The input order is preserved. */
  return crpx_quantile_double (values, 4, 0.5, out);
}
```

Inspect bins with `crpx_empfreq_entries()`, sort them with `crpx_empfreq_sort()` and release with `crpx_empfreq_free()`. For several probabilities pass an array to `crpx_quantile_vector_double()`. See [selection references](references.md#selection-and-quantiles).

## Simplex minimisation

Pass `crpx_simplex_new()` the dimension, a function that writes a finite objective and returns a status, and a pointer to your parameters. Keep those parameters alive. Initialise with the starting point and one step per coordinate. `crpx_simplex_iterate()` performs one Nelder–Mead update. `crpx_simplex_run()` stops when both the vertex distances and objective differences from the best point meet their absolute tolerances.

`CRPX_ERROR_CONVERGENCE` signals an exhausted iteration budget. Inspect `crpx_simplex_best_value()` and copy the borrowed `crpx_simplex_best_point()` before `crpx_simplex_free()`. A failed callback leaves the iteration uncommitted. The $d+1$ vertices take $O(d^2)$ space and a shrink can require $O(d)$ objective evaluations. This direct search finds a local candidate. [Nelder and Mead (1965)](https://doi.org/10.1093/comjnl/7.4.308) describe the simplex method.

## Low-discrepancy numbers

Choose Halton, reverse Halton or Sobol and the dimension with `crpx_quasi_sequence_new()`. Each call to `crpx_quasi_sequence_next()` writes one point into the supplied array. The first point has index 1 by default. Use `crpx_quasi_sequence_seek()` to select any index from 0 (the origin) to $2^{53}-1$.

Halton uses distinct prime bases for up to 2048 dimensions. Sobol uses the Bratley–Fox direction numbers for up to eight. Higher dimensions return an error. Both sequences are unscrambled. Halton projections can correlate in high dimensions, and error estimates based on random scrambling require a separate randomisation procedure.

The [Runtime sequences](generators.md#randomised-sequences) also support random slopes.

- [Bratley and Fox (1988)](https://doi.org/10.1145/42288.214372). Sobol direction numbers.

## Set and frequency sketches

Supply uniformly distributed 64-bit hashes in a common coordinate system. For example, canonicalise splits in the same taxon order before hashing. Each mutable sketch belongs to one worker. Constructors return owned objects with matching destructors `crpx_sketch_free()`, `crpx_minhash_free()` and `crpx_count_min_free()`.

```c
#include <curupixa/core.h>

crpx_status sample_set (const uint64_t *hashes, size_t n, crpx_sketch **out)
{
  /* Keep at most 1024 distinct hashes from the lower half of the range. */
  crpx_status s = crpx_sketch_new (1024, UINT64_MAX / 2, out);
  for (size_t i = 0; !s && i < n; ++i)
    s = crpx_sketch_add (*out, hashes[i], 1);
  if (s) { crpx_sketch_free (*out); *out = NULL; }
  return s;
}
```

Use SIZE_MAX for threshold sampling alone, UINT64_MAX for bottom-k alone. The sorted sample counts repeated keys. Rejected high hashes take constant time, retained insertions can shift $O(k)$ entries. For large unrestricted samples, sorted insertion can take quadratic total time. `crpx_sketch_hashes()` borrows the keys until mutation. `crpx_sketch_compare()` merges in linear time up to the smaller cutoff and capacity. It reports sampled intersection and union counts, their ratio (Jaccard), intersection divided by each sampled set size (containment), dot product divided by both norms (cosine), and summed minima divided by summed maxima (weighted Jaccard). Zero denominators give NaN. These ratios describe retained keys and can be noisy for small overlap.

For probability Jaccard use `crpx_minhash_add()` with the complete weight for each key. For each coordinate the key with the smallest seeded exponential draw divided by weight wins. Repeated keys therefore retain their largest weight. `crpx_minhash_similarity()` gives the fraction of matching winners for the same seed and width. Equal weights give ordinary MinHash. ProbMinHash2 generates exponential times in increasing order and permutes their coordinates. A maximum tree lets each update stop when no remaining draw can improve a coordinate. Storage is linear in width $m$. Visiting $v$ coordinates costs at most $O(1+v\log(m+1))$ work, including restoration of the permutation.

`crpx_count_min_add()` increments one hashed counter per row. `crpx_count_min_get()` returns the minimum across rows, an upper bound because collisions add positive counts. Cost is linear in depth and storage is width times depth counters. For distinct counts feed the same full stream to `crpx_hll_add_hash()` before subsampling.

- [Broder (1997)](https://doi.org/10.1109/SEQUEN.1997.666900) describes resemblance and containment.
- [Ertl (2022)](https://doi.org/10.1109/TKDE.2020.3021176) discusses exponential races and accelerated ProbMinHash variants.
- [Cormode and Muthukrishnan (2005)](https://doi.org/10.1016/j.jalgor.2003.12.001) describe Count-Min frequency estimates.
