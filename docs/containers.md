# Hash tables, containers and statistics

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

A [hash table](#hash-tables) stores keys and exact values. A [sketch](#set-and-frequency-sketches) keeps a compact summary of many observations, for example to estimate how much two sets overlap. For numerical samples, [frequency tables and quantiles](#frequencies-and-quantiles) describe the observed distribution.

For [generating permutations and combinations](generators.md#permutations-and-combinations) use the context-based iterators in Runtime. For regression and empirical Bayes see [numerics](numerics.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Compare sets and count observations](#set-and-frequency-sketches) | [sketch.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sketch.h) | `crpx_sketch_new()`, `crpx_minhash_new()`, `crpx_count_min_new()` |
| [Store and retrieve keys](#hash-tables) | [hashtable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hashtable.h) | `crpx_hashtable_new()`, `crpx_hashtable_put_string()`, `crpx_hashtable_find()` |
| [Estimate cardinality](#distinct-values) | [hll.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hll.h) | `crpx_hll_new()`, `crpx_hll_add()`, `crpx_hll_estimate_cardinality()` |
| [Store strings and bit sets](#strings-and-bit-sets) | [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h), [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_char_vector_new()`, `crpx_bipartition_new()` |
| [Tabulate and sort](#frequencies-and-quantiles) | [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h), [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_empfreq_new()`, `crpx_argsort_double()`, `crpx_quantile_double()` |
| [Byte and integer hashes](#byte-hashes-and-integer-mixers) | [global/hash_functions_generators.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions_generators.h) | `crpx_fnv_hash64()`, `crpx_hashint_splitmix64()` |
| [Minimise an objective](#simplex-minimisation) | [minimiser_simplex.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimiser_simplex.h) | `crpx_simplex_new()`, `crpx_simplex_init()`, `crpx_simplex_minimise()` |
| [Quasi-random points](#low-discrepancy-numbers) | [quasi_sequence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_sequence.h) | `crpx_quasi_sequence_new()`, `crpx_quasi_sequence_next()` |

## Hash tables

Declare `crpx_hashtable_t table = NULL`. The type is a pointer. Pass the expected item count, a hash seed and `&table` to `crpx_hashtable_new()`. The table copies keys and stores one `uint64_t` per key. For a C string, `crpx_hashtable_put_string()` copies the bytes before the terminating zero. For a binary key, use `crpx_hashtable_put()` with the exact byte count, including any embedded zeros. This complete example updates a taxon count and looks it up.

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

The table uses open addressing. A hash determines which slots to check in turn, and comparing the full keys distinguishes keys with the same hash. Expected lookup time after hashing is constant under well-distributed hashes, with a linear worst case in table capacity. Concurrent readers can share the table between mutations.

## Byte hashes and integer mixers

A hash maps a key to a fixed-width number. Use a byte hash for variable-length keys such as names. For integer keys, a mixer spreads similar inputs over the range of a machine word. Choose the same function and seed whenever two calculations need comparable results.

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

Integer mixers are implemented in `hash_functions_generators.c`, ordinary byte hashes in `hash_bytes.c`, and MetroHash in `hash_metro.c`. The private byte-reading helpers accept unaligned keys and define little-endian key words. Integer seeds passed by address use native byte order and may also be unaligned. For 128-bit hashes, the optional output contains two native `uint64_t` words. Serialise those words explicitly if a persistent file format needs a fixed byte order.

FastHash, MetroHash and SuperFastHash now use the permissively licensed [sources listed in the licence notes](generators.md#original-sources-and-licence-notices). Earlier versions came through a GPL intermediary. In FNV-1 each multiplication precedes the bitwise exclusive OR (XOR). The Mailund-named functions use the public-domain Jenkins one-at-a-time and lookup2 algorithms. The rotating hash was removed because the licence of the adaptation could not be verified.

When migrating stored hashes, check the following changes. FastHash now reads `length / 8` complete words, correcting a previous count of `length * 8`. Fletcher treats its argument as a byte count, sums little-endian 16-bit words modulo 65535 and zero-pads an odd final byte. Jenkins lookup2 uses the correct word offsets and total length. Pearson handles an empty key and shifts 64-bit lanes without integer-promotion errors. The two multiplication mixers now fold the full 128-bit product by addition or XOR. This also changes the convenience 64-bit returns from the 128-bit hashes. The underlying MurmurHash, MetroHash and SipHash 128-bit output words retain their specified values on little-endian hosts. Rebuild stored hashes produced by affected functions.

For ordinary table keys use FastHash or MurmurHash3. SipHash-2-4 accepts a 128-bit key for keyed hashing. FNV supports compatibility with existing tables. Tests of statistical randomness do not establish collision resistance.

## Distinct values

Use HyperLogLog (HLL) to estimate the number of different keys in a stream. For example, adding the same name a hundred times contributes only one distinct name. A sketch stores a fixed number of small counters called registers. The precision parameter controls their number.

Use `crpx_hll_new()` with precision $p$ from 4 to 18 and a seed. Let each worker build its own sketch. Merge them once all workers finish. Use the same hash, seed and precision in each worker. Pass `crpx_hll_estimate_cardinality()` a pointer for the estimated count and optionally one for the relative standard error. For small sets the estimate uses the fraction of empty registers (linear counting). `crpx_hll_serialize()` and `crpx_hll_deserialize()` use a little-endian format. Reuse with `crpx_hll_reset()` or release with `crpx_hll_free()`.

Use `crpx_hll_add()` for bytes or `crpx_hll_add_hash()` for uniformly distributed 64-bit hashes. Retain a table when you need exact keys or counts. The number of registers, `crpx_hll_register_count()`, is $m=2^p$. The typical relative standard error is about $1.04/\sqrt{m}$ in its main range. To estimate a union while preserving both inputs, make an independent copy with `crpx_hll_clone()` and pass it as the destination of `crpx_hll_merge()`. Each register takes the larger of the two values. [Flajolet et al. (2007)](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf) derive the estimator.

## Strings and bit sets

Create an array of strings with `crpx_char_vector_new()`. To build a list of names, use `crpx_char_vector_push()` for each new entry. To change an existing entry, replace its text with `crpx_char_vector_set()` or add a suffix with `crpx_char_vector_append()`. All three copy the supplied text.

Use `crpx_char_vector_size()` to count slots and `crpx_char_vector_length()` to count bytes in one string, excluding its terminating zero. Growing the vector with `crpx_char_vector_resize()` adds empty strings. Shrinking it discards the final entries. Finish reading any string borrowed through `crpx_char_vector_get()` before changing or freeing the vector.

To preserve the original order, make an independent copy with `crpx_char_vector_clone()` before sorting. `crpx_char_vector_sort()` preserves input order among ties and can return the original indices. `crpx_char_vector_select()` copies selected entries and permits repeated indices. Use `crpx_char_vector_equal()` to compare two vectors entry by entry in their current order.

`crpx_char_vector_find()` looks up a string. `crpx_char_vector_remove_empty()` and `crpx_char_vector_deduplicate()` remove empty and repeated entries. Release the vector with `crpx_char_vector_free()`.

A bit set records membership with one bit per observation. In phylogenetics the same bits can describe a bipartition, the two sets of taxa separated by a tree edge. With taxa in order A, B, C, D, the strings `1100` and `0011` represent different sets but the same unrooted split. `crpx_bipartition_equal()` tests set equality and `crpx_bipartition_same_split()` accepts either orientation of the split.

Create a set with `crpx_bipartition_new()` and change membership with `crpx_bipartition_set()`. Keep the same taxon order for both inputs to `crpx_bipartition_combine()`. Either input can also hold the result. Use `crpx_bipartition_get_set_indices()` to export members and `crpx_bipartition_count()` for their number. Operations across all $n$ bits take $O(\lceil n/64\rceil)$ word operations. `crpx_bipartition_words()` gives read-only access to the packed `uint64_t` words, with unused bits set to zero. Resizing or freeing the set invalidates this pointer. Release the set with `crpx_bipartition_free()`.

Two splits can coexist on one unrooted tree when at least one of the four intersections between their sides is empty. Test this with `crpx_bipartition_compatible()`. To store one representation for each split, `crpx_bipartition_canonicalise()` keeps the smaller side, choosing the side without bit zero on ties.

When some taxa are absent, supply a separate bit set of the same width with ones for observed taxa. `crpx_bipartition_same_split_masked()` compares the two splits only on those positions. `crpx_bipartition_canonicalise_masked()` clears absent taxa and keeps the smaller observed side, choosing the side without the first observed taxon on ties. Use distinct objects for the split and the mask.

## Frequencies and quantiles

Use `crpx_empfreq_new()` to count integer observations, optionally supplying an integer weight per observation. The resulting histogram owns its entries, omits zero weights and accepts empty input. Combine two histograms with `crpx_empfreq_merge()`. Count overflow gives an error.

For example, the values `{3, 3, 7}` with weights `{1, 2, 4}` give two distinct values from `crpx_empfreq_size()` and total weight seven from `crpx_empfreq_total()`.

Use `crpx_empfreq_range()` for the smallest and largest observed values and `crpx_empfreq_mode()` for the value with the greatest combined weight. Ties favour the smaller value. Both calls return `CRPX_ERROR_NOT_FOUND` for an empty histogram. If you only need the mode, pass the observations and optional weights directly to `crpx_mode_int64()`.

Use `crpx_argsort_double()` or `crpx_argsort_int64()` to obtain the order of observations while preserving the input array. For example, sorting `{7, 1, 5}` in ascending order gives indices `{1, 2, 0}`. The observation of rank $j$ is `values[indices[j]]` with ranks starting at zero. Equal values keep their input order even in a decreasing sort.

To find just one value at a given rank, `crpx_select_double()` rearranges the input in place. `crpx_quantile_double()` preserves the input and returns the observation at zero-based rank $\min(\lfloor np\rfloor,n-1)$ for a probability $p$ in $[0,1]$. Selection and quantiles accept infinities and reject NaNs. For even sample sizes, the median by this convention is the larger of the two middle values.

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

Use the Nelder–Mead method to search for a local minimum when you can evaluate an objective function but lack derivatives. The simplex is a set of $d+1$ trial points in $d$ dimensions. In two dimensions, for example, it is a triangle.

Pass `crpx_simplex_new()` the dimension, a function that writes a finite objective and returns a status, and a pointer to your parameters. Keep those parameters alive. Initialise with the starting point and one non-zero step per coordinate. The other vertices are one step from the starting point along each axis. The search is unconstrained, so the callback must handle trial points outside the initial simplex. `crpx_simplex_iterate()` performs one Nelder–Mead update. `crpx_simplex_minimise()` stops when both the vertex distances and objective differences from the best point meet their absolute tolerances.

To monitor successive updates, use `crpx_simplex_size()` for the greatest Euclidean distance from the best point to another vertex. The number of coordinates in each point is `crpx_simplex_dimensions()`.

This example minimises a sum of two squared deviations. The minimum is zero at $(2,-1)$. The first tolerance applies to distance in the coordinate plane. The second applies to differences in the sum of squares.

```c
#include <curupixa/core.h>
#include <stdio.h>

static crpx_status squared_error (const double *x, size_t d, void *data, double *value)
{
  const double *target = data;
  *value = 0;
  for (size_t i = 0; i < d; ++i) {
    double diff = x[i] - target[i];
    *value += diff * diff;
  }
  return CRPX_OK;
}

int main (void)
{
  double target[] = {2, -1};
  crpx_simplex *fit = NULL;
  crpx_status s = crpx_simplex_new (2, squared_error, target, &fit);
  /* Start at the origin with a unit step along each axis. */
  if (!s) s = crpx_simplex_init (fit, (double[]){0, 0}, (double[]){1, 1});
  size_t steps;
  if (!s) s = crpx_simplex_minimise (fit, 500, 1e-8, 1e-16, &steps);
  if (!s) {
    const double *best = crpx_simplex_best_point (fit);
    printf ("Minimum near (%.5f, %.5f) after %zu steps\n", best[0], best[1], steps);
  }
  crpx_simplex_free (fit);
  return s != CRPX_OK;
}
```

`CRPX_ERROR_CONVERGENCE` signals an exhausted iteration budget. You can inspect `crpx_simplex_best_value()` and resume the search on the same simplex. Copy the coordinates returned by `crpx_simplex_best_point()` before another update or `crpx_simplex_free()`. If the callback fails, the simplex retains its previous vertices. The $d+1$ vertices take $O(d^2)$ space and a shrink can require $O(d)$ objective evaluations. This direct search finds a local candidate. [Nelder and Mead (1965)](https://doi.org/10.1093/comjnl/7.4.308) describe the simplex method.

## Low-discrepancy numbers

For numerical integration over a unit cube, a low-discrepancy sequence spreads successive points across the domain. Choose Halton, reverse Halton or Sobol and the dimension with `crpx_quasi_sequence_new()`. Each call to `crpx_quasi_sequence_next()` writes one point into the supplied array. The first point has index 1 by default. Use `crpx_quasi_sequence_seek()` to select any index from 0 (the origin) to $2^{53}-1$.

Halton uses distinct prime bases for up to 2048 dimensions. Sobol uses the Bratley–Fox direction numbers for up to eight. Higher dimensions return an error. Both sequences are unscrambled. Halton projections can correlate in high dimensions, and error estimates based on random scrambling require a separate randomisation procedure.

The [Runtime sequences](generators.md#randomised-sequences) also support random slopes.

- [Bratley and Fox (1988)](https://doi.org/10.1145/42288.214372). Sobol direction numbers.

## Set and frequency sketches

Use a sketch when you can trade exact counts for smaller storage. Represent each key by the same uniformly distributed 64-bit hash in every dataset. For example, canonicalise splits in the same taxon order before hashing. Each mutable sketch belongs to one worker. Constructors return owned objects with matching destructors `crpx_sketch_free()`, `crpx_minhash_free()` and `crpx_count_min_free()`.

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

To retain the $k$ smallest distinct hashes (bottom-$k$ sampling), pass `UINT64_MAX` as the threshold. To retain all hashes at or below a threshold, pass `SIZE_MAX` as the capacity. The sorted sample accumulates repeated weights. Rejecting a high hash takes constant time. Inserting a retained hash can shift $O(k)$ entries. For an unrestricted sample the total insertion time can grow quadratically. `crpx_sketch_hashes()` borrows the keys until mutation or destruction.

`crpx_sketch_compare()` merges samples in linear time, applying the smaller threshold and keeping at most the smaller capacity of distinct keys from the union. It returns the sampled intersection and union counts and the following ratios. A zero denominator gives NaN. Estimates from small overlaps can be noisy.

| Statistic | Calculation on retained keys |
| --- | --- |
| Jaccard similarity | Number of shared keys divided by the number of keys in the union |
| Containment | Number of shared keys divided by the size of each sample in turn |
| Cosine similarity | Dot product of the two weight vectors divided by the product of their Euclidean norms |
| Weighted Jaccard similarity | Sum of the smaller weights for each key divided by the sum of the larger weights, treating missing keys as zero |

Probability Jaccard is the probability that two weighted sets select the same key using shared random draws. Supply `crpx_minhash_add()` with the complete positive weight for each key. In each of $m$ independent trials, select the key with the smallest seeded exponential draw divided by its weight. Repeated keys therefore retain their largest weight. `crpx_minhash_similarity()` gives the fraction of matching winners for two non-empty sketches with the same seed and width. Equal weights give ordinary MinHash. ProbMinHash2 generates exponential times in increasing order and permutes their coordinates. Curupixá stores the maximum of the current winning values in a tree, so an update can stop when no remaining draw can improve a coordinate. Storage is linear in width $m$. Visiting $v$ coordinates costs at most $O(1+v\log(m+1))$ work, including restoration of the permutation.

For an upper bound on each key’s frequency, use a Count-Min sketch, an array with a chosen number of rows (depth) and columns (width). `crpx_count_min_add()` increments one hashed counter per row. `crpx_count_min_get()` returns the minimum across rows, an upper bound because collisions add positive counts. Cost is linear in depth and storage is width times depth counters. For distinct counts feed the same full stream to `crpx_hll_add_hash()` before subsampling.

- [Broder (1997)](https://doi.org/10.1109/SEQUEN.1997.666900) describes resemblance and containment.
- [Ertl (2022)](https://doi.org/10.1109/TKDE.2020.3021176) discusses exponential races and accelerated ProbMinHash variants.
- [Cormode and Muthukrishnan (2005)](https://doi.org/10.1016/j.jalgor.2003.12.001) describe Count-Min frequency estimates.
