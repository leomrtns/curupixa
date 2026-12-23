# Hash tables, containers and statistics

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use these utilities directly on bytes, arrays and callback functions. For byte hash functions see [hashes and integer mixers](runtime.md#byte-hashes-and-integer-mixers). For probability distributions, regression and empirical Bayes see [core](core.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Store and retrieve keys](#hash-tables) | [hashtable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hashtable.h) | `crpx_hashtable_new()`, `crpx_hashtable_put_string()`, `crpx_hashtable_find()` |
| [Estimate cardinality](#distinct-values) | [hll.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hll.h) | `crpx_hll_new()`, `crpx_hll_add()`, `crpx_hll_estimate()` |
| [Store strings and bit sets](#strings-and-bit-sets) | [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h), [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_char_vector_new()`, `crpx_bipartition_new()` |
| [Tabulate and rank](#frequencies-and-quantiles) | [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h), [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_empfreq_new()`, `crpx_rank_double()`, `crpx_quantile_double()` |
| [Enumerate subsets](#permutations-and-combinations) | [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()`, `crpx_index_combination_new()` |
| [Minimise an objective](#simplex-minimisation) | [minimiser_simplex.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/minimiser_simplex.h) | `crpx_simplex_new()`, `crpx_simplex_initialise()`, `crpx_simplex_run()` |
| [Quasi-random points](#low-discrepancy-numbers) | [quasi_sequence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_sequence.h), [quasi_random.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_random.h) | `crpx_quasi_sequence_new()`, `crpx_quasi_sequence_next()` |

## Hash tables

A `crpx_hashtable_t` is already a pointer. Give `crpx_hashtable_new()` the expected item count, a deterministic hash seed and its address. The table copies keys and stores one `uint64_t` per key. Use the string calls for C strings or the byte calls with an explicit length for binary data, including embedded zeros. This complete example updates a taxon count and looks it up.

```c
#include <curupixa/phylogenetics.h>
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

The output is `oak = 5, keys = 1`. With `crpx_hashtable_get_string()` or `crpx_hashtable_get()`, a missing key returns `CRPX_ERROR_NOT_FOUND`. Use `crpx_hashtable_find()` for an expected miss. Start a `size_t cursor` at zero for `crpx_hashtable_next()`. Each successful step borrows the key until the next mutation. `CRPX_ERROR_NOT_FOUND` marks the end. Remove one entry with `crpx_hashtable_remove(table, "oak", 3)` or empty the table with `crpx_hashtable_clear()`.

Open addressing uses the hash to choose a probe sequence and compares keys to distinguish collisions. Expected lookup time after hashing is constant under well-distributed hashes, with a linear worst case in table capacity. Concurrent readers can share the table between mutations.

## Distinct values

Use `crpx_hll_new()` with precision $p$ from 4 to 18 and a seed. Build a sketch per worker and merge after synchronisation. Use the same hash, seed and precision in each worker. `crpx_hll_estimate()` includes linear counting at small cardinalities. `crpx_hll_serialize()` and `crpx_hll_deserialize()` use a little-endian format. Reuse with `crpx_hll_reset()` or release with `crpx_hll_free()`.

Use `crpx_hll_add()` for bytes or `crpx_hll_add_hash()` for uniformly distributed 64-bit hashes. Retain a table when you need exact keys or counts. HyperLogLog uses $m=2^p$ registers and has typical relative standard error about $1.04/\sqrt{m}$ in its main range. `crpx_hll_merge()` combines compatible sketches by register maxima. [Flajolet et al. (2007)](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf) derive the estimator.

## Strings and bit sets

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_bipartition_new()`, `crpx_bipartition_combine()`, `crpx_bipartition_canonicalise()`, `crpx_bipartition_words()` | Packed uint64_t sets, zero padding, alias-safe bit operations. An unrooted split equals its complement; compatibility requires one empty intersection. Canonicalisation chooses the smaller side and clears bit zero on ties. Borrowed words last until resize/free. |
| [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h) | `crpx_char_vector_new()`, `crpx_char_vector_set()`, `crpx_char_vector_select()`, `crpx_char_vector_sort()`, `crpx_char_vector_deduplicate()` | Owns strings; empty slots read as empty strings. Selection may repeat indices and copies them. Sort ties preserve input order and can return old indices. Borrowed strings require no mutation until the reader finishes. |

Use `crpx_char_vector_push()` to append a copied string and `crpx_char_vector_get()` to borrow one. Free the vector with `crpx_char_vector_free()`. A bipartition stores membership by taxon index. Give both sets the same index order, then use `crpx_bipartition_set()`, `crpx_bipartition_same_split()` or `crpx_bipartition_compatible()`. Operations across all words cost $O(\lceil n/64\rceil)$. Release with `crpx_bipartition_free()`.

`crpx_char_vector_find()` looks up a string. `crpx_char_vector_remove_empty()` and `crpx_char_vector_deduplicate()` remove gaps and repeated entries. For bit sets, `crpx_bipartition_equal()` tests literal equality. `crpx_bipartition_same_split()` also accepts complements. Use `crpx_bipartition_indices()` to export members and `crpx_bipartition_count()` for their number.

## Frequencies and quantiles

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h) | `crpx_empfreq_new()`, `crpx_empfreq_merge()`, `crpx_empfreq_mode()`; `crpx_rank_double()` | Owns weighted histograms, omits zero weights and permits empty input. Frequency ties choose the smaller value; ranks break ties by original index. Count overflow is reported; an empty mode has no result. |
| [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_select_double()`, `crpx_quantile_double()`, `crpx_quantile_vector_double()` | Selection rearranges its input; quantiles copy it. Quantiles use rank min(floor(n*p),n-1), without interpolation. NaNs are rejected and infinities allowed. These are order statistics, not a fitted probability distribution. |

```c
#include <curupixa/phylogenetics.h>

crpx_status upper_median (double *out)
{
  const double values[] = {7, 1, 5, 3};
  /* Zero-based rank 2 gives 5. The input order is preserved. */
  return crpx_quantile_double (values, 4, 0.5, out);
}
```

Inspect bins with `crpx_empfreq_entries()`, sort them with `crpx_empfreq_sort()` and release with `crpx_empfreq_free()`. For several probabilities pass an array to `crpx_quantile_vector_double()`. See [selection references](references.md#selection-and-quantiles).

## Permutations and combinations

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()` / `crpx_index_permutation_free()`; `crpx_index_combination_new()` / `crpx_index_combination_free()` | Worker-owned mutable permutations and k-subsets retain their context. Reset/next/prev traverse deterministic orders; ordinary iterator exhaustion and validity predicates are not errors. Checked mutation functions validate bounds; the explicitly unchecked swap requires caller validation. |

Create a [context](runtime.md) for these objects. `crpx_index_permutation_reset()` restores the starting permutation. Use `crpx_index_permutation_next()` to advance and `crpx_index_permutation_inverse()` to undo a reordering. For subsets use `crpx_index_combination_reset_first()` and `crpx_index_combination_next()`. Enumerating all $k$-subsets visits $\binom nk$ combinations.

## Simplex minimisation

Pass `crpx_simplex_new()` the dimension, a function that writes a finite objective and returns a status, and a pointer to your parameters. Keep those parameters alive. Initialise with the starting point and one step per coordinate. `crpx_simplex_iterate()` performs one Nelder–Mead update. `crpx_simplex_run()` stops when both the vertex distances and objective differences from the best point meet their absolute tolerances.

`CRPX_ERROR_CONVERGENCE` signals an exhausted iteration budget. Inspect `crpx_simplex_best_value()` and copy the borrowed `crpx_simplex_best_point()` before `crpx_simplex_free()`. A failed callback leaves the iteration uncommitted. The $d+1$ vertices take $O(d^2)$ space and a shrink can require $O(d)$ objective evaluations. This direct search finds a local candidate. [Nelder and Mead (1965)](https://doi.org/10.1093/comjnl/7.4.308) describe the simplex method.

## Low-discrepancy numbers

`quasi_sequence.h` provides deterministic, seekable Halton, reverse Halton and Sobol sequences in the lower library. No random context is required. `crpx_quasi_sequence_new()` chooses the kind and dimension; `crpx_quasi_sequence_seek()` sets the next point index; `crpx_quasi_sequence_next()` writes one point into a supplied array. The default first point has index 1; seek to 0 to include the origin. Indices run through 2^53-1.

Halton uses distinct prime bases for up to 2048 dimensions; Sobol uses the Bratley–Fox direction numbers for up to eight dimensions. Unsupported dimensions return an error rather than repeating coordinates. These are unscrambled sequences: high-dimensional Halton projections can correlate, and there is no scrambled-QMC error estimate.

The context-based sequence API uses `crpx_quasi_random_next_additive()` for independent random slopes, `crpx_quasi_random_next_reverse_halton()` for the reversed-digit construction, and `crpx_quasi_random_next_halton_reversed_coordinates()` for standard Halton with reversed coordinate order. These names replace the misleading Korobov/original labels without changing point laws. `crpx_quasi_random_randomise()` draws new slopes and resets the point/iteration; it is not the deterministic rewind available through `quasi_sequence.h`. Operations return `crpx_status` and preserve context logging; callers should check that status.

- [Bratley and Fox (1988)](https://doi.org/10.1145/42288.214372). Sobol direction numbers.
