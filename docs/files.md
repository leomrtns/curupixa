# Files and byte strings

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use a stream for sequential access, a rolling hash for successive windows and a suffix index for repeated queries on the same bytes. For FASTA, NEXUS, GFF3 and biological alphabets see [sequences and annotations](sequences.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Raw and compressed streams](#compressed-streams) | [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_file_open()`, `crpx_file_getline()` |
| [Sliding windows](#sliding-windows) | [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h) | `crpx_rolling_hash_new()`, `crpx_rolling_hash_reset()` |
| [Index or compare strings](#substring-and-edit-distance) | [suffix_tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/suffix_tree.h), [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) | `crpx_suffix_index_find()`, `crpx_levenshtein_distance()` |

## Compressed streams

Open one handle per worker with `crpx_file_open()`. In automatic mode, reads use the file signature and writes use the suffix. Check [codec support](build-systems.md#optional-codecs) before requesting gzip, bzip2, XZ or Zstandard (.zst or .zstd, CRPX_FILE_ZSTD, libzstd ≥ 1.4 via pkg-config in CMake). Zstandard writes include a frame checksum. Unavailable formats fail before file creation. Explicit formats require matching headers.

Compressed readers process concatenated members and allow standard XZ padding. Read to EOF and check every read and close status to detect truncation or trailing garbage. Closing early leaves the remaining bytes unchecked. Once a backend fails, closing the handle also reports failure.

Use `crpx_file_read()` and `crpx_file_write()` for byte buffers or `crpx_file_getline()` for lines. `crpx_file_close()` releases the stream. The API distinguishes EOF, I/O errors and allocation failures.

Use `crpx_file_format_available()` to check a codec before starting.

```c
#include <curupixa/core.h>
#include <stdlib.h>

crpx_status count_lines (const char *path, size_t *out)
{
  crpx_file *file = NULL;
  crpx_status status = crpx_file_open (path, "r", CRPX_FILE_AUTO, &file);
  if (status != CRPX_OK) return status;
  char *line = NULL;
  size_t capacity = 0, length, count = 0;
  while ((status = crpx_file_getline (file, &line, &capacity, &length)) == CRPX_OK)
    ++count;
  free (line);  /* The caller owns the reusable line buffer. */
  crpx_status closed = crpx_file_close (file);
  if (status != CRPX_ERROR_NOT_FOUND) return status;  /* Only clean EOF is expected. */
  if (closed == CRPX_OK) *out = count;
  return closed;
}
```

## Sliding windows

`rolling_hash.h` provides a seeded polynomial hash for arbitrary byte windows, including embedded zero bytes. It computes the first window in linear time and updates successive windows in constant time. It borrows the input; keep the bytes unchanged until reset or destruction. Hashes are non-cryptographic.

Allocate an iterator with `crpx_rolling_hash_new()`. Set the byte range with `crpx_rolling_hash_reset()` and read a hash and starting offset with `crpx_rolling_hash_next()` until it returns `CRPX_ERROR_NOT_FOUND`. Verify candidate matches against the original bytes. Release the iterator with `crpx_rolling_hash_free()`.

## Substring and edit distance

For repeated substring queries use the `crpx_suffix_index_*` functions in `suffix_tree.h`. Build an immutable index with `crpx_suffix_index_new()`. It copies the input bytes and constructs a suffix array and longest-common-prefix table in $O(n\log^2 n)$ time and linear memory. Concurrent queries can share the index.

`crpx_suffix_index_find()` returns a range in suffix order. Use `crpx_suffix_index_position()` to recover byte offsets, `crpx_suffix_index_lcp()` for common prefixes and `crpx_suffix_index_longest_repeat()` for repeated substrings, including overlaps.

For one literal search use `crpx_string_last_substring()` or `crpx_string_common_prefix()`. `crpx_levenshtein_distance()` compares byte sequences with explicit substitution and insertion/deletion costs. Set `free_ends` to allow trailing overhangs. Dynamic programming takes $O(nm)$ work and $O(\min(n,m))$ memory.

Release the index with `crpx_suffix_index_free()`. See [algorithm sources](references.md) for the suffix array and edit distance references.
