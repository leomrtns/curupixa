# Files and byte strings

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use a stream for sequential access, a rolling hash for successive windows and a suffix index for repeated queries on the same bytes. For FASTA, NEXUS, GFF3 and biological alphabets see [sequences and annotations](sequences.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Raw and compressed streams](#compressed-streams) | [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_file_open()`, `crpx_file_getline()` |
| [Sliding windows](#sliding-windows) | [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h) | `crpx_rolling_hash_new()`, `crpx_rolling_hash_reset()` |
| [Index or compare strings](#substring-and-edit-distance) | [suffix_tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/suffix_tree.h), [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) | `crpx_suffix_index_find()`, `crpx_levenshtein_distance()` |

## Compressed streams

Use `crpx_file_open()` with mode `"r"` to read or `"w"` to write. Give each worker its own handle. With `CRPX_FILE_AUTO`, Curupixá detects compression from the file signature on input and the suffix on output (`.gz`, `.bz2`, `.xz`, `.zst` or `.zstd`). When you specify a compression format for reading, the file header must match. Check [thread and memory limits](#codec-workers-and-memory) when processing large files.

A codec is the library that compresses and decompresses the bytes. Check [codec support](build-systems.md#optional-codecs) for gzip, bzip2, XZ or Zstandard. With CMake, Zstandard (`CRPX_FILE_ZSTD`) requires libzstd ≥ 1.4 via pkg-config. Curupixá includes a checksum in each Zstandard frame it writes. An unavailable compression format gives `CRPX_ERROR_UNSUPPORTED` before file creation.

Compressed readers process concatenated members and allow standard XZ padding. Read to the end of the file (EOF) and check every read and close status to detect truncation or trailing garbage. Closing early leaves the remaining bytes unchecked. Once a backend fails, closing the handle also reports failure.

Use `crpx_file_read()` and `crpx_file_write()` for byte buffers or `crpx_file_getline()` for lines. `crpx_file_close()` releases the stream. The API distinguishes EOF, I/O errors and allocation failures.

Use `crpx_file_format_available()` to check a codec before starting. In this example `crpx_file_getline()` grows the line buffer as needed. A final line without a newline still counts.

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

### Codec workers and memory

`crpx_file_open_with_options()` copies a `crpx_file_options` structure at open. Passing `NULL` or setting all fields to zero gives the serial behaviour of `crpx_file_open()`. The per-file thread limit includes the caller. Zero and one select serial execution. A request above `CRPX_FILE_MAX_THREADS` (16,384) fails with `CRPX_ERROR_OUT_OF_RANGE` before opening the file. With a budget of at least two, the codec can run up to `threads - 1` background workers for the handle. Each application worker still owns its stream and line buffer. When processing many files concurrently, count these codec workers in the application budget.

```c
#include <curupixa/file_compression.h>

crpx_status write_zstd (const char *path, const void *data, size_t size, unsigned threads)
{
  /* Limit the history of each compressed frame to 2^21 bytes (2 MiB). */
  crpx_file_options options = {threads, 0, 21};
  crpx_file *file;
  crpx_status status = crpx_file_open_with_options (path, "w", CRPX_FILE_ZSTD, &options, &file);
  if (status != CRPX_OK) return status;
  status = crpx_file_write (file, data, size);

  /* Closing drains pending work and writes the checksum. Always check its result. */
  crpx_status closed = crpx_file_close (file);
  return status != CRPX_OK ? status : closed;
}
```

`crpx_file_thread_limit(file)` gives the configured ceiling after any reduction at open. Curupixá reports a warning when the codec, build or budget requires a lower ceiling. The actual number of workers depends on the stream. Codec workers are independent of the OpenMP build option. Keep the handle open across successive writes to reuse the codec state. These calls preserve the original byte sequence on decompression. Compression ratio and compressed bytes can vary with the worker count.

| Codec | Parallel operation | Memory control |
| --- | --- | --- |
| XZ | Writes with liblzma ≥ 5.2 and reads with liblzma ≥ 5.4, subject to build support | `xz_memory_limit` in bytes applies to the encoder estimate or the decoder limit |
| Zstandard | Writes with a multithreading-enabled libzstd | `zstd_window_log` limits per-frame history to $2^b$ bytes for a value $b$ within the codec's range |
| Raw, gzip and bzip2 | Each stream runs serially | Both codec-specific fields are ignored |

XZ uses preset 6 and CRC64. The writer selects the largest requested worker count that fits liblzma's workspace estimate and falls back to serial if necessary. A zero memory setting allows a 512 MiB threading budget and retains the unrestricted serial decoder default. A positive setting also caps the serial decoder. XZ reports `CRPX_ERROR_OUT_OF_RANGE` if the encoder estimate exceeds the budget even with serial operation or a block exceeds the decoder limit. Parallel decoding requires several blocks with their sizes in the block headers. Concatenated streams are processed in order.

The Zstandard window limits how far back in the frame the codec can look for matching bytes. Zstandard uses the codec's default window when `zstd_window_log` is zero. Invalid window settings return `CRPX_ERROR_OUT_OF_RANGE` before creating output. Reading a frame with a window above the configured limit returns `CRPX_ERROR_IO`. Worker queues, dictionaries and auxiliary buffers also contribute to memory use. The window controls the history distance only.

- [liblzma stream options](https://tukaani.org/xz/liblzma/structlzma__mt.html) describe the block buffers and separate memory limits for threaded and serial decoding.
- [Zstandard API manual](https://facebook.github.io/zstd/zstd_manual.html) describes worker jobs, frame windows and completion of asynchronous writes.

### Choosing a stream budget

The [measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/codec-workers.tsv) record median wall time over three complete transfers, including open and close. Each read verifies the bytes. The [driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/codec-workers.c) repeats one fixed-seed 1 MiB DNA block to 64 MiB and uses its first 128 KiB for the small case. Each read comparison uses the same stream recorded with the largest requested budget. Peak resident set size (RSS) measures the maximum physical memory occupied by the process, including codec buffers and input data. The allocation columns count only Core's direct `calloc` requests.

Writing 128 KiB was fastest serially with both codecs. For 64 MiB, increasing the XZ thread budget from one to four reduced write time from 56.4 to 21.1 s. Peak RSS rose from 94 to 346 MiB, and the extra block boundaries increased output from 297,588 to 873,200 bytes. Requesting eight threads still gave an XZ write ceiling of four under the default memory budget. The same four-thread request slowed XZ reading from 39 to 67 ms and Zstandard writing from 34 to 43 ms. Prefer serial operation for short streams and for this highly repetitive Zstandard input.

The tests ran on a shared AMD EPYC 9V74 host with a four-CPU quota, GCC 14.2, liblzma 5.8.1 and libzstd 1.5.7. The data are highly repetitive, so measure representative input before setting application defaults. To replay on Linux with the codec development libraries installed, run from the repository root using a new temporary output path.

```sh
B=build/codec-bench
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
  -DCURUPIXA_BUILD_PHYLOGENETICS=OFF -DCURUPIXA_ENABLE_BZIP2=ON \
  -DCURUPIXA_ENABLE_ZLIB=ON -DCURUPIXA_ENABLE_ZSTD=ON -DCURUPIXA_ENABLE_LZMA=ON
cmake --build "$B" --target curupixa_core
cc -std=c17 -O3 -Iinclude benchmarks/codec-workers.c "$B/libcurupixa_core.a" \
  -Wl,--wrap=calloc -llzma -lzstd -lz -lbz2 -o "$B/codec-workers"
"$B/codec-workers" "$B/tmp-stream" > "$B/codec-workers.tsv"
```

## Sliding windows

A sliding window is a fixed number of consecutive bytes. For example, the three-byte windows of `abcde` are `abc`, `bcd` and `cde`. Use the seeded polynomial hash in `rolling_hash.h` to compare windows, including ones containing zero bytes. Computing the first hash takes linear time in the window length. Each shift by one byte costs constant time. The iterator borrows the input, so keep the bytes unchanged until reset or destruction. These hashes serve as non-cryptographic filters.

Allocate an iterator with `crpx_rolling_hash_new()`. Set the byte range with `crpx_rolling_hash_reset()` and read a hash and starting offset with `crpx_rolling_hash_next()` until it returns `CRPX_ERROR_NOT_FOUND`. Verify candidate matches against the original bytes. Release the iterator with `crpx_rolling_hash_free()`.

## Substring and edit distance

To align ordered observations with separate costs for opening and extending a gap, see [affine alignment](affine.md).

For repeated substring queries use the `crpx_suffix_index_*` functions in `suffix_tree.h`. Build an immutable index with `crpx_suffix_index_new()`. This copies the input and sorts the starting positions of its suffixes by the byte strings they introduce. Building the resulting suffix array and a table of common prefix lengths takes $O(n\log^2 n)$ time and linear memory. Concurrent queries can share the index.

`crpx_suffix_index_find()` returns a range in suffix order. Use `crpx_suffix_index_position()` to recover byte offsets, `crpx_suffix_index_lcp()` for common prefixes and `crpx_suffix_index_longest_repeat()` for repeated substrings, including overlaps.

For instance, `ana` occurs twice in `banana`. The suffix `ana` sorts before `anana`, so the result lists zero-based byte positions 3 and 1 in that order.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  crpx_suffix_index *index = NULL;
  crpx_status s = crpx_suffix_index_new ("banana", 6, &index);
  size_t first, count;
  if (!s) s = crpx_suffix_index_find (index, "ana", 3, &first, &count);
  /* Translate each matching rank into an offset in the original string. */
  for (size_t i = 0; !s && i < count; ++i) {
    size_t offset;
    s = crpx_suffix_index_position (index, first + i, &offset);
    if (!s) printf ("%zu\n", offset);
  }
  crpx_suffix_index_free (index);
  return s != CRPX_OK;
}
```

For a single search, use `crpx_string_last_substring()` to locate the last occurrence of a substring or `crpx_string_common_prefix()` to measure a shared prefix. `crpx_levenshtein_distance()` compares byte sequences with explicit substitution and insertion/deletion costs. Set `free_ends` to ignore any unmatched suffix after one sequence ends. For byte strings of lengths $n$ and $m$, dynamic programming takes $O(nm)$ work and $O(\min(n,m))$ memory.

Release the index with `crpx_suffix_index_free()`. See [algorithm sources](references.md) for the suffix array and edit distance references.
