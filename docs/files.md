# Files and byte strings

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use a stream for sequential access, a rolling hash for successive windows and a suffix index for repeated queries on the same bytes. For FASTA, NEXUS, GFF3 and biological alphabets see [sequences and annotations](sequences.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Raw and compressed streams](#compressed-streams) | [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_file_open()`, `crpx_file_getline()` |
| [Sliding windows](#sliding-windows) | [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h) | `crpx_rolling_hash_new()`, `crpx_rolling_hash_reset()` |
| [Index or compare strings](#substring-and-edit-distance) | [suffix_tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/suffix_tree.h), [lowlevel_algorithms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/lowlevel_algorithms.h) | `crpx_suffix_index_find()`, `crpx_levenshtein_distance()` |

## Compressed streams

Open one handle per worker with `crpx_file_open()`. To limit memory or choose a thread budget see [codec workers and memory](#codec-workers-and-memory). In automatic mode, reads use the file signature and writes use the suffix. Check [codec support](build-systems.md#optional-codecs) before requesting gzip, bzip2, XZ or Zstandard (.zst or .zstd, CRPX_FILE_ZSTD, libzstd ≥ 1.4 via pkg-config in CMake). Zstandard writes include a frame checksum. Unavailable formats fail before file creation. Explicit formats require matching headers.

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

### Codec workers and memory

`crpx_file_open_with_options()` copies a `crpx_file_options` structure at open. Passing `NULL` or setting all fields to zero gives the serial behaviour of `crpx_file_open()`. The thread ceiling includes the caller. Zero and one select serial execution. A request above `CRPX_FILE_MAX_THREADS` (16,384) fails with `CRPX_ERROR_OUT_OF_RANGE` before opening the file. With a budget of at least two, the codec can run up to `threads - 1` background workers for the handle. Each application worker still owns its stream and line buffer. When processing many files concurrently, count these codec workers in the application budget.

```c
#include <curupixa/file_compression.h>

crpx_status write_zstd (const char *path, const void *data, size_t size, unsigned threads)
{
  /* The caller sets a per-file budget. Limit frame history to 2 MiB. */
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

Zstandard uses the codec's default window when `zstd_window_log` is zero. Invalid window settings return `CRPX_ERROR_OUT_OF_RANGE` before creating output. Reading a frame with a window above the configured limit returns `CRPX_ERROR_IO`. Worker queues, dictionaries and auxiliary buffers also contribute to memory use. The window controls the history distance only.

- [liblzma stream options](https://tukaani.org/xz/liblzma/structlzma__mt.html) describe the block buffers and separate memory limits for threaded and serial decoding.
- [Zstandard API manual](https://facebook.github.io/zstd/zstd_manual.html) describes worker jobs, frame windows and completion of asynchronous writes.

### Choosing a stream budget

The [measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/codec-workers.tsv) record median wall time over three complete transfers, including open and close. Each read verifies the bytes. The [driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/codec-workers.c) repeats one fixed-seed 1 MiB DNA block to 64 MiB and uses its first 128 KiB for the small case. Each read comparison uses the same stream recorded with the largest requested budget. Per-process peak RSS includes codec buffers and input data. The allocation columns count only Core's direct `calloc` requests.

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

`rolling_hash.h` provides a seeded polynomial hash for arbitrary byte windows, including embedded zero bytes. It computes the first window in linear time and updates successive windows in constant time. It borrows the input; keep the bytes unchanged until reset or destruction. Hashes are non-cryptographic.

Allocate an iterator with `crpx_rolling_hash_new()`. Set the byte range with `crpx_rolling_hash_reset()` and read a hash and starting offset with `crpx_rolling_hash_next()` until it returns `CRPX_ERROR_NOT_FOUND`. Verify candidate matches against the original bytes. Release the iterator with `crpx_rolling_hash_free()`.

## Substring and edit distance

For repeated substring queries use the `crpx_suffix_index_*` functions in `suffix_tree.h`. Build an immutable index with `crpx_suffix_index_new()`. It copies the input bytes and constructs a suffix array and longest-common-prefix table in $O(n\log^2 n)$ time and linear memory. Concurrent queries can share the index.

`crpx_suffix_index_find()` returns a range in suffix order. Use `crpx_suffix_index_position()` to recover byte offsets, `crpx_suffix_index_lcp()` for common prefixes and `crpx_suffix_index_longest_repeat()` for repeated substrings, including overlaps.

For one literal search use `crpx_string_last_substring()` or `crpx_string_common_prefix()`. `crpx_levenshtein_distance()` compares byte sequences with explicit substitution and insertion/deletion costs. Set `free_ends` to allow trailing overhangs. Dynamic programming takes $O(nm)$ work and $O(\min(n,m))$ memory.

Release the index with `crpx_suffix_index_free()`. See [algorithm sources](references.md) for the suffix array and edit distance references.
