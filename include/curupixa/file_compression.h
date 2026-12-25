/* Reimplementation of biomcmc-lib file_compression (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file file_compression.h
   \brief Read and write raw or optionally compressed streams through a common interface. */
#ifndef CURUPIXA_FILE_COMPRESSION_H
#define CURUPIXA_FILE_COMPRESSION_H
#include <stddef.h>
#include <stdint.h>
#include "status.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_file crpx_file;
typedef enum { CRPX_FILE_AUTO, CRPX_FILE_RAW, CRPX_FILE_GZIP, CRPX_FILE_BZIP2, CRPX_FILE_XZ, CRPX_FILE_ZSTD } crpx_file_format;
/* mode is "r" or "w". Read AUTO detects magic bytes, write AUTO uses suffix (.gz, .bz2, .xz, .zst or .zstd). Unavailable compression returns UNSUPPORTED before creating
   output. Each handle belongs to one worker. Compressed readers process concatenated members and reject truncated streams and trailing
   garbage when read to EOF. XZ permits standard stream padding. Explicit compression formats require valid headers. No shell commands,
   process exit or global error state. */
crpx_status crpx_file_open (const char *path, const char *mode, crpx_file_format format, crpx_file **out);
/*! Maximum accepted thread budget, including the caller. Larger values return CRPX_ERROR_OUT_OF_RANGE. */
#define CRPX_FILE_MAX_THREADS 16384U
/*! Per-stream resource limits. Use {0} for the serial defaults of crpx_file_open(). Threads include the
   caller. Codec-specific fields apply only to the detected or selected format. */
typedef struct {
  unsigned threads;          /**< 0 or 1 for serial, otherwise up to threads-1 background workers. */
  uint64_t xz_memory_limit;   /**< Bytes for decoder or estimated encoder workspace. Zero uses defaults. */
  unsigned zstd_window_log;   /**< Base-2 log of the maximum frame window in bytes. Zero uses codec defaults. */
} crpx_file_options;
/*! Options are copied. XZ can use workers for encoding and eligible multi-block decoding, Zstandard for
   encoding. Unsupported parallel requests run serially with a warning. For XZ the default threaded budget
   is 512 MiB. Decoding can use a larger serial dictionary unless xz_memory_limit is set. The Zstandard
   window bounds history per frame, excluding auxiliary buffers. Check every read/write and close. */
crpx_status crpx_file_open_with_options (const char *path, const char *mode, crpx_file_format format,
                                          const crpx_file_options *options, crpx_file **out);
/*! Configured thread ceiling including the caller after fallback. Actual use can be lower. Zero for NULL. */
unsigned crpx_file_thread_limit (const crpx_file *file);
/* Close always destroys the handle, also on I/O failure. */
crpx_status crpx_file_close (crpx_file *file);
crpx_status crpx_file_read (crpx_file *file, void *buffer, size_t capacity, size_t *read_size);
crpx_status crpx_file_write (crpx_file *file, const void *buffer, size_t length);
/* Grow caller-owned *line (initially NULL, *capacity=0); includes newline and a terminating NUL. NOT_FOUND denotes clean EOF without an error callback, distinct from
   IO failure. The caller frees *line. A read/allocation error may consume part of the input. */
crpx_status crpx_file_getline (crpx_file *file, char **line, size_t *capacity, size_t *length);
crpx_file_format crpx_file_get_format (const crpx_file *file);
int crpx_file_format_available (crpx_file_format format);

#ifdef __cplusplus
}
#endif
#endif
