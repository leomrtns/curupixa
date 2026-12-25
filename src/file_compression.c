/* Reimplementation of biomcmc-lib file_compression (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Read and write raw or optionally compressed streams through a common interface. */
#include "file_compression.h"
#include "config.h"
#include <limits.h>
#ifdef HAVE_ZSTD
#include <zstd.h>
#endif
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef HAVE_ZLIB
#include <zlib.h>
#endif
#ifdef HAVE_BZIP2
#include <bzlib.h>
#endif
#ifdef HAVE_LZMA
#include <lzma.h>
#endif

struct crpx_file {
  crpx_file_format format;
  crpx_file_options options;
  unsigned thread_limit;
  bool writing, input_eof, read_finished, member_end, codec_initialised;
  crpx_status failure;
  FILE *raw;
#ifdef HAVE_ZSTD
  ZSTD_CCtx *encoder;
  ZSTD_DCtx *decoder;
#endif
#ifdef HAVE_ZLIB
  z_stream gzip;
#endif
#ifdef HAVE_BZIP2
  bz_stream bzip2;
#endif
#ifdef HAVE_LZMA
  lzma_stream xz;
#endif
  unsigned char input[8192], lines[8192];
  size_t input_position, input_size, line_position, line_size;
};

int
crpx_file_format_available (crpx_file_format format)
{
  switch (format) {
#ifdef HAVE_ZSTD
  case CRPX_FILE_ZSTD:
#endif
  case CRPX_FILE_AUTO:
  case CRPX_FILE_RAW:
    return 1;
#ifdef HAVE_ZLIB
  case CRPX_FILE_GZIP:
    return 1;
#endif
#ifdef HAVE_BZIP2
  case CRPX_FILE_BZIP2:
    return 1;
#endif
#ifdef HAVE_LZMA
  case CRPX_FILE_XZ:
    return 1;
#endif
  default:
    return 0;
  }
}

static int
has_suffix (const char *text, const char *suffix)
{
  size_t a = strlen (text), b = strlen (suffix);
  return a >= b && !strcmp (text + a - b, suffix);
}

#ifdef HAVE_ZSTD
static crpx_status
initialise_zstd (crpx_file *file)
{
  /* A frame window limits the decoder's history. Additional job buffers depend on the encoder. */
  unsigned window = file->options.zstd_window_log;
  if (window) {
    ZSTD_bounds bounds =
        file->writing ? ZSTD_cParam_getBounds (ZSTD_c_windowLog) : ZSTD_dParam_getBounds (ZSTD_d_windowLogMax);
    if (ZSTD_isError (bounds.error) || window > INT_MAX || (int)window < bounds.lowerBound ||
        (int)window > bounds.upperBound)
      return CRPX_ERROR_OUT_OF_RANGE;
  }
  if (file->writing) {
    ZSTD_CCtx *ctx = ZSTD_createCCtx ();
    if (!ctx) return CRPX_ERROR_ALLOCATION;
    if (ZSTD_isError (ZSTD_CCtx_setParameter (ctx, ZSTD_c_checksumFlag, 1)) ||
        (window && ZSTD_isError (ZSTD_CCtx_setParameter (ctx, ZSTD_c_windowLog, (int)window)))) {
      ZSTD_freeCCtx (ctx);
      return CRPX_ERROR_IO;
    }
    if (file->options.threads > 1) {
      /* A libzstd build without thread support can reject the parameter. */
      ZSTD_bounds bounds = ZSTD_cParam_getBounds (ZSTD_c_nbWorkers);
      if (!ZSTD_isError (bounds.error) && bounds.upperBound > 0) {
        int workers = (int)(file->options.threads - 1);
        if (workers > bounds.upperBound) workers = bounds.upperBound;
        if (!ZSTD_isError (ZSTD_CCtx_setParameter (ctx, ZSTD_c_nbWorkers, workers)))
          file->thread_limit += (unsigned)workers;
      }
    }
    file->encoder = ctx;
  } else {
    ZSTD_DCtx *ctx = ZSTD_createDCtx ();
    if (!ctx) return CRPX_ERROR_ALLOCATION;
    if (window && ZSTD_isError (ZSTD_DCtx_setParameter (ctx, ZSTD_d_windowLogMax, (int)window))) {
      ZSTD_freeDCtx (ctx);
      return CRPX_ERROR_IO;
    }
    file->decoder = ctx;
  }
  return CRPX_OK;
}
#endif

#ifdef HAVE_LZMA
static crpx_status
xz_status (lzma_ret code)
{
  if (code == LZMA_MEM_ERROR) return CRPX_ERROR_ALLOCATION;
  if (code == LZMA_MEMLIMIT_ERROR || code == LZMA_OPTIONS_ERROR) return CRPX_ERROR_OUT_OF_RANGE;
  return code == LZMA_OK ? CRPX_OK : CRPX_ERROR_IO;
}

static crpx_status
initialise_xz (crpx_file *file)
{
  uint64_t limit = file->options.xz_memory_limit;
  /* Bound outstanding blocks even for a trusted stream with unrestricted serial decoding. */
  const uint64_t budget = limit ? limit : UINT64_C (512) * 1024 * 1024;
  if (file->writing) {
#if defined(HAVE_LZMA_STREAM_ENCODER_MT) && defined(HAVE_LZMA_STREAM_ENCODER_MT_MEMUSAGE) && LZMA_VERSION >= 50020002
    if (file->options.threads > 1) {
      /* Each worker buffers a block and an LZMA dictionary. Select a count before opening the output. */
      lzma_mt mt = {.threads = file->options.threads - 1, .preset = 6, .check = LZMA_CHECK_CRC64};
      for (; mt.threads; --mt.threads) {
        uint64_t required = lzma_stream_encoder_mt_memusage (&mt);
        if (required == UINT64_MAX) return CRPX_ERROR_OUT_OF_RANGE;
        if (required > budget) continue;
        file->thread_limit += mt.threads;
        return xz_status (lzma_stream_encoder_mt (&file->xz, &mt));
      }
    }
#endif
    if (lzma_easy_encoder_memusage (6) > budget) return CRPX_ERROR_OUT_OF_RANGE;
    return xz_status (lzma_easy_encoder (&file->xz, 6, LZMA_CHECK_CRC64));
  }
  if (!limit) limit = UINT64_MAX;
#if defined(HAVE_LZMA_STREAM_DECODER_MT) && LZMA_VERSION >= 50040002
  if (file->options.threads > 1) {
    lzma_mt mt = {.threads = file->options.threads - 1,
                  .flags = LZMA_CONCATENATED,
                  .memlimit_threading = budget,
                  .memlimit_stop = limit};
    file->thread_limit += mt.threads;
    return xz_status (lzma_stream_decoder_mt (&file->xz, &mt));
  }
#endif
  return xz_status (lzma_stream_decoder (&file->xz, limit, LZMA_CONCATENATED));
}
#endif

static crpx_status
initialise_codec (crpx_file *file)
{
  file->thread_limit = 1;
  switch (file->format) {
  case CRPX_FILE_RAW:
    return CRPX_OK;
#ifdef HAVE_ZSTD
  case CRPX_FILE_ZSTD: {
    crpx_status status = initialise_zstd (file);
    if (status != CRPX_OK) return status;
    break;
  }
#endif
#ifdef HAVE_ZLIB
  case CRPX_FILE_GZIP: {
    int code = file->writing ? deflateInit2 (&file->gzip, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 31, 8, Z_DEFAULT_STRATEGY)
                             : inflateInit2 (&file->gzip, 31);
    if (code != Z_OK) return CRPX_REPORT_STATUS (code == Z_MEM_ERROR ? CRPX_ERROR_ALLOCATION : CRPX_ERROR_IO);
    break;
  }
#endif
#ifdef HAVE_BZIP2
  case CRPX_FILE_BZIP2: {
    int code = file->writing ? BZ2_bzCompressInit (&file->bzip2, 9, 0, 30) : BZ2_bzDecompressInit (&file->bzip2, 0, 0);
    if (code != BZ_OK) return CRPX_REPORT_STATUS (code == BZ_MEM_ERROR ? CRPX_ERROR_ALLOCATION : CRPX_ERROR_IO);
    break;
  }
#endif
#ifdef HAVE_LZMA
  case CRPX_FILE_XZ: {
    crpx_status status = initialise_xz (file);
    if (status != CRPX_OK) return status;
    break;
  }
#endif
  default:
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  file->codec_initialised = true;
  return CRPX_OK;
}

static void
destroy_codec (crpx_file *file)
{
  if (!file->codec_initialised) return;
  switch (file->format) {
#ifdef HAVE_ZLIB
  case CRPX_FILE_GZIP:
    if (file->writing) deflateEnd (&file->gzip);
    else inflateEnd (&file->gzip);
    break;
#endif
#ifdef HAVE_BZIP2
  case CRPX_FILE_BZIP2:
    if (file->writing) BZ2_bzCompressEnd (&file->bzip2);
    else BZ2_bzDecompressEnd (&file->bzip2);
    break;
#endif
#ifdef HAVE_LZMA
  case CRPX_FILE_XZ:
    lzma_end (&file->xz);
    break;
#endif
#ifdef HAVE_ZSTD
  case CRPX_FILE_ZSTD:
    ZSTD_freeCCtx (file->encoder);
    ZSTD_freeDCtx (file->decoder);
    break;
#endif
  default:
    break;
  }
  file->codec_initialised = false;
}

crpx_status
crpx_file_open (const char *path, const char *mode, crpx_file_format format, crpx_file **out)
{ return crpx_file_open_with_options (path, mode, format, NULL, out); }

unsigned
crpx_file_thread_limit (const crpx_file *file)
{ return file ? file->thread_limit : 0; }

crpx_status
crpx_file_open_with_options (const char *path, const char *mode, crpx_file_format format,
                             const crpx_file_options *options, crpx_file **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!path || !mode || (strcmp (mode, "r") && strcmp (mode, "w")) || format < CRPX_FILE_AUTO ||
      format > CRPX_FILE_ZSTD)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Bound setup even if the backend accepts an arbitrarily large worker count. */
  if (options && options->threads > CRPX_FILE_MAX_THREADS) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  bool writing = mode[0] == 'w';
  if (format == CRPX_FILE_AUTO && writing)
    format = has_suffix (path, ".gz")    ? CRPX_FILE_GZIP
             : has_suffix (path, ".bz2") ? CRPX_FILE_BZIP2
             : has_suffix (path, ".zst") || has_suffix (path, ".zstd") ? CRPX_FILE_ZSTD
             : has_suffix (path, ".xz")  ? CRPX_FILE_XZ
                                         : CRPX_FILE_RAW;
  if (format != CRPX_FILE_AUTO && !crpx_file_format_available (format))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  crpx_file *file = calloc (1, sizeof (*file));
  if (!file) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  file->writing = writing;
  if (options) file->options = *options;
  /* Finish codec and budget checks before truncating any existing output. */
  if (!writing) {
    file->raw = fopen (path, "rb");
    if (!file->raw) { free (file); return CRPX_REPORT_STATUS (CRPX_ERROR_IO); }
  }
  if (format == CRPX_FILE_AUTO) {
    file->input_size = fread (file->input, 1, 6, file->raw);
    if (ferror (file->raw)) { fclose (file->raw); free (file); return CRPX_REPORT_STATUS (CRPX_ERROR_IO); }
    const unsigned char *magic = file->input;
    size_t count = file->input_size;
    format = count >= 2 && magic[0] == 0x1f && magic[1] == 0x8b ? CRPX_FILE_GZIP
             : count >= 3 && !memcmp (magic, "BZh", 3)          ? CRPX_FILE_BZIP2
             : count >= 4 && (!memcmp (magic, "\x28\xb5\x2f\xfd", 4) ||
                              ((magic[0] & 0xf0) == 0x50 && !memcmp (magic + 1, "\x2a\x4d\x18", 3))) ? CRPX_FILE_ZSTD
             : count >= 6 && !memcmp (magic,
                                      "\xfd"
                                      "7zXZ\0",
                                      6)
                 ? CRPX_FILE_XZ
                 : CRPX_FILE_RAW;
  }
  file->format = format;
  if (!crpx_file_format_available (format)) {
    if (file->raw) fclose (file->raw);
    free (file);
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
  crpx_status status = initialise_codec (file);
  if (status != CRPX_OK) {
    if (file->raw) fclose (file->raw);
    free (file);
    return CRPX_REPORT_STATUS (status);
  }
  if (writing && !(file->raw = fopen (path, "wb"))) {
    destroy_codec (file);
    free (file);
    return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  }
  if (file->options.threads > file->thread_limit)
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Codec support or memory budget reduced the stream thread limit.");
  *out = file;
  return CRPX_OK;
}

/* One codec step. All library-specific pointer/size conventions stay here. */
static crpx_status
codec_step (crpx_file *file, const unsigned char *input, size_t input_size, unsigned char *output, size_t output_size,
            bool finish, size_t *consumed, size_t *produced, bool *ended)
{
  (void)input;
  (void)output;
  (void)finish;
  *consumed = *produced = 0;
  *ended = false;
  if (input_size > UINT_MAX) input_size = UINT_MAX;
  if (output_size > UINT_MAX) output_size = UINT_MAX;
  switch (file->format) {
#ifdef HAVE_ZSTD
  case CRPX_FILE_ZSTD: {
    ZSTD_inBuffer in = {input, input_size, 0};
    ZSTD_outBuffer out = {output, output_size, 0};
    size_t code = file->writing ? ZSTD_compressStream2 (file->encoder, &out, &in, finish ? ZSTD_e_end : ZSTD_e_continue)
                                : ZSTD_decompressStream (file->decoder, &out, &in);
    if (ZSTD_isError (code)) return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
    *consumed = in.pos;
    *produced = out.pos;
    *ended = code == 0 && (!file->writing || finish);
    return CRPX_OK;
  }
#endif
#ifdef HAVE_ZLIB
  case CRPX_FILE_GZIP: {
    file->gzip.next_in = (Bytef *)input;
    file->gzip.avail_in = (uInt)input_size;
    file->gzip.next_out = output;
    file->gzip.avail_out = (uInt)output_size;
    int code =
        file->writing ? deflate (&file->gzip, finish ? Z_FINISH : Z_NO_FLUSH) : inflate (&file->gzip, Z_NO_FLUSH);
    *consumed = input_size - file->gzip.avail_in;
    *produced = output_size - file->gzip.avail_out;
    *ended = code == Z_STREAM_END;
    if (code == Z_MEM_ERROR) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    return CRPX_REPORT_STATUS (code == Z_OK || code == Z_BUF_ERROR || *ended ? CRPX_OK : CRPX_ERROR_IO);
  }
#endif
#ifdef HAVE_BZIP2
  case CRPX_FILE_BZIP2: {
    file->bzip2.next_in = (char *)input;
    file->bzip2.avail_in = (unsigned int)input_size;
    file->bzip2.next_out = (char *)output;
    file->bzip2.avail_out = (unsigned int)output_size;
    int code =
        file->writing ? BZ2_bzCompress (&file->bzip2, finish ? BZ_FINISH : BZ_RUN) : BZ2_bzDecompress (&file->bzip2);
    *consumed = input_size - file->bzip2.avail_in;
    *produced = output_size - file->bzip2.avail_out;
    *ended = code == BZ_STREAM_END;
    if (code == BZ_MEM_ERROR) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    return CRPX_REPORT_STATUS (code == BZ_OK || code == BZ_RUN_OK || code == BZ_FINISH_OK || *ended ? CRPX_OK
                                                                                                    : CRPX_ERROR_IO);
  }
#endif
#ifdef HAVE_LZMA
  case CRPX_FILE_XZ: {
    file->xz.next_in = input;
    file->xz.avail_in = input_size;
    file->xz.next_out = output;
    file->xz.avail_out = output_size;
    lzma_ret code = lzma_code (&file->xz, finish ? LZMA_FINISH : LZMA_RUN);
    *consumed = input_size - file->xz.avail_in;
    *produced = output_size - file->xz.avail_out;
    *ended = code == LZMA_STREAM_END;
    if (code == LZMA_MEM_ERROR || code == LZMA_MEMLIMIT_ERROR) return CRPX_REPORT_STATUS (xz_status (code));
    return CRPX_REPORT_STATUS (code == LZMA_OK || *ended ? CRPX_OK : CRPX_ERROR_IO);
  }
#endif
  default:
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  }
}

static crpx_status
fill_input (crpx_file *file)
{
  if (file->input_position < file->input_size || file->input_eof) return CRPX_OK;
  file->input_position = 0;
  file->input_size = fread (file->input, 1, sizeof (file->input), file->raw);
  if (ferror (file->raw)) return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  if (!file->input_size) file->input_eof = true;
  return CRPX_OK;
}

static crpx_status
read_backend (crpx_file *file, void *buffer, size_t capacity, size_t *count)
{
  *count = 0;
  if (file->failure != CRPX_OK) return CRPX_REPORT_STATUS (file->failure);
  if (!capacity || file->read_finished) return CRPX_OK;
  unsigned char *output = buffer;
  if (file->format == CRPX_FILE_RAW) {
    size_t pending = file->input_size - file->input_position;
    if (pending > capacity) pending = capacity;
    if (pending) memcpy (output, file->input + file->input_position, pending);
    file->input_position += pending;
    *count = pending;
    if (pending < capacity) *count += fread (output + pending, 1, capacity - pending, file->raw);
    if (ferror (file->raw)) return CRPX_REPORT_STATUS (file->failure = CRPX_ERROR_IO);
    return CRPX_OK;
  }
  while (*count < capacity && !file->read_finished) {
    crpx_status status = fill_input (file);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (file->failure = status);
    if (file->member_end) {
      if (file->input_position == file->input_size && file->input_eof) { file->read_finished = true; break; }
      destroy_codec (file);
#ifdef HAVE_ZLIB
      if (file->format == CRPX_FILE_GZIP) memset (&file->gzip, 0, sizeof (file->gzip));
#endif
#ifdef HAVE_BZIP2
      if (file->format == CRPX_FILE_BZIP2) memset (&file->bzip2, 0, sizeof (file->bzip2));
#endif
      status = initialise_codec (file);
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (file->failure = status);
      file->member_end = false;
    }
    size_t consumed, produced;
    bool ended;
    status = codec_step (file, file->input + file->input_position, file->input_size - file->input_position,
                         output + *count, capacity - *count, file->input_eof, &consumed, &produced, &ended);
    file->input_position += consumed;
    *count += produced;
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (file->failure = status);
    if (ended) {
      if (file->format == CRPX_FILE_XZ) file->read_finished = true;
      else file->member_end = true;
    } else if (!consumed && !produced) return CRPX_REPORT_STATUS (file->failure = CRPX_ERROR_IO);
  }
  return CRPX_OK;
}

crpx_status
crpx_file_read (crpx_file *file, void *buffer, size_t capacity, size_t *read_size)
{
  if (!file || (!buffer && capacity) || !read_size || file->writing)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *read_size = 0;
  if (file->failure != CRPX_OK) return CRPX_REPORT_STATUS (file->failure);
  size_t buffered = file->line_size - file->line_position;
  if (buffered) {
    if (buffered > capacity) buffered = capacity;
    if (buffered) memcpy (buffer, file->lines + file->line_position, buffered);
    file->line_position += buffered;
    *read_size = buffered;
    return CRPX_OK;
  }
  return CRPX_REPORT_STATUS (read_backend (file, buffer, capacity, read_size));
}

static crpx_status
encode (crpx_file *file, const unsigned char *input, size_t length, bool finish)
{
  unsigned char output[8192];
  bool ended = false;
  do {
    size_t consumed, produced;
    crpx_status status =
        codec_step (file, input, length, output, sizeof (output), finish, &consumed, &produced, &ended);
    if (status != CRPX_OK) return CRPX_REPORT_STATUS (file->failure = status);
    if (produced && fwrite (output, 1, produced, file->raw) != produced)
      return CRPX_REPORT_STATUS (file->failure = CRPX_ERROR_IO);
    if (consumed) { input += consumed; length -= consumed; }
    if (!consumed && !produced && !ended && (length || finish))
      return CRPX_REPORT_STATUS (file->failure = CRPX_ERROR_IO);
  } while (length || (finish && !ended));
  return CRPX_OK;
}

crpx_status
crpx_file_write (crpx_file *file, const void *buffer, size_t length)
{
  if (!file || (!buffer && length) || !file->writing) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (file->failure != CRPX_OK) return CRPX_REPORT_STATUS (file->failure);
  if (!length) return CRPX_OK;
  if (file->format == CRPX_FILE_RAW) {
    if (fwrite (buffer, 1, length, file->raw) != length) return CRPX_REPORT_STATUS (file->failure = CRPX_ERROR_IO);
    return CRPX_OK;
  }
  return CRPX_REPORT_STATUS (encode (file, buffer, length, false));
}

crpx_status
crpx_file_close (crpx_file *file)
{
  if (!file) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = file->failure;
  if (file->writing && file->format != CRPX_FILE_RAW && status == CRPX_OK) status = encode (file, NULL, 0, true);
  destroy_codec (file);
  if (fclose (file->raw) && status == CRPX_OK) status = CRPX_ERROR_IO;
  free (file);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_file_getline (crpx_file *file, char **line, size_t *capacity, size_t *length)
{
  if (!file || !line || !capacity || !length || file->writing || (!*line && *capacity))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *length = 0;
  for (;;) {
    if (file->line_position == file->line_size) {
      crpx_status status = read_backend (file, file->lines, sizeof (file->lines), &file->line_size);
      file->line_position = 0;
      if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
      if (!file->line_size) return *length ? CRPX_OK : CRPX_ERROR_NOT_FOUND;
    }
    /* Scan a whole buffered span. Long sequence lines often cross several codec blocks. */
    unsigned char *start = file->lines + file->line_position;
    size_t available = file->line_size - file->line_position;
    const unsigned char *newline = memchr (start, '\n', available);
    size_t take = newline ? (size_t)(newline - start) + 1 : available;
    if (take >= SIZE_MAX - *length) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    size_t need = *length + take + 1;
    if (*capacity < need) {
      size_t grown = need <= SIZE_MAX / 2 ? need * 2 : need;
      if (grown < 256) grown = 256;
      char *replacement = realloc (*line, grown);
      if (!replacement) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
      *line = replacement;
      *capacity = grown;
    }
    memcpy (*line + *length, start, take);
    file->line_position += take;
    *length += take;
    (*line)[*length] = '\0';
    if (newline) return CRPX_OK;
  }
}

crpx_file_format
crpx_file_get_format (const crpx_file *file)
{
  return file ? file->format : CRPX_FILE_AUTO;
}
