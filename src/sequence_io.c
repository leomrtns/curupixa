/* SPDX-License-Identifier: MIT */
/* Stream FASTA and FASTQ records from a Core file handle. */
#include "sequence_io.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

struct buffer {
  char *data;
  size_t length, cap;
};
struct crpx_sequence_reader {
  crpx_file *input;
  struct buffer line, header, sequence, quality;
  char format;
  bool pending;
};
static crpx_status
append (struct buffer *buffer, const char *data, size_t length)
{
  if (length >= SIZE_MAX - buffer->length) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t required = buffer->length + length + 1;
  if (required > buffer->cap) {
    size_t cap = required <= SIZE_MAX / 2 ? 2 * required : required;
    char *resized = realloc (buffer->data, cap);
    if (!resized) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    buffer->data = resized;
    buffer->cap = cap;
  }
  memcpy (buffer->data + buffer->length, data, length);
  buffer->length += length;
  buffer->data[buffer->length] = 0;
  return CRPX_OK;
}
static crpx_status
next_line (crpx_sequence_reader *reader)
{
  struct buffer *buffer = &reader->line;
  crpx_status status = crpx_file_getline (reader->input, &buffer->data, &buffer->cap, &buffer->length);
  if (status) return status;
  if (buffer->length && buffer->data[buffer->length - 1] == '\n') buffer->length--;
  if (buffer->length && buffer->data[buffer->length - 1] == '\r') buffer->length--;
  buffer->data[buffer->length] = 0;
  if (!buffer->length || memchr (buffer->data, 0, buffer->length)) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  return CRPX_OK;
}
crpx_status
crpx_sequence_reader_new (crpx_file *input, crpx_sequence_reader **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!input) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof **out);
  if (!*out) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  (*out)->input = input;
  return CRPX_OK;
}
void
crpx_sequence_reader_free (crpx_sequence_reader *reader)
{
  if (!reader) return;
  free (reader->line.data);
  free (reader->header.data);
  free (reader->sequence.data);
  free (reader->quality.data);
  free (reader);
}
crpx_status
crpx_sequence_reader_next (crpx_sequence_reader *reader, crpx_sequence_record *record)
{
  if (!reader || !record) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = reader->pending ? CRPX_OK : next_line (reader);
  if (status) return status;
  reader->pending = false;
  struct buffer *line = &reader->line;
  if (!reader->format) reader->format = line->data[0];
  if ((reader->format != '>' && reader->format != '@') || line->data[0] != reader->format)
    return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  reader->sequence.length = reader->quality.length = reader->header.length = 0;
  status = append (&reader->header, line->data + 1, line->length - 1);
  if (status) return status;
  char *name = reader->header.data, *description = name + strcspn (name, " \t");
  if (description == name) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  if (*description) {
    *description++ = 0;
    description += strspn (description, " \t");
  }
  /* Keep the next FASTA header in the line buffer until the next call. */
  while (!(status = next_line (reader))) {
    if (reader->format == '>' && line->data[0] == '>') {
      reader->pending = true;
      break;
    }
    if (reader->format == '@' && line->data[0] == '+') break;
    for (size_t i = 0; i < line->length; i++)
      if (line->data[i] < '!' || line->data[i] > '~' || line->data[i] == '>' || line->data[i] == '@')
        return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    if ((status = append (&reader->sequence, line->data, line->length))) return status;
  }
  if (status && status != CRPX_ERROR_NOT_FOUND) return status;
  if (!reader->sequence.length || (status && reader->format == '@')) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  /* Quality characters may include '@' and '+'. The sequence length determines
     where a wrapped FASTQ record ends. */
  if (reader->format == '@')
    while (reader->quality.length < reader->sequence.length) {
      status = next_line (reader);
      if (status) return CRPX_REPORT_STATUS (status == CRPX_ERROR_NOT_FOUND ? CRPX_ERROR_PARSE : status);
      if (line->length > reader->sequence.length - reader->quality.length) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      for (size_t i = 0; i < line->length; i++)
        if (line->data[i] < '!' || line->data[i] > '~') return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      if ((status = append (&reader->quality, line->data, line->length))) return status;
    }
  *record =
      (crpx_sequence_record){name, description, reader->sequence.data, reader->quality.data, reader->sequence.length};
  return CRPX_OK;
}
