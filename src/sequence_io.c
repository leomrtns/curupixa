/* SPDX-License-Identifier: MIT */
/* Stream FASTA and FASTQ records from a Core file handle. */
#include "sequence_io.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

struct buffer {
  char *p;
  size_t n, cap;
};
struct crpx_sequence_reader {
  crpx_file *input;
  struct buffer line, header, seq, qual;
  char format;
  bool pending;
};
static crpx_status
append (struct buffer *b, const char *p, size_t n)
{
  if (n >= SIZE_MAX - b->n) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t need = b->n + n + 1;
  if (need > b->cap) {
    size_t cap = need <= SIZE_MAX / 2 ? 2 * need : need;
    char *q = realloc (b->p, cap);
    if (!q) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    b->p = q;
    b->cap = cap;
  }
  memcpy (b->p + b->n, p, n);
  b->n += n;
  b->p[b->n] = 0;
  return CRPX_OK;
}
static crpx_status
next_line (crpx_sequence_reader *r)
{
  struct buffer *b = &r->line;
  crpx_status s = crpx_file_getline (r->input, &b->p, &b->cap, &b->n);
  if (s) return s;
  if (b->n && b->p[b->n - 1] == '\n') b->n--;
  if (b->n && b->p[b->n - 1] == '\r') b->n--;
  b->p[b->n] = 0;
  if (!b->n || memchr (b->p, 0, b->n)) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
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
crpx_sequence_reader_free (crpx_sequence_reader *r)
{
  if (!r) return;
  free (r->line.p);
  free (r->header.p);
  free (r->seq.p);
  free (r->qual.p);
  free (r);
}
crpx_status
crpx_sequence_reader_next (crpx_sequence_reader *r, crpx_sequence_record *record)
{
  if (!r || !record) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status s = r->pending ? CRPX_OK : next_line (r);
  if (s) return s;
  r->pending = false;
  struct buffer *l = &r->line;
  if (!r->format) r->format = l->p[0];
  if ((r->format != '>' && r->format != '@') || l->p[0] != r->format) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  r->seq.n = r->qual.n = r->header.n = 0;
  s = append (&r->header, l->p + 1, l->n - 1);
  if (s) return s;
  char *name = r->header.p, *desc = name + strcspn (name, " \t");
  if (desc == name) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  if (*desc) {
    *desc++ = 0;
    desc += strspn (desc, " \t");
  }
  /* FASTA needs one header of lookahead. FASTQ ends at the matching quality count,
   even when the quality line begins with @ or +. */
  while (!(s = next_line (r))) {
    if (r->format == '>' && l->p[0] == '>') {
      r->pending = true;
      break;
    }
    if (r->format == '@' && l->p[0] == '+') break;
    for (size_t i = 0; i < l->n; i++)
      if (l->p[i] < '!' || l->p[i] > '~' || l->p[i] == '>' || l->p[i] == '@')
        return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
    if ((s = append (&r->seq, l->p, l->n))) return s;
  }
  if (s && s != CRPX_ERROR_NOT_FOUND) return s;
  if (!r->seq.n || (s && r->format == '@')) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
  if (r->format == '@')
    while (r->qual.n < r->seq.n) {
      s = next_line (r);
      if (s) return CRPX_REPORT_STATUS (s == CRPX_ERROR_NOT_FOUND ? CRPX_ERROR_PARSE : s);
      if (l->n > r->seq.n - r->qual.n) return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      for (size_t i = 0; i < l->n; i++)
        if (l->p[i] < '!' || l->p[i] > '~') return CRPX_REPORT_STATUS (CRPX_ERROR_PARSE);
      if ((s = append (&r->qual, l->p, l->n))) return s;
    }
  *record = (crpx_sequence_record){name, desc, r->seq.p, r->qual.p, r->seq.n};
  return CRPX_OK;
}
