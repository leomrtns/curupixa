/* SPDX-License-Identifier: MIT */
/* Read labelled scores independently of the biological interpretation of each token. */
#include "affine.h"
#include "file_compression.h"
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

void
crpx_score_matrix_free (crpx_score_matrix *m)
{
  if (!m) return;
  free (m->labels);
  free (m->scores);
  free (m);
}

crpx_status
crpx_score_matrix_code (const crpx_score_matrix *m, const char *label, uint8_t *code)
{
  if (!m || !label || !code) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < m->width; ++i)
    if (!strcmp (label, m->labels[i])) {
      *code = (uint8_t)i;
      return CRPX_OK;
    }
  return CRPX_ERROR_NOT_FOUND;
}

/* Split the caller's line in place without shared tokenizer state. */
static char *
token (char **cursor)
{
  const char *spaces = " \t\r\n\v\f";
  char *start = *cursor + strspn (*cursor, spaces);
  if (!*start) return NULL;
  *cursor = start + strcspn (start, spaces);
  if (**cursor) *(*cursor)++ = '\0';
  return start;
}

static crpx_status
header (crpx_score_matrix *m, char *label, char *rest)
{
  char *names[256];
  do {
    if (m->width == 256 || strlen (label) >= sizeof (*m->labels)) return CRPX_ERROR_PARSE;
    for (size_t i = 0; i < m->width; ++i)
      if (!strcmp (label, names[i])) return CRPX_ERROR_PARSE;
    names[m->width++] = label;
  } while ((label = token (&rest)));
  m->labels = malloc (m->width * sizeof (*m->labels));
  m->scores = malloc (m->width * m->width * sizeof (*m->scores));
  if (!m->labels || !m->scores) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < m->width; ++i) strcpy (m->labels[i], names[i]);
  return CRPX_OK;
}

crpx_status
crpx_score_matrix_read (const char *path, crpx_score_matrix **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  crpx_file *file;
  crpx_status status = crpx_file_open (path, "r", CRPX_FILE_AUTO, &file);
  if (status) return status;
  crpx_score_matrix *m = calloc (1, sizeof (*m));
  unsigned char seen[256] = {0};
  size_t capacity = 0, length, rows = 0;
  char *line = NULL;
  if (!m) status = CRPX_ERROR_ALLOCATION;
  while (!status) {
    status = crpx_file_getline (file, &line, &capacity, &length);
    if (status == CRPX_ERROR_NOT_FOUND) {
      status = rows && rows == m->width ? CRPX_OK : CRPX_ERROR_PARSE;
      break;
    }
    if (status) break;
    if (memchr (line, 0, length)) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    line[strcspn (line, "#")] = '\0';
    char *cursor = line, *name = token (&cursor);
    if (!name) continue;
    if (!m->width) {
      status = header (m, name, cursor);
      continue;
    }
    /* Map by name so a reordered row cannot silently change the alphabet. */
    uint8_t code;
    if (crpx_score_matrix_code (m, name, &code) || seen[code]) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    seen[code] = 1;
    ++rows;
    for (size_t i = 0; i < m->width; ++i) {
      char *field = token (&cursor), *end;
      if (!field) {
        status = CRPX_ERROR_PARSE;
        break;
      }
      errno = 0;
      double value = strtod (field, &end);
      if (errno == ERANGE || *end || !isfinite (value)) {
        status = CRPX_ERROR_PARSE;
        break;
      }
      m->scores[code * m->width + i] = value;
    }
    if (token (&cursor)) status = CRPX_ERROR_PARSE;
  }
  free (line);
  crpx_status close_status = crpx_file_close (file);
  if (!status) status = close_status;
  if (status) {
    if (status == CRPX_ERROR_PARSE)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Expected unique labels and one complete row of finite scores per label.");
    crpx_score_matrix_free (m);
    return CRPX_REPORT_STATUS (status);
  }
  *out = m;
  return CRPX_OK;
}
