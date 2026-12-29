/* SPDX-License-Identifier: MIT */
/* Estimate and exchange labelled scores independently of the interpretation of each token. */
#include "affine.h"
#include "matrix_io_internal.h"

#ifndef CRPX_MATRIX_DIR
#define CRPX_MATRIX_DIR "matrices"
#endif

const char *
crpx_matrix_directory (void)
{
  const char *dir = getenv ("CURUPIXA_MATRIX_DIR");
  return dir && *dir ? dir : CRPX_MATRIX_DIR;
}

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
allocate_table (crpx_score_matrix *m, size_t n, const char *const *names)
{
  if (!n || n > 256 || !names) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < n; ++i) {
    if (!names[i] || !*names[i] || strlen (names[i]) >= sizeof (*m->labels) || strpbrk (names[i], "# \t\r\n\v\f"))
      return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t j = 0; j < i; ++j)
      if (!strcmp (names[i], names[j])) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  m->width = n;
  m->labels = malloc (n * sizeof (*m->labels));
  m->scores = malloc (n * n * sizeof (*m->scores));
  if (!m->labels || !m->scores) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) strcpy (m->labels[i], names[i]);
  return CRPX_OK;
}

static crpx_status
header (crpx_score_matrix *m, char *label, char *rest)
{
  const char *names[256];
  size_t n = 0;
  do {
    if (n == 256) return CRPX_ERROR_PARSE;
    names[n++] = label;
  } while ((label = token (&rest)));
  crpx_status s = allocate_table (m, n, names);
  return s == CRPX_ERROR_INVALID_ARGUMENT ? CRPX_ERROR_PARSE : s;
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
      char *field = token (&cursor);
      double value;
      if (!field || !matrix_number (field, &value)) {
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

crpx_status
crpx_score_matrix_new (size_t n, const char *const *labels, const double *values, crpx_score_matrix **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!values || !n || n > 256) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < n * n; ++i)
    if (!isfinite (values[i])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_score_matrix *m = calloc (1, sizeof *m);
  if (!m) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status s = allocate_table (m, n, labels);
  if (s) {
    crpx_score_matrix_free (m);
    return CRPX_REPORT_STATUS (s);
  }
  memcpy (m->scores, values, n * n * sizeof *values);
  *out = m;
  return CRPX_OK;
}

crpx_status
crpx_score_matrix_write (const char *path, const crpx_score_matrix *m)
{
  if (!path || !m || !m->width || m->width > 256 || !m->labels || !m->scores)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Check public fields before opening a possibly existing file for replacement. */
  for (size_t i = 0; i < m->width; ++i) {
    if (!memchr (m->labels[i], 0, sizeof *m->labels) || !m->labels[i][0] || strpbrk (m->labels[i], "# \t\r\n\v\f"))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < i; ++j)
      if (!strcmp (m->labels[i], m->labels[j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < m->width; ++j)
      if (!isfinite (m->scores[i * m->width + j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  crpx_file *file;
  crpx_status s = crpx_file_open (path, "w", CRPX_FILE_AUTO, &file);
  if (s) return s;
  for (size_t j = 0; !s && j < m->width; ++j) {
    s = crpx_file_write (file, m->labels[j], strlen (m->labels[j]));
    if (!s) s = crpx_file_write (file, j + 1 == m->width ? "\n" : " ", 1);
  }
  for (size_t i = 0; !s && i < m->width; ++i) {
    s = crpx_file_write (file, m->labels[i], strlen (m->labels[i]));
    if (!s) s = crpx_file_write (file, " ", 1);
    for (size_t j = 0; !s && j < m->width; ++j)
      s = matrix_write_number (file, m->scores[i * m->width + j], j + 1 == m->width ? '\n' : ' ');
  }
  crpx_status closed = crpx_file_close (file);
  return CRPX_REPORT_STATUS (s ? s : closed);
}

crpx_status
crpx_pair_counts_add (size_t n, const uint8_t *a, const uint8_t *b, size_t length, const double *weights,
                      bool symmetric, double *counts)
{
  if (!counts || !n || n > 256 || (length && (!a || !b))) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Check the input before updating a table accumulated over multiple alignments. */
  for (size_t k = 0; k < length; ++k) {
    if (weights && weights[k] == 0) continue;
    if (weights && (weights[k] < 0 || !isfinite (weights[k]))) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (a[k] >= n || b[k] >= n) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  }
  for (size_t k = 0; k < length; ++k) {
    double w = weights ? weights[k] : 1;
    if (!w) continue;
    size_t i = a[k], j = b[k];
    if (symmetric && i != j) {
      w *= .5;
      if (!w) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      counts[j * n + i] += w;
      if (!isfinite (counts[j * n + i])) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    }
    counts[i * n + j] += w;
    if (!isfinite (counts[i * n + j])) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  return CRPX_OK;
}

/* Work in log space so rare positive probabilities never need to be multiplied together. */
static crpx_status
log_odds (size_t n, const char *const *labels, const double *values, const double *background, double alpha,
          double scale, crpx_score_matrix **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (alpha) || alpha < 0 || !isfinite (scale) || !(scale > 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_score_matrix *m;
  crpx_status s = crpx_score_matrix_new (n, labels, values, &m);
  if (s) return s;
  double row[256] = {0}, col[256] = {0}, total = 0;
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = 0; j < n; ++j) {
      double x = values[i * n + j] + alpha;
      if (values[i * n + j] < 0 || !(x > 0)) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                 "Finite log odds require positive probabilities or positive smoothed counts.");
        s = CRPX_ERROR_INVALID_ARGUMENT;
        goto fail;
      }
      row[i] += x;
      col[j] += x;
      m->scores[i * n + j] = log2 (x);
    }
    if (background && (fabs (row[i] - 1) > 1e-10 || !(background[i] > 0))) {
      s = CRPX_ERROR_INVALID_ARGUMENT;
      goto fail;
    }
    total += background ? background[i] : row[i];
  }
  if (!isfinite (total) || (background && fabs (total - 1) > 1e-10)) {
    s = background ? CRPX_ERROR_INVALID_ARGUMENT : CRPX_ERROR_OVERFLOW;
    goto fail;
  }
  /* For counts, log joint minus both log marginals. For conditional probabilities
     the source frequency already cancels, leaving only the destination background. */
  double log_total = background ? 0 : log2 (total);
  for (size_t i = 0; i < n; ++i) {
    row[i] = background ? 0 : log2 (row[i]);
    col[i] = log2 (background ? background[i] : col[i]);
  }
  for (size_t k = 0; k < n * n; ++k) {
    double score = scale * ((m->scores[k] + log_total) - (row[k / n] + col[k % n]));
    if (!isfinite (score)) {
      s = CRPX_ERROR_OVERFLOW;
      goto fail;
    }
    m->scores[k] = score;
  }
  *out = m;
  return CRPX_OK;
fail:
  crpx_score_matrix_free (m);
  return CRPX_REPORT_STATUS (s);
}

crpx_status
crpx_score_matrix_from_counts (size_t n, const char *const *labels, const double *counts, double alpha, double scale,
                               crpx_score_matrix **out)
{ return log_odds (n, labels, counts, NULL, alpha, scale, out); }

crpx_status
crpx_score_matrix_from_transition (size_t n, const char *const *labels, const double *p, const double *background,
                                   double scale, crpx_score_matrix **out)
{
  if (!background) {
    if (out) *out = NULL;
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  return log_odds (n, labels, p, background, 0, scale, out);
}
