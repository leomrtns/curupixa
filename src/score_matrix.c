/* SPDX-License-Identifier: MIT */
/* Estimate and exchange labelled scores independently of the interpretation of each token. */
#include "affine.h"
#include "matrix_io_internal.h"

#ifndef CRPX_MATRIX_DIR
#define CRPX_MATRIX_DIR "matrices"
#endif

const char *
crpx_matrix_get_data_directory (void)
{
  const char *dir = getenv ("CURUPIXA_MATRIX_DIR");
  return dir && *dir ? dir : CRPX_MATRIX_DIR;
}

void
crpx_score_matrix_free (crpx_score_matrix *matrix)
{
  if (!matrix) return;
  free (matrix->labels);
  free (matrix->scores);
  free (matrix);
}

crpx_status
crpx_score_matrix_find_code (const crpx_score_matrix *matrix, const char *label, uint8_t *code)
{
  if (!matrix || !label || !code) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (size_t i = 0; i < matrix->width; ++i)
    if (!strcmp (label, matrix->labels[i])) {
      *code = (uint8_t)i;
      return CRPX_OK;
    }
  return CRPX_ERROR_NOT_FOUND;
}

/* Split the caller's line in place without shared tokenizer state. */
static char *
next_token (char **cursor)
{
  const char *spaces = " \t\r\n\v\f";
  char *start = *cursor + strspn (*cursor, spaces);
  if (!*start) return NULL;
  *cursor = start + strcspn (start, spaces);
  if (**cursor) *(*cursor)++ = '\0';
  return start;
}

static crpx_status
allocate_score_table (crpx_score_matrix *matrix, size_t n, const char *const *names)
{
  if (!n || n > 256 || !names) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < n; ++i) {
    if (!names[i] || !*names[i] || strlen (names[i]) >= sizeof (*matrix->labels) || strpbrk (names[i], "# \t\r\n\v\f"))
      return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t j = 0; j < i; ++j)
      if (!strcmp (names[i], names[j])) return CRPX_ERROR_INVALID_ARGUMENT;
  }
  matrix->width = n;
  matrix->labels = malloc (n * sizeof (*matrix->labels));
  matrix->scores = malloc (n * n * sizeof (*matrix->scores));
  if (!matrix->labels || !matrix->scores) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < n; ++i) strcpy (matrix->labels[i], names[i]);
  return CRPX_OK;
}

static crpx_status
parse_table_header (crpx_score_matrix *matrix, char *label, char *rest)
{
  const char *names[256];
  size_t n = 0;
  do {
    if (n == 256) return CRPX_ERROR_PARSE;
    names[n++] = label;
  } while ((label = next_token (&rest)));
  crpx_status s = allocate_score_table (matrix, n, names);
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
  crpx_score_matrix *matrix = calloc (1, sizeof (*matrix));
  unsigned char seen[256] = {0};
  size_t capacity = 0, length, rows = 0;
  char *line = NULL;
  if (!matrix) status = CRPX_ERROR_ALLOCATION;
  while (!status) {
    status = crpx_file_getline (file, &line, &capacity, &length);
    if (status == CRPX_ERROR_NOT_FOUND) {
      status = rows && rows == matrix->width ? CRPX_OK : CRPX_ERROR_PARSE;
      break;
    }
    if (status) break;
    if (memchr (line, 0, length)) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    line[strcspn (line, "#")] = '\0';
    char *cursor = line, *name = next_token (&cursor);
    if (!name) continue;
    if (!matrix->width) {
      status = parse_table_header (matrix, name, cursor);
      continue;
    }
    /* Map by name so a reordered row cannot silently change the alphabet. */
    uint8_t code;
    if (crpx_score_matrix_find_code (matrix, name, &code) || seen[code]) {
      status = CRPX_ERROR_PARSE;
      break;
    }
    seen[code] = 1;
    ++rows;
    for (size_t i = 0; i < matrix->width; ++i) {
      char *field = next_token (&cursor);
      double value;
      if (!field || !matrix_number (field, &value)) {
        status = CRPX_ERROR_PARSE;
        break;
      }
      matrix->scores[code * matrix->width + i] = value;
    }
    if (next_token (&cursor)) status = CRPX_ERROR_PARSE;
  }
  free (line);
  crpx_status close_status = crpx_file_close (file);
  if (!status) status = close_status;
  if (status) {
    if (status == CRPX_ERROR_PARSE)
      crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                               "Expected unique labels and one complete row of finite scores per label.");
    crpx_score_matrix_free (matrix);
    return CRPX_REPORT_STATUS (status);
  }
  *out = matrix;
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
  crpx_score_matrix *matrix = calloc (1, sizeof *matrix);
  if (!matrix) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  crpx_status s = allocate_score_table (matrix, n, labels);
  if (s) {
    crpx_score_matrix_free (matrix);
    return CRPX_REPORT_STATUS (s);
  }
  memcpy (matrix->scores, values, n * n * sizeof *values);
  *out = matrix;
  return CRPX_OK;
}

crpx_status
crpx_score_matrix_write (const char *path, const crpx_score_matrix *matrix)
{
  if (!path || !matrix || !matrix->width || matrix->width > 256 || !matrix->labels || !matrix->scores)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Check public fields before opening a possibly existing file for replacement. */
  for (size_t i = 0; i < matrix->width; ++i) {
    if (!memchr (matrix->labels[i], 0, sizeof *matrix->labels) || !matrix->labels[i][0] ||
        strpbrk (matrix->labels[i], "# \t\r\n\v\f"))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < i; ++j)
      if (!strcmp (matrix->labels[i], matrix->labels[j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (size_t j = 0; j < matrix->width; ++j)
      if (!isfinite (matrix->scores[i * matrix->width + j])) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  crpx_file *file;
  crpx_status s = crpx_file_open (path, "w", CRPX_FILE_AUTO, &file);
  if (s) return s;
  for (size_t j = 0; !s && j < matrix->width; ++j) {
    s = crpx_file_write (file, matrix->labels[j], strlen (matrix->labels[j]));
    if (!s) s = crpx_file_write (file, j + 1 == matrix->width ? "\n" : " ", 1);
  }
  for (size_t i = 0; !s && i < matrix->width; ++i) {
    s = crpx_file_write (file, matrix->labels[i], strlen (matrix->labels[i]));
    if (!s) s = crpx_file_write (file, " ", 1);
    for (size_t j = 0; !s && j < matrix->width; ++j)
      s = matrix_write_number (file, matrix->scores[i * matrix->width + j], j + 1 == matrix->width ? '\n' : ' ');
  }
  crpx_status closed = crpx_file_close (file);
  return CRPX_REPORT_STATUS (s ? s : closed);
}

crpx_status
crpx_pair_counts_add (size_t width, const uint8_t *first, const uint8_t *second, size_t length, const double *weights,
                      bool symmetric, double *counts)
{
  if (!counts || !width || width > 256 || (length && (!first || !second)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  /* Check the input before updating a table accumulated over multiple alignments. */
  for (size_t k = 0; k < length; ++k) {
    if (weights && weights[k] == 0) continue;
    if (weights && (weights[k] < 0 || !isfinite (weights[k]))) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    if (first[k] >= width || second[k] >= width) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  }
  for (size_t k = 0; k < length; ++k) {
    double weight = weights ? weights[k] : 1;
    if (!weight) continue;
    size_t i = first[k], j = second[k];
    if (symmetric && i != j) {
      weight *= .5;
      if (!weight) return CRPX_REPORT_STATUS (CRPX_ERROR_NUMERIC);
      counts[j * width + i] += weight;
      if (!isfinite (counts[j * width + i])) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    }
    counts[i * width + j] += weight;
    if (!isfinite (counts[i * width + j])) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  }
  return CRPX_OK;
}

/* Work in log space so rare positive probabilities never need to be multiplied together. */
static crpx_status
build_log_odds_table (size_t width, const char *const *labels, const double *values, const double *background,
                      double pseudocount, double units_per_bit, crpx_score_matrix **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!isfinite (pseudocount) || pseudocount < 0 || !isfinite (units_per_bit) || !(units_per_bit > 0))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_score_matrix *matrix;
  crpx_status status = crpx_score_matrix_new (width, labels, values, &matrix);
  if (status) return status;
  double row_totals[256] = {0}, column_totals[256] = {0}, total = 0;
  for (size_t i = 0; i < width; ++i) {
    for (size_t j = 0; j < width; ++j) {
      double x = values[i * width + j] + pseudocount;
      if (values[i * width + j] < 0 || !(x > 0)) {
        crpx_diagnostic_message (CRPX_DIAGNOSTIC_ERROR, __FILE__, __LINE__, __func__,
                                 "Finite log odds require positive probabilities or positive smoothed counts.");
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto fail;
      }
      row_totals[i] += x;
      column_totals[j] += x;
      matrix->scores[i * width + j] = log2 (x);
    }
    if (background && (fabs (row_totals[i] - 1) > 1e-10 || !(background[i] > 0))) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto fail;
    }
    total += background ? background[i] : row_totals[i];
  }
  if (!isfinite (total) || (background && fabs (total - 1) > 1e-10)) {
    status = background ? CRPX_ERROR_INVALID_ARGUMENT : CRPX_ERROR_OVERFLOW;
    goto fail;
  }
  /* For counts, log joint minus both log marginals. For conditional probabilities
     the source frequency already cancels, leaving only the destination background. */
  double log_total = background ? 0 : log2 (total);
  for (size_t i = 0; i < width; ++i) {
    row_totals[i] = background ? 0 : log2 (row_totals[i]);
    column_totals[i] = log2 (background ? background[i] : column_totals[i]);
  }
  for (size_t k = 0; k < width * width; ++k) {
    double score =
        units_per_bit * ((matrix->scores[k] + log_total) - (row_totals[k / width] + column_totals[k % width]));
    if (!isfinite (score)) {
      status = CRPX_ERROR_OVERFLOW;
      goto fail;
    }
    matrix->scores[k] = score;
  }
  *out = matrix;
  return CRPX_OK;
fail:
  crpx_score_matrix_free (matrix);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_score_matrix_new_from_pair_counts (size_t width, const char *const *labels, const double *counts,
                                        double pseudocount, double units_per_bit, crpx_score_matrix **out)
{ return build_log_odds_table (width, labels, counts, NULL, pseudocount, units_per_bit, out); }

crpx_status
crpx_score_matrix_new_from_transition_probabilities (size_t width, const char *const *labels,
                                                     const double *probabilities, const double *background,
                                                     double units_per_bit, crpx_score_matrix **out)
{
  if (!background) {
    if (out) *out = NULL;
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  return build_log_odds_table (width, labels, probabilities, background, 0, units_per_bit, out);
}

/* Forward the original ABI to the same implementation as the public names above. */
const char *
crpx_matrix_directory (void)
{ return crpx_matrix_get_data_directory (); }

crpx_status
crpx_score_matrix_from_counts (size_t width, const char *const *labels, const double *counts, double pseudocount,
                               double units_per_bit, crpx_score_matrix **out)
{ return crpx_score_matrix_new_from_pair_counts (width, labels, counts, pseudocount, units_per_bit, out); }

crpx_status
crpx_score_matrix_from_transition (size_t width, const char *const *labels, const double *transition,
                                   const double *background, double units_per_bit, crpx_score_matrix **out)
{
  return crpx_score_matrix_new_from_transition_probabilities (width, labels, transition, background, units_per_bit,
                                                              out);
}

crpx_status
crpx_score_matrix_code (const crpx_score_matrix *matrix, const char *label, uint8_t *code)
{ return crpx_score_matrix_find_code (matrix, label, code); }
