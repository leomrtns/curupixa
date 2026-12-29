/* Reimplementation of biomcmc-lib lowlevel algorithms (Leonardo de Oliveira Martins).
 * Copyright (C) 2019-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Solve assignment and edit-distance problems used by tree and sequence comparisons. */
#include "lowlevel_algorithms.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

crpx_status
crpx_assignment_solve_hungarian (const double *costs, size_t rows, size_t columns, size_t *assignment, double *total)
{
  size_t *matched = NULL, *previous = NULL;
  long double *row_potential = NULL, *column_potential = NULL, *slack = NULL;
  bool *used = NULL;
  crpx_status status = CRPX_OK;
  if (!total || rows > columns || (!costs && rows && columns) || (!assignment && rows))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!rows) { *total = 0; return CRPX_OK; }
  if (columns == SIZE_MAX || rows == SIZE_MAX || columns > SIZE_MAX / rows ||
      columns + 1 > SIZE_MAX / sizeof (long double) || columns + 1 > SIZE_MAX / sizeof (size_t))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  for (size_t i = 0; i < rows * columns; ++i)
    if (!isfinite (costs[i]) || costs[i] < 0) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  row_potential = calloc (rows + 1, sizeof (*row_potential));
  column_potential = calloc (columns + 1, sizeof (*column_potential));
  slack = malloc ((columns + 1) * sizeof (*slack));
  used = malloc ((columns + 1) * sizeof (*used));
  matched = calloc (columns + 1, sizeof (*matched));
  previous = malloc ((columns + 1) * sizeof (*previous));
  if (!row_potential || !column_potential || !slack || !used || !matched || !previous) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  /* Hungarian assignment uses one-based indices internally. Column zero starts
     the alternating path from the row that still needs a match. */
  for (size_t row = 1; row <= rows; ++row) {
    matched[0] = row;
    size_t column = 0;
    for (size_t j = 0; j <= columns; ++j) { slack[j] = INFINITY; used[j] = false; }
    do {
      used[column] = true;
      size_t active_row = matched[column], next_column = 0;
      long double delta = INFINITY;
      for (size_t j = 1; j <= columns; ++j) if (!used[j]) {
        long double reduced = (long double)costs[(active_row - 1) * columns + j - 1]
                              - row_potential[active_row] - column_potential[j];
        if (reduced < slack[j]) { slack[j] = reduced; previous[j] = column; }
        if (slack[j] < delta) { delta = slack[j]; next_column = j; }
      }
      if (!next_column || !isfinite (delta)) { status = CRPX_ERROR_OVERFLOW; goto done; }
      /* The minimum slack makes one more column reachable at zero reduced cost. */
      for (size_t j = 0; j <= columns; ++j) {
        if (used[j]) {
          row_potential[matched[j]] += delta;
          column_potential[j] -= delta;
        } else slack[j] -= delta;
      }
      column = next_column;
    } while (matched[column]);
    do {
      size_t last = previous[column];
      matched[column] = matched[last];
      column = last;
    } while (column);
  }
  long double sum = 0;
  for (size_t j = 1; j <= columns; ++j) if (matched[j]) sum += costs[(matched[j] - 1) * columns + j - 1];
  if (!isfinite (sum) || sum > DBL_MAX) { status = CRPX_ERROR_OVERFLOW; goto done; }
  for (size_t j = 1; j <= columns; ++j) if (matched[j]) assignment[matched[j] - 1] = j - 1;
  *total = (double)sum;
done:
  free (row_potential);
  free (column_potential);
  free (slack);
  free (used);
  free (matched);
  free (previous);
  return CRPX_REPORT_STATUS (status);
}

struct edit_cost {
  uint64_t value;
  bool overflow;
};
static struct edit_cost
edit_add (struct edit_cost a, uint64_t b)
{
  if (a.overflow || a.value > UINT64_MAX - b) return (struct edit_cost){UINT64_MAX, true};
  return (struct edit_cost){a.value + b, false};
}
static struct edit_cost
edit_min (struct edit_cost a, struct edit_cost b)
{
  return a.value < b.value || (a.value == b.value && !a.overflow) ? a : b;
}

crpx_status
crpx_levenshtein_distance (const void *left, size_t n, const void *right, size_t m, uint64_t substitution,
                           uint64_t indel, bool free_ends, uint64_t *distance)
{
  if ((!left && n) || (!right && m) || !distance) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const unsigned char *a = left, *b = right;
  if (m > n) {
    const unsigned char *p = a;
    a = b;
    b = p;
    size_t size = n;
    n = m;
    m = size;
  }
  if (m == SIZE_MAX || m + 1 > SIZE_MAX / sizeof (struct edit_cost)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  struct edit_cost *row = malloc ((m + 1) * sizeof (*row));
  if (!row) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  row[0] = (struct edit_cost){0, false};
  for (size_t j = 1; j <= m; ++j) row[j] = edit_add (row[j - 1], indel);
  struct edit_cost edge_minimum = row[m];
  for (size_t i = 1; i <= n; ++i) {
    struct edit_cost diagonal = row[0];
    row[0] = edit_add (row[0], indel);
    for (size_t j = 1; j <= m; ++j) {
      struct edit_cost before = row[j];
      struct edit_cost replace = a[i - 1] == b[j - 1] ? diagonal : edit_add (diagonal, substitution);
      struct edit_cost insert = edit_add (row[j - 1], indel), remove = edit_add (before, indel);
      row[j] = edit_min (edit_min (replace, insert), remove);
      diagonal = before;
    }
    edge_minimum = edit_min (edge_minimum, row[m]);
  }
  struct edit_cost result = row[m];
  if (free_ends) {
    result = edge_minimum;
    for (size_t j = 0; j <= m; ++j) result = edit_min (result, row[j]);
  }
  free (row);
  if (result.overflow) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *distance = result.value;
  return CRPX_OK;
}

/* Each wavefront keeps the furthest prefix i on diagonal k=i-j at the current edit cost.
   Unlike a full matrix this only visits diagonals reachable within the caller's budget. */
crpx_status
crpx_levenshtein_bounded (const void *left, size_t n, const void *right, size_t m, size_t limit, ptrdiff_t *scratch,
                          size_t *distance)
{
  if ((!left && n) || (!right && m) || !distance) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > PTRDIFF_MAX || m > PTRDIFF_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if ((n > m ? n - m : m - n) > limit) return CRPX_ERROR_NOT_FOUND;
  const unsigned char *a = left, *b = right;
  while (n && m && a[n - 1] == b[m - 1]) {
    --n;
    --m;
  }
  size_t prefix = 0;
  while (prefix < n && prefix < m && a[prefix] == b[prefix]) ++prefix;
  if (prefix == n || prefix == m) {
    *distance = (n > m ? n : m) - prefix;
    return CRPX_OK;
  }
  if (!limit) return CRPX_ERROR_NOT_FOUND;
  if (limit > (n > m ? n : m) - prefix) limit = (n > m ? n : m) - prefix;
  if (limit > (SIZE_MAX / sizeof (ptrdiff_t) - 3) / 2) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  ptrdiff_t *storage = scratch ? scratch : malloc ((2 * limit + 3) * sizeof (*storage));
  if (!storage) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  ptrdiff_t *front = storage + limit + 1;
  front[0] = (ptrdiff_t)prefix;
  crpx_status status = CRPX_ERROR_NOT_FOUND;
  for (ptrdiff_t d = 1; d <= (ptrdiff_t)limit; ++d) {
    /* Scan in place. Save the old left neighbour for the next deletion. */
    ptrdiff_t lower = -1;
    front[-d] = front[d] = front[d + 1] = -1;
    for (ptrdiff_t k = -d; k <= d; ++k) {
      ptrdiff_t old = front[k], higher = front[k + 1], i = -1;
      if (lower >= 0 && lower < (ptrdiff_t)n) i = lower + 1;
      if (old >= 0 && old < (ptrdiff_t)n && old - k < (ptrdiff_t)m && old + 1 > i) i = old + 1;
      if (higher > i && higher - (k + 1) < (ptrdiff_t)m) i = higher;
      lower = old;
      if (i >= 0) {
        ptrdiff_t j = i - k;
        while (i < (ptrdiff_t)n && j < (ptrdiff_t)m && a[i] == b[j]) {
          ++i;
          ++j;
        }
        if (i == (ptrdiff_t)n && j == (ptrdiff_t)m) {
          *distance = (size_t)d;
          status = CRPX_OK;
          goto done;
        }
      }
      front[k] = i;
    }
  }
done:
  if (!scratch) free (storage);
  return status;
}

const char *
crpx_string_last_substring (const char *text, const char *needle)
{
  if (!text || !needle) { (void)CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return NULL; }
  if (!*needle) return text + strlen (text);
  const char *last = NULL, *found = text;
  while ((found = strstr (found, needle))) { last = found; ++found; }
  return last;
}
size_t
crpx_string_common_prefix (const char *a, const char *b)
{
  size_t count = 0;
  if (!a || !b) { (void)CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT); return 0; }
  while (a[count] && a[count] == b[count]) ++count;
  return count;
}

/* A smaller tail of the same length leaves more options for later extensions. Keep predecessor
   indices so replacing a tail never destroys an earlier witness (Fredman, 1975). */
static crpx_status
longest_chain (const size_t *keys, const size_t *ends, size_t n, size_t *indices, size_t *length, size_t *tails,
               size_t *previous)
{
  if (!length || (n && (!keys || !indices || !tails || !previous)))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  size_t used = 0;
  for (size_t i = 0; i < n; ++i) {
    if (ends && ends[i] < keys[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    size_t lo = 0, hi = used;
    while (lo < hi) {
      size_t mid = lo + (hi - lo) / 2;
      if (ends ? ends[tails[mid]] <= keys[i] : keys[tails[mid]] < keys[i]) lo = mid + 1;
      else hi = mid;
    }
    /* An interval can extend a shorter chain while leaving a worse end than the current witness. */
    if (lo < used && (ends ? ends[tails[lo]] <= ends[i] : keys[tails[lo]] == keys[i])) continue;
    previous[i] = lo ? tails[lo - 1] : SIZE_MAX;
    tails[lo] = i;
    if (lo == used) ++used;
  }
  if (used) {
    size_t last = tails[used - 1];
    for (size_t i = used; i; last = previous[last]) indices[--i] = last;
  }
  *length = used;
  return CRPX_OK;
}

crpx_status
crpx_longest_increasing_subsequence (const size_t *keys, size_t n, size_t *indices, size_t *length, size_t *tails,
                                     size_t *previous)
{ return longest_chain (keys, NULL, n, indices, length, tails, previous); }

crpx_status
crpx_longest_ordered_intervals (const size_t *lower, const size_t *upper, size_t n, size_t *indices, size_t *length,
                                size_t *tails, size_t *previous)
{
  if (n && !upper) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  return longest_chain (lower, upper, n, indices, length, tails, previous);
}

/* Forward the original ABI to the same implementation as the public names above. */
crpx_status
crpx_assignment_solve (const double *costs, size_t rows, size_t columns, size_t *row_to_column, double *total)
{ return crpx_assignment_solve_hungarian (costs, rows, columns, row_to_column, total); }
