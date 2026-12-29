/* SPDX-License-Identifier: MIT */
/* File formats use a decimal point regardless of the application's numeric locale.
   Ask snprintf for this thread's separator without changing process settings. */
#ifndef CRPX_MATRIX_IO_INTERNAL_H
#define CRPX_MATRIX_IO_INTERNAL_H
#include "file_compression.h"
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline int
matrix_number (const char *text, double *value)
{
  char local[96], *end;
  errno = 0;
  *value = strtod (text, &end);
  /* Retry with the local separator only if the ordinary conversion stopped at a point. */
  const char *point = end;
  if (*point == '.') {
    char sample[16];
    int n = snprintf (sample, sizeof sample, "%.1f", 1.5);
    if (n < 3 || (size_t)n >= sizeof sample) return 0;
    if (sample[1] != '.') {
      size_t left = (size_t)(point - text);
      if (strlen (text) + n >= sizeof local) return 0;
      memcpy (local, text, left);
      memcpy (local + left, sample + 1, n - 2);
      strcpy (local + left + n - 2, point + 1);
      text = local;
      errno = 0;
      *value = strtod (text, &end);
    }
  }
  return end != text && !*end && isfinite (*value) && (errno != ERANGE || (*value != 0 && fabs (*value) < DBL_MIN));
}

static inline crpx_status
matrix_write_number (crpx_file *file, double x, char separator)
{
  char number[64];
  int n = snprintf (number, sizeof number, "%.*g", DBL_DECIMAL_DIG, x);
  if (n <= 0 || (size_t)n >= sizeof number) return CRPX_ERROR_NUMERIC;
  /* The first non-digit after the sign and mantissa digits is a decimal point or exponent. */
  char *p = number + strspn (number, "-0123456789");
  if (*p && *p != 'e') {
    char *digits = p + strcspn (p, "0123456789");
    *p++ = '.';
    if (digits != p) memmove (p, digits, strlen (digits) + 1);
  }
  size_t length = strlen (number);
  number[length] = separator;
  return crpx_file_write (file, number, length + 1);
}
#endif
