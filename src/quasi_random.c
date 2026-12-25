/* Copyright (C) 2026 Leonardo de Oliveira Martins
   SPDX-License-Identifier: MIT */
/* Compatibility interface over the checked, seekable numerical sequence module. */
#include "quasi_random.h"
#include <math.h>

static void
log_quasi_failure (crpx_global_t context, crpx_status status)
{
  if (status != CRPX_OK) crpx_logger_error (context, "Quasi-random operation failed: %s", crpx_status_string (status));
}

static crpx_status quasi_randomise (crpx_quasi_random_t q);

crpx_quasi_random_t
crpx_quasi_random_new (crpx_global_t context, size_t dimensions)
{
  if (!context || !dimensions || dimensions > 2048) {
    log_quasi_failure (context, CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT));
    return NULL;
  }
  crpx_quasi_random_t q = calloc (1, sizeof (*q));
  if (!q) { log_quasi_failure (context, CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION)); return NULL; }
  q->size = dimensions;
  q->rem = dimensions;
  q->cglob = crpx_global_retain (context);
  if (!q->cglob) { free (q); return NULL; }
  q->r = calloc (dimensions, sizeof (double));
  q->slopes = malloc (dimensions * sizeof (double));
  crpx_status status = CRPX_OK;
  if (!q->r || !q->slopes) status = CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  if (status == CRPX_OK) status = crpx_quasi_sequence_new (CRPX_QUASI_HALTON, dimensions, &q->halton);
  if (status == CRPX_OK) status = crpx_quasi_sequence_new (CRPX_QUASI_REVERSE_HALTON, dimensions, &q->reverse);
  if (status == CRPX_OK) status = quasi_randomise (q);
  if (status != CRPX_OK) { log_quasi_failure (context, status); crpx_quasi_random_free (q); return NULL; }
  return q;
}
void
crpx_quasi_random_free (crpx_quasi_random_t q)
{
  if (!q) return;
  crpx_quasi_sequence_free (q->halton);
  crpx_quasi_sequence_free (q->reverse);
  free (q->r);
  free (q->slopes);
  crpx_global_free (q->cglob);
  free (q);
}
static crpx_status
quasi_randomise (crpx_quasi_random_t q)
{
  if (!q || !q->cglob || !q->r || !q->slopes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  q->iteration = 0;
  for (size_t i = 0; i < q->size; i++) {
    uint64_t value;
    do {
      crpx_status status = crpx_random_64bits_checked (q->cglob, &value);
      if (status != CRPX_OK) return status;
    } while (!(value >> 11));
    q->r[i] = 0;
    q->slopes[i] = (double)(value >> 11) / 9007199254740992.0;
  }
  return CRPX_OK;
}

static crpx_status
quasi_next_additive (crpx_quasi_random_t q)
{
  if (!q || !q->r || !q->slopes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (q->iteration == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  q->iteration++;
  for (size_t i = 0; i < q->size; i++) {
    q->r[i] += q->slopes[i];
    if (q->r[i] >= 1) q->r[i] -= 1;
  }
  return CRPX_OK;
}

static crpx_status
next_halton (crpx_quasi_random_t q, bool reversed_coordinates)
{
  if (!q || !q->r || !(reversed_coordinates ? q->halton : q->reverse))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status;
  if (q->iteration == SIZE_MAX || q->iteration >= UINT64_C (9007199254740991))
    status = CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  else {
    crpx_quasi_sequence *sequence = reversed_coordinates ? q->halton : q->reverse;
    status = crpx_quasi_sequence_seek (sequence, ++q->iteration);
    if (status == CRPX_OK) status = crpx_quasi_sequence_next (sequence, q->r, q->size);
  }
  if (status != CRPX_OK) {
    for (size_t i = 0; i < q->size; i++) q->r[i] = NAN;
    return status;
  }
  /* Preserve the original interface's reversed coordinate order. */
  if (reversed_coordinates)
    for (size_t i = 0; i < q->size / 2; i++) {
      double x = q->r[i];
      q->r[i] = q->r[q->size - i - 1];
      q->r[q->size - i - 1] = x;
    }
  return CRPX_OK;
}

/* Primary operations return their status and also report context-bound errors; callers need no separate checked/void family. */
crpx_status
crpx_quasi_random_randomise (crpx_quasi_random_t q)
{
  crpx_status status = quasi_randomise (q);
  log_quasi_failure (q ? q->cglob : NULL, status);
  return status;
}
crpx_status
crpx_quasi_random_next_additive (crpx_quasi_random_t q)
{
  crpx_status status = quasi_next_additive (q);
  log_quasi_failure (q ? q->cglob : NULL, status);
  return status;
}
crpx_status
crpx_quasi_random_next_reverse_halton (crpx_quasi_random_t q)
{
  crpx_status status = next_halton (q, false);
  log_quasi_failure (q ? q->cglob : NULL, status);
  return status;
}
crpx_status
crpx_quasi_random_next_halton_reversed_coordinates (crpx_quasi_random_t q)
{
  crpx_status status = next_halton (q, true);
  log_quasi_failure (q ? q->cglob : NULL, status);
  return status;
}
