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

crpx_quasi_random_t
new_crpx_quasi_random (crpx_global_t context, size_t dimensions)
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
  q->r = calloc (dimensions, sizeof (double));
  q->ko = malloc (dimensions * sizeof (double));
  crpx_status status = CRPX_OK;
  if (!q->r || !q->ko) status = CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  if (status == CRPX_OK) status = crpx_quasi_sequence_new (CRPX_QUASI_HALTON, dimensions, &q->halton);
  if (status == CRPX_OK) status = crpx_quasi_sequence_new (CRPX_QUASI_REVERSE_HALTON, dimensions, &q->reverse);
  if (status == CRPX_OK) status = crpx_quasi_random_reset_checked (q);
  if (status != CRPX_OK) { log_quasi_failure (context, status); del_crpx_quasi_random (q); return NULL; }
  return q;
}
void
del_crpx_quasi_random (crpx_quasi_random_t q)
{
  if (!q) return;
  crpx_quasi_sequence_free (q->halton);
  crpx_quasi_sequence_free (q->reverse);
  free (q->r);
  free (q->ko);
  crpx_global_finalise (q->cglob);
  free (q);
}
crpx_status
crpx_quasi_random_reset_checked (crpx_quasi_random_t q)
{
  if (!q || !q->cglob || !q->r || !q->ko) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  q->iteration = 0;
  for (size_t i = 0; i < q->size; i++) {
    uint64_t value;
    do {
      crpx_status status = crpx_random_64bits_checked (q->cglob, &value);
      if (status != CRPX_OK) return status;
    } while (!(value >> 11));
    q->r[i] = 0;
    q->ko[i] = (double)(value >> 11) / 9007199254740992.0;
  }
  return CRPX_OK;
}
void
crpx_quasi_random_reset (crpx_quasi_random_t q)
{
  log_quasi_failure (q ? q->cglob : NULL, crpx_quasi_random_reset_checked (q));
}
crpx_status
crpx_quasi_random_next_korobov_checked (crpx_quasi_random_t q)
{
  if (!q || !q->r || !q->ko) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (q->iteration == SIZE_MAX) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  q->iteration++;
  for (size_t i = 0; i < q->size; i++) {
    q->r[i] += q->ko[i];
    if (q->r[i] >= 1) q->r[i] -= 1;
  }
  return CRPX_OK;
}
void
crpx_quasi_random_next_korobov (crpx_quasi_random_t q)
{
  log_quasi_failure (q ? q->cglob : NULL, crpx_quasi_random_next_korobov_checked (q));
}
static crpx_status
next_halton (crpx_quasi_random_t q, bool original)
{
  if (!q || !q->r || !(original ? q->halton : q->reverse)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status;
  if (q->iteration == SIZE_MAX || q->iteration >= UINT64_C (9007199254740991))
    status = CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  else {
    crpx_quasi_sequence *sequence = original ? q->halton : q->reverse;
    status = crpx_quasi_sequence_seek (sequence, ++q->iteration);
    if (status == CRPX_OK) status = crpx_quasi_sequence_next (sequence, q->r, q->size);
  }
  if (status != CRPX_OK) {
    for (size_t i = 0; i < q->size; i++) q->r[i] = NAN;
    return status;
  }
  /* Preserve the original interface's reversed coordinate order. */
  if (original)
    for (size_t i = 0; i < q->size / 2; i++) {
      double x = q->r[i];
      q->r[i] = q->r[q->size - i - 1];
      q->r[q->size - i - 1] = x;
    }
  return CRPX_OK;
}
crpx_status
crpx_quasi_random_next_halton_checked (crpx_quasi_random_t q)
{
  return next_halton (q, false);
}
void
crpx_quasi_random_next_halton (crpx_quasi_random_t q)
{
  log_quasi_failure (q ? q->cglob : NULL, crpx_quasi_random_next_halton_checked (q));
}
crpx_status
crpx_quasi_random_next_halton_original_checked (crpx_quasi_random_t q)
{
  return next_halton (q, true);
}
void
crpx_quasi_random_next_halton_original (crpx_quasi_random_t q)
{
  log_quasi_failure (q ? q->cglob : NULL, crpx_quasi_random_next_halton_original_checked (q));
}
