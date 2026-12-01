/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file status.h
    \brief Describe recoverable C API errors so applications and language bindings can report failed calculations.
 */
#ifndef CURUPIXA_STATUS_H
#define CURUPIXA_STATUS_H

#ifdef __cplusplus
extern "C" {
#endif

/* New APIs return a status and leave ownership with the caller. No process-global last-error variable, callbacks,
   logging, MPI calls or process termination. */
typedef enum crpx_status {
  CRPX_OK = 0,
  CRPX_ERROR_INVALID_ARGUMENT,
  CRPX_ERROR_ALLOCATION,
  CRPX_ERROR_OVERFLOW,
  CRPX_ERROR_OUT_OF_RANGE,
  CRPX_ERROR_PARSE,
  CRPX_ERROR_TOPOLOGY,
  CRPX_ERROR_NOT_FOUND,
  CRPX_ERROR_IO,
  CRPX_ERROR_UNSUPPORTED,
  CRPX_ERROR_CONVERGENCE,
  CRPX_ERROR_RANK, /**< Required numerical rank is absent. */
  CRPX_ERROR_NUMERIC, /**< Non-finite or otherwise unusable numerical arithmetic. */
  CRPX_ERROR_INCREASE /**< Optimisation objective increased beyond its allowed round-off. */
} crpx_status;

/*! Return a borrowed immutable description; unknown enum values give
    "unknown status". The caller must not free or modify the string. */
const char *crpx_status_string(crpx_status status);

#ifdef __cplusplus
}
#endif
#endif
