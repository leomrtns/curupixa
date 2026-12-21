/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Describe recoverable C API errors so applications and language bindings can report failed calculations. */
#include "status.h"
#include <errno.h>

#if defined(_MSC_VER) && !defined(__clang__)
#define CRPX_THREAD_LOCAL __declspec (thread)
#else
#define CRPX_THREAD_LOCAL _Thread_local
#endif

static CRPX_THREAD_LOCAL crpx_status_handler error_handler;
static CRPX_THREAD_LOCAL crpx_status last_error;
static CRPX_THREAD_LOCAL int reporting;
static CRPX_THREAD_LOCAL crpx_diagnostic_handler diagnostic_handler;

crpx_status_handler
crpx_status_set_handler (crpx_status_callback callback, void *user_data)
{
  crpx_status_handler previous = error_handler;
  error_handler.callback = callback;
  error_handler.user_data = user_data;
  return previous;
}

crpx_status
crpx_status_last_error (void)
{
  return last_error;
}

void
crpx_status_clear_error (void)
{
  if (!reporting) last_error = CRPX_OK;
}

crpx_status
crpx_status_report (crpx_status status, const char *file, int line, const char *function)
{
  if (status == CRPX_OK) return status;
  return crpx_status_report_completion (status, file, line, function);
}

crpx_status
crpx_status_report_completion (crpx_status status, const char *file, int line, const char *function)
{
  if (reporting) return status;
  if (status != CRPX_OK) last_error = status;
  crpx_status_handler handler = error_handler;
  if (handler.callback) {
    int saved_errno = errno;
    reporting = 1;
    handler.callback (handler.user_data, status, file, line, function);
    reporting = 0;
    errno = saved_errno;
  }
  return status;
}

crpx_diagnostic_handler
crpx_diagnostic_set_handler (crpx_diagnostic_callback callback, void *user_data)
{
  crpx_diagnostic_handler previous = diagnostic_handler;
  diagnostic_handler.callback = callback;
  diagnostic_handler.user_data = user_data;
  return previous;
}

void
crpx_diagnostic_message (crpx_diagnostic_level level, const char *file, int line, const char *function,
                         const char *message)
{
  if (reporting || !message || level < CRPX_DIAGNOSTIC_ERROR || level > CRPX_DIAGNOSTIC_INFO) return;
  if (diagnostic_handler.callback) {
    int saved_errno = errno;
    reporting = 1;
    diagnostic_handler.callback (diagnostic_handler.user_data, level, file, line, function, message);
    reporting = 0;
    errno = saved_errno;
  }
}

/* Return a borrowed immutable description without global error storage. */
const char *
crpx_status_string (crpx_status status)
{
  switch (status) {
  case CRPX_OK:
    return "success";
  case CRPX_ERROR_INVALID_ARGUMENT:
    return "invalid argument";
  case CRPX_ERROR_ALLOCATION:
    return "memory allocation failed";
  case CRPX_ERROR_OVERFLOW:
    return "size or arithmetic overflow";
  case CRPX_ERROR_OUT_OF_RANGE:
    return "index out of range";
  case CRPX_ERROR_PARSE:
    return "invalid input syntax";
  case CRPX_ERROR_TOPOLOGY:
    return "invalid tree topology";
  case CRPX_ERROR_NOT_FOUND:
    return "item not found";
  case CRPX_ERROR_IO:
    return "input/output failure";
  case CRPX_ERROR_UNSUPPORTED:
    return "unsupported operation";
  case CRPX_ERROR_CONVERGENCE:
    return "numerical iteration did not converge";
  case CRPX_ERROR_RANK:
    return "numerically rank-deficient matrix";
  case CRPX_ERROR_NUMERIC:
    return "numerical arithmetic failed";
  case CRPX_ERROR_INCREASE:
    return "optimisation objective increased";
  }
  return "unknown status";
}
