/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file status.h
   \brief Describe recoverable C API errors so applications and language bindings can report failed calculations. */
#ifndef CURUPIXA_STATUS_H
#define CURUPIXA_STATUS_H

#ifdef __cplusplus
extern "C" {
#endif

/* APIs return a status and leave ownership with the caller. Diagnostics are local to the calling thread; no API terminates the process. */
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
  CRPX_ERROR_RANK,    /**< Required numerical rank is absent. */
  CRPX_ERROR_NUMERIC, /**< Non-finite or otherwise unusable numerical arithmetic. */
  CRPX_ERROR_INCREASE /**< Optimisation objective increased beyond its allowed round-off. */
} crpx_status;

/*! Return a borrowed immutable description; unknown enum values give "unknown status". The caller must not free or modify the string. */
const char *crpx_status_string (crpx_status status);

/*! Optional diagnostics. The callback runs synchronously on the calling thread and must not throw or longjmp. file and function are borrowed
   strings. Each failing return may report, including propagation through callers. A diagnostic may also describe a failed internal attempt.
   An explicit completion report can deliver CRPX_OK. Use the API's return value to decide whether it succeeded. */
typedef void (*crpx_status_callback) (void *user_data, crpx_status status, const char *file, int line,
                                      const char *function);
typedef struct crpx_status_handler {
  crpx_status_callback callback;
  void *user_data;
} crpx_status_handler;

/*! Install a handler for this thread, returning the previous binding for scoped restoration. NULL disables callbacks (the default). The
   caller owns user_data and must keep it alive until the binding is replaced. Each worker installs its own binding. Callbacks may call
   library functions: recursive diagnostics are suppressed and do not replace the original failure. */
crpx_status_handler crpx_status_set_handler (crpx_status_callback callback, void *user_data);

/*! Most recent reported failure on this thread, initially CRPX_OK. Successful calls do not clear it. This is supplemental diagnostic state
   for legacy sentinel APIs, not a substitute for checking returned statuses. Clear it before a legacy call when needed. */
crpx_status crpx_status_last_error (void);
void crpx_status_clear_error (void);

/*! Record and report a failure, returning status unchanged. CRPX_OK has no diagnostic side effects. */
crpx_status crpx_status_report (crpx_status status, const char *file, int line, const char *function);
#define CRPX_REPORT_STATUS(status) crpx_status_report ((status), __FILE__, __LINE__, __func__)

/*! Report an operation's final status and return it unchanged. CRPX_OK invokes the handler and preserves the last error. Other statuses
   follow crpx_status_report. Recursive reports from a handler are suppressed. */
crpx_status crpx_status_report_completion (crpx_status status, const char *file, int line, const char *function);

/* Rich per-thread messages complement status codes. Warning/info messages never set last_error. Callback data is borrowed under the same
   lifetime and recursion rules as crpx_status_set_handler(). Set a runtime logger adapter or an application callback in each worker. */
typedef enum { CRPX_DIAGNOSTIC_ERROR = 1, CRPX_DIAGNOSTIC_WARNING = 2, CRPX_DIAGNOSTIC_INFO = 3 } crpx_diagnostic_level;
typedef void (*crpx_diagnostic_callback) (void *data, crpx_diagnostic_level level, const char *file, int line,
                                          const char *function, const char *message);
typedef struct {
  crpx_diagnostic_callback callback;
  void *user_data;
} crpx_diagnostic_handler;
crpx_diagnostic_handler crpx_diagnostic_set_handler (crpx_diagnostic_callback callback, void *user_data);
void crpx_diagnostic_message (crpx_diagnostic_level level, const char *file, int line, const char *function,
                              const char *message);

#ifdef __cplusplus
}
#endif
#endif
