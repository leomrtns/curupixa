/*
 * This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file lowlevel.c
   \brief Lowest level basic functions, that should be available to all other modules. */

/* Provide platform definitions, allocation helpers and logging used by the runtime context. */
#include "lowlevel.h"
#include "runtime_internal.h"

void *
crpx_malloc_with_errmsg (const char *file, int line, crpx_global_t context, size_t size)
{
  if (!size) return NULL;
  void *value = malloc (size);
  if (!value) {
    CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    crpx_logger_message (CRPX_LOGLEVEL_ERROR, file, line, context, "Failed to allocate %zu bytes", size);
  }
  return value;
}

void *
crpx_calloc_with_errmsg (const char *file, int line, crpx_global_t context, size_t count, size_t size)
{
  if (!count || !size) return NULL;
  if (count > SIZE_MAX / size) {
    errno = ENOMEM;
    CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    crpx_logger_message (CRPX_LOGLEVEL_ERROR, file, line, context, "Allocation size overflow");
    return NULL;
  }
  void *value = calloc (count, size);
  if (!value) {
    CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    crpx_logger_message (CRPX_LOGLEVEL_ERROR, file, line, context, "Failed to allocate %zu members of %zu bytes", count,
                         size);
  }
  return value;
}

void *
crpx_realloc_with_errmsg (const char *file, int line, crpx_global_t context, void *pointer, size_t size)
{
  if (!size) { free (pointer); return NULL; }
  void *value = realloc (pointer, size);
  if (!value) {
    CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    crpx_logger_message (CRPX_LOGLEVEL_ERROR, file, line, context, "Failed to reallocate %zu bytes", size);
  }
  return value;
}

void *
crpx_reallocarray_with_errmsg (const char *file, int line, crpx_global_t context, void *pointer, size_t count,
                               size_t size)
{
  if (size && count > SIZE_MAX / size) {
    errno = ENOMEM;
    CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    crpx_logger_message (CRPX_LOGLEVEL_ERROR, file, line, context, "Allocation size overflow");
    return NULL;
  }
  return crpx_realloc_with_errmsg (file, line, context, pointer, count * size);
}

void
crpx_free_with_errmsg (const char *file, int line, crpx_global_t context, void *pointer)
{
  (void)file;
  (void)line;
  (void)context;
  free (pointer);
}

void
crpx_fprintf_colour (FILE *stream, int regular, int colour, const char *message, const char *normaltext, ...)
{
  va_list arguments;
  if (!stream || !message || !normaltext) return;
  if (regular < 0 || regular > 6) regular = 0;
  if (colour < 0 || colour > 7) colour = 1;
  fprintf (stream, "\033[%d;%dm%s\033[0m", regular == 1 ? 1 : 0, 30 + colour, message);
  va_start (arguments, normaltext);
  vfprintf (stream, normaltext, arguments);
  va_end (arguments);
}

static const char *const level_names[] = {"FATAL", "ERROR", "WARNING", "INFO", "VERBOSE", "DEBUG"};

void
crpx_logger_message (uint8_t level, const char *file, int line, crpx_global_t context, const char *format, ...)
{
  if (!context || !format || level > CRPX_LOGLEVEL_DEBUG) return;
  crpx_runtime_lock (&context->runtime_state->logger_lock);
  if (level == CRPX_LOGLEVEL_FATAL) context->error = 2;
  else if (level == CRPX_LOGLEVEL_ERROR && !context->error) context->error = 1;
  FILE *outputs[2] = {stderr, context->logfile};
  uint8_t levels[2] = {context->loglevel_stderr, context->loglevel_file};
  for (size_t i = 0; i < 2; i++) {
    if (!outputs[i] || level > levels[i]) continue;
    va_list arguments;
    fprintf (outputs[i], "[%s] ", level_names[level]);
    va_start (arguments, format);
    vfprintf (outputs[i], format, arguments);
    va_end (arguments);
    if (level <= CRPX_LOGLEVEL_ERROR || level == CRPX_LOGLEVEL_DEBUG)
      fprintf (outputs[i], " [file %s line %d]", file ? file : "?", line);
    fputc ('\n', outputs[i]);
    fflush (outputs[i]);
  }
  crpx_runtime_unlock (&context->runtime_state->logger_lock);
}

void
crpx_logger_set_level (crpx_global_t context, uint8_t level)
{
  if (!context) return;
  if (level > CRPX_LOGLEVEL_DEBUG) level = CRPX_LOGLEVEL_DEBUG;
  crpx_runtime_lock (&context->runtime_state->logger_lock);
  context->loglevel_stderr = level;
  crpx_runtime_unlock (&context->runtime_state->logger_lock);
}

void
crpx_logger_set_file (crpx_global_t context, const char *filename, const char *level_string)
{
  (void)crpx_logger_set_file_checked (context, filename, level_string);
}

crpx_status
crpx_logger_set_file_checked (crpx_global_t context, const char *filename, const char *level_string)
{
  if (!context || !filename) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  FILE *replacement = fopen (filename, "a");
  if (!replacement) {
    crpx_logger_error (context, "Could not open log file %s", filename);
    return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  }
  crpx_runtime_lock (&context->runtime_state->logger_lock);
  FILE *previous = context->logfile;
  context->logfile = replacement;
  context->loglevel_file = crpx_logger_parse_level (level_string, NULL);
  if (previous) fclose (previous);
  crpx_runtime_unlock (&context->runtime_state->logger_lock);
  return CRPX_OK;
}

void
crpx_logger_status_callback (void *context, crpx_status status, const char *file, int line, const char *function)
{
  uint8_t level = CRPX_LOGLEVEL_ERROR;
  if (status == CRPX_OK) level = CRPX_LOGLEVEL_INFO;
  else if (status == CRPX_ERROR_CONVERGENCE || status == CRPX_ERROR_INCREASE) level = CRPX_LOGLEVEL_WARN;
  crpx_logger_message (level, file, line, context, "%s: %s", function ? function : "?", crpx_status_string (status));
}

void
crpx_logger_diagnostic_callback (void *context, crpx_diagnostic_level level, const char *file, int line,
                                 const char *function, const char *message)
{
  uint8_t severity = level == CRPX_DIAGNOSTIC_ERROR     ? CRPX_LOGLEVEL_ERROR
                     : level == CRPX_DIAGNOSTIC_WARNING ? CRPX_LOGLEVEL_WARN
                                                        : CRPX_LOGLEVEL_INFO;
  crpx_logger_message (severity, file, line, context, "%s: %s", function ? function : "?", message ? message : "");
}

uint8_t
crpx_logger_get_error (crpx_global_t context)
{
  if (!context) return 0;
  crpx_runtime_lock (&context->runtime_state->logger_lock);
  uint8_t error = context->error;
  crpx_runtime_unlock (&context->runtime_state->logger_lock);
  return error;
}

void
crpx_logger_clear_error (crpx_global_t context)
{
  if (!context) return;
  crpx_runtime_lock (&context->runtime_state->logger_lock);
  context->error = 0;
  crpx_runtime_unlock (&context->runtime_state->logger_lock);
}

uint8_t
crpx_logger_parse_level (const char *level_string, char *level_output)
{
  uint8_t level = CRPX_LOGLEVEL_ERROR;
  if (level_string) switch (level_string[0]) {
    case 'f':
    case 'F':
      level = CRPX_LOGLEVEL_FATAL;
      break;
    case 'w':
    case 'W':
      level = CRPX_LOGLEVEL_WARN;
      break;
    case 'i':
    case 'I':
      level = CRPX_LOGLEVEL_INFO;
      break;
    case 'v':
    case 'V':
      level = CRPX_LOGLEVEL_VERBOSE;
      break;
    case 'd':
    case 'D':
      level = CRPX_LOGLEVEL_DEBUG;
      break;
    default:
      break;
    }
  if (level_output) strcpy (level_output, level_names[level]);
  return level;
}

/* Forward the original ABI to the same implementation as the public names above. */
uint8_t
crpx_get_logger_level_number (const char *level_string, char *level_output)
{ return crpx_logger_parse_level (level_string, level_output); }
