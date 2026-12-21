# `<curupixa/global/lowlevel.h>`
Provide platform definitions, allocation helpers and logging used by the runtime context.

Include `<curupixa/global/lowlevel.h>` and link `curupixa::runtime`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/lowlevel.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [runtime and hashing](../runtime-and-hashing.md), [random hashing](../random-hashing.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`global/context_types.h`](global_context_types.md) | Included automatically. |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_calloc_with_errmsg()`](#crpx_calloc_with_errmsg), [`crpx_free_with_errmsg()`](#crpx_free_with_errmsg), [`crpx_get_logger_level_number()`](#crpx_get_logger_level_number), [`crpx_global_retain()`](#crpx_global_retain), [`crpx_link_add_global_pointer()`](#crpx_link_add_global_pointer), [`crpx_logger_clear_error()`](#crpx_logger_clear_error), [`crpx_logger_diagnostic_callback()`](#crpx_logger_diagnostic_callback), [`crpx_logger_get_error()`](#crpx_logger_get_error), [`crpx_logger_message()`](#crpx_logger_message), [`crpx_logger_set_file()`](#crpx_logger_set_file), [`crpx_logger_set_file_checked()`](#crpx_logger_set_file_checked), [`crpx_logger_set_level()`](#crpx_logger_set_level), [`crpx_logger_status_callback()`](#crpx_logger_status_callback), [`crpx_malloc_with_errmsg()`](#crpx_malloc_with_errmsg), [`crpx_realloc_with_errmsg()`](#crpx_realloc_with_errmsg), [`crpx_reallocarray_with_errmsg()`](#crpx_reallocarray_with_errmsg).
### crpx_calloc_with_errmsg
\brief Memory-safe calloc() function, with default error message in case of failure. Variadic args start at cglobal

```c
void *crpx_calloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, size_t nmemb, size_t size);
```
### crpx_free_with_errmsg
\brief Memory-safe free() function, with default error message in case of failure. Variadic args start at cglobal. If cglobal==NULL no message is print

```c
void crpx_free_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr);
```
### crpx_get_logger_level_number
```c
uint8_t crpx_get_logger_level_number (const char *level_string, char *level_stdout);
```
### crpx_global_retain
Retain one ownership reference; NULL is accepted. The caller must still own a live reference.

```c
crpx_global_t crpx_global_retain (crpx_global_t original);
```
### crpx_link_add_global_pointer
Legacy source-compatible assignment helper; prefer explicit crpx_global_retain().

```c
#define crpx_link_add_global_pointer(original, destination) ((destination) = crpx_global_retain (original))

void crpx_fprintf_colour (FILE *stream, int regular, int colour, const char *message, const char *normaltext, ...);
```
### crpx_logger_clear_error
```c
void crpx_logger_clear_error (crpx_global_t context);
```
### crpx_logger_diagnostic_callback
Synchronised access to the legacy sticky error flag (0 none, 1 error, 2 fatal). Direct field access requires exclusive ownership.

```c
void crpx_logger_diagnostic_callback (void *context, crpx_diagnostic_level level, const char *file, int line,
                                      const char *function, const char *message);
```
### crpx_logger_get_error
```c
uint8_t crpx_logger_get_error (crpx_global_t context);
```
### crpx_logger_message
Print to stderr and the optional log file at the context's configured levels. Calls sharing a context are serialised. Independent contexts writing to the same destination may interleave messages. ERROR and FATAL set a sticky flag even when output is filtered; neither terminates the process. Use crpx_logger_error(context, "message") etc.; variadic arguments start at context.

```c
void crpx_logger_message (uint8_t level, const char *c_file, const int c_line, crpx_global_t cglobal, const char *fmt,
                          ...);
```
### crpx_logger_set_file
```c
void crpx_logger_set_file (crpx_global_t cglobal, const char *filename, const char *level_string);
```
### crpx_logger_set_file_checked
Checked logger configuration; failure preserves the old destination.

```c
crpx_status crpx_logger_set_file_checked (crpx_global_t cglobal, const char *filename, const char *level_string);
```
### crpx_logger_set_level
```c
void crpx_logger_set_level (crpx_global_t cglobal, uint8_t level);
```
### crpx_logger_status_callback
Bind with crpx_status_set_handler(crpx_logger_status_callback, context) in each worker. Successful completions use INFO, iteration limits and objective increases use WARNING, and other failures use ERROR. Keep the context live until the handler is replaced.

```c
void crpx_logger_status_callback (void *context, crpx_status status, const char *file, int line, const char *function);
```
### crpx_malloc_with_errmsg
\brief Memory-safe malloc() function, with default error message in case of failure. Variadic args start at cglobal

```c
void *crpx_malloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, size_t size);
```
### crpx_realloc_with_errmsg
! \brief Memory-safe realloc() function, with default error message in case of failure. Variadic args start at cglobal. In case of error, it does _not_ touch/free *ptr, but returns NULL; thus DO NOT "ptr = realloc (ptr)" but use a pivot/tmp pointer instead

```c
void *crpx_realloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr, size_t size);
```
### crpx_reallocarray_with_errmsg
! \brief Memory-safe reallocarray() function, with default error message in case of failure. Variadic args start at cglobal. In case of error, it does _not_ touch/free *ptr, but returns NULL; thus DO NOT ptr = reallocarray (ptr) but use a pivot/tmp instead

```c
void *crpx_reallocarray_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr,
                                     size_t nmemb, size_t size);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef _global_lowlevel_h_
#define _global_lowlevel_h_
#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

#if defined(WIN32) || defined(_WIN32) || defined(__WIN32__) || defined(__NT__)
#define CRPX_OS_WINDOWS
#elif defined(__linux__) || defined(__unix__) || defined(_POSIX_VERSION)
#define CRPX_OS_UNIX
#elif defined(__APPLE__) || defined(__MACH__)
#define CRPX_OS_MACOS
#else
#error "Unknown compiler"
#endif

#include "config.h"
#include "context_types.h"
#include "../status.h"

#include <stdio.h>
#include <stdlib.h>    /* random number, searching, sorting, EXIT_SUCCESS */
#include <string.h>    /* string manipulation */
#include <stdarg.h>    /* Access to va_arg, va_list */
#include <stdint.h>    /* standard integer types (int32_t typedef etc.) */
#include <ctype.h>     /* char operation functions (e.g. isspace() ), case convertion */
#include <math.h>      /* standard math functions (e.g. exp() ) */
#include <float.h>     /* DBL_MAX_EXP, DBL_EPSILON constants (to avoid underflow etc) */
#include <time.h>      /* speed profiling(e.g. clock(), clock_gettime(), struct timespec ) */
#include <unistd.h>    /* sysconf(), getrandom() getentropy(), and getpid() function, used together with sys/types.h */
#include <sys/time.h>  /* random seed (e.g. gettimeofday(), struct timeval) */
#include <sys/types.h> /* pid_t for process ID, used together with unistd.h */
#include <fcntl.h>     /* open() read() close() for /dev/urandom */
#include <sys/stat.h>  /* mkdir(); returns EEXIST from sys/types.h if dir already exist (as dir or not) */
#include <libgen.h>    /* standard XPG basename() - the one provided by string.h is a GNU extension, fails on macOSX */
#include <stdbool.h>   /* macros bool, true, and false */
#include <limits.h>    /* UINT_MAX etc */
#include <errno.h>     /* errno, perror(), strerror() */
#include <assert.h>

// errno.h, sys/time.h, and time.h may be wing64 extensions so will work only on "unix-aware" Windows systems

#ifdef CRPX_OS_WINDOWS
#include <windows.h>  /* GetTickCount() */
#include <wincrypt.h> /* CryptAcquireContext() CryptGenRandom() */
#include <crtdefs.h>  /* size_t in windows, mingw */
#else
//  #include <sys/times.h>  /* speed profiling in clock ticks (e.g. times() ) */ // unused at the moment
#if defined(__linux__)
#include <sys/syscall.h>
#endif
#endif

#ifdef _OPENMP
#include <omp.h> /* OpenMP parallel threading library when available */
#define CRPX_THREAD_NUM                                                                                                \
  omp_get_thread_num () /* may not be most generic approach, but useful in  get_rng (cglobal, CRPX_TRHEAD_NUM) */
#else
#define CRPX_THREAD_NUM 0
#endif

#if defined HAVE_SSE || defined HAVE_AVX /* these are defined in config.h, not __SSE2__ from gcc */
//#if defined __SSE4_2__ || defined __AVX2__    /* we compile with -msse4.2 or -mno-sse (i.e. whole range is included or excluded) */
#include <immintrin.h>
#endif

/* Global constants */

#if defined(__GNUC__) && __GNUC__ >= 7
#define CRPX_attribute_FALLTHROUGH __attribute__ ((fallthrough));
#else
#define CRPX_attribute_FALLTHROUGH ((void)0);
#endif /* __GNUC__ >= 7 */

#define CRPX_MIN(x, y) (((x) < (y)) ? (x) : (y))
#define CRPX_MAX(x, y) (((x) > (y)) ? (x) : (y))
#define CRPX_MOD(a) (((a) > 0) ? (a) : (-a))

#define CRPX_LOGLEVEL_FATAL 0U // enum{} would complain about unsigned
#define CRPX_LOGLEVEL_ERROR 1U
#define CRPX_LOGLEVEL_WARN 2U
#define CRPX_LOGLEVEL_INFO 3U
#define CRPX_LOGLEVEL_VERBOSE 4U
#define CRPX_LOGLEVEL_DEBUG 5U
#define crpx_logger_fatal(...) crpx_logger_message (CRPX_LOGLEVEL_FATAL, __FILE__, __LINE__, __VA_ARGS__)
#define crpx_logger_error(...) crpx_logger_message (CRPX_LOGLEVEL_ERROR, __FILE__, __LINE__, __VA_ARGS__)
#define crpx_logger_warning(...) crpx_logger_message (CRPX_LOGLEVEL_WARN, __FILE__, __LINE__, __VA_ARGS__)
#define crpx_logger_info(...) crpx_logger_message (CRPX_LOGLEVEL_INFO, __FILE__, __LINE__, __VA_ARGS__)
#define crpx_logger_verbose(...) crpx_logger_message (CRPX_LOGLEVEL_VERBOSE, __FILE__, __LINE__, __VA_ARGS__)
#define crpx_logger_debug(...) crpx_logger_message (CRPX_LOGLEVEL_DEBUG, __FILE__, __LINE__, __VA_ARGS__)

#define crpx_free(...) crpx_free_with_errmsg (__FILE__, __LINE__, __VA_ARGS__)
#define crpx_malloc(...) crpx_malloc_with_errmsg (__FILE__, __LINE__, __VA_ARGS__)
#define crpx_calloc(...) crpx_calloc_with_errmsg (__FILE__, __LINE__, __VA_ARGS__)
#define crpx_realloc(...) crpx_realloc_with_errmsg (__FILE__, __LINE__, __VA_ARGS__)
#define crpx_reallocarray(...) crpx_reallocarray_with_errmsg (__FILE__, __LINE__, __VA_ARGS__)

/* Context lifetime is reference-counted. Retain a reference before publishing it to another thread. RNG calls and logging are serialised,
   including callers outside OpenMP. Per-worker streams avoid lock contention and make results independent of scheduling. Direct field
   mutation requires exclusive access. */
struct crpx_global_struct {
  size_t nthreads, rng_size;
  uint8_t loglevel_stderr, loglevel_file, error;
  bool sse, avx;
  uint64_t elapsed_time[2];
  uint64_t *rng_seed_vector;
  uint64_t (*rng_get) (void *);
  char rng_name[32];
  FILE *logfile;
  struct crpx_runtime_state *runtime_state;
};

/*! \brief Memory-safe malloc() function, with default error message in case of failure. Variadic args start at cglobal */
void *crpx_malloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, size_t size);
/*! \brief Memory-safe calloc() function, with default error message in case of failure. Variadic args start at cglobal */
void *crpx_calloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, size_t nmemb, size_t size);

/* ! \brief Memory-safe realloc() function, with default error message in case of failure. Variadic args start at cglobal. In case of error,
   it does _not_ touch/free *ptr, but returns NULL; thus DO NOT "ptr = realloc (ptr)" but use a pivot/tmp pointer instead */
void *crpx_realloc_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr, size_t size);
/* ! \brief Memory-safe reallocarray() function, with default error message in case of failure. Variadic args start at cglobal. In case of
   error, it does _not_ touch/free *ptr, but returns NULL; thus DO NOT ptr = reallocarray (ptr) but use a pivot/tmp instead */
void *crpx_reallocarray_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr,
                                     size_t nmemb, size_t size);
/*! \brief Memory-safe free() function, with default error message in case of failure. Variadic args start at cglobal. If cglobal==NULL no message is print */
void crpx_free_with_errmsg (const char *c_file, const int c_line, crpx_global_t cglobal, void *ptr);

/*! Retain one ownership reference; NULL is accepted. The caller must still own a live reference. */
crpx_global_t crpx_global_retain (crpx_global_t original);
/* Legacy source-compatible assignment helper; prefer explicit crpx_global_retain(). */
#define crpx_link_add_global_pointer(original, destination) ((destination) = crpx_global_retain (original))

void crpx_fprintf_colour (FILE *stream, int regular, int colour, const char *message, const char *normaltext, ...);

/* Print to stderr and the optional log file at the context's configured levels. Calls sharing a context are serialised. Independent
   contexts writing to the same destination may interleave messages. ERROR and FATAL set a sticky flag even when output is filtered; neither
   terminates the process. Use crpx_logger_error(context, "message") etc.; variadic arguments start at context. */
void crpx_logger_message (uint8_t level, const char *c_file, const int c_line, crpx_global_t cglobal, const char *fmt,
                          ...);
void crpx_logger_set_level (crpx_global_t cglobal, uint8_t level);
void crpx_logger_set_file (crpx_global_t cglobal, const char *filename, const char *level_string);
/*! Checked logger configuration; failure preserves the old destination. */
crpx_status crpx_logger_set_file_checked (crpx_global_t cglobal, const char *filename, const char *level_string);
/*! Bind with crpx_status_set_handler(crpx_logger_status_callback, context) in each worker. Successful completions use INFO, iteration limits
   and objective increases use WARNING, and other failures use ERROR. Keep the context live until the handler is replaced. */
void crpx_logger_status_callback (void *context, crpx_status status, const char *file, int line, const char *function);
/*! Synchronised access to the legacy sticky error flag (0 none, 1 error, 2 fatal). Direct field access requires exclusive ownership. */
void crpx_logger_diagnostic_callback (void *context, crpx_diagnostic_level level, const char *file, int line,
                                      const char *function, const char *message);
uint8_t crpx_logger_get_error (crpx_global_t context);
void crpx_logger_clear_error (crpx_global_t context);
uint8_t crpx_get_logger_level_number (const char *level_string, char *level_stdout);

#ifdef __cplusplus
}
#endif // __cplusplus
#endif // if header not defined
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
