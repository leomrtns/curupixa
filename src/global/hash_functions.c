/* This file is part of curupixa, a low-level library for phylogenomic analysis.
 * Copyright (C) 2022-today  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 * SPDX-License-Identifier: MIT */

/*! \file hash_functions.c
   \brief hash functions, higher level in the sense that use curupixa_global_t */

/* Hash scientific data using deterministic keys and explicit context where required. */
#include "lowlevel.h" /* configuration/feature macros must precede system headers */
#include "hash_functions.h"
#include "internal_random_constants.h" // not available to the user, only locally

#ifdef CRPX_OS_WINDOWS
int windows_getentropy (void *buf, size_t n);
#endif

size_t
crpx_generate_bytesized_random_seeds_from_cpu (crpx_global_t cglob, void *seed, size_t seed_size)
{
  if (!seed_size) return 0;
  if (!seed) {
    crpx_logger_error (cglob, "Entropy output must be non-NULL for a nonempty request");
    (void)CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return 0;
  }
#ifdef CRPX_OS_WINDOWS
  size_t count = windows_getentropy (seed, seed_size) == 0 ? seed_size : 0;
#else
  FILE *source = fopen ("/dev/urandom", "rb");
  if (!source) {
    crpx_logger_error (cglob, "Could not open OS entropy source");
    (void)CRPX_REPORT_STATUS (CRPX_ERROR_IO);
    return 0;
  }
  size_t count = fread (seed, 1, seed_size, source);
  if (fclose (source)) count = 0;
#endif
  if (count != seed_size) {
    crpx_logger_error (cglob, "Could not read complete OS entropy request");
    (void)CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  }
  return count;
}

#ifdef CRPX_OS_WINDOWS
int
windows_getentropy (void *buf, size_t n)
{ // https://github.com/dsprenkels/randombytes
  HCRYPTPROV ctx;
  BOOL success;
  DWORD to_read = 0;
  const size_t MAX_DWORD = 0xFFFFFFFF;
  success = CryptAcquireContext (&ctx, NULL, NULL, PROV_RSA_FULL, CRYPT_VERIFYCONTEXT);
  if (success == FALSE) return -1;

  while (n > 0) {
    to_read = (DWORD)(n < MAX_DWORD ? n : MAX_DWORD);
    success = CryptGenRandom (ctx, to_read, (BYTE *)buf);
    if (success == FALSE) { CryptReleaseContext (ctx, 0); return -1; }
    buf = ((char *)buf) + to_read;
    n -= to_read;
  }
  success = CryptReleaseContext (ctx, 0);
  if (success == FALSE) return -1;
  return 0;
}
#endif

void
crpx_generate_bytesized_random_seeds_from_seed (crpx_global_t cglob, void *seed, size_t seed_size,
                                                uint64_t initial_seed)
{
  if (!seed_size) return;
  if (!seed) {
    crpx_logger_error (cglob, "Seed output must be non-NULL for a nonempty request");
    (void)CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    return;
  }
  unsigned char *bytes = seed;
  while (seed_size) {
    initial_seed += UINT64_C (0x9e3779b97f4a7c15);
    uint64_t value = crpx_hashint_splitmix64 (initial_seed);
    size_t count = seed_size < sizeof (value) ? seed_size : sizeof (value);
    /* Explicit byte order makes deterministic seeding independent of host alignment and endianness. */
    for (size_t i = 0; i < count; i++) bytes[i] = (unsigned char)(value >> (8 * i));
    bytes += count;
    seed_size -= count;
  }
}

/* Use the same backend selection for timestamps and elapsed-time conversion. */
#if defined(_POSIX_TIMERS) && _POSIX_TIMERS > 0 && defined(CLOCK_MONOTONIC)
#define CRPX_CLOCK_TICKS_PER_SECOND 1.e9
#else
#define CRPX_CLOCK_TICKS_PER_SECOND 1.e6
#endif

crpx_status
crpx_get_time_128bits_checked (uint64_t time[2])
{
  if (!time) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
#if defined(_POSIX_TIMERS) && _POSIX_TIMERS > 0 && defined(CLOCK_MONOTONIC)
  struct timespec now;
  if (clock_gettime (CLOCK_MONOTONIC, &now)) return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  time[1] = now.tv_nsec;
#else
  struct timeval now;
  if (gettimeofday (&now, NULL)) return CRPX_REPORT_STATUS (CRPX_ERROR_IO);
  time[1] = now.tv_usec;
#endif
  time[0] = now.tv_sec;
  return CRPX_OK;
}

void
crpx_get_time_128bits (uint64_t time[2])
{
  (void)crpx_get_time_128bits_checked (time);
}

crpx_status
crpx_update_elapsed_time_128bits_checked (uint64_t past[2], double *elapsed)
{
  if (!past || !elapsed) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  uint64_t now[2];
  crpx_status status = crpx_get_time_128bits_checked (now);
  if (status != CRPX_OK) return status;
  double seconds =
      ((double)now[0] - (double)past[0]) + ((double)now[1] - (double)past[1]) / CRPX_CLOCK_TICKS_PER_SECOND;
  past[0] = now[0];
  past[1] = now[1];
  *elapsed = seconds;
  return CRPX_OK;
}

double
crpx_update_elapsed_time_128bits (uint64_t past[2])
{
  double elapsed = NAN;
  (void)crpx_update_elapsed_time_128bits_checked (past, &elapsed);
  return elapsed;
}
