/* SPDX-License-Identifier: MIT */
/* Linux, GNU-compatible linker. Build with the commands in docs/files.md. Run with an unused temporary
   file path. Each process measures one codec and stream direction. A parent verifies every writer. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/file_compression.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#define CHECK(test)                                                                                                    \
  do {                                                                                                                 \
    if (!(test)) {                                                                                                     \
      fprintf (stderr, "failed line %d\n", __LINE__);                                                                  \
      exit (1);                                                                                                        \
    }                                                                                                                  \
  } while (0)

static size_t allocations, requested;
void *__real_calloc (size_t, size_t);
void *
__wrap_calloc (size_t count, size_t size)
{
  ++allocations;
  requested += count * size;
  return __real_calloc (count, size);
}

static double
now (void)
{
  struct timespec ts;
  CHECK (!clock_gettime (CLOCK_MONOTONIC, &ts));
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

enum { MIB = 1024 * 1024, REPEATS = 3 };
static unsigned char sample[MIB], decoded[MIB];

/* Mix repetitive and variable bytes. All streams start at the same seed. */
static void
generate (void)
{
  uint32_t x = 181;
  for (size_t i = 0; i < MIB; ++i) {
    x = 1664525U * x + 1013904223U;
    sample[i] = "ACGT"[x >> 30];
  }
}

/* Include open and close and, on reading, a bytewise check against the input. */
static unsigned
transfer (const char *path, crpx_file_format format, int writing, unsigned threads, size_t size)
{
  crpx_file *file;
  crpx_file_options options = {.threads = threads};
  CHECK (!crpx_file_open_with_options (path, writing ? "w" : "r", format, &options, &file));
  unsigned limit = crpx_file_thread_limit (file);
  CHECK (limit >= 1 && limit <= threads);
  for (size_t i = 0; i < size;) {
    size_t count = size - i < MIB ? size - i : MIB;
    if (writing) CHECK (!crpx_file_write (file, sample, count));
    else {
      size_t n;
      CHECK (!crpx_file_read (file, decoded, count, &n) && count == n && !memcmp (decoded, sample, n));
    }
    i += count;
  }
  if (!writing) {
    size_t n;
    CHECK (!crpx_file_read (file, decoded, 1, &n) && !n);
  }
  CHECK (!crpx_file_close (file));
  return limit;
}

static void
measure (const char *path, crpx_file_format format, int writing, unsigned threads, size_t size)
{
  double elapsed[REPEATS];
  unsigned limit = 0;
  for (size_t repeat = 0; repeat < REPEATS; ++repeat) {
    allocations = requested = 0;
    double start = now ();
    limit = transfer (path, format, writing, threads, size);
    double duration = now () - start;
    size_t j = repeat;
    while (j && elapsed[j - 1] > duration) {
      elapsed[j] = elapsed[j - 1];
      --j;
    }
    elapsed[j] = duration;
  }
  struct rusage usage;
  struct stat st;
  CHECK (!stat (path, &st) && !getrusage (RUSAGE_SELF, &usage));
  printf ("%s\t%s\t%zu\t%u\t%u\t%.3f\t%zu\t%zu\t%zu\t%ld\n", format == CRPX_FILE_XZ ? "xz" : "zstd",
          writing ? "write" : "read", size, threads, limit, 1000 * elapsed[REPEATS / 2], (size_t)st.st_size,
          allocations, requested, usage.ru_maxrss);
  CHECK (!fflush (stdout));
}

int
main (int argc, char **argv)
{
  CHECK (argc == 2);
  char *path = argv[1];
  FILE *temp = fopen (path, "wbx");
  CHECK (temp && !fclose (temp));
  generate ();
  puts ("codec\tdirection\tbytes\tbudget\tlimit\tmedian_ms\tcompressed_bytes\tcore_callocs\tcore_bytes\tpeak_rss_KiB");
  CHECK (!fflush (stdout));
  for (int c = CRPX_FILE_XZ; c <= CRPX_FILE_ZSTD; ++c)
    for (size_t size = MIB / 8; size <= 64 * MIB; size *= 512) {
      /* Readers use the last writer's stream so that every XZ reader has identical block boundaries. */
      for (int writing = 1; writing >= 0; --writing)
        for (unsigned threads = 1; threads <= 8; threads *= 2) {
          if (!writing && c == CRPX_FILE_ZSTD && threads != 1) continue;
          pid_t pid = fork ();
          CHECK (pid >= 0);
          if (!pid) {
            measure (path, c, writing, threads, size);
            _exit (0);
          }
          int status;
          CHECK (waitpid (pid, &status, 0) == pid && WIFEXITED (status) && !WEXITSTATUS (status));
          if (writing) transfer (path, c, 0, 1, size);
        }
    }
  CHECK (!remove (path));
  return 0;
}
