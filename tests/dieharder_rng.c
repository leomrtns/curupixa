/* Copyright (C) 2022-today Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* Optional binary stream for Dieharder (-g 200) or PractRand, and a CPU benchmark.
   See docs/generators.md for compilation and exact inputs. */
#include <curupixa/global/global_variable.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BLOCK = 1024, REPETITIONS = 7 };
enum method { WORD, DOUBLE, RANGE, CONTEXT, FILL, FILL_DOUBLE, FILL_RANGE, SMALL, MEDIUM };
static const char *names[] = {"word",        "double",     "range",         "context",       "fill",
                              "fill_double", "fill_range", "xoroshiro64ss", "xoroshiro128ss"};

typedef struct {
  crpx_global_t context;
  crpx_rng_stream stream;
  uint64_t wide[2], words[BLOCK];
  uint32_t narrow[2], small[BLOCK];
  double values[BLOCK];
} sample;

static int
generate (sample *s, enum method method, size_t count)
{
  switch (method) {
  case WORD:
    for (size_t i = 0; i < count; ++i) s->words[i] = crpx_rng_stream_next (&s->stream);
    break;
  case DOUBLE:
    for (size_t i = 0; i < count; ++i) s->values[i] = crpx_rng_stream_double (&s->stream);
    break;
  case RANGE:
    for (size_t i = 0; i < count; ++i)
      if (crpx_rng_stream_range (&s->stream, 1009, &s->words[i])) return 1;
    break;
  case CONTEXT:
    for (size_t i = 0; i < count; ++i)
      if (crpx_random_64bits_checked (s->context, &s->words[i])) return 1;
    break;
#ifndef CRPX_BASELINE
  case FILL:
    return crpx_rng_stream_fill (&s->stream, count, s->words);
  case FILL_DOUBLE:
    return crpx_rng_stream_fill_double (&s->stream, count, s->values);
  case FILL_RANGE:
    return crpx_rng_stream_fill_range (&s->stream, 1009, count, s->words);
  case SMALL:
    for (size_t i = 0; i < count; ++i) s->small[i] = crpx_rng_xoroshiro64_starstar (s->narrow);
    break;
  case MEDIUM:
    for (size_t i = 0; i < count; ++i) s->words[i] = crpx_rng_xoroshiro128_starstar (s->wide);
    break;
#endif
  default:
    return 1;
  }
  return 0;
}

static int
run (enum method method, unsigned id, uint64_t draws)
{
  double elapsed[REPETITIONS];
  uint64_t expected = 0;
  for (size_t pass = 0; pass < REPETITIONS; ++pass) {
    sample s = {.wide = {1, 2}, .narrow = {1, 2}};
    crpx_rng_stream_init (&s.stream, 17, 42);
    if (method == CONTEXT) {
      s.context = crpx_global_new (17, NULL);
      if (!s.context || crpx_set_random_generator_checked (s.context, id, 17)) {
        crpx_global_free (s.context);
        return 1;
      }
    }
    /* Without a draw count, stream native words until the reader closes its pipe. */
    if (!draws) {
      void *data = method == SMALL ? (void *)s.small : (void *)s.words;
      size_t width = method == SMALL ? sizeof (uint32_t) : sizeof (uint64_t);
      while (!generate (&s, method, BLOCK) && fwrite (data, width, BLOCK, stdout) == BLOCK) {}
      crpx_global_free (s.context);
      return 1;
    }
    uint64_t checksum = 0;
    clock_t start = clock ();
    for (uint64_t left = draws; left;) {
      size_t n = left < BLOCK ? (size_t)left : BLOCK;
      if (generate (&s, method, n)) {
        crpx_global_free (s.context);
        return 1;
      }
      /* Sample one output per block so that the check costs little compared with generation. */
      uint64_t last;
      if (method == DOUBLE || method == FILL_DOUBLE) memcpy (&last, s.values + n - 1, sizeof (last));
      else last = method == SMALL ? s.small[n - 1] : s.words[n - 1];
      checksum ^= last;
      left -= n;
    }
    double ns = (clock () - start) * 1e9 / CLOCKS_PER_SEC / draws;
    crpx_global_free (s.context);
    if (pass && checksum != expected) return 1;
    expected = checksum;
    size_t j = pass;
    while (j && elapsed[j - 1] > ns) {
      elapsed[j] = elapsed[j - 1];
      --j;
    }
    elapsed[j] = ns;
  }
  printf ("%s\t%" PRIu64 "\t%.3f\t%016" PRIx64 "\n", names[method], draws, elapsed[REPETITIONS / 2], expected);
  return 0;
}

int
main (int argc, char **argv)
{
  if (argc == 1) return 77;
  if (argc > 3) return 1;
  if (!strcmp (argv[1], "bench")) {
    puts ("method\tdraws\tmedian_cpu_ns_per_draw\tchecksum");
#ifdef CRPX_BASELINE
    const int end = CONTEXT;
#else
    const int end = MEDIUM;
#endif
    for (int i = WORD; i <= end; ++i)
      if (run (i, 17, 4194304)) return 1;
    return 0;
  }
  char *end;
  errno = 0;
  uint64_t draws = argc == 3 ? strtoull (argv[2], &end, 10) : 0;
  if (argc == 3 && (errno || !draws || *end || argv[2][0] == '-')) return 1;
  if (!strcmp (argv[1], "stream")) return run (WORD, 0, draws);
#ifndef CRPX_BASELINE
  if (!strcmp (argv[1], "xoroshiro64ss")) return run (SMALL, 0, draws);
#endif
  unsigned long id = strtoul (argv[1], &end, 10);
  if (errno || *end || end == argv[1] || id > UINT8_MAX) return 1;
  return run (CONTEXT, id, draws);
}
