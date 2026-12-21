/* SPDX-License-Identifier: GPL-2.0-or-later */
/* GNU ld wrappers: only the memory executable links these. Usable bytes include allocator rounding, not metadata/RSS. */
#include "bench.h"
#include <malloc.h>
#include <stdlib.h>
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void *__real_realloc (void *, size_t);
void __real_free (void *);
static int64_t live, base, peak;
static uint64_t count;
static void
add (void *p)
{
  if (p) {
    live += (int64_t)malloc_usable_size (p);
    if (live > peak) peak = live;
    count++;
  }
}
void *
__wrap_malloc (size_t n)
{
  void *p = __real_malloc (n);
  add (p);
  return p;
}
void *
__wrap_calloc (size_t n, size_t s)
{
  void *p = __real_calloc (n, s);
  add (p);
  return p;
}
void *
__wrap_realloc (void *p, size_t n)
{
  int64_t old = p ? (int64_t)malloc_usable_size (p) : 0;
  void *q = __real_realloc (p, n);
  if (q || !n) { live -= old; add (q); }
  return q;
}
void
__wrap_free (void *p)
{
  if (p) live -= (int64_t)malloc_usable_size (p);
  __real_free (p);
}
void
memory_reset (void)
{
  base = peak = live;
  count = 0;
}
memory_stats
memory_get (void)
{
  return (memory_stats){live - base, peak - base, count};
}
