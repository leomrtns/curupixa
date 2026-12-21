/* SPDX-License-Identifier: GPL-2.0-or-later */
#ifndef TREE_PAIR_BENCH_H
#define TREE_PAIR_BENCH_H
#include <stddef.h>
#include <stdint.h>
/* Neutral, child-indexed histories are generated before timing. No library is used to choose their distribution. */
typedef struct {
  size_t tips;
  size_t *children;
} fixture;
typedef struct {
  uint64_t rf, spr, extra, hdist, dup, loss, coal;
} scores;
typedef struct {
  const char *name;
  void *(*create) (const fixture *);
  void (*destroy) (void *);
  uint64_t (*links) (void *);
  void *(*traversal_new) (void *);
  void (*traversal_free) (void *);
  void (*refresh) (void *, void *);
  uint64_t (*cached) (void *, void *);
  void (*move) (void *, size_t, size_t);
  void *(*pair_new) (void *, void *, int);
  void (*pair_free) (void *);
  scores (*compare) (void *, void *, int);
  size_t (*storage) (void *);
} adapter;
extern const adapter curupixa_adapter, biomcmc_adapter;
/* Allocation interposition is linked only into the separate memory executable. */
typedef struct {
  int64_t live, peak;
  uint64_t allocations;
} memory_stats;
void memory_reset (void);
memory_stats memory_get (void);
#endif
