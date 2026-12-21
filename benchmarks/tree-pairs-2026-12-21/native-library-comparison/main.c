/* SPDX-License-Identifier: GPL-2.0-or-later */
/* One process links both native libraries. Dispatch is once per tree operation, never per node. */
#include "bench.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef BENCH_MEMORY
void
memory_reset (void)
{
}
memory_stats
memory_get (void)
{
  return (memory_stats){0};
}
#endif
static volatile uint64_t consumed;
static double
now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * t.tv_nsec;
}
static void
emit (const char *phase, double start, size_t operations, uint64_t checksum, size_t reported)
{
  double elapsed = now () - start;
  memory_stats m = memory_get ();
  consumed ^= checksum;
  printf (
      "{\"phase\":\"%s\",\"seconds\":%.9g,\"operations\":%zu,\"checksum\":%llu,\"live_bytes\":%lld,\"peak_bytes\":%lld,\"allocations\":%llu,\"reported_tree_bytes\":%zu}\n",
      phase, elapsed, operations, (unsigned long long)checksum, (long long)m.live, (long long)m.peak,
      (unsigned long long)m.allocations, reported);
  fflush (stdout);
}
static uint64_t
expected (const fixture *f)
{
  uint64_t *count = calloc (2 * f->tips - 1, sizeof (*count)), sum = f->tips;
  for (size_t i = 0; i < f->tips; i++) count[i] = 1;
  for (size_t i = 0; i < f->tips - 1; i++) {
    count[f->tips + i] = count[f->children[2 * i]] + count[f->children[2 * i + 1]];
    sum += count[f->tips + i];
  }
  free (count);
  return sum;
}
int
main (int argc, char **argv)
{
  if (argc != 7) {
    fprintf (stderr, "Usage: %s library case input.hist moves.txt passes scores.csv\n", argv[0]);
    return 2;
  }
  const adapter *a = !strcmp (argv[1], "curupixa") ? &curupixa_adapter : &biomcmc_adapter;
  const char *kind = argv[2];
  FILE *in = fopen (argv[3], "r");
  size_t tips, count;
  if (!in || fscanf (in, "%zu%zu", &tips, &count) != 2 || tips < 3 || count < 2) return 2;
  fixture *f = calloc (count, sizeof (*f));
  for (size_t k = 0; k < count; k++) {
    f[k].tips = tips;
    f[k].children = calloc (2 * (tips - 1), sizeof (size_t));
    for (size_t j = 0; j < 2 * (tips - 1); j++) if (fscanf (in, "%zu", f[k].children + j) != 1) return 2;
  }
  fclose (in);
  size_t passes = strtoul (argv[5], NULL, 10);
  if (!passes) return 2;
  void **trees = calloc (count, sizeof (*trees)), **ws = calloc (count, sizeof (*ws));
  uint64_t checksum = 0;
  double start;
  memory_stats mem;
  if (!strcmp (kind, "create") || !strcmp (kind, "cached")) {
    memory_reset ();
    start = now ();
    for (size_t k = 0; k < count; k++) trees[k] = a->create (f + k);
    emit ("create", start, count, 0, a->storage (trees[0]));
    if (!strcmp (kind, "cached")) {
      memory_reset ();
      start = now ();
      for (size_t k = 0; k < count; k++) { ws[k] = a->traversal_new (trees[k]); a->refresh (trees[k], ws[k]); }
      emit ("prepare_traversal", start, count, 0, 0);
    }
    memory_reset ();
    start = now ();
    for (size_t p = 0; p < passes; p++)
      for (size_t k = 0; k < count; k++)
        checksum += !strcmp (kind, "cached") ? a->cached (trees[k], ws[k]) : a->links (trees[k]);
    emit (!strcmp (kind, "cached") ? "cached_postorder" : "links_postorder", start, count * passes, checksum, 0);
    uint64_t wanted = 0;
    for (size_t k = 0; k < count; k++) wanted += expected (f + k) * passes;
    if (checksum != wanted) { fprintf (stderr, "Traversal checksum mismatch\n"); return 3; }
    for (size_t k = 0; k < count; k++) a->traversal_free (ws[k]);
    memory_reset ();
    start = now ();
    for (size_t k = 0; k < count; k++) a->destroy (trees[k]);
    emit ("destroy", start, count, 0, 0);
  } else if (!strcmp (kind, "move") || !strcmp (kind, "move_walk")) {
    in = fopen (argv[4], "r");
    size_t moves;
    if (!in || fscanf (in, "%zu", &moves) != 1) return 2;
    size_t *prune = calloc (moves, sizeof (size_t)), *regraft = calloc (moves, sizeof (size_t));
    for (size_t i = 0; i < moves; i++) if (fscanf (in, "%zu%zu", prune + i, regraft + i) != 2) return 2;
    fclose (in);
    trees[0] = a->create (f);
    ws[0] = a->traversal_new (trees[0]);
    a->refresh (trees[0], ws[0]);
    memory_reset ();
    start = now ();
    for (size_t i = 0; i < moves; i++) {
      a->move (trees[0], prune[i], regraft[i]);
      if (!strcmp (kind, "move_walk")) { a->refresh (trees[0], ws[0]); checksum += a->cached (trees[0], ws[0]); }
    }
    emit (kind, start, moves, checksum, 0);
    /* The generator stores the exact common final topology as the last history. */

    void *reference = a->create (f + count - 1), *check = a->pair_new (trees[0], reference, 1);
    if (a->compare (check, trees[0], 1).rf) {
      fprintf (stderr, "SPR final topology differs from common reference\n");
      return 3;
    }
    a->pair_free (check);
    a->destroy (reference);
    a->traversal_free (ws[0]);
    a->destroy (trees[0]);
    free (prune);
    free (regraft);
  } else {
    int mode = !strcmp (kind, "rf") ? 1 : !strcmp (kind, "split_dspr") ? 2 : !strcmp (kind, "reconcile") ? 3 : 0;
    for (size_t k = 0; k < count; k++) {
      trees[k] = a->create (f + k);
      ws[k] = a->traversal_new (trees[k]);
      a->refresh (trees[k], ws[k]);
    }
    memory_reset ();
    start = now ();
    void *pair = a->pair_new (trees[1], trees[0], mode);
    emit ("pair_prepare", start, 1, 0, 0);
    scores *out = calloc (count - 1, sizeof (*out));
    memory_reset ();
    start = now ();
    out[0] = a->compare (pair, trees[1], mode);
    emit ("compare_first", start, 1, out[0].spr + out[0].rf + out[0].dup, 0);
    memory_reset ();
    start = now ();
    for (size_t p = 0; p < passes; p++)
      for (size_t k = 1; k < count; k++) {
        out[k - 1] = a->compare (pair, trees[k], mode);
        checksum += out[k - 1].rf + out[k - 1].spr + out[k - 1].extra + out[k - 1].hdist + out[k - 1].dup +
                    out[k - 1].loss + out[k - 1].coal;
      }
    emit ("compare_batch", start, (count - 1) * passes, checksum, 0);
    /* Repeated same-pair control exposes warm MRCA/scratch behaviour separately from a varied stream. */
    memory_reset ();
    start = now ();
    checksum = 0;
    size_t hot = (mode == 0 || mode == 2) ? passes : passes * (count - 1);
    for (size_t p = 0; p < hot; p++) { scores s = a->compare (pair, trees[1], mode); checksum += s.rf + s.spr + s.dup; }
    emit ("compare_same_pair", start, hot, checksum, 0);
    FILE *results = fopen (argv[6], "w");
    if (!results) return 2;
    fputs ("pair,rf,spr,spr_extra,hdist,duplications,losses,extra_lineages\n", results);
    for (size_t k = 0; k < count - 1; k++)
      fprintf (results, "%zu,%llu,%llu,%llu,%llu,%llu,%llu,%llu\n", k, (unsigned long long)out[k].rf,
               (unsigned long long)out[k].spr, (unsigned long long)out[k].extra, (unsigned long long)out[k].hdist,
               (unsigned long long)out[k].dup, (unsigned long long)out[k].loss, (unsigned long long)out[k].coal);
    fclose (results);
    free (out);
    a->pair_free (pair);
    for (size_t k = 0; k < count; k++) { a->traversal_free (ws[k]); a->destroy (trees[k]); }
  }
  (void)mem;
  for (size_t k = 0; k < count; k++) free (f[k].children);
  free (f);
  free (trees);
  free (ws);
  return 0;
}
