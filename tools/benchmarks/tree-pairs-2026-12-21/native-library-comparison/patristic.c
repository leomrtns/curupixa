/* SPDX-License-Identifier: GPL-2.0-or-later */
/* Same driver linked to baseline or candidate static libraries. Matrices are checked against direct path sums before timing. */
#define _POSIX_C_SOURCE 200809L
#include "bench.h"
#include <curupixa/topology_distance.h>
#include <curupixa/sampling.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(call)                                                                                                       \
  do {                                                                                                                 \
    if ((call) != CRPX_OK) {                                                                                           \
      fprintf (stderr, "Failed: %s\n", #call);                                                                         \
      return 2;                                                                                                        \
    }                                                                                                                  \
  } while (0)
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
static double
now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + 1e-9 * t.tv_nsec;
}
int
main (int argc, char **argv)
{
  if (argc != 3) return 2;
  FILE *in = fopen (argv[1], "r");
  size_t tips, entries, repeats = strtoul (argv[2], NULL, 10);
  if (!in || fscanf (in, "%zu%zu", &tips, &entries) != 2 || !tips || !entries || !repeats) return 2;
  size_t *children = malloc (2 * (tips - 1) * sizeof (*children));
  if (!children) return 2;
  for (size_t i = 0; i < 2 * (tips - 1); i++) if (fscanf (in, "%zu", children + i) != 1) return 2;
  fclose (in);
  crpx_tree *tree;
  OK (crpx_tree_from_binary_history (tips, children, 2 * tips - 2, NULL, NULL, &tree));
  free (children);
  OK (crpx_tree_set_rooted (tree, false));
  for (size_t node = 1; node < crpx_tree_node_count (tree); node++)
    OK (crpx_tree_set_branch_length (tree, (crpx_node_id)node, .01 + .03 * (double)(node % 7)));
  crpx_distance_matrix_t matrix;
  crpx_node_id *order;
  OK (crpx_tree_patristic_matrix (tree, NAN, &matrix, &order));
  long double expected = 0;
  for (size_t i = 0; i < tips; ++i)
    for (size_t j = i + 1; j < tips; ++j) {
      double actual, path;
      OK (crpx_distance_matrix_get (matrix, i, j, &actual));
      OK (crpx_tree_patristic_distance (tree, order[i], order[j], NAN, &path));
      if (fabs (actual - path) > 1e-12 * fmax (1, fabs (path))) return 3;
      expected += actual;
    }
  crpx_distance_matrix_free (matrix);
  crpx_tree_node_ids_free (order);
  double start = now ();
  long double checksum = 0;
  memory_reset ();
  for (size_t r = 0; r < repeats; r++) {
    OK (crpx_tree_patristic_matrix (tree, NAN, &matrix, &order));
    double value;
    OK (crpx_distance_matrix_get (matrix, 0, tips - 1, &value));
    checksum += value;
    crpx_distance_matrix_free (matrix);
    crpx_tree_node_ids_free (order);
  }
  double elapsed = now () - start;
  memory_stats m = memory_get ();
  printf ("{\"seconds\":%.9g,\"operations\":%zu,\"checksum\":%.17Lg,\"all_pairs_checksum\":%.17Lg,"
          "\"peak_bytes\":%lld,\"live_bytes\":%lld,\"allocations\":%llu}\n",
          elapsed, repeats, checksum, expected, (long long)m.peak, (long long)m.live,
          (unsigned long long)m.allocations);
  crpx_tree_free (tree);
  return 0;
}
