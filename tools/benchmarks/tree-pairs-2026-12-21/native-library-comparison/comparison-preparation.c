/* SPDX-License-Identifier: GPL-2.0-or-later */
/* Native prepared-comparison review: identical driver for baseline/candidate; optional allocation wrapper from bench.h. */
#define _POSIX_C_SOURCE 200809L
#include "bench.h"
#include <curupixa/tree_comparison.h>
#include <curupixa/topology_distance.h>
#include <curupixa/sampling.h>
#include <curupixa/random_stream.h>
#include <curupixa/phylogenetic_regression.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define OK(call)                                                                                                       \
  do {                                                                                                                 \
    crpx_status s = (call);                                                                                            \
    if (s != CRPX_OK) {                                                                                                \
      fprintf (stderr, "%s: %s\n", #call, crpx_status_string (s));                                                     \
      exit (2);                                                                                                        \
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
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
int
main (int argc, char **argv)
{
  if (argc != 8) return 2;
  size_t n = strtoul (argv[1], NULL, 10), repeats = strtoul (argv[4], NULL, 10);
  bool rooted = atoi (argv[5]), weighted = atoi (argv[6]), verify = atoi (argv[7]);
  if (n < 2 || n > 5000 || !repeats) return 2;
  size_t *children = calloc (2 * (n - 1), sizeof (*children)), *active = malloc (n * sizeof (*active));
  crpx_node_id *tips = malloc (n * sizeof (*tips)), *peer_tips = malloc (n * sizeof (*peer_tips));
  if (!children || !active || !tips || !peer_tips) return 2;
  for (size_t i = 0; i < n; i++) active[i] = i;
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 983, 0);
  size_t next = n;
  if (!strcmp (argv[2], "balanced")) {
    size_t count = n;
    while (count > 1) {
      size_t used = 0;
      for (size_t i = 0; i < count; i += 2) {
        if (i + 1 == count) active[used++] = active[i];
        else {
          children[2 * (next - n)] = active[i];
          children[2 * (next - n) + 1] = active[i + 1];
          active[used++] = next++;
        }
      }
      count = used;
    }
  } else {
    for (size_t count = n; count > 1; count--) {
      size_t a = 0, b = 1;
      if (!strcmp (argv[2], "random")) { uint64_t r; OK (crpx_rng_stream_range (&stream, count, &r)); a = (size_t)r; }
      size_t left = active[a];
      active[a] = active[count - 1];
      if (!strcmp (argv[2], "random")) {
        uint64_t r;
        OK (crpx_rng_stream_range (&stream, count - 1, &r));
        b = (size_t)r;
      } else b = 0;
      children[2 * (next - n)] = left;
      children[2 * (next - n) + 1] = active[b];
      active[b] = next++;
    }
  }
  crpx_tree *tree = NULL, *peer = NULL;
  OK (crpx_tree_from_binary_history (n, children, 2 * n - 2, NULL, NULL, &tree));
  for (crpx_node_id v = 0; v < crpx_tree_node_count (tree); v++) {
    if (v != crpx_tree_root (tree)) OK (crpx_tree_set_branch_length (tree, v, .01 + .03 * (v % 7)));
    if (crpx_tree_first_child (tree, v) == CRPX_NODE_NONE) tips[strtoul (crpx_tree_label (tree, v), NULL, 10)] = v;
  }
  OK (crpx_tree_clone (tree, &peer));
  OK (crpx_tree_swap_subtrees (peer, tips[0], tips[n / 2]));
  double edge;
  OK (crpx_tree_branch_length (peer, tips[0], &edge));
  OK (crpx_tree_set_branch_length (peer, tips[0], edge + .125));
  /* Nontrivial correspondence order, independently of construction and traversal order. */
  for (size_t i = 0; i < n; i++) peer_tips[i] = tips[i];
  crpx_tree_comparison *x = NULL, *y = NULL;
  double path = 0, diagnostic = 0;
  crpx_tree_distance_result score = {0};
  bool comparison_mode = strcmp (argv[3], "patristic") && strcmp (argv[3], "ou");
  if (comparison_mode) {
    OK (crpx_tree_comparison_new (tree, tips, n, rooted, weighted, &x));
    OK (crpx_tree_comparison_new (peer, peer_tips, n, rooted, weighted, &y));
    OK (crpx_tree_comparison_path_difference (x, y, weighted, &path));
    OK (crpx_tree_comparison_distance (x, y, &score));
  }
  if (verify && weighted && comparison_mode) {
    long double square = 0;
    for (size_t i = 0; i < n; i++)
      for (size_t j = 0; j < i; j++) {
        double a, b;
        OK (crpx_tree_patristic_distance (tree, tips[i], tips[j], NAN, &a));
        OK (crpx_tree_patristic_distance (peer, peer_tips[i], peer_tips[j], NAN, &b));
        square += ((long double)a - b) * ((long double)a - b);
      }
    double expected = (double)sqrtl (square);
    if (fabs (path - expected) > 1e-10 * fmax (1, expected)) return 3;
  }
  char *newick;
  OK (crpx_tree_to_newick (tree, &newick));
  if (strcmp (argv[3], "compare") && strcmp (argv[3], "path")) {
    crpx_tree_comparison_free (x);
    crpx_tree_comparison_free (y);
    x = y = NULL;
  }
  crpx_trait_covariance_options options;
  crpx_trait_covariance_options_init (&options);
  options.kind = CRPX_TRAIT_OU_STATIONARY;
  /* Warm the operation actually measured; unrelated comparison indices would alter glibc's mmap threshold and bias matrix timings. */
  if (!strcmp (argv[3], "patristic")) {
    crpx_distance_matrix_t m;
    OK (crpx_tree_patristic_matrix (tree, NAN, &m, NULL));
    OK (crpx_distance_matrix_get (m, 0, n - 1, &diagnostic));
    crpx_distance_matrix_free (m);
  }
  if (!strcmp (argv[3], "ou")) {
    crpx_covariance *c;
    OK (crpx_phylogenetic_covariance (tree, tips, n, &options, &c));
    diagnostic = c->log_determinant;
    crpx_covariance_free (c);
  }
  memory_stats retained = memory_get ();
  memory_reset ();
  double start = now ();
  for (size_t rep = 0; rep < repeats; rep++) {
    if (!strcmp (argv[3], "prepare")) {
      crpx_tree_comparison *z;
      OK (crpx_tree_comparison_new (tree, tips, n, rooted, weighted, &z));
      crpx_tree_comparison_free (z);
    } else if (!strcmp (argv[3], "compare")) OK (crpx_tree_comparison_distance (x, y, &score));
    else if (!strcmp (argv[3], "path")) OK (crpx_tree_comparison_path_difference (x, y, weighted, &path));
    else if (!strcmp (argv[3], "patristic")) {
      crpx_distance_matrix_t m;
      OK (crpx_tree_patristic_matrix (tree, NAN, &m, NULL));
      crpx_distance_matrix_free (m);
    } else if (!strcmp (argv[3], "ou")) {
      crpx_covariance *c;
      OK (crpx_phylogenetic_covariance (tree, tips, n, &options, &c));
      crpx_covariance_free (c);
    } else return 2;
  }
  double seconds = now () - start;
  memory_stats mem = memory_get ();
  printf (
      "{\"seconds\":%.12g,\"operations\":%zu,\"rf\":%zu,\"weighted_rf\":%.17g,\"path\":%.17g,\"peak_bytes\":%lld,\"live_bytes\":%lld,\"allocations\":%llu,\"retained_bytes\":%lld,\"diagnostic\":%.17g,\"input\":\"%s\"}\n",
      seconds, repeats, score.rf, isfinite (score.weighted_rf) ? score.weighted_rf : -1, path, (long long)mem.peak,
      (long long)mem.live, (unsigned long long)mem.allocations, (long long)retained.live, diagnostic, newick);
  crpx_tree_string_free (newick);
  crpx_tree_comparison_free (x);
  crpx_tree_comparison_free (y);
  crpx_tree_free (tree);
  crpx_tree_free (peer);
  free (children);
  free (active);
  free (tips);
  free (peer_tips);
  return 0;
}
