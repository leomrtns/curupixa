/* SPDX-License-Identifier: MIT
   Linux, Release static libraries. Use -DBASELINE and B pointing to a build of 1ae38a9 for the previous scores.
   Compile with current headers, omit -DBASELINE for the current build.
   cc -std=c17 -O3 -Iinclude -I"$B"/include/curupixa/global tests/benchmarks/taxon-scores.c -L"$B" -lcurupixa_phylogenetics -lcurupixa_runtime \
     -lcurupixa_core -lm -lz -l:libbz2.so.1 -lzstd -l:liblzma.so.5 -Wl,--wrap=malloc,--wrap=calloc -o /tmp/taxon
   /tmp/taxon
   Five blocks, median CPU microseconds per call. Counts are requested malloc/calloc bytes and calls per operation
   in directly linked code, excluding libc internals and realloc. Inputs are fixed-seed independent binary histories.
   Allocation figures describe the last timed block (warm workspace). Output checksums sum the tip contributions, or all prefix diversities. Preparation includes destruction. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/phylogenetics.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#define OK(x) assert ((x) == CRPX_OK)
#ifdef BASELINE
#define VERSION "1ae38a9"
#else
#define VERSION "current"
#endif
static size_t calls, bytes;
extern void *__real_malloc (size_t);
extern void *__real_calloc (size_t, size_t);
void *
__wrap_malloc (size_t n)
{
  ++calls;
  bytes += n;
  return __real_malloc (n);
}
void *
__wrap_calloc (size_t n, size_t m)
{
  ++calls;
  bytes += n * m;
  return __real_calloc (n, m);
}
static double
cpu (void)
{
  struct timespec t;
  clock_gettime (CLOCK_PROCESS_CPUTIME_ID, &t);
  return t.tv_sec * 1e6 + t.tv_nsec / 1e3;
}
static crpx_rng_stream rng;
static size_t
draw (size_t n)
{
  uint64_t v;
  OK (crpx_rng_stream_range (&rng, n, &v));
  return v;
}

enum { limit = 1024 };
static crpx_tree *
generate (size_t n, crpx_node_id *tips)
{
  size_t ids[limit], history[2 * limit];
  for (size_t i = 0; i < n; ++i) ids[i] = i;
  for (size_t k = n; k > 1; --k) {
    size_t j = draw (k);
    history[2 * (n - k)] = ids[j];
    ids[j] = ids[k - 1];
    j = draw (k - 1);
    history[2 * (n - k) + 1] = ids[j];
    ids[j] = 2 * n - k;
  }
  crpx_tree *t;
  OK (crpx_tree_new_from_binary_history (n, history, 2 * n - 2, NULL, NULL, &t));
  size_t count = 0;
  for (crpx_node_id i = 0; i < crpx_tree_node_count (t); ++i) {
    if (i != crpx_tree_root (t)) OK (crpx_tree_set_branch_length (t, i, 1 + draw (10000)));
    if (crpx_tree_first_child (t, i) == CRPX_NODE_NONE) {
      char label[24];
      snprintf (label, sizeof (label), "leaf%zu", count);
      OK (crpx_tree_set_label (t, i, label));
      tips[count++] = i;
    }
  }
  return t;
}

#ifndef BASELINE
/* Independent alternative for PD. Mark the paths already covered and rescan uncovered lengths per addition.
   The initial unrooted endpoint is found independently by a sweep of all distances from the first tip. */
static double
rescan (const crpx_tree *t, const crpx_node_id *tips, size_t n)
{
  crpx_node_id parent[2 * limit];
  double edge[2 * limit] = {0};
  bool selected[2 * limit] = {false}, covered[2 * limit] = {false};
  crpx_node_id anchor = crpx_tree_root (t);
  size_t begin = 0;
  for (crpx_node_id v = 0; v < crpx_tree_node_count (t); ++v) {
    parent[v] = crpx_tree_parent (t, v);
    if (v != anchor) OK (crpx_tree_get_branch_length (t, v, &edge[v]));
  }
  if (!crpx_tree_is_rooted (t)) {
    double best = -1;
    for (size_t i = 0; i < n; ++i) {
      double d;
      OK (crpx_tree_patristic_distance (t, tips[0], tips[i], NAN, &d));
      if (d > best) {
        best = d;
        anchor = tips[i];
      }
    }
    crpx_node_id prev = CRPX_NODE_NONE;
    double length = 0;
    for (crpx_node_id v = anchor; v != CRPX_NODE_NONE;) {
      crpx_node_id next = parent[v];
      parent[v] = prev;
      prev = v;
      double old = edge[v];
      edge[v] = length;
      length = old;
      v = next;
    }
    selected[anchor] = true;
    begin = 1;
  }
  covered[anchor] = true;
  double total = 0, sum = 0;
  for (size_t k = begin; k < n; ++k) {
    double best = -1;
    crpx_node_id tip = 0;
    for (size_t i = 0; i < n; ++i)
      if (!selected[tips[i]]) {
        double d = 0;
        for (crpx_node_id v = tips[i]; !covered[v]; v = parent[v]) d += edge[v];
        if (d > best) {
          best = d;
          tip = tips[i];
        }
      }
    selected[tip] = true;
    for (crpx_node_id v = tip; !covered[v]; v = parent[v]) covered[v] = true;
    total += best;
    sum += total;
  }
  return sum;
}
static double
rebuild (crpx_tree *a, crpx_tree *b, const crpx_node_id *x, const crpx_node_id *y, size_t n, size_t rf)
{
  double total = 0;
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id u[limit], v[limit];
    for (size_t j = 0; j < n; ++j)
      if (i != j) {
        u[j - (j > i)] = x[j];
        v[j - (j > i)] = y[j];
      }
    crpx_splitset *l, *r;
    OK (crpx_splitset_new_from_tree (a, u, n - 1, &l));
    OK (crpx_splitset_new_from_tree (b, v, n - 1, &r));
    size_t remaining;
    OK (crpx_splitset_compare (l, r, &remaining, NULL));
    total += rf - remaining;
    crpx_splitset_free (l);
    crpx_splitset_free (r);
  }
  return total;
}
#endif
static int
cmp (const void *x, const void *y)
{
  double a = *(const double *)x, b = *(const double *)y;
  return (a > b) - (a < b);
}
#define TIME(name, reps, ...)                                                                                          \
  do {                                                                                                                 \
    size_t loops = (reps);                                                                                             \
    double time[5];                                                                                                    \
    for (size_t block = 0; block < 5; ++block) {                                                                       \
      calls = bytes = 0;                                                                                               \
      double start = cpu ();                                                                                           \
      for (size_t rep = 0; rep < loops; ++rep) { __VA_ARGS__ }                                                         \
      time[block] = (cpu () - start) / loops;                                                                          \
    }                                                                                                                  \
    qsort (time, 5, sizeof (double), cmp);                                                                             \
    printf ("%s\t%zu\t%d\t%s\t%zu\t%.3f\t%zu\t%zu\t%.12g\n", VERSION, n, rooted, name, loops, time[2], calls / loops,  \
            bytes / loops, value);                                                                                     \
    fflush (stdout);                                                                                                   \
  } while (0)

static void
run (size_t n)
{
  crpx_node_id x[limit], y[limit];
  crpx_tree *a = generate (n, x), *b = generate (n, y);
  double value;
  size_t repeat = n < 100 ? 200 : 10;
  for (int rooted = 0; rooted <= 1; ++rooted) {
    OK (crpx_tree_set_rooted (a, rooted));
    OK (crpx_tree_set_rooted (b, rooted));
    crpx_tree_comparison *l, *r;
    TIME ("packed_prepare", repeat, OK (crpx_tree_comparison_new (a, x, n, rooted, true, &l));
          crpx_tree_comparison_free (l); value = n;);
    OK (crpx_tree_comparison_new (a, x, n, rooted, true, &l));
    OK (crpx_tree_comparison_new (b, y, n, rooted, true, &r));
    TIME ("packed_topology", repeat * 2, OK (crpx_tree_comparison_cophenetic_topology (l, r, &value)););
    double topo = value;
    TIME ("packed_length", repeat * 2, OK (crpx_tree_comparison_cophenetic_length (l, r, &value)););
    double length = value;
    TIME ("one_off_length", repeat, OK (crpx_tree_cophenetic_length_distance (a, b, &value)););
    assert (fabs (length - value) < 1e-8 * length);
#ifndef BASELINE
    crpx_cophenetic_index *u, *v;
    TIME ("linear_prepare", repeat, OK (crpx_cophenetic_index_new (a, x, n, rooted, true, &u));
          crpx_cophenetic_index_free (u); value = n;);
    for (int weighted = 0; weighted < 2; ++weighted) {
      OK (crpx_cophenetic_index_new (a, x, n, rooted, weighted, &u));
      OK (crpx_cophenetic_index_new (b, y, n, rooted, weighted, &v));
      TIME (weighted ? "linear_length" : "linear_topology", repeat, OK (crpx_cophenetic_distance (u, v, &value)););
      double expected = weighted ? length : topo;
      assert (fabs (expected - value) < 1e-8 * expected);
      crpx_cophenetic_index_free (u);
      crpx_cophenetic_index_free (v);
    }
    crpx_tanglegram_workspace *layout;
    crpx_tanglegram_result drawing;
    crpx_tanglegram_link links[limit];
    /* Permute the links so that label order alone cannot yield a trivial starting layout. */
    for (size_t i = 0; i < n; ++i) links[i] = (crpx_tanglegram_link){x[i], y[(i * 37 + 3) % n]};
    OK (crpx_tanglegram_workspace_new (a, b, links, n, &layout));
    TIME ("supplied_order", repeat, OK (crpx_tanglegram_score (layout, &drawing)); value = drawing.crossings;);
    double supplied = value;
    TIME ("alternate", repeat, OK (crpx_tanglegram_optimise (layout, 0, &drawing)); value = drawing.crossings;);
    assert (value <= supplied);
    crpx_tanglegram_workspace_free (layout);

    crpx_tree_diversity *p;
    crpx_diversity_step steps[limit];
    size_t used;
    double scores[limit];
    TIME ("pd_rescan", repeat / 5, value = rescan (a, x, n););
    double expected = value;
    TIME ("pd_prepare", repeat, OK (crpx_tree_diversity_new (a, CRPX_LENGTHS_REQUIRE, &p));
          crpx_tree_diversity_free (p); value = n;);
    OK (crpx_tree_diversity_new (a, CRPX_LENGTHS_REQUIRE, &p));
    TIME ("pd_order", repeat * 2, OK (crpx_tree_diversity_order (p, NULL, steps, n, &used)); value = 0;
          for (size_t j = 0; j < used; ++j) value += steps[j].diversity;);
    assert (value == expected);
    crpx_tree_diversity_free (p);
#else
    (void)topo;
#endif
    crpx_tree_comparison_free (l);
    crpx_tree_comparison_free (r);
    if (rooted) continue;
    crpx_splitset *s, *t;
    OK (crpx_splitset_new_from_tree (a, x, n, &s));
    OK (crpx_splitset_new_from_tree (b, y, n, &t));
    size_t rf;
    uint64_t cost;
    TIME ("rf", repeat, OK (crpx_splitset_compare (s, t, &rf, NULL)); value = rf;);
    TIME ("assignment", n > 100 ? 1 : 20, OK (crpx_splitset_compare (s, t, NULL, &cost)); value = cost;);
#ifndef BASELINE
    TIME ("assignment_scores", n > 100 ? 1 : 20, OK (crpx_splitset_assignment_scores (s, t, scores, n, &cost));
          value = 0; for (size_t j = 0; j < n; ++j) value += scores[j];);
    assert (value == cost);
    TIME ("rf_rebuild", 1, value = rebuild (a, b, x, y, n, rf););
    expected = value;
    TIME ("rf_scores", repeat, OK (crpx_splitset_rf_removal_scores (s, t, scores, n, &rf)); value = 0;
          for (size_t j = 0; j < n; ++j) value += scores[j];);
    assert (value == expected);
    {
      /* Nearby comparison at both sizes. Limit independent repeated traces to 50 tips. */
      crpx_spr_workspace *w;
      OK (crpx_spr_workspace_new (&w));
      crpx_node_id swap = x[0];
      x[0] = x[n - 1];
      x[n - 1] = swap;
      crpx_splitset *nearby;
      OK (crpx_splitset_new_from_tree (a, x, n, &nearby));
      OK (crpx_splitset_spr_pruning_scores (s, nearby, w, scores, n));
      TIME ("dspr_one_swap", 5, OK (crpx_splitset_spr_pruning_scores (s, nearby, w, scores, n)); value = 0;
            for (size_t j = 0; j < n; ++j) value += scores[j];);
      crpx_splitset_free (nearby);
      x[n - 1] = x[0];
      x[0] = swap;
      if (n < 100)
        TIME ("dspr_scores", 2, OK (crpx_splitset_spr_pruning_scores (s, t, w, scores, n)); value = 0;
              for (size_t j = 0; j < n; ++j) value += scores[j];);
      crpx_spr_workspace_free (w);
    }
#endif
    crpx_splitset_free (s);
    crpx_splitset_free (t);
  }
  crpx_tree_free (a);
  crpx_tree_free (b);
}
int
main (void)
{
  crpx_rng_stream_init (&rng, 105, 0);
#ifdef BASELINE
  printf ("build\ttips\trooted\tmethod\trepeats\tmedian_us\tcalls\tbytes\tchecksum\n");
#endif
  run (50);
  run (500);
  return 0;
}
