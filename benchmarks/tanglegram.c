/* SPDX-License-Identifier: MIT
   Reproduce from repository root using a Release static build in $B (Linux, GNU ld):
   git show db85aaf:src/tanglegram.c > /tmp/previous.c
   cc -c -O3 -Iinclude/curupixa /tmp/previous.c -o /tmp/previous.o \
     -Dcrpx_tanglegram_workspace_new=old_new -Dcrpx_tanglegram_optimise=old_search \
     -Dcrpx_tanglegram_workspace_free=old_free
   cc -std=c17 -O3 -Iinclude/curupixa benchmarks/tanglegram.c /tmp/previous.o -L"$B" \
     -lcurupixa_phylogenetics -lcurupixa_runtime -lcurupixa_core -lm -lz -l:libbz2.so.1 -lzstd -l:liblzma.so.5 \
     -Wl,--wrap=malloc,--wrap=calloc -o /tmp/tangle
   /tmp/tangle > benchmarks/tanglegram.tsv
   The generated inputs use the fixed seed below. Time includes neither input generation nor verification.
   Allocation counters sum requested bytes in directly linked malloc/calloc calls, excluding libc internals. */
#define _POSIX_C_SOURCE 200809L
#include "tanglegram.h"
#include "random_stream.h"
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define OK(call) assert ((call) == CRPX_OK)
typedef crpx_tanglegram_workspace ws;
typedef crpx_tanglegram_tree snapshot;
typedef crpx_tanglegram_link link_pair;
extern crpx_status old_new (const crpx_tree *, const crpx_tree *, const link_pair *, size_t, ws **);
extern crpx_status old_search (ws *, size_t, crpx_tanglegram_result *);
extern void old_free (ws *);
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
__wrap_calloc (size_t n, size_t size)
{
  ++calls;
  bytes += n * size;
  return __real_calloc (n, size);
}
static double
now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_PROCESS_CPUTIME_ID, &t);
  return t.tv_sec * 1e6 + t.tv_nsec / 1e3;
}
static crpx_rng_stream rng;
static size_t
draw (size_t n)
{
  uint64_t value;
  OK (crpx_rng_stream_range (&rng, n, &value));
  return (size_t)value;
}
static void
grow (crpx_tree *tree, crpx_node_id parent, size_t n, crpx_node_id *tips, bool comb)
{
  crpx_node_id v;
  OK (crpx_tree_add_node (tree, parent, &v));
  if (n == 1) {
    *tips = v;
    return;
  }
  size_t left = comb ? 1 : 1 + draw (n - 1);
  grow (tree, v, left, tips, comb);
  grow (tree, v, n - left, tips + left, comb);
}
enum { MAX = 500, METHODS = 8, REPS = 5 };
typedef struct {
  double setup[REPS], search[REPS];
  size_t alloc, bytes, exact, wins, evals, better, worse;
  uint64_t cost;
} stats;
static int
cmp (const void *a, const void *b)
{
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
static void
run (size_t n, size_t pairs, bool paralogs, bool comb, bool nearby)
{
  const char *names[] = {"old",           "mean",     "alternate", "both_starts", "auto", "shared_reference",
                         "reuse_buffers", "mean_both"};
  stats row[METHODS] = {0};
  crpx_node_id a[MAX], b[MAX];
  size_t m = paralogs ? n / 2 : n;
  crpx_tree *species;
  OK (crpx_tree_new (&species));
  grow (species, CRPX_NODE_NONE, m, b, comb);
  typedef struct {
    crpx_tree *gene;
    link_pair links[MAX];
    uint64_t cost[METHODS];
  } example;
  example *corpus = calloc (pairs, sizeof (*corpus));
  assert (corpus);
  for (size_t p = 0; p < pairs; ++p) {
    crpx_tree *gene;
    link_pair *links = corpus[p].links;
    if (nearby) {
      OK (crpx_tree_clone (species, &gene));
      for (size_t j = 0; j < n; ++j) links[j] = (link_pair){b[j], b[j]};
      for (size_t j = 0; j < 5; ++j) {
        size_t x = draw (n), y = draw (n);
        crpx_node_id tmp = links[x].second;
        links[x].second = links[y].second;
        links[y].second = tmp;
      }

    } else {
      OK (crpx_tree_new (&gene));
      grow (gene, CRPX_NODE_NONE, n, a, comb);
      for (size_t j = 0; j < n; ++j) {
        size_t swap = draw (j + 1);
        if (swap != j) links[j] = links[swap];
        links[swap] = (link_pair){a[j], b[j % m]};
      }
      for (size_t j = 0; j < n; ++j) links[j].first = a[j];
    }
    corpus[p].gene = gene;
  }
  /* One pass per method and repetition keeps the reference and worker buffers in use
     across successive families. Include the initial preparation in amortised setup. */
  for (size_t rep = 0; rep < REPS; ++rep)
    for (size_t k = 0; k < METHODS; ++k) {
      size_t i = (k * (2 * rep + 1) + rep) % METHODS;
      ws *reused = NULL;
      snapshot *previous = NULL, *ref = NULL;
      if (i == 5 || i == 6) {
        calls = bytes = 0;
        double start = now ();
        OK (crpx_tanglegram_tree_new (species, &ref));
        row[i].setup[rep] += now () - start;
        if (!rep) {
          row[i].alloc += calls;
          row[i].bytes += bytes;
        }
      }
      for (size_t p = 0; p < pairs; ++p) {
        const crpx_tree *gene = corpus[p].gene;
        link_pair *links = corpus[p].links;
        uint64_t *cost = corpus[p].cost;
        size_t budget = n <= 7 ? 0 : 8 * n;
        crpx_tanglegram_options opt = {i == 1 || i == 7   ? CRPX_TANGLEGRAM_MEAN_RANK
                                       : i == 2 || i == 3 ? CRPX_TANGLEGRAM_ALTERNATE
                                                          : CRPX_TANGLEGRAM_CERTIFY,
                                       budget, i == 3 || i == 7 ? 2 : 0, 0};
        ws *w;
        snapshot *family = NULL;
        calls = bytes = 0;
        double start = now ();
        if (i == 0) {
          OK (old_new (gene, species, links, n, &w));
        } else if (i == 5 || i == 6) {
          OK (crpx_tanglegram_tree_new (gene, &family));
          if (i == 5) OK (crpx_tanglegram_workspace_new_prepared (family, ref, links, n, &w));
          else {
            OK (crpx_tanglegram_workspace_bind (&reused, family, ref, links, n));
            w = reused;
          }
        } else {
          OK (crpx_tanglegram_workspace_new (gene, species, links, n, &w));
        }
        double ready = now ();
        crpx_tanglegram_result r;
        if (!i) {
          OK (old_search (w, budget, &r));
        } else {
          OK (crpx_tanglegram_search (w, &opt, &r));
        }
        row[i].search[rep] += now () - ready;
        row[i].setup[rep] += ready - start;
        if (!rep) {
          row[i].alloc += calls;
          row[i].bytes += bytes;
          row[i].cost += r.crossings;
          row[i].exact += r.exact;
          row[i].evals += r.evaluations;
          cost[i] = r.crossings;

          size_t left[2 * MAX], right[2 * MAX];
          for (size_t j = 0; j < n; ++j) left[r.first_order[j]] = j;
          for (size_t j = 0; j < m; ++j) right[r.second_order[j]] = j;
          uint64_t actual = 0;
          for (size_t j = 0; j < n; ++j)
            for (size_t h = 0; h < j; ++h)
              if (links[j].second != links[h].second)
                actual +=
                    (left[links[j].first] < left[links[h].first]) != (right[links[j].second] < right[links[h].second]);
          assert (actual == r.crossings);
        } else assert (cost[i] == r.crossings);
        if (i == 6) {
          crpx_tanglegram_tree_free (previous);
          previous = family;
        } else {
          if (!i) old_free (w);
          else crpx_tanglegram_workspace_free (w);
          crpx_tanglegram_tree_free (family);
        }
      }
      crpx_tanglegram_workspace_free (reused);
      crpx_tanglegram_tree_free (previous);
      crpx_tanglegram_tree_free (ref);
    }
  for (size_t p = 0; p < pairs; ++p) {
    uint64_t *cost = corpus[p].cost, best = UINT64_MAX;
    for (size_t i = 0; i < METHODS; ++i)
      if (cost[i] < best) best = cost[i];
    assert (cost[4] == cost[5] && cost[4] == cost[6]);
    if (n <= 7) assert (cost[0] == cost[4] && best == cost[0]);
    for (size_t i = 0; i < METHODS; ++i) {
      row[i].wins += cost[i] == best;
      row[i].better += cost[i] < cost[0];
      row[i].worse += cost[i] > cost[0];
    }
    crpx_tree_free (corpus[p].gene);
  }
  for (size_t i = 0; i < METHODS; ++i) {
    stats *s = row + i;
    qsort (s->setup, REPS, sizeof (double), cmp);
    qsort (s->search, REPS, sizeof (double), cmp);
    int mid = REPS / 2;
    printf ("%zu\t%zu\t%s\t%zu\t%s\t%.3f\t%.3f\t%.2f\t%.1f\t%.1f\t%llu\t%zu\t%zu\t%zu\t%zu\n", n, m,
            nearby ? "five_swaps"
            : comb ? "comb"
                   : "random",
            pairs, names[i], s->setup[mid] / pairs, s->search[mid] / pairs, (double)s->alloc / pairs,
            (double)s->bytes / pairs, (double)s->evals / pairs, (unsigned long long)s->cost, s->wins, s->exact,
            s->better, s->worse);
  }
  free (corpus);
  crpx_tree_free (species);
}
int
main (void)
{
  crpx_rng_stream_init (&rng, 12345, 0);
  puts (
      "tips\treference\tshape\tpairs\tmethod\tsetup_us\tsearch_us\tcalls\tbytes\tevaluations\tsum_crossings\ttied_best\tcertified\tbetter_than_old\tworse_than_old");
  run (7, 64, false, false, false);
  run (50, 80, false, false, false);
  run (50, 80, true, false, false);
  run (500, 20, false, false, false);
  run (500, 20, true, false, false);
  run (500, 12, false, true, false);
  run (500, 12, false, false, true);
}
