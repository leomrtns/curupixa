/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Same generated species/gene trees and explicit paralog map for all implementations. Preparation is timed separately; legacy APIs remain
   linked alongside alternatives. Allocation runs use the existing benchmark's wrappers, and must never supply performance timings. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/reconciliation.h>
#include <curupixa/dtl.h>
#include <curupixa/sampling.h>
#include "bench.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>
#define OK(call)                                                                                                       \
  do {                                                                                                                 \
    crpx_status status = (call);                                                                                       \
    if (status != CRPX_OK) {                                                                                           \
      fprintf (stderr, "%s: %s\n", #call, crpx_status_string (status));                                                \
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
static uint64_t state;
static uint64_t
draw (void)
{
  state += UINT64_C (0x9e3779b97f4a7c15);
  uint64_t z = state;
  z = (z ^ (z >> 30)) * UINT64_C (0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C (0x94d049bb133111eb);
  return z ^ (z >> 31);
}
static double
now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}
static crpx_tree *
make_tree (size_t tips, const char *shape, char prefix)
{
  size_t *active = malloc (2 * tips * sizeof (*active)), *children = malloc (2 * (tips - 1) * sizeof (*children));
  char **labels = calloc (tips, sizeof (*labels));
  for (size_t i = 0; i < tips; i++) {
    active[i] = i;
    labels[i] = malloc (32);
    snprintf (labels[i], 32, "%c%zu", prefix, i);
  }
  size_t count = tips, used = 0;
  if (!strcmp (shape, "balanced")) {
    size_t head = 0, tail = tips;
    while (used < tips - 1) {
      children[2 * used] = active[head++];
      children[2 * used + 1] = active[head++];
      active[tail++] = tips + used++;
    }
  } else if (!strcmp (shape, "caterpillar")) {
    for (size_t i = 0; i < tips - 1; i++) { children[2 * i] = i ? tips + i - 1 : 0; children[2 * i + 1] = i + 1; }
  } else
    while (count > 1) {
      size_t a = draw () % count;
      size_t first = active[a];
      active[a] = active[--count];
      size_t b = draw () % count;
      size_t second = active[b];
      active[b] = active[--count];
      children[2 * used] = first;
      children[2 * used + 1] = second;
      active[count++] = tips + used++;
    }
  crpx_tree *t;
  OK (crpx_tree_from_binary_history (tips, children, 2 * tips - 2, NULL, (const char *const *)labels, &t));
  for (size_t i = 0; i < tips; i++) free (labels[i]);
  free (labels);
  free (active);
  free (children);
  return t;
}
/* Independent pruning of unrepresented species for the historical induced-species DL/ILS convention. */
static char *
induced (const crpx_tree *s, crpx_node_id x, const unsigned char *present)
{
  crpx_node_id a = crpx_tree_first_child (s, x);
  if (a == CRPX_NODE_NONE) return present[x] ? strdup (crpx_tree_label (s, x)) : NULL;
  char *left = induced (s, a, present), *right = induced (s, crpx_tree_next_sibling (s, a), present);
  if (!left) return right;
  if (!right) return left;
  char *text = malloc (strlen (left) + strlen (right) + 4);
  sprintf (text, "(%s,%s)", left, right);
  free (left);
  free (right);
  return text;
}
static void
reduce_map (const crpx_tree *g, const crpx_tree *original, const crpx_tree *reduced, const crpx_node_id *map,
            crpx_node_id *result)
{
  for (size_t i = 0; i < crpx_tree_node_count (g); i++)
    if (crpx_tree_first_child (g, (crpx_node_id)i) == CRPX_NODE_NONE) {
      const char *label = crpx_tree_label (original, map[i]);
      for (size_t j = 0; j < crpx_tree_node_count (reduced); j++)
        if (crpx_tree_label (reduced, (crpx_node_id)j) && !strcmp (label, crpx_tree_label (reduced, (crpx_node_id)j)))
          result[i] = (crpx_node_id)j;
    }
}
int
main (int argc, char **argv)
{
  if (argc != 10) return 2;
  const char *model = argv[1], *implementation = argv[2], *shape = argv[5], *save = argv[9];
  bool rooted = atoi (argv[3]) != 0, dated = atoi (argv[7]) != 0;
  size_t tips = strtoul (argv[4], NULL, 10), repeats = strtoul (argv[8], NULL, 10);
  state = strtoull (argv[6], NULL, 10);
  crpx_tree *s = make_tree (tips / 2, shape, 'S'), *g = make_tree (tips, shape, 'G');
  OK (crpx_tree_set_rooted (g, rooted));
  size_t gn = crpx_tree_node_count (g), sn = crpx_tree_node_count (s);
  crpx_node_id *species_tips = malloc (sn * sizeof (*species_tips)), *map = malloc (gn * sizeof (*map));
  size_t ns = 0;
  for (size_t i = 0; i < sn; i++)
    if (crpx_tree_first_child (s, (crpx_node_id)i) == CRPX_NODE_NONE) species_tips[ns++] = (crpx_node_id)i;
  unsigned char *presence = calloc (sn, 1);
  for (size_t i = 0; i < gn; i++) {
    map[i] = CRPX_NODE_NONE;
    if (crpx_tree_first_child (g, (crpx_node_id)i) == CRPX_NODE_NONE) {
      map[i] = species_tips[draw () % (ns * 3 / 4)];
      presence[map[i]] = 1;
    }
  }
  if (strcmp (save, "-")) {
    char path[4096], *text;
    snprintf (path, sizeof (path), "%s/gene.nwk", save);
    FILE *f = fopen (path, "w");
    OK (crpx_tree_to_newick (g, &text));
    fprintf (f, "%s\n", text);
    free (text);
    fclose (f);
    snprintf (path, sizeof (path), "%s/species.nwk", save);
    f = fopen (path, "w");
    OK (crpx_tree_to_newick (s, &text));
    fprintf (f, "%s\n", text);
    free (text);
    fclose (f);
    snprintf (path, sizeof (path), "%s/map.tsv", save);
    f = fopen (path, "w");
    for (size_t i = 0; i < gn; i++) if (map[i] != CRPX_NODE_NONE) fprintf (f, "%zu\t%u\n", i, map[i]);
    fclose (f);
  }
  crpx_dli_species *ds = NULL;
  crpx_dli_workspace *dw = NULL;
  crpx_ancestry_index *index = NULL;
  crpx_reconciliation_workspace *old_dli = NULL;
  crpx_dtl_species *ts = NULL;
  crpx_dtl_workspace *old_dtl = NULL;
  crpx_dtl_optimiser *tw = NULL;
  crpx_tree *reduced = NULL;
  crpx_node_id *reduced_map = malloc (gn * sizeof (*reduced_map));
  crpx_dtl_mapping *mapping = malloc ((gn + 1) * sizeof (*mapping));
  memory_reset ();
  double prep = now ();
  bool fast = !strcmp (implementation, "new"), dli = !strcmp (model, "dli");
  if (dli) {
    if (fast) {
      OK (crpx_dli_species_new (s, &ds));
      OK (crpx_dli_workspace_new (&dw));
    } else if (rooted) {
      char *part = induced (s, crpx_tree_root (s), presence), *terminated = malloc (strlen (part) + 2);
      sprintf (terminated, "%s;", part);
      OK (crpx_tree_from_newick (terminated, &reduced, NULL));
      free (part);
      free (terminated);
      reduce_map (g, s, reduced, map, reduced_map);
    } else {
      OK (crpx_ancestry_index_new (s, &index));
      OK (crpx_reconciliation_workspace_new (&old_dli));
    }
  } else {
    double *ages = calloc (sn, sizeof (*ages));
    crpx_tree_workspace *traversal;
    OK (crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal));
    OK (crpx_tree_workspace_refresh (traversal, s));
    const crpx_node_id *post = crpx_tree_workspace_postorder (traversal);
    for (size_t i = 0; i < sn; i++) {
      crpx_node_id x = post[i], p = crpx_tree_parent (s, x);
      if (p != CRPX_NODE_NONE && ages[x] + 1 > ages[p]) ages[p] = ages[x] + 1;
    }
    OK (crpx_dtl_species_new (s, dated ? ages : NULL, ages[crpx_tree_root (s)] + 1, &ts));
    free (ages);
    crpx_tree_workspace_free (traversal);
    if (fast) OK (crpx_dtl_optimiser_new (&tw));
    else OK (crpx_dtl_workspace_new (&old_dtl));
  }
  prep = now () - prep;
  memory_stats preparation_memory = memory_get ();
  crpx_dtl_costs costs = {2, 3, 1};
  double checksum = 0, cost = 0;
  uint64_t d = 0, l = 0, ils = 0, t = 0;
  size_t rootings = 0;
  /* One warm-up is included in score verification but excluded from the timed batch. */
  double start = 0;
  memory_stats retained = {0};
  memory_reset ();
  for (size_t iteration = 0; iteration <= repeats; iteration++) {
    if (iteration == 1) { retained = memory_get (); memory_reset (); start = now (); }
    if (dli) {
      if (fast) {
        crpx_dli_result r;
        OK (crpx_dli_evaluate (g, ds, map, CRPX_RECONCILE_REPRESENTED_SPECIES, dw, &r));
        d = r.duplication.duplications;
        l = r.loss.losses;
        ils = r.ils.extra_lineages;
        rootings = r.rootings;
      } else if (rooted) {
        crpx_reconciliation *r;
        OK (crpx_reconcile_lca (g, reduced, reduced_map, &r));
        d = crpx_reconciliation_duplications (r);
        l = crpx_reconciliation_losses (r);
        ils = crpx_reconciliation_extra_lineages (r);
        crpx_reconciliation_free (r);
        rootings = 1;
      } else {
        const crpx_root_reconciliations *r;
        OK (crpx_reconcile_all_roots_into (g, index, map, CRPX_RECONCILE_REPRESENTED_SPECIES, old_dli, &r));
        size_t a, b, c;
        OK (crpx_root_reconciliations_minima (r, &a, &b, &c));
        d = r->scores[a].duplications;
        l = r->scores[b].losses;
        ils = r->scores[c].extra_lineages;
        rootings = r->count;
      }
      cost = (double)(d + l + ils);
    } else if (fast) {
      crpx_dtl_optimum r;
      OK (crpx_dtl_optimise (g, ts, map, &costs, tw, &r));
      cost = r.cost;
      d = r.counts.duplications;
      t = r.counts.transfers;
      l = r.counts.losses;
      rootings = r.rootings;
    } else if (rooted) {
      crpx_dtl_counts counts;
      OK (crpx_dtl_evaluate (g, ts, map, &costs, CRPX_DTL_MINIMUM_COST, old_dtl, &cost));
      OK (crpx_dtl_traceback (old_dtl, mapping, gn, &counts));
      d = counts.duplications;
      t = counts.transfers;
      l = counts.losses;
      rootings = 1;
    } else {
      cost = INFINITY;
      rootings = 0;
      for (size_t i = 0; i < gn; i++) if (i != crpx_tree_root (g)) {
        crpx_node_id p = crpx_tree_parent (g, (crpx_node_id)i);
        if (p == crpx_tree_root (g) && i != crpx_tree_first_child (g, p)) continue;
        crpx_tree *copy;
        OK (crpx_tree_clone (g, &copy));
        crpx_node_id root;
        OK (crpx_tree_reroot_edge (copy, (crpx_node_id)i, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
        double value;
        OK (crpx_dtl_evaluate (copy, ts, map, &costs, CRPX_DTL_MINIMUM_COST, old_dtl, &value));
        if (value < cost) {
          crpx_dtl_counts counts;
          OK (crpx_dtl_traceback (old_dtl, mapping, gn, &counts));
          cost = value;
          d = counts.duplications;
          t = counts.transfers;
          l = counts.losses;
        }
        rootings++;
        crpx_tree_free (copy);
      }
    }
    if (!dli && fabs (cost - (d * costs.duplication + t * costs.transfer + l * costs.loss)) > 1e-9) return 3;
    if (iteration) checksum += cost;
  }
  double elapsed = now () - start;
  memory_stats mem = memory_get ();
  size_t prepared = dli ? (fast    ? crpx_dli_species_storage_size (ds)
                           : index ? crpx_ancestry_index_storage_size (index)
                                   : 0)
                        : crpx_dtl_species_storage_size (ts);
  size_t workspace =
      dli ? (fast ? crpx_dli_workspace_storage_size (dw) : crpx_reconciliation_workspace_storage_size (old_dli))
          : (fast ? crpx_dtl_optimiser_storage_size (tw) : crpx_dtl_workspace_storage_size (old_dtl));
  struct rusage usage;
  getrusage (RUSAGE_SELF, &usage);
  printf (
      "{\"seconds\":%.9g,\"preparation_seconds\":%.9g,\"operations\":%zu,\"cost\":%.17g,\"duplications\":%llu,\"losses\":%llu,\"ils\":%llu,\"transfers\":%llu,\"rootings\":%zu,\"checksum\":%.17g,\"preparation_live_bytes\":%lld,\"preparation_peak_bytes\":%lld,\"peak_rss_kb\":%ld,\"prepared_bytes\":%zu,\"workspace_bytes\":%zu,\"warmup_live_bytes\":%lld,\"peak_additional_bytes\":%lld,\"allocations\":%llu}\n",
      elapsed, prep, repeats, cost, (unsigned long long)d, (unsigned long long)l, (unsigned long long)ils,
      (unsigned long long)t, rootings, checksum, (long long)preparation_memory.live, (long long)preparation_memory.peak,
      usage.ru_maxrss, prepared, workspace, (long long)retained.live, (long long)mem.peak,
      (unsigned long long)mem.allocations);
  crpx_dli_species_free (ds);
  crpx_dli_workspace_free (dw);
  crpx_ancestry_index_free (index);
  crpx_reconciliation_workspace_free (old_dli);
  crpx_dtl_species_free (ts);
  crpx_dtl_workspace_free (old_dtl);
  crpx_dtl_optimiser_free (tw);
  crpx_tree_free (reduced);
  crpx_tree_free (g);
  crpx_tree_free (s);
  free (species_tips);
  free (map);
  free (presence);
  free (reduced_map);
  free (mapping);
  return 0;
}
