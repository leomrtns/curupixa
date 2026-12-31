/* SPDX-License-Identifier: MIT */
/* Installed C API consumer for the fixed-species reconciliation comparison. */
#define _POSIX_C_SOURCE 200809L
#include <curupixa/gene_species.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(call) do { if ((call) != CRPX_OK) { fprintf (stderr, "Failed: %s\n", #call); return 1; } } while (0)

static double
seconds (clockid_t clock)
{
  struct timespec t;
  clock_gettime (clock, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

int
main (int argc, char **argv)
{
  if (argc != 6) return 2;
  const char *mode = argv[3];
  int repeats = atoi (argv[4]);
  if (repeats < 1) return 2;
  crpx_tree *gene, *species;
  CHECK (crpx_tree_new_from_newick (argv[1], &gene, NULL));
  CHECK (crpx_tree_new_from_newick (argv[2], &species, NULL));
  size_t nodes = crpx_tree_node_count (gene);
  crpx_node_id *map = malloc (nodes * sizeof (*map));
  if (!map) return 1;
  CHECK (crpx_gene_species_map_labels (gene, species, '_', 0, map, nodes));
  crpx_dli_species *prepared;
  crpx_dli_workspace *work;
  CHECK (crpx_dli_species_new (species, &prepared));
  CHECK (crpx_dli_workspace_new (&work));
  crpx_dli_result best;
#ifndef DLI_PARENT
  const crpx_dli_root_scores *roots = NULL;
#endif
  crpx_dli_details *details = NULL;
  double start = 0, cpu_start = 0;
  /* One warm-up precedes each timed batch. Labels, parsing and species preparation are outside the timer. */
  for (int i = 0; i <= repeats; ++i) {
    if (i == 1) { start = seconds (CLOCK_MONOTONIC); cpu_start = seconds (CLOCK_PROCESS_CPUTIME_ID); }
    if (!strcmp (mode, "legacy-best")) {
      CHECK (crpx_dli_reconcile (gene, prepared, map, CRPX_DLI_ALL_SPECIES, work, &best));
    } else if (!strcmp (mode, "fixed-details")) {
      CHECK (crpx_dli_reconcile_detailed (gene, species, map, &details));
      crpx_dli_details_free (details);
#ifndef DLI_PARENT
    } else if (!strcmp (mode, "selected-counts") || !strcmp (mode, "selected-details")) {
      CHECK (crpx_dli_reconcile (gene, prepared, map, CRPX_DLI_FROM_SPECIES_ROOT, work, &best));
      if (!strcmp (mode, "selected-counts")) {
        crpx_dli_event_counts counts;
        CHECK (crpx_dli_get_root_event_counts (work, best.loss.first, best.loss.second, &counts));
      } else {
        CHECK (crpx_dli_get_root_details (work, best.loss.first, best.loss.second, &details));
        crpx_dli_details_free (details);
      }
    } else if (!strcmp (mode, "full-best") || !strcmp (mode, "full-vector")) {
      CHECK (crpx_dli_reconcile_with_scopes (gene, prepared, map, CRPX_DLI_FROM_SPECIES_ROOT,
                                             CRPX_DLI_FULL_SPECIES_LINEAGES, work, &best,
                                             !strcmp (mode, "full-vector") ? &roots : NULL));
#endif
    } else return 2;
  }
  double cpu = seconds (CLOCK_PROCESS_CPUTIME_ID) - cpu_start;
  printf ("time %.3f %.3f %zu\n", (seconds (CLOCK_MONOTONIC) - start) * 1e6 / repeats, cpu * 1e6 / repeats,
          crpx_dli_workspace_storage_size (work));
#ifndef DLI_PARENT
  if (!strcmp (argv[5], "scores") && roots) {
    for (size_t i = 0; i < roots->count; ++i) {
      crpx_dli_event_counts counts;
      crpx_dli_root_score root = roots->scores[i];
      CHECK (crpx_dli_get_root_event_counts (work, root.first, root.second, &counts));
      printf ("score %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
              counts.duplications, counts.species_root_losses, counts.represented_losses);
    }
  }
#endif
  crpx_dli_workspace_free (work);
  crpx_dli_species_free (prepared);
  free (map);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  return 0;
}
