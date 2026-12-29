/* Compile against an installed package:
 * cc -std=c17 gene_species_distances.c $(pkg-config --cflags --libs --static curupixa-gene-species)
 * SPDX-License-Identifier: MIT */
#include <curupixa/gene_species.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

int
main (void)
{
  crpx_tree *gene = NULL, *species = NULL;
  crpx_dli_species *index = NULL;
  crpx_spr_workspace *workspace = NULL;
  crpx_dli_workspace *reconciliation = NULL;
  crpx_node_id *map = NULL;
  crpx_status status = crpx_tree_new_from_newick ("[&U] (((A|1,A|2),C|1),(B|1,D|1));", &gene, NULL);
  if (status != CRPX_OK) goto done;
  status = crpx_tree_new_from_newick ("[&R] ((A,B),(C,D));", &species, NULL);
  if (status != CRPX_OK) goto done;
  {
    size_t nodes = crpx_tree_node_count (gene);
    map = (crpx_node_id *)malloc (nodes * sizeof (*map));
    if (!map) { status = CRPX_ERROR_ALLOCATION; goto done; }
    /* Use the field before the delimiter. Both A copies map to the same species tip. */
    status = crpx_gene_species_map_labels (gene, species, '|', 0, map, nodes);
    if (status != CRPX_OK) goto done;
  }
  status = crpx_spr_workspace_new (&workspace);
  if (status == CRPX_OK) {
    crpx_spr_result distances;
    status = crpx_gene_species_spr_distance (gene, species, map, workspace, &distances);
    if (status == CRPX_OK)
      printf ("RF=%zu dSPR=%zu crossing-prunes=%zu hdist=%" PRIu64 "\n", distances.rf, distances.spr,
              distances.spr_extra, distances.hdist);
  }
  /* Reuse this species index and the worker for other families on the same species tree. */
  if (status == CRPX_OK) status = crpx_dli_species_new (species, &index);
  if (status == CRPX_OK) status = crpx_dli_workspace_new (&reconciliation);
  if (status == CRPX_OK) {
    crpx_dli_result result;
    status = crpx_dli_reconcile (gene, index, map, CRPX_DLI_REPRESENTED_SPECIES, reconciliation, &result);
    if (status == CRPX_OK)
      printf ("%zu candidate roots: D=%" PRIu64 ", L=%" PRIu64 ", I=%" PRIu64 "\n", result.rootings,
              result.duplication.duplications, result.loss.losses, result.ils.extra_lineages);
    /* Each result record retains its own candidate edge and all its scores. Rooted genes use only their supplied root. */
  }

done:
  if (status != CRPX_OK) fprintf (stderr, "curupixa: %s\n", crpx_status_string (status));
  crpx_dli_workspace_free (reconciliation);
  crpx_dli_species_free (index);
  crpx_spr_workspace_free (workspace);
  free (map);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  return status == CRPX_OK ? EXIT_SUCCESS : EXIT_FAILURE;
}
