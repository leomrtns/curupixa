/* SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "dtl.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)

/* Test convenience for scalar assertions; production callers retain the complete reconciliation result. */
static crpx_status
reconcile_cost (const crpx_tree *g, const crpx_dtl_species *s, const crpx_node_id *map, const crpx_dtl_costs *c,
                crpx_dtl_workspace *w, double *value)
{
  crpx_dtl_result r;
  crpx_status status = crpx_dtl_reconcile (g, s, map, c, w, &r);
  if (status == CRPX_OK) *value = r.cost;
  return status;
}

static void
map_tips (const crpx_tree *gene, const crpx_tree *species, crpx_node_id *mapping)
{
  for (size_t node = 0; node < crpx_tree_node_count (gene); node++) {
    mapping[node] = CRPX_NODE_NONE;
    if (crpx_tree_first_child (gene, (crpx_node_id)node) != CRPX_NODE_NONE) continue;
    const char *label = crpx_tree_get_label (gene, (crpx_node_id)node);
    size_t length = strcspn (label, "|");
    for (size_t tip = 0; tip < crpx_tree_node_count (species); tip++) {
      if (crpx_tree_first_child (species, (crpx_node_id)tip) != CRPX_NODE_NONE) continue;
      const char *species_label = crpx_tree_get_label (species, (crpx_node_id)tip);
      if (strlen (species_label) == length && !strncmp (label, species_label, length))
        mapping[node] = (crpx_node_id)tip;
    }
    assert (mapping[node] != CRPX_NODE_NONE);
  }
}

static void
check_two_species (bool dated)
{
  crpx_tree *gene, *species;
  OK (crpx_tree_new_from_newick ("(A|1,B|1);", &gene, NULL));
  OK (crpx_tree_set_rooted (gene, true));
  OK (crpx_tree_new_from_newick ("(A,B);", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  crpx_node_id map[3];
  map_tips (gene, species, map);
  double ages[3];
  for (size_t node = 0; node < 3; node++)
    ages[node] = crpx_tree_first_child (species, (crpx_node_id)node) == CRPX_NODE_NONE ? 0 : 1;
  crpx_dtl_species *prepared;
  OK (crpx_dtl_species_new (species, dated ? ages : NULL, 2, &prepared));
  crpx_dtl_workspace *workspace;
  OK (crpx_dtl_workspace_new (&workspace));
  crpx_dtl_costs costs = {3, 2, 1};
  double value;
  OK (reconcile_cost (gene, prepared, map, &costs, workspace, &value));
  assert (value == 0);
  size_t storage = crpx_dtl_workspace_storage_size (workspace);
  crpx_dtl_mapping mapping[3];
  crpx_dtl_counts counts;
  OK (crpx_dtl_get_mapping (workspace, mapping, 3, &counts));
  assert (!counts.duplications && !counts.transfers && !counts.losses);
  assert (mapping[crpx_tree_root (gene)].event == CRPX_DTL_SPECIATION);
  OK (crpx_dtl_log_partition (gene, prepared, map, &costs, workspace, &value));
  /* Enumerate the four observed histories: speciation; loss then A->B transfer; loss then B->A transfer; root-stem duplication with two
     subsequent losses. */
  double partition = 1 + 2 * exp (-costs.loss - costs.transfer) + exp (-costs.duplication - 2 * costs.loss);
  assert (fabs (value - log (partition)) < 1e-12);
  assert (crpx_dtl_get_mapping (workspace, mapping, 3, &counts) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (storage == crpx_dtl_workspace_storage_size (workspace));
  costs.transfer = 0;
  OK (reconcile_cost (gene, prepared, map, &costs, workspace, &value));
  assert (value == 0);
  map[1] = CRPX_NODE_NONE;
  value = 123;
  assert (reconcile_cost (gene, prepared, map, &costs, workspace, &value) == CRPX_ERROR_INVALID_ARGUMENT &&
          value == 123);
  crpx_dtl_workspace_free (workspace);
  crpx_dtl_species_free (prepared);
  crpx_tree_free (gene);
  crpx_tree_free (species);
}

static void
check_paralogs_and_losses (void)
{
  crpx_tree *gene, *species;
  OK (crpx_tree_new_from_newick ("(A|1,A|2);", &gene, NULL));
  OK (crpx_tree_set_rooted (gene, true));
  OK (crpx_tree_new_from_newick ("(A,B);", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  crpx_node_id map[3];
  map_tips (gene, species, map);
  crpx_dtl_species *prepared;
  OK (crpx_dtl_species_new (species, NULL, 0, &prepared));
  crpx_dtl_workspace *workspace;
  OK (crpx_dtl_workspace_new (&workspace));
  crpx_dtl_costs costs = {3, 2, 1};
  double value;
  OK (reconcile_cost (gene, prepared, map, &costs, workspace, &value));
  assert (value == 4);
  crpx_dtl_mapping mapping[3];
  crpx_dtl_counts counts;
  OK (crpx_dtl_get_mapping (workspace, mapping, 3, &counts));
  assert (counts.duplications == 1 && counts.losses == 1 && counts.transfers == 0);
  OK (crpx_dtl_log_partition (gene, prepared, map, &costs, workspace, &value));
  assert (fabs (value - log (exp (-4) + exp (-5))) < 1e-12);
  crpx_dtl_species_free (prepared);
  crpx_tree_free (species);
  OK (crpx_tree_new_from_newick ("A;", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  map_tips (gene, species, map);
  OK (crpx_dtl_species_new (species, NULL, 0, &prepared));
  OK (reconcile_cost (gene, prepared, map, &costs, workspace, &value));
  assert (value == 3);
  OK (crpx_dtl_get_mapping (workspace, mapping, 3, &counts));
  assert (counts.duplications == 1 && !counts.losses && !counts.transfers);
  crpx_dtl_workspace_clear (workspace);
  crpx_dtl_workspace_free (workspace);
  crpx_dtl_species_free (prepared);
  crpx_tree_free (species);
  crpx_tree_free (gene);
}

static void
check_dates_and_shapes (void)
{
  crpx_tree *species, *gene;
  crpx_dtl_species *prepared = NULL;
  OK (crpx_tree_new_from_newick ("(A,B,C);", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  assert (crpx_dtl_species_new (species, NULL, 0, &prepared) == CRPX_ERROR_UNSUPPORTED && !prepared);
  crpx_tree_free (species);
  OK (crpx_tree_new_from_newick ("((A,B),C);", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  size_t nodes = crpx_tree_node_count (species);
  double ages[5];
  for (size_t node = 0; node < nodes; node++) {
    ages[node] = crpx_tree_first_child (species, (crpx_node_id)node) == CRPX_NODE_NONE ? 0 : 1;
    if (node == crpx_tree_root (species)) ages[node] = 2;
  }
  OK (crpx_dtl_species_new (species, ages, 3, &prepared));
  assert (crpx_dtl_species_states (prepared) == 6); /* C crosses the age-1 boundary. */
  crpx_dtl_workspace *workspace;
  OK (crpx_dtl_workspace_new (&workspace));
  crpx_dtl_costs costs = {10, 1, 1};
  OK (crpx_tree_new_from_newick ("((A|1,C|1),B|1);", &gene, NULL));
  OK (crpx_tree_set_rooted (gene, true));
  crpx_node_id map[5];
  map_tips (gene, species, map);
  double value;
  OK (reconcile_cost (gene, prepared, map, &costs, workspace, &value));
  crpx_dtl_mapping mapping[5];
  crpx_dtl_counts counts;
  OK (crpx_dtl_get_mapping (workspace, mapping, 5, &counts));
  assert (counts.transfers >= 1 && value == counts.transfers * costs.transfer + counts.losses * costs.loss +
                                                counts.duplications * costs.duplication);
  crpx_tree_free (gene);
  crpx_dtl_species_free (prepared);
  ages[crpx_tree_root (species)] = 1;
  assert (crpx_dtl_species_new (species, ages, 3, &prepared) == CRPX_ERROR_INVALID_ARGUMENT && !prepared);
  crpx_dtl_workspace_free (workspace);
  crpx_tree_free (species);
}

static void
check_temporal_restriction (void)
{
  crpx_tree *species, *gene;
  OK (crpx_tree_new_from_newick ("(((A,B),C),((D,E),F));", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  OK (crpx_tree_new_from_newick ("(((B,A),F),(E,(D,C)));", &gene, NULL));
  OK (crpx_tree_set_rooted (gene, true));
  /* AB and DE incoming branches occupy disjoint intervals. */
  double ages[11] = {0};
  crpx_node_id root = crpx_tree_root (species);
  crpx_node_id abc = crpx_tree_first_child (species, root);
  crpx_node_id def = crpx_tree_next_sibling (species, abc);
  ages[root] = 5;
  ages[abc] = 4;
  ages[crpx_tree_first_child (species, abc)] = 3;
  ages[def] = 2;
  ages[crpx_tree_first_child (species, def)] = 1;
  crpx_node_id tip_map[11];
  map_tips (gene, species, tip_map);
  crpx_dtl_species *dated, *undated;
  OK (crpx_dtl_species_new (species, ages, 6, &dated));
  OK (crpx_dtl_species_new (species, NULL, 0, &undated));
  crpx_dtl_workspace *workspace;
  OK (crpx_dtl_workspace_new (&workspace));
  crpx_dtl_costs costs = {10, 1, 1};
  double undated_cost, dated_cost;
  OK (reconcile_cost (gene, undated, tip_map, &costs, workspace, &undated_cost));
  OK (reconcile_cost (gene, dated, tip_map, &costs, workspace, &dated_cost));
  assert (undated_cost == 3 && dated_cost == 4);
  crpx_dtl_mapping mapping[11];
  crpx_dtl_counts counts;
  OK (crpx_dtl_get_mapping (workspace, mapping, 11, &counts));
  assert (dated_cost ==
          counts.duplications * costs.duplication + counts.transfers * costs.transfer + counts.losses * costs.loss);
  crpx_dtl_workspace_free (workspace);
  crpx_dtl_species_free (dated);
  crpx_dtl_species_free (undated);
  crpx_tree_free (species);
  crpx_tree_free (gene);
}

/* For these small integral-cost fixtures, the log number of histories is far below 500000. Scaling all costs by one million makes rounding
   -log(Z)/1000000 an independent minimum-cost reference. Its recipient-enumerating sum recurrence differs from the minimiser. */
static crpx_status
reference_cost (const crpx_tree *g, const crpx_dtl_species *s, const crpx_node_id *map, const crpx_dtl_costs *c,
                crpx_dtl_workspace *w, double *value)
{
  crpx_dtl_costs scaled = {c->duplication * 1e6, c->transfer * 1e6, c->loss * 1e6};
  double logz;
  crpx_status status = crpx_dtl_log_partition (g, s, map, &scaled, w, &logz);
  if (status == CRPX_OK) *value = nearbyint (-logz / 1e6);
  return status;
}
/* Independent reference explicitly clones/reroots at every edge and runs the original recipient-enumerating DP. */
static void
check_optimiser (const char *gene_text, bool dated)
{
  crpx_tree *gene, *species;
  OK (crpx_tree_new_from_newick (gene_text, &gene, NULL));
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &species, NULL));
  double ages[7];
  for (size_t i = 0; i < 7; i++)
    ages[i] = crpx_tree_first_child (species, (crpx_node_id)i) == CRPX_NODE_NONE ? 0
              : i == crpx_tree_root (species)                                    ? 2
                                                                                 : 1;
  crpx_dtl_species *prepared;
  OK (crpx_dtl_species_new (species, dated ? ages : NULL, 3, &prepared));
  crpx_dtl_workspace *old;
  crpx_dtl_workspace *fast;
  OK (crpx_dtl_workspace_new (&old));
  OK (crpx_dtl_workspace_new (&fast));
  crpx_node_id map[32];
  map_tips (gene, species, map);
  for (unsigned c = 0; c < 4; c++) {
    crpx_dtl_costs costs = {c == 0 ? 0 : 3, c == 1 ? 0 : c == 2 ? 100 : 1, c == 3 ? 0 : 1};
    if (crpx_tree_is_rooted (gene)) {
      double expected;
      crpx_dtl_result result;
      OK (reference_cost (gene, prepared, map, &costs, old, &expected));
      OK (crpx_dtl_reconcile (gene, prepared, map, &costs, fast, &result));
      assert (fabs (expected - result.cost) < 1e-10 && result.rootings == 1);
    }
    OK (crpx_tree_set_rooted (gene, false));
    crpx_dtl_result result;
    OK (crpx_dtl_reconcile (gene, prepared, map, &costs, fast, &result));
    double expected = INFINITY;
    size_t candidates = 0;
    for (size_t i = 0; i < crpx_tree_node_count (gene); i++) if (i != crpx_tree_root (gene)) {
      crpx_node_id parent = crpx_tree_parent (gene, (crpx_node_id)i);
      bool binary_root =
          crpx_tree_next_sibling (
              gene, crpx_tree_next_sibling (gene, crpx_tree_first_child (gene, crpx_tree_root (gene)))) ==
          CRPX_NODE_NONE;
      if (binary_root && parent == crpx_tree_root (gene) && i != crpx_tree_first_child (gene, parent)) continue;
      crpx_tree *copy;
      OK (crpx_tree_clone (gene, &copy));
      crpx_node_id root;
      OK (crpx_tree_reroot_edge (copy, (crpx_node_id)i, .5,
                                 binary_root ? CRPX_TREE_REUSE_BINARY_ROOT : CRPX_TREE_KEEP_OLD_ROOT, &root));
      crpx_node_id copied_map[32];
      map_tips (copy, species, copied_map);
      double value;
      OK (reference_cost (copy, prepared, copied_map, &costs, old, &value));
      if (value < expected) expected = value;
      candidates++;
      crpx_tree_free (copy);
    }
    assert (fabs (result.cost - expected) < 1e-10 && candidates == result.rootings);
    assert (fabs (result.cost - (result.counts.duplications * costs.duplication +
                                 result.counts.transfers * costs.transfer + result.counts.losses * costs.loss)) <
            1e-10);
    crpx_dtl_mapping mapping[32];
    OK (crpx_dtl_get_mapping (fast, mapping, 32, NULL));
    for (size_t i = 0; i < crpx_tree_node_count (gene); i++)
      if (crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE)
        assert (mapping[i].event == CRPX_DTL_TIP && mapping[i].species == map[i]);
  }
  crpx_dtl_result unchanged = {.cost = 123};
  crpx_node_id bad_map[32];
  memcpy (bad_map, map, crpx_tree_node_count (gene) * sizeof (*map));
  for (size_t i = 0; i < crpx_tree_node_count (gene); i++)
    if (crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE) { bad_map[i] = CRPX_NODE_NONE; break; }
  crpx_dtl_costs positive = {2, 3, 1};
  assert (crpx_dtl_reconcile (gene, prepared, bad_map, &positive, fast, &unchanged) == CRPX_ERROR_INVALID_ARGUMENT &&
          unchanged.cost == 123);
  assert (crpx_dtl_mapping_size (fast) == 0);
  crpx_dtl_workspace_free (fast);
  crpx_dtl_workspace_free (old);
  crpx_dtl_species_free (prepared);
  crpx_tree_free (gene);
  crpx_tree_free (species);
}

int
main (void)
{
  check_optimiser ("(((A|1,A|2),C|1),(B|1,D|1));", false);
  check_optimiser ("(((A|1,A|2),C|1),(B|1,D|1));", true);
  check_optimiser ("[&U] (A|1,B|1,(C|1,A|2));", false);
  check_optimiser ("[&U] (A|1,B|1,(C|1,A|2));", true);
  check_two_species (false);
  check_two_species (true);
  check_paralogs_and_losses ();
  check_dates_and_shapes ();
  check_temporal_restriction ();
  puts ("finite-history DTL: analytic partitions, event costs, paralogs, dates and workspace reuse passed");
  return 0;
}
