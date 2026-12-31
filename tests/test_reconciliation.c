/* SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "ancestry_index.h"
#include "reconciliation.h"
#include "taxon_map.h"
#include "topology_distance.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static crpx_node_id
leaf (const crpx_tree *t, const char *name)
{
  for (size_t i = 0; i < crpx_tree_node_count (t); ++i) {
    const char *s = crpx_tree_get_label (t, (crpx_node_id)i);
    if (s && !strcmp (s, name) && crpx_tree_first_child (t, (crpx_node_id)i) == CRPX_NODE_NONE) return (crpx_node_id)i;
  }
  return CRPX_NODE_NONE;
}
static void
test_index (void)
{
  crpx_tree *t;
  OK (crpx_tree_new_from_newick ("(((A,B),C),(D,E));", &t, NULL));
  crpx_ancestry_index *idx;
  OK (crpx_ancestry_index_new (t, &idx));
  for (size_t a = 0; a < crpx_tree_node_count (t); ++a)
    for (size_t b = 0; b < crpx_tree_node_count (t); ++b) {
      crpx_node_id x, y;
      OK (crpx_tree_lca (t, (crpx_node_id)a, (crpx_node_id)b, &x));
      OK (crpx_ancestry_index_lca (idx, (crpx_node_id)a, (crpx_node_id)b, &y));
      assert (x == y);
    }
  crpx_node_id a = leaf (t, "A"), b = leaf (t, "B"), expected = crpx_tree_parent (t, a), result;
  crpx_tree_free (t);
  OK (crpx_ancestry_index_lca (idx, a, b, &result));
  assert (result == expected);
  crpx_ancestry_index_free (idx);
}
/* Independent scans compare optimum records with the complete candidate vector. */
static void
root_minima (const crpx_dli_root_scores *r, size_t *d, size_t *l, size_t *c)
{
  *d = *l = *c = 0;
  for (size_t i = 1; i < r->count; i++) {
    if (r->scores[i].duplications < r->scores[*d].duplications) *d = i;
    if (r->scores[i].losses < r->scores[*l].losses) *l = i;
    if (r->scores[i].extra_lineages < r->scores[*c].extra_lineages) *c = i;
  }
}
/* Test-only independent re-rooting rebuilds a fresh tree for each edge. */
typedef struct {
  crpx_node_id adjacent[32][3];
  size_t degree[32];
} graph;
static void
link_nodes (graph *g, crpx_node_id a, crpx_node_id b)
{
  g->adjacent[a][g->degree[a]++] = b;
  g->adjacent[b][g->degree[b]++] = a;
}
static void
copy_component (const graph *g, const crpx_tree *source, crpx_tree *target, crpx_node_id node, crpx_node_id previous,
                crpx_node_id parent, crpx_node_id *old_to_new)
{
  crpx_node_id added;
  OK (crpx_tree_add_node (target, parent, &added));
  old_to_new[node] = added;
  if (crpx_tree_first_child (source, node) == CRPX_NODE_NONE)
    OK (crpx_tree_set_label (target, added, crpx_tree_get_label (source, node)));
  for (size_t i = 0; i < g->degree[node]; ++i)
    if (g->adjacent[node][i] != previous)
      copy_component (g, source, target, g->adjacent[node][i], node, added, old_to_new);
}
static char *
induced (const crpx_tree *species, crpx_node_id node, const bool *present)
{
  crpx_node_id a = crpx_tree_first_child (species, node);
  if (a == CRPX_NODE_NONE) {
    if (!present[node]) return NULL;
    const char *s = crpx_tree_get_label (species, node);
    char *text = malloc (strlen (s) + 1);
    assert (text);
    strcpy (text, s);
    return text;
  }
  crpx_node_id b = crpx_tree_next_sibling (species, a);
  char *x = induced (species, a, present), *y = induced (species, b, present);
  if (!x) return y;
  if (!y) return x;
  char *r = malloc (strlen (x) + strlen (y) + 4);
  assert (r);
  sprintf (r, "(%s,%s)", x, y);
  free (x);
  free (y);
  return r;
}
/* Trace every mapped gene edge up the species tree, independently of endpoint balances and score identities. */
static void
check_branch_crossings (const crpx_tree *gene, const crpx_tree *species, const crpx_dli_details *reference,
                        const crpx_dli_details *candidate)
{
  const crpx_node_id *map = crpx_dli_details_mapping (reference);
  uint64_t walked[32] = {0}, extra = 0;
  size_t n;
  for (size_t i = 0; i < crpx_tree_node_count (gene); ++i) {
    crpx_node_id parent = crpx_tree_parent (gene, (crpx_node_id)i);
    if (parent == CRPX_NODE_NONE) continue;
    for (crpx_node_id x = map[i]; x != map[parent]; x = crpx_tree_parent (species, x)) ++walked[x];
  }
  const uint64_t *counted = crpx_dli_details_species_lineages (candidate, &n);
  assert (n == crpx_tree_node_count (species) && !memcmp (walked, counted, n * sizeof (*walked)));
  for (size_t i = 0; i < n; ++i) if (walked[i]) extra += walked[i] - 1;
  assert (extra == crpx_dli_details_extra_lineages (candidate));
}

static void
case_roots (const char *newick, const char *species_newick)
{
  crpx_tree *gene, *species, *reduced;
  OK (crpx_tree_new_from_newick (newick, &gene, NULL));
  OK (crpx_tree_new_from_newick (species_newick, &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  size_t n = crpx_tree_node_count (gene);
  assert (n < 32);
  crpx_node_id map[32];
  OK (crpx_gene_species_map_labels (gene, species, '|', 0, map, 32));
  bool present[32] = {0};
  assert (crpx_tree_node_count (species) < 32);
  for (size_t i = 0; i < n; ++i) if (map[i] != CRPX_NODE_NONE) present[map[i]] = true;
  char *text = induced (species, crpx_tree_root (species), present);
  assert (text);
  char *terminated = malloc (strlen (text) + 2);
  assert (terminated);
  sprintf (terminated, "%s;", text);
  OK (crpx_tree_new_from_newick (terminated, &reduced, NULL));
  OK (crpx_tree_set_rooted (reduced, true));
  free (text);
  free (terminated);
  crpx_dli_species *index;
  OK (crpx_dli_species_new (species, &index));
  crpx_node_id root = crpx_tree_root (gene), left = crpx_tree_first_child (gene, root);
  graph g = {0};
  for (size_t i = 0; i < n; ++i) if (i != root) {
    crpx_node_id p = crpx_tree_parent (gene, (crpx_node_id)i);
    if (p != root) link_nodes (&g, (crpx_node_id)i, p);
  }
  link_nodes (&g, left, crpx_tree_next_sibling (gene, left));
  for (unsigned scope = 0; scope < 3; ++scope) {
    const crpx_dli_root_scores *r;
    crpx_dli_workspace *workspace;
    const crpx_dli_root_scores *view;
    OK (crpx_dli_workspace_new (&workspace));
    OK (crpx_dli_reconcile_all_roots (gene, index, map, (crpx_dli_loss_scope)scope, workspace, &view));
    r = view;
    size_t count = r->count;
    const crpx_dli_root_score *scores = r->scores;
    assert (count == 2 * crpx_tree_leaf_count (gene) - 3);
    for (size_t i = 0; i < count; ++i) {
      crpx_tree *oriented;
      crpx_node_id newroot;
      OK (crpx_tree_new (&oriented));
      OK (crpx_tree_set_rooted (oriented, true));
      OK (crpx_tree_add_node (oriented, CRPX_NODE_NONE, &newroot));
      crpx_node_id old_to_new[32];
      old_to_new[root] = newroot;
      copy_component (&g, gene, oriented, scores[i].first, scores[i].second, newroot, old_to_new);
      copy_component (&g, gene, oriented, scores[i].second, scores[i].first, newroot, old_to_new);
      crpx_node_id mapped[32];
      crpx_dli_details *expected, *coal;
      const crpx_tree *loss_species = scope == CRPX_DLI_REPRESENTED_SPECIES ? reduced : species;
      OK (crpx_gene_species_map_labels (oriented, loss_species, '|', 0, mapped, 32));
      OK (crpx_dli_reconcile_detailed (oriented, loss_species, mapped, &expected));
      assert (scores[i].duplications == crpx_dli_details_duplications (expected));
      uint64_t stem = 0;
      crpx_node_id origin = crpx_dli_details_mapping (expected)[newroot];
      for (crpx_node_id x = origin; x != crpx_tree_root (loss_species); x = crpx_tree_parent (loss_species, x)) ++stem;
      assert (scores[i].losses == crpx_dli_details_losses (expected) + (scope == CRPX_DLI_FROM_SPECIES_ROOT ? stem : 0));
      OK (crpx_gene_species_map_labels (oriented, reduced, '|', 0, mapped, 32));
      OK (crpx_dli_reconcile_detailed (oriented, reduced, mapped, &coal));
      assert (scores[i].extra_lineages == crpx_dli_details_extra_lineages (coal));
      crpx_node_id selected_mapping[32];
      crpx_dli_details *full_mapping;
      OK (crpx_gene_species_map_labels (oriented, species, '|', 0, mapped, 32));
      OK (crpx_dli_reconcile_detailed (oriented, species, mapped, &full_mapping));
      OK (crpx_dli_get_root_mapping (workspace, scores[i].first, scores[i].second, selected_mapping, 32));
      for (size_t node = 0; node < n; node++)
        assert (selected_mapping[node] == crpx_dli_details_mapping (full_mapping)[old_to_new[node]]);
      crpx_dli_event_counts counts;
      crpx_dli_details *details;
      OK (crpx_dli_get_root_event_counts (workspace, scores[i].second, scores[i].first, &counts));
      OK (crpx_dli_get_root_details (workspace, scores[i].second, scores[i].first, &details));
      check_branch_crossings (oriented, species, full_mapping, details);
      for (size_t node = 0; node < n; ++node) {
        assert (crpx_dli_details_duplication_nodes (details)[node] ==
                crpx_dli_details_duplication_nodes (full_mapping)[old_to_new[node]]);
        assert (crpx_dli_details_node_losses (details)[node] == crpx_dli_details_node_losses (full_mapping)[old_to_new[node]]);
      }
      assert (counts.duplications == scores[i].duplications && counts.represented_losses == crpx_dli_details_losses (coal));
      assert (counts.full_losses == crpx_dli_details_losses (full_mapping));
      assert (counts.full_extra_lineages == crpx_dli_details_extra_lineages (details));
      assert (counts.represented_extra_lineages == scores[i].extra_lineages);
      if (scope != CRPX_DLI_REPRESENTED_SPECIES) assert (counts.species_root_losses == counts.full_losses + stem);
      crpx_dli_details_free (details);
      crpx_dli_details_free (full_mapping);
      crpx_dli_details_free (expected);
      crpx_dli_details_free (coal);
      crpx_tree_free (oriented);
    }
    crpx_ancestry_index *shared_index;
    crpx_dli_species *shared_species;
    crpx_dli_workspace *shared_worker;
    OK (crpx_ancestry_index_new (species, &shared_index));
    OK (crpx_dli_species_new_from_index (shared_index, &shared_species));
    OK (crpx_dli_workspace_new (&shared_worker));
    const crpx_dli_root_scores *shared_scores;
    OK (crpx_dli_reconcile_all_roots (gene, shared_species, map, (crpx_dli_loss_scope)scope, shared_worker,
                                      &shared_scores));
    assert (shared_scores->count == count);
    for (size_t k = 0; k < count; k++) assert (!memcmp (&shared_scores->scores[k], &scores[k], sizeof (scores[k])));
    crpx_dli_workspace_free (shared_worker);
    crpx_dli_species_free (shared_species);
    crpx_ancestry_index_free (shared_index);
    crpx_dli_species *fast_species;
    crpx_dli_workspace *fast;
    crpx_dli_result summary;
    OK (crpx_dli_species_new (species, &fast_species));
    OK (crpx_dli_workspace_new (&fast));
    OK (crpx_tree_set_rooted (gene, false));
    OK (crpx_dli_reconcile (gene, fast_species, map, (crpx_dli_loss_scope)scope, fast, &summary));
    assert (summary.rootings == count);
    crpx_dli_root_score minima[3] = {summary.duplication, summary.loss, summary.ils};
    for (size_t objective = 0; objective < 3; objective++) {
      crpx_dli_root_score best = minima[objective];
      for (size_t k = 0; k < count; k++) {
        assert (objective == 0   ? best.duplications <= scores[k].duplications
                : objective == 1 ? best.losses <= scores[k].losses
                                 : best.extra_lineages <= scores[k].extra_lineages);
        if (best.first == scores[k].first && best.second == scores[k].second) {
          assert (best.duplications == scores[k].duplications && best.losses == scores[k].losses &&
                  best.extra_lineages == scores[k].extra_lineages);
          crpx_node_id actual[32], expected_map[32];
          OK (crpx_dli_get_mapping (fast, (crpx_dli_objective)objective, actual, 32));
          OK (crpx_dli_get_root_mapping (workspace, best.first, best.second, expected_map, 32));
          assert (!memcmp (actual, expected_map, n * sizeof (*actual)));
        }
      }
    }
    /* Full-species optima and the excess filter must agree with independent scans over each candidate. */
    const crpx_dli_root_scores *all;
    OK (crpx_dli_reconcile_with_scopes (gene, fast_species, map, (crpx_dli_loss_scope)scope,
                                        CRPX_DLI_FULL_SPECIES_LINEAGES, fast, &summary, &all));
    assert (all->count == count);
    uint64_t minimum = UINT64_MAX;
    for (size_t k = 0; k < count; ++k) {
      crpx_dli_event_counts counts;
      OK (crpx_dli_get_root_event_counts (workspace, scores[k].first, scores[k].second, &counts));
      assert (all->scores[k].losses == scores[k].losses && all->scores[k].extra_lineages == counts.full_extra_lineages);
      if (counts.full_extra_lineages < minimum) minimum = counts.full_extra_lineages;
    }
    assert (summary.ils.extra_lineages == minimum);
    for (uint64_t gap = 0; gap <= 2; ++gap) {
      size_t needed, copied = 0;
      crpx_dli_root_score selected[32];
      OK (crpx_dli_copy_near_optimal_roots (all, CRPX_DLI_ILS, gap, NULL, 0, &needed));
      selected[0].first = CRPX_NODE_NONE;
      assert (crpx_dli_copy_near_optimal_roots (all, CRPX_DLI_ILS, gap, selected, needed-1, &copied)
              == CRPX_ERROR_OUT_OF_RANGE && copied == needed && selected[0].first == CRPX_NODE_NONE);
      OK (crpx_dli_copy_near_optimal_roots (all, CRPX_DLI_ILS, gap, selected, needed, &copied));
      size_t j = 0;
      for (size_t k = 0; k < count; ++k) if (all->scores[k].extra_lineages <= minimum + gap) {
        assert (!memcmp (&selected[j], &all->scores[k], sizeof (selected[j])));
        ++j;
      }
      assert (j == copied && copied == needed);
    }
    OK (crpx_tree_set_rooted (gene, true));
    crpx_dli_details *fixed;
    OK (crpx_dli_reconcile_detailed (gene, species, map, &fixed));
    OK (crpx_dli_reconcile (gene, fast_species, map, CRPX_DLI_ALL_SPECIES, fast, &summary));
    assert (summary.rootings == 1 && summary.duplication.duplications == crpx_dli_details_duplications (fixed));
    assert (summary.loss.losses == crpx_dli_details_losses (fixed));
    /* Explicit edge crossings are independent of the loss/duplication identity, including unequal copy and species counts. */
    crpx_dli_details_free (fixed);
    crpx_node_id reduced_map[32];
    OK (crpx_gene_species_map_labels (gene, reduced, '|', 0, reduced_map, 32));
    OK (crpx_dli_reconcile_detailed (gene, reduced, reduced_map, &fixed));
    assert (summary.ils.extra_lineages == crpx_dli_details_extra_lineages (fixed));
    crpx_dli_details_free (fixed);
    crpx_dli_workspace_free (fast);
    crpx_dli_species_free (fast_species);
    size_t d, l, c;
    root_minima (r, &d, &l, &c);
    for (size_t i = 0; i < count; ++i)
      assert (scores[d].duplications <= scores[i].duplications && scores[l].losses <= scores[i].losses &&
              scores[c].extra_lineages <= scores[i].extra_lineages);
    crpx_dli_workspace_free (workspace);
  }
  crpx_node_id bad[32];
  memcpy (bad, map, n * sizeof (*bad));
  bad[leaf (gene, "A|1")] = CRPX_NODE_NONE;
  const crpx_dli_root_scores *r = (void *)1;
  crpx_dli_workspace *invalid_worker;
  OK (crpx_dli_workspace_new (&invalid_worker));
  assert (crpx_dli_reconcile_all_roots (gene, index, bad, CRPX_DLI_ALL_SPECIES, invalid_worker, &r) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !r);
  crpx_dli_workspace_free (invalid_worker);
  crpx_dli_species_free (index);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  crpx_tree_free (reduced);
}
static void
test_map (void)
{
  crpx_tree *g, *s;
  OK (crpx_tree_new_from_newick ("(copy|A,copy|B);", &g, NULL));
  OK (crpx_tree_new_from_newick ("(A,B);", &s, NULL));
  OK (crpx_tree_set_rooted (s, true));
  crpx_node_id map[3];
  OK (crpx_gene_species_map_labels (g, s, '|', 1, map, 3));
  assert (map[1] == leaf (s, "A"));
  crpx_node_id before[3];
  memcpy (before, map, sizeof (map));
  assert (crpx_gene_species_map_labels (g, s, '|', 2, map, 3) == CRPX_ERROR_NOT_FOUND);
  assert (!memcmp (before, map, sizeof (map)));
  crpx_tree_free (g);
  crpx_tree_free (s);
}
static void
test_single_and_polytomy (void)
{
  crpx_tree *g, *s;
  crpx_dli_species *prepared;
  crpx_dli_workspace *w;
  const crpx_dli_root_scores *r;
  OK (crpx_tree_new_from_newick ("A;", &g, NULL));
  OK (crpx_tree_new_from_newick ("((A,B),C);", &s, NULL));
  OK (crpx_dli_species_new (s, &prepared));
  OK (crpx_dli_workspace_new (&w));
  crpx_node_id map[4];
  OK (crpx_gene_species_map_labels (g, s, 0, 0, map, 4));
  OK (crpx_dli_reconcile_all_roots (g, prepared, map, CRPX_DLI_ALL_SPECIES, w, &r));
  crpx_node_id tip = crpx_tree_root (g);
  crpx_tree_free (g);
  crpx_tree_free (s);
  crpx_dli_species_free (prepared);
  assert (r->count == 1 && r->scores[0].first == tip && r->scores[0].second == CRPX_NODE_NONE);
  assert (!r->scores[0].duplications && !r->scores[0].losses && !r->scores[0].extra_lineages);
  crpx_dli_workspace_free (w);
  OK (crpx_tree_new_from_newick ("(A,B,C,D);", &g, NULL));
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &s, NULL));
  OK (crpx_dli_species_new (s, &prepared));
  OK (crpx_dli_workspace_new (&w));
  crpx_node_id many[5];
  OK (crpx_gene_species_map_labels (g, s, 0, 0, many, 5));
  assert (crpx_dli_reconcile_all_roots (g, prepared, many, CRPX_DLI_ALL_SPECIES, w, &r) == CRPX_ERROR_UNSUPPORTED &&
          !r);
  crpx_tree_free (g);
  crpx_tree_free (s);
  crpx_dli_species_free (prepared);
  crpx_dli_workspace_free (w);
}
static void
test_workspace (void)
{
  crpx_dli_workspace *workspace;
  OK (crpx_dli_workspace_new (&workspace));
  crpx_dli_workspace *second_worker;
  OK (crpx_dli_workspace_new (&second_worker));
  const char *genes[] = {"((A|1,B|1),(A|2,C|1));", "(A|1,C|1);", "A|1;", "(((A|1,A|2),(B|1,C|1)),(B|2,C|2));"};
  crpx_tree *species;
  crpx_dli_species *index;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  OK (crpx_dli_species_new (species, &index));
  for (size_t example = 0; example < sizeof (genes) / sizeof (*genes); example++) {
    crpx_tree *gene;
    OK (crpx_tree_new_from_newick (genes[example], &gene, NULL));
    size_t nodes = crpx_tree_node_count (gene);
    crpx_node_id tip_map[32], mapping[32];
    OK (crpx_gene_species_map_labels (gene, species, '|', 0, tip_map, 32));
    const crpx_dli_root_scores *view;
    OK (crpx_dli_reconcile_all_roots (gene, index, tip_map, CRPX_DLI_ALL_SPECIES, workspace, &view));
    size_t storage = crpx_dli_workspace_storage_size (workspace);
    const crpx_dli_root_scores *owned;
    OK (crpx_dli_reconcile_all_roots (gene, index, tip_map, CRPX_DLI_ALL_SPECIES, second_worker, &owned));
    assert (view->count == owned->count);
    for (size_t candidate = 0; candidate < view->count; candidate++) {
      assert (view->scores[candidate].first == owned->scores[candidate].first);
      assert (view->scores[candidate].second == owned->scores[candidate].second);
      assert (view->scores[candidate].duplications == owned->scores[candidate].duplications);
      assert (view->scores[candidate].losses == owned->scores[candidate].losses);
      assert (view->scores[candidate].extra_lineages == owned->scores[candidate].extra_lineages);
    }
    crpx_node_id root = crpx_tree_root (gene), first = crpx_tree_first_child (gene, root);
    crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (gene, first);
    if (first == CRPX_NODE_NONE) first = root;
    OK (crpx_dli_get_root_mapping (workspace, first, second, mapping, 32));
    crpx_dli_details *rooted;
    OK (crpx_tree_set_rooted (gene, true));
    OK (crpx_dli_reconcile_detailed (gene, species, tip_map, &rooted));
    assert (!memcmp (mapping, crpx_dli_details_mapping (rooted), nodes * sizeof (*mapping)));
    crpx_dli_details_free (rooted);
    OK (crpx_dli_reconcile_all_roots (gene, index, tip_map, CRPX_DLI_REPRESENTED_SPECIES, workspace, &view));
    assert (storage == crpx_dli_workspace_storage_size (workspace));
    crpx_node_id bad[32];
    memcpy (bad, tip_map, nodes * sizeof (*bad));
    for (size_t node = 0; node < nodes; node++)
      if (crpx_tree_first_child (gene, (crpx_node_id)node) == CRPX_NODE_NONE) { bad[node] = CRPX_NODE_NONE; break; }
    assert (crpx_dli_reconcile_all_roots (gene, index, bad, CRPX_DLI_ALL_SPECIES, workspace, &view) ==
                CRPX_ERROR_INVALID_ARGUMENT &&
            !view);
    assert (crpx_dli_get_root_mapping (workspace, first, second, mapping, 32) == CRPX_ERROR_INVALID_ARGUMENT);
    OK (crpx_dli_reconcile_all_roots (gene, index, tip_map, CRPX_DLI_ALL_SPECIES, workspace, &view));
    assert (storage == crpx_dli_workspace_storage_size (workspace));
    crpx_tree_free (gene);
  }
  crpx_dli_workspace_free (second_worker);
  crpx_dli_workspace_clear (workspace);
  crpx_dli_workspace_free (workspace);
  crpx_dli_species_free (index);
  crpx_tree_free (species);
}
/* Y is lost below the common ancestor of A and B. X is lost only if the gene predates that ancestor. */
static void
test_family_origin (void)
{
  crpx_tree *species, *gene;
  crpx_dli_species *prepared;
  crpx_dli_workspace *work;
  crpx_node_id map[8];
  OK (crpx_tree_new_from_newick ("(X,((A,Y),B));", &species, NULL));
  OK (crpx_dli_species_new (species, &prepared));
  OK (crpx_dli_workspace_new (&work));
  const char *examples[] = {"(A,B);", "[&U] (A,B);", "[&U] A;", "A;"};
  for (unsigned i = 0; i < 4; ++i) {
    OK (crpx_tree_new_from_newick (examples[i], &gene, NULL));
    OK (crpx_gene_species_map_labels (gene, species, 0, 0, map, 8));
    crpx_dli_result best;
    const crpx_dli_root_scores *view;
    OK (crpx_dli_reconcile_with_scopes (gene, prepared, map, CRPX_DLI_FROM_SPECIES_ROOT,
                                        CRPX_DLI_FULL_SPECIES_LINEAGES, work, &best, &view));
    assert (view->count == 1 && best.rootings == 1);
    crpx_dli_root_score root = best.loss;
    crpx_dli_event_counts counts;
    OK (crpx_dli_get_root_event_counts (work, root.first, root.second, &counts));
    assert (!counts.duplications && !counts.represented_losses && !counts.represented_extra_lineages && !counts.full_extra_lineages);
    assert (counts.full_losses == (i < 2) && counts.species_root_losses == (i < 2 ? 2 : 3));
    assert (root.losses == counts.species_root_losses && !root.extra_lineages);
    crpx_dli_details *details;
    OK (crpx_dli_get_root_details (work, root.first, root.second, &details));
    assert (crpx_dli_details_losses (details) == counts.full_losses);
    crpx_dli_details_free (details);
    assert (crpx_dli_get_root_details (work, CRPX_NODE_NONE, CRPX_NODE_NONE, &details) == CRPX_ERROR_NOT_FOUND && !details);
    best.rootings = 99;
    assert (crpx_dli_reconcile_with_scopes (gene, prepared, map, CRPX_DLI_ALL_SPECIES, (crpx_dli_lineage_scope)99,
                                            work, &best, &view) == CRPX_ERROR_INVALID_ARGUMENT);
    assert (!view && best.rootings == 99);
    assert (crpx_dli_get_root_event_counts (work, root.first, root.second, &counts) == CRPX_ERROR_INVALID_ARGUMENT);
    crpx_tree_free (gene);
  }
  crpx_dli_workspace_free (work);
  crpx_dli_species_free (prepared);
  crpx_tree_free (species);
}

/* Fixed-root event interpretation needs both roots; two-pass gene rooting does not. */
static void
test_root_contract (void)
{
  crpx_tree *g, *s;
  crpx_dli_species *p = NULL;
  crpx_dli_workspace *w;
  const crpx_dli_root_scores *all;
  crpx_dli_details *details = NULL;
  OK (crpx_tree_new_from_newick ("[&U] (A,B);", &g, NULL));
  OK (crpx_tree_new_from_newick ("[&U] (A,B);", &s, NULL));
  assert (crpx_dli_species_new (s, &p) == CRPX_ERROR_UNSUPPORTED && !p);
  OK (crpx_tree_set_rooted (s, true));
  OK (crpx_dli_species_new (s, &p));
  OK (crpx_dli_workspace_new (&w));
  crpx_node_id mapping[3] = {CRPX_NODE_NONE, 1, 2};
  OK (crpx_dli_reconcile_all_roots (g, p, mapping, CRPX_DLI_ALL_SPECIES, w, &all));
  assert (!crpx_tree_is_rooted (g) && all->count == 1);
  assert (crpx_dli_reconcile_detailed (g, s, mapping, &details) == CRPX_ERROR_UNSUPPORTED && !details);
  OK (crpx_tree_set_rooted (g, true));
  OK (crpx_dli_reconcile_detailed (g, s, mapping, &details));
  crpx_dli_details_free (details);
  crpx_dli_species_free (p);
  crpx_dli_workspace_free (w);
  crpx_tree_free (g);
  crpx_tree_free (s);
}

static void
test_fast_shapes (void)
{
  crpx_tree *s, *g;
  crpx_dli_species *prepared;
  crpx_dli_workspace *w;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &s, NULL));
  OK (crpx_dli_species_new (s, &prepared));
  OK (crpx_dli_workspace_new (&w));
  OK (crpx_tree_new_from_newick ("[&U] (A|1,(B|1,A|2),C|1);", &g, NULL));
  crpx_node_id map[32], actual[32];
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  crpx_dli_result r;
  OK (crpx_dli_reconcile (g, prepared, map, CRPX_DLI_ALL_SPECIES, w, &r));
  assert (r.rootings == 5 && crpx_dli_mapping_size (w) == crpx_tree_node_count (g) + 1);
  crpx_dli_root_score best[3] = {r.duplication, r.loss, r.ils};
  for (size_t k = 0; k < 3; k++) {
    OK (crpx_dli_get_mapping (w, (crpx_dli_objective)k, actual, 32));
    crpx_tree *copy;
    OK (crpx_tree_clone (g, &copy));
    crpx_node_id child = crpx_tree_parent (g, best[k].first) == best[k].second ? best[k].first : best[k].second, root;
    OK (crpx_tree_reroot_edge (copy, child, .5, CRPX_TREE_KEEP_OLD_ROOT, &root));
    crpx_node_id copied_map[32];
    OK (crpx_gene_species_map_labels (copy, s, '|', 0, copied_map, 32));
    crpx_dli_details *reference;
    OK (crpx_dli_reconcile_detailed (copy, s, copied_map, &reference));
    assert (!memcmp (actual, crpx_dli_details_mapping (reference), crpx_tree_node_count (copy) * sizeof (*actual)));
    crpx_dli_details *details;
    OK (crpx_dli_get_root_details (w, best[k].first, best[k].second, &details));
    check_branch_crossings (copy, s, reference, details);
    crpx_dli_details_free (details);
    crpx_dli_details_free (reference);
    crpx_tree_free (copy);
  }
  OK (crpx_tree_set_rooted (g, true));
  r.rootings = 123;
  assert (crpx_dli_reconcile (g, prepared, map, CRPX_DLI_ALL_SPECIES, w, &r) == CRPX_ERROR_UNSUPPORTED &&
          r.rootings == 123);
  assert (!crpx_dli_mapping_size (w));
  crpx_tree_free (g);
  OK (crpx_tree_new_from_newick ("[&U] A|1;", &g, NULL));
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  OK (crpx_dli_reconcile (g, prepared, map, CRPX_DLI_ALL_SPECIES, w, &r));
  assert (r.rootings == 1 && !r.ils.extra_lineages && !r.loss.losses);
  OK (crpx_dli_get_mapping (w, CRPX_DLI_ILS, actual, 32));
  assert (actual[0] == map[0]);
  map[0] = CRPX_NODE_NONE;
  assert (crpx_dli_reconcile (g, prepared, map, CRPX_DLI_ALL_SPECIES, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!crpx_dli_mapping_size (w));
  crpx_tree_free (g);
  crpx_tree_free (s);
  crpx_dli_species_free (prepared);
  crpx_dli_workspace_free (w);
}

/* ILS ties can legitimately select a root with more duplications; never substitute the DL winner for the independently ranked ILS result. */
static void
test_independent_optima (void)
{
  crpx_tree *s, *g;
  OK (crpx_tree_new_from_newick ("(((A,B),(C,D)),(E,F));", &s, NULL));
  OK (crpx_tree_new_from_newick ("[&U] (A|1,(((B|2,((C|3,(D|4,E|5)),F|6)),D|7),F|8));", &g, NULL));
  crpx_node_id map[32];
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  crpx_dli_species *p;
  crpx_dli_workspace *w;
  crpx_dli_result r;
  OK (crpx_dli_species_new (s, &p));
  OK (crpx_dli_workspace_new (&w));
  OK (crpx_dli_reconcile (g, p, map, CRPX_DLI_REPRESENTED_SPECIES, w, &r));
  assert (r.duplication.duplications == 5 && r.duplication.losses == 17 && r.duplication.extra_lineages == 11);
  assert (r.ils.duplications == 6 && r.ils.losses == 19 && r.ils.extra_lineages == 11);
  assert (r.duplication.first != r.ils.first || r.duplication.second != r.ils.second);
  crpx_dli_species_free (p);
  crpx_dli_workspace_free (w);
  crpx_tree_free (g);
  crpx_tree_free (s);
}

/* Mix root conventions and repeated families. One failed map must leave later scores usable. */
static void
test_family_batch (void)
{
  crpx_tree *s, *a, *b;
  OK (crpx_tree_new_from_newick ("((A,B),(C,D));", &s, NULL));
  OK (crpx_tree_new_from_newick ("((A|1,B|1),C|1);", &a, NULL));
  OK (crpx_tree_new_from_newick ("[&U] (A|1,(B|1,A|2),C|1);", &b, NULL));
  crpx_dli_species *species;
  OK (crpx_dli_species_new (s, &species));
  crpx_node_id ma[8], mb[8];
  OK (crpx_gene_species_map_labels (a, s, '|', 0, ma, 8));
  OK (crpx_gene_species_map_labels (b, s, '|', 0, mb, 8));
  const crpx_tree *genes[] = {a, b, b, a};
  const crpx_node_id *maps[] = {ma, NULL, mb, ma};
  crpx_dli_workspace *w[2];
  OK (crpx_dli_workspace_new (&w[0]));
  OK (crpx_dli_workspace_new (&w[1]));
  crpx_execution_options plan = {.threads = 2, .block_size = 1};
  crpx_status statuses[4] = {CRPX_ERROR_UNSUPPORTED};
  crpx_dli_result results[4], expected;
  results[1].rootings = 123;
  crpx_dli_loss_scope scope = CRPX_DLI_REPRESENTED_SPECIES;
  OK (crpx_dli_reconcile_batch (NULL, NULL, NULL, 0, scope, NULL, 0, NULL, NULL, NULL));
  assert (crpx_dli_reconcile_batch (species, genes, maps, 4, scope, w, 0, results, &plan, statuses)
          == CRPX_ERROR_INVALID_ARGUMENT);
  if (crpx_batch_workers (4, &plan) > 1) {
    crpx_dli_workspace *aliased[] = {w[0], w[0]};
    assert (crpx_dli_reconcile_batch (species, genes, maps, 4, scope, aliased, 2, results, &plan, statuses)
            == CRPX_ERROR_INVALID_ARGUMENT);
  }
  assert (statuses[0] == CRPX_ERROR_UNSUPPORTED);
  assert (crpx_dli_reconcile_batch (species, genes, maps, 4, scope, w, 2, results, &plan, statuses)
          == CRPX_ERROR_INVALID_ARGUMENT);
  assert (statuses[1] == CRPX_ERROR_INVALID_ARGUMENT && results[1].rootings == 123);
  assert (!crpx_dli_mapping_size (w[0]) && !crpx_dli_mapping_size (w[1]));
  for (size_t i = 0; i < 4; ++i) if (maps[i]) {
    OK (statuses[i]);
    OK (crpx_dli_reconcile (genes[i], species, maps[i], scope, w[0], &expected));
    assert (results[i].rootings == expected.rootings && results[i].loss.losses == expected.loss.losses);
    assert (results[i].duplication.duplications == expected.duplication.duplications);
    assert (results[i].ils.extra_lineages == expected.ils.extra_lineages);
    assert (results[i].ils.first == expected.ils.first && results[i].ils.second == expected.ils.second);
  }
  maps[1] = mb;
  OK (crpx_dli_reconcile_batch (species, genes, maps, 4, CRPX_DLI_ALL_SPECIES, w, 1, results, NULL, NULL));
  assert (results[0].rootings == 1 && results[1].rootings == 5 && !crpx_dli_mapping_size (w[0]));
  OK (crpx_dli_reconcile_batch_with_scopes (species, genes, maps, 4, CRPX_DLI_FROM_SPECIES_ROOT,
                                             CRPX_DLI_FULL_SPECIES_LINEAGES, w, 2, results, &plan, statuses));
  for (size_t i = 0; i < 4; ++i) {
    OK (statuses[i]);
    OK (crpx_dli_reconcile_with_scopes (genes[i], species, maps[i], CRPX_DLI_FROM_SPECIES_ROOT,
                                        CRPX_DLI_FULL_SPECIES_LINEAGES, w[0], &expected, NULL));
    assert (!memcmp (&expected, &results[i], sizeof expected));
  }
  crpx_dli_workspace_free (w[0]);
  crpx_dli_workspace_free (w[1]);
  crpx_dli_species_free (species);
  crpx_tree_free (a);
  crpx_tree_free (b);
  crpx_tree_free (s);
}

int
main (void)
{
  test_family_origin ();
  test_family_batch ();
  test_independent_optima ();
  test_fast_shapes ();
  test_root_contract ();
  test_index ();
  test_map ();
  test_single_and_polytomy ();
  test_workspace ();
  case_roots ("((A|1,A|2),(((C|2,C|1),D|1),B|1));", "((((A,B),X),Y),(C,D));");
  const char *trees[] = {"((A|1,B|1),(C|1,D|1));",
                         "((A|1,C|1),(B|1,D|1));",
                         "(((A|1,A|2),C|1),(B|1,D|1));",
                         "((A|1,C|1),(A|2,C|2));",
                         "(A|1,C|1);",
                         "(((A|1,A|2),A|3),A|4);"};
  for (size_t i = 0; i < sizeof (trees) / sizeof (*trees); ++i) {
    case_roots (trees[i], "((A,B),(C,D));");
    case_roots (trees[i], "((((A,B),E),C),D);"); /* absent side branches at unequal depths */
  }
  puts ("indexed LCA and all-root reconciliation vs independent rooted reconstructions: passed");
  return 0;
}
