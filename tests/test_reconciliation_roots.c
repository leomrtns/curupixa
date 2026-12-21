/* SPDX-License-Identifier: MIT */
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "reconciliation_roots.h"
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
    const char *s = crpx_tree_label (t, (crpx_node_id)i);
    if (s && !strcmp (s, name) && crpx_tree_first_child (t, (crpx_node_id)i) == CRPX_NODE_NONE) return (crpx_node_id)i;
  }
  return CRPX_NODE_NONE;
}
static void
test_index (void)
{
  crpx_tree *t;
  OK (crpx_tree_from_newick ("(((A,B),C),(D,E));", &t, NULL));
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
    OK (crpx_tree_set_label (target, added, crpx_tree_label (source, node)));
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
    const char *s = crpx_tree_label (species, node);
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
static void
case_roots (const char *newick, const char *species_newick)
{
  crpx_tree *gene, *species, *reduced;
  OK (crpx_tree_from_newick (newick, &gene, NULL));
  OK (crpx_tree_from_newick (species_newick, &species, NULL));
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
  OK (crpx_tree_from_newick (terminated, &reduced, NULL));
  OK (crpx_tree_set_rooted (reduced, true));
  free (text);
  free (terminated);
  crpx_ancestry_index *index;
  OK (crpx_ancestry_index_new (species, &index));
  crpx_node_id root = crpx_tree_root (gene), left = crpx_tree_first_child (gene, root);
  graph g = {0};
  for (size_t i = 0; i < n; ++i) if (i != root) {
    crpx_node_id p = crpx_tree_parent (gene, (crpx_node_id)i);
    if (p != root) link_nodes (&g, (crpx_node_id)i, p);
  }
  link_nodes (&g, left, crpx_tree_next_sibling (gene, left));
  for (unsigned scope = 0; scope < 2; ++scope) {
    crpx_root_reconciliations *r;
    OK (crpx_reconcile_all_roots (gene, index, map, (crpx_reconciliation_scope)scope, &r));
    crpx_reconciliation_workspace *workspace;
    const crpx_root_reconciliations *view;
    OK (crpx_reconciliation_workspace_new (&workspace));
    OK (crpx_reconcile_all_roots_into (gene, index, map, (crpx_reconciliation_scope)scope, workspace, &view));
    size_t count;
    const crpx_root_reconciliation_score *scores = crpx_root_reconciliations_scores (r, &count);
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
      crpx_reconciliation *expected, *coal;
      const crpx_tree *loss_species = scope ? reduced : species;
      OK (crpx_gene_species_map_labels (oriented, loss_species, '|', 0, mapped, 32));
      OK (crpx_reconcile_lca (oriented, loss_species, mapped, &expected));
      assert (scores[i].duplications == crpx_reconciliation_duplications (expected));
      assert (scores[i].losses == crpx_reconciliation_losses (expected));
      OK (crpx_gene_species_map_labels (oriented, reduced, '|', 0, mapped, 32));
      OK (crpx_reconcile_lca (oriented, reduced, mapped, &coal));
      assert (scores[i].extra_lineages == crpx_reconciliation_extra_lineages (coal));
      crpx_node_id selected_mapping[32];
      crpx_reconciliation *full_mapping;
      OK (crpx_gene_species_map_labels (oriented, species, '|', 0, mapped, 32));
      OK (crpx_reconcile_lca (oriented, species, mapped, &full_mapping));
      OK (crpx_reconciliation_root_mapping (workspace, scores[i].first, scores[i].second, selected_mapping, 32));
      for (size_t node = 0; node < n; node++)
        assert (selected_mapping[node] == crpx_reconciliation_mapping (full_mapping)[old_to_new[node]]);
      crpx_reconciliation_free (full_mapping);
      crpx_reconciliation_free (expected);
      crpx_reconciliation_free (coal);
      crpx_tree_free (oriented);
    }
    crpx_dli_species *fast_species;
    crpx_dli_workspace *fast;
    crpx_dli_result summary;
    OK (crpx_dli_species_new (species, &fast_species));
    OK (crpx_dli_workspace_new (&fast));
    OK (crpx_tree_set_rooted (gene, false));
    OK (crpx_dli_evaluate (gene, fast_species, map, (crpx_reconciliation_scope)scope, fast, &summary));
    assert (summary.rootings == count);
    crpx_root_reconciliation_score minima[3] = {summary.duplication, summary.loss, summary.ils};
    for (size_t objective = 0; objective < 3; objective++) {
      crpx_root_reconciliation_score best = minima[objective];
      for (size_t k = 0; k < count; k++) {
        assert (objective == 0   ? best.duplications <= scores[k].duplications
                : objective == 1 ? best.losses <= scores[k].losses
                                 : best.extra_lineages <= scores[k].extra_lineages);
        if (best.first == scores[k].first && best.second == scores[k].second) {
          assert (best.duplications == scores[k].duplications && best.losses == scores[k].losses &&
                  best.extra_lineages == scores[k].extra_lineages);
          crpx_node_id actual[32], expected_map[32];
          OK (crpx_dli_mapping (fast, (crpx_dli_objective)objective, actual, 32));
          OK (crpx_reconciliation_root_mapping (workspace, best.first, best.second, expected_map, 32));
          assert (!memcmp (actual, expected_map, n * sizeof (*actual)));
        }
      }
    }
    OK (crpx_tree_set_rooted (gene, true));
    crpx_reconciliation *fixed;
    OK (crpx_reconcile_lca (gene, species, map, &fixed));
    OK (crpx_dli_evaluate (gene, fast_species, map, CRPX_RECONCILE_ALL_SPECIES, fast, &summary));
    assert (summary.rootings == 1 && summary.duplication.duplications == crpx_reconciliation_duplications (fixed));
    assert (summary.loss.losses == crpx_reconciliation_losses (fixed));
    /* Explicit edge crossings are independent of the loss/duplication identity, including unequal copy and species counts. */
    crpx_reconciliation_free (fixed);
    crpx_node_id reduced_map[32];
    OK (crpx_gene_species_map_labels (gene, reduced, '|', 0, reduced_map, 32));
    OK (crpx_reconcile_lca (gene, reduced, reduced_map, &fixed));
    assert (summary.ils.extra_lineages == crpx_reconciliation_extra_lineages (fixed));
    crpx_reconciliation_free (fixed);
    crpx_dli_workspace_free (fast);
    crpx_dli_species_free (fast_species);
    size_t d, l, c;
    OK (crpx_root_reconciliations_minima (r, &d, &l, &c));
    for (size_t i = 0; i < count; ++i)
      assert (scores[d].duplications <= scores[i].duplications && scores[l].losses <= scores[i].losses &&
              scores[c].extra_lineages <= scores[i].extra_lineages);
    crpx_root_reconciliations_free (r);
    crpx_reconciliation_workspace_free (workspace);
  }
  crpx_node_id bad[32];
  memcpy (bad, map, n * sizeof (*bad));
  bad[leaf (gene, "A|1")] = CRPX_NODE_NONE;
  crpx_root_reconciliations *r = (void *)1;
  assert (crpx_reconcile_all_roots (gene, index, bad, CRPX_RECONCILE_ALL_SPECIES, &r) == CRPX_ERROR_INVALID_ARGUMENT &&
          !r);
  crpx_ancestry_index_free (index);
  crpx_tree_free (gene);
  crpx_tree_free (species);
  crpx_tree_free (reduced);
}
static void
test_map (void)
{
  crpx_tree *g, *s;
  OK (crpx_tree_from_newick ("(copy|A,copy|B);", &g, NULL));
  OK (crpx_tree_from_newick ("(A,B);", &s, NULL));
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
  crpx_ancestry_index *index;
  crpx_root_reconciliations *r;
  OK (crpx_tree_from_newick ("A;", &g, NULL));
  OK (crpx_tree_from_newick ("((A,B),C);", &s, NULL));
  OK (crpx_tree_set_rooted (s, true));
  OK (crpx_ancestry_index_new (s, &index));
  crpx_node_id map[1];
  OK (crpx_gene_species_map_labels (g, s, 0, 0, map, 1));
  OK (crpx_reconcile_all_roots (g, index, map, CRPX_RECONCILE_ALL_SPECIES, &r));
  crpx_tree_free (g);
  crpx_ancestry_index_free (index);
  crpx_tree_free (s);
  size_t n;
  const crpx_root_reconciliation_score *scores = crpx_root_reconciliations_scores (r, &n);
  assert (n == 1 && scores[0].first == CRPX_NODE_NONE && scores[0].second == CRPX_NODE_NONE);
  assert (!scores[0].duplications && !scores[0].losses && !scores[0].extra_lineages);
  crpx_root_reconciliations_free (r);
  OK (crpx_tree_from_newick ("(A,B,C);", &g, NULL));
  OK (crpx_tree_from_newick ("((A,B),C);", &s, NULL));
  OK (crpx_tree_set_rooted (s, true));
  OK (crpx_ancestry_index_new (s, &index));
  crpx_node_id many[4];
  OK (crpx_gene_species_map_labels (g, s, 0, 0, many, 4));
  assert (crpx_reconcile_all_roots (g, index, many, CRPX_RECONCILE_ALL_SPECIES, &r) == CRPX_ERROR_UNSUPPORTED && !r);
  crpx_tree_free (g);
  crpx_tree_free (s);
  crpx_ancestry_index_free (index);
}
static void
test_workspace (void)
{
  crpx_reconciliation_workspace *workspace;
  OK (crpx_reconciliation_workspace_new (&workspace));
  const char *genes[] = {"((A|1,B|1),(A|2,C|1));", "(A|1,C|1);", "A|1;", "(((A|1,A|2),(B|1,C|1)),(B|2,C|2));"};
  crpx_tree *species;
  crpx_ancestry_index *index;
  OK (crpx_tree_from_newick ("((A,B),(C,D));", &species, NULL));
  OK (crpx_tree_set_rooted (species, true));
  OK (crpx_ancestry_index_new (species, &index));
  for (size_t example = 0; example < sizeof (genes) / sizeof (*genes); example++) {
    crpx_tree *gene;
    OK (crpx_tree_from_newick (genes[example], &gene, NULL));
    size_t nodes = crpx_tree_node_count (gene);
    crpx_node_id tip_map[32], mapping[32];
    OK (crpx_gene_species_map_labels (gene, species, '|', 0, tip_map, 32));
    const crpx_root_reconciliations *view;
    OK (crpx_reconcile_all_roots_into (gene, index, tip_map, CRPX_RECONCILE_ALL_SPECIES, workspace, &view));
    size_t storage = crpx_reconciliation_workspace_storage_size (workspace);
    crpx_root_reconciliations *owned;
    OK (crpx_reconcile_all_roots (gene, index, tip_map, CRPX_RECONCILE_ALL_SPECIES, &owned));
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
    OK (crpx_reconciliation_root_mapping (workspace, first, second, mapping, 32));
    crpx_reconciliation *rooted;
    OK (crpx_tree_set_rooted (gene, true));
    OK (crpx_reconcile_lca (gene, species, tip_map, &rooted));
    assert (!memcmp (mapping, crpx_reconciliation_mapping (rooted), nodes * sizeof (*mapping)));
    crpx_reconciliation_free (rooted);
    OK (crpx_reconcile_all_roots_into (gene, index, tip_map, CRPX_RECONCILE_REPRESENTED_SPECIES, workspace, &view));
    assert (storage == crpx_reconciliation_workspace_storage_size (workspace));
    crpx_node_id bad[32];
    memcpy (bad, tip_map, nodes * sizeof (*bad));
    for (size_t node = 0; node < nodes; node++)
      if (crpx_tree_first_child (gene, (crpx_node_id)node) == CRPX_NODE_NONE) { bad[node] = CRPX_NODE_NONE; break; }
    assert (crpx_reconcile_all_roots_into (gene, index, bad, CRPX_RECONCILE_ALL_SPECIES, workspace, &view) ==
                CRPX_ERROR_INVALID_ARGUMENT &&
            !view);
    assert (crpx_reconciliation_root_mapping (workspace, first, second, mapping, 32) == CRPX_ERROR_INVALID_ARGUMENT);
    OK (crpx_reconcile_all_roots_into (gene, index, tip_map, CRPX_RECONCILE_ALL_SPECIES, workspace, &view));
    assert (storage == crpx_reconciliation_workspace_storage_size (workspace));
    crpx_root_reconciliations_free (owned);
    crpx_tree_free (gene);
  }
  crpx_reconciliation_workspace_clear (workspace);
  crpx_reconciliation_workspace_free (workspace);
  crpx_ancestry_index_free (index);
  crpx_tree_free (species);
}
/* Fixed-root event interpretation needs both roots; two-pass gene rooting does not. */
static void
test_root_contract (void)
{
  crpx_tree *gene, *species;
  crpx_ancestry_index *index;
  crpx_root_reconciliations *all = NULL;
  crpx_reconciliation *fixed = NULL;
  OK (crpx_tree_from_newick ("[&U] (A,B);", &gene, NULL));
  OK (crpx_tree_from_newick ("[&U] (A,B);", &species, NULL));
  crpx_node_id mapping[3] = {CRPX_NODE_NONE, 1, 2};
  OK (crpx_ancestry_index_new (species, &index));
  assert (crpx_reconcile_all_roots (gene, index, mapping, CRPX_RECONCILE_ALL_SPECIES, &all) == CRPX_ERROR_UNSUPPORTED);
  crpx_ancestry_index_free (index);
  OK (crpx_tree_set_rooted (species, true));
  OK (crpx_ancestry_index_new (species, &index));
  OK (crpx_reconcile_all_roots (gene, index, mapping, CRPX_RECONCILE_ALL_SPECIES, &all));
  assert (!crpx_tree_is_rooted (gene) && all->count == 1);
  assert (crpx_reconcile_lca (gene, species, mapping, &fixed) == CRPX_ERROR_UNSUPPORTED && !fixed);
  OK (crpx_tree_set_rooted (gene, true));
  OK (crpx_reconcile_lca (gene, species, mapping, &fixed));
  crpx_reconciliation_free (fixed);
  crpx_root_reconciliations_free (all);
  crpx_ancestry_index_free (index);
  crpx_tree_free (gene);
  crpx_tree_free (species);
}

static void
test_fast_shapes (void)
{
  crpx_tree *s, *g;
  crpx_dli_species *prepared;
  crpx_dli_workspace *w;
  OK (crpx_tree_from_newick ("((A,B),(C,D));", &s, NULL));
  OK (crpx_dli_species_new (s, &prepared));
  OK (crpx_dli_workspace_new (&w));
  OK (crpx_tree_from_newick ("[&U] (A|1,(B|1,A|2),C|1);", &g, NULL));
  crpx_node_id map[32], actual[32];
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  crpx_dli_result r;
  OK (crpx_dli_evaluate (g, prepared, map, CRPX_RECONCILE_ALL_SPECIES, w, &r));
  assert (r.rootings == 5 && crpx_dli_mapping_size (w) == crpx_tree_node_count (g) + 1);
  crpx_root_reconciliation_score best[3] = {r.duplication, r.loss, r.ils};
  for (size_t k = 0; k < 3; k++) {
    OK (crpx_dli_mapping (w, (crpx_dli_objective)k, actual, 32));
    crpx_tree *copy;
    OK (crpx_tree_clone (g, &copy));
    crpx_node_id child = crpx_tree_parent (g, best[k].first) == best[k].second ? best[k].first : best[k].second, root;
    OK (crpx_tree_reroot_edge (copy, child, .5, CRPX_TREE_KEEP_OLD_ROOT, &root));
    crpx_node_id copied_map[32];
    OK (crpx_gene_species_map_labels (copy, s, '|', 0, copied_map, 32));
    crpx_reconciliation *reference;
    OK (crpx_reconcile_lca (copy, s, copied_map, &reference));
    assert (!memcmp (actual, crpx_reconciliation_mapping (reference), crpx_tree_node_count (copy) * sizeof (*actual)));
    crpx_reconciliation_free (reference);
    crpx_tree_free (copy);
  }
  OK (crpx_tree_set_rooted (g, true));
  r.rootings = 123;
  assert (crpx_dli_evaluate (g, prepared, map, CRPX_RECONCILE_ALL_SPECIES, w, &r) == CRPX_ERROR_UNSUPPORTED &&
          r.rootings == 123);
  assert (!crpx_dli_mapping_size (w));
  crpx_tree_free (g);
  OK (crpx_tree_from_newick ("[&U] A|1;", &g, NULL));
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  OK (crpx_dli_evaluate (g, prepared, map, CRPX_RECONCILE_ALL_SPECIES, w, &r));
  assert (r.rootings == 1 && !r.ils.extra_lineages && !r.loss.losses);
  OK (crpx_dli_mapping (w, CRPX_DLI_ILS, actual, 32));
  assert (actual[0] == map[0]);
  map[0] = CRPX_NODE_NONE;
  assert (crpx_dli_evaluate (g, prepared, map, CRPX_RECONCILE_ALL_SPECIES, w, &r) == CRPX_ERROR_INVALID_ARGUMENT);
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
  OK (crpx_tree_from_newick ("(((A,B),(C,D)),(E,F));", &s, NULL));
  OK (crpx_tree_from_newick ("[&U] (A|1,(((B|2,((C|3,(D|4,E|5)),F|6)),D|7),F|8));", &g, NULL));
  crpx_node_id map[32];
  OK (crpx_gene_species_map_labels (g, s, '|', 0, map, 32));
  crpx_dli_species *p;
  crpx_dli_workspace *w;
  crpx_dli_result r;
  OK (crpx_dli_species_new (s, &p));
  OK (crpx_dli_workspace_new (&w));
  OK (crpx_dli_evaluate (g, p, map, CRPX_RECONCILE_REPRESENTED_SPECIES, w, &r));
  assert (r.duplication.duplications == 5 && r.duplication.losses == 17 && r.duplication.extra_lineages == 11);
  assert (r.ils.duplications == 6 && r.ils.losses == 19 && r.ils.extra_lineages == 11);
  assert (r.duplication.first != r.ils.first || r.duplication.second != r.ils.second);
  crpx_dli_species_free (p);
  crpx_dli_workspace_free (w);
  crpx_tree_free (g);
  crpx_tree_free (s);
}

int
main (void)
{
  test_independent_optima ();
  test_fast_shapes ();
  test_root_contract ();
  test_index ();
  test_map ();
  test_single_and_polytomy ();
  test_workspace ();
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
