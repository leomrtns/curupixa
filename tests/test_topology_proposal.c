/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Verify topology proposal inverses and aggregated Metropolis detailed balance.
 * Hastings (1970), doi:10.1093/biomet/57.1.97. */
#include "curupixa/topology_randomise.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { LIMIT = 32, STATES = 128, KEY_SIZE = 512 };
typedef struct {
  crpx_node_id root;
  size_t count;
  crpx_tree_links links[LIMIT];
  unsigned char adjacency[LIMIT][LIMIT];
} snapshot;
typedef struct {
  uint64_t word;
  size_t calls;
} stream;

/*! Deterministic explicit word stream, with a counter for failure atomicity. */
static uint64_t
next_word (void *state)
{
  stream *rng = (stream *)state;
  ++rng->calls;
  rng->word = rng->word * UINT64_C (6364136223846793005) + UINT64_C (1442695040888963407);
  return rng->word;
}

/*! Parse branchless fixtures as unrooted; rooted-kernel fixtures explicitly set their required interpretation. */
static crpx_tree *
parse (const char *newick)
{
  crpx_tree *tree = NULL;
  assert (crpx_tree_new_from_newick_with_rooting (newick, CRPX_TREE_ROOTING_UNROOTED, &tree, NULL) == CRPX_OK);
  return tree;
}

/*! Find the observed anchor without depending on parser node ordering. */
static crpx_node_id
labelled (const crpx_tree *tree, const char *label)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); ++i) {
    const char *value = crpx_tree_get_label (tree, (crpx_node_id)i);
    if (value && !strcmp (value, label)) return (crpx_node_id)i;
  }
  assert (0);
  return CRPX_NODE_NONE;
}

/*! Capture ordered relationships and ID-labelled undirected adjacency. */
static snapshot
capture (const crpx_tree *tree)
{
  snapshot result;
  memset (&result, 0, sizeof (result));
  result.count = crpx_tree_node_count (tree);
  result.root = crpx_tree_root (tree);
  assert (result.count <= LIMIT);
  for (size_t i = 0; i < result.count; ++i) {
    crpx_node_id node = (crpx_node_id)i, parent = crpx_tree_parent (tree, node);
    result.links[i] =
        (crpx_tree_links){parent, crpx_tree_first_child (tree, node), crpx_tree_next_sibling (tree, node)};
    if (parent != CRPX_NODE_NONE) result.adjacency[i][parent] = result.adjacency[parent][i] = 1;
  }
  return result;
}

/*! Ordered rollback is stronger than an unordered topology comparison. */
static void
assert_snapshot (const crpx_tree *tree, const snapshot *before, bool ordered)
{
  snapshot after = capture (tree);
  assert (after.count == before->count);
  if (ordered) {
    assert (after.root == before->root);
    assert (!memcmp (after.links, before->links, after.count * sizeof (*after.links)));
  } else assert (!memcmp (after.adjacency, before->adjacency, sizeof (after.adjacency)));
}

/*! Canonical sorted-child key ignores ancillary internal node IDs and order. Unrooted fixtures are rooted at the anchor neighbour or its
   artificial edge. */
static void
node_key (const crpx_tree *tree, crpx_node_id node, char result[KEY_SIZE])
{
  char children[3][KEY_SIZE], swap[KEY_SIZE];
  crpx_node_id child = crpx_tree_first_child (tree, node);
  size_t count = 0, used;
  if (child == CRPX_NODE_NONE) { snprintf (result, KEY_SIZE, "%s", crpx_tree_get_label (tree, node)); return; }
  for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling (tree, child)) {
    assert (count < 3);
    node_key (tree, child, children[count++]);
  }
  for (size_t i = 0; i < count; ++i)
    for (size_t j = i + 1; j < count; ++j) if (strcmp (children[i], children[j]) > 0) {
      strcpy (swap, children[i]);
      strcpy (children[i], children[j]);
      strcpy (children[j], swap);
    }
  used = (size_t)snprintf (result, KEY_SIZE, "(");
  for (size_t i = 0; i < count; ++i)
    used += (size_t)snprintf (result + used, KEY_SIZE - used, "%s%s", i ? "," : "", children[i]);
  assert (used + 2 < KEY_SIZE);
  strcpy (result + used, ")");
}

/*! Copy a borrowed descriptor array because the next workspace call overwrites it. */
static size_t
choices (const crpx_tree *tree, crpx_tree_proposal_kind kind, crpx_node_id anchor, crpx_node_id first,
         crpx_tree_proposal_workspace *workspace, crpx_node_id result[LIMIT])
{
  const crpx_node_id *ids;
  size_t count;
  assert (crpx_tree_proposal_list_candidates (tree, kind, anchor, first, workspace, &ids, &count) == CRPX_OK);
  assert (count <= LIMIT);
  memcpy (result, ids, count * sizeof (*ids));
  return count;
}

/*! Exhaust all small-state descriptions, checking the explicit inverse and then aggregating accepted flux by topology. This detects
   coincident SPR/NNI descriptions and verifies detailed balance after those descriptions are summed. */
static void
exhaustive_balance (const char *newick, crpx_tree_proposal_kind kind, size_t expected_states)
{
  crpx_tree *trees[STATES] = {parse (newick)};
  assert (crpx_tree_set_rooted (trees[0], kind == CRPX_TREE_PROPOSAL_ROOTED_SPR ||
                                              kind == CRPX_TREE_PROPOSAL_ROOTED_NNI) == CRPX_OK);
  char keys[STATES][KEY_SIZE], key[KEY_SIZE];
  double flux[STATES][STATES] = {{0}};
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_edit *edit = NULL;
  size_t states = 1, descriptions = 0;
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  assert (crpx_tree_edit_new (true, &edit) == CRPX_OK);
  node_key (trees[0], crpx_tree_root (trees[0]), keys[0]);
  for (size_t x = 0; x < states; ++x) {
    crpx_node_id sources[LIMIT], targets[LIMIT], reverse[LIMIT];
    crpx_node_id anchor = labelled (trees[x], "a");
    snapshot before = capture (trees[x]);
    size_t ns = choices (trees[x], kind, anchor, CRPX_NODE_NONE, workspace, sources);
    double proposed_mass = 0;
    for (size_t p = 0; p < ns; ++p) {
      size_t nt = choices (trees[x], kind, anchor, sources[p], workspace, targets);
      for (size_t r = 0; r < nt; ++r) {
        crpx_tree_proposal_info info, inverse;
        crpx_tree_edit_record changes;
        size_t y, nrs, nrt;
        assert (crpx_tree_edit_begin (edit, trees[x]) == CRPX_OK);
        assert (crpx_tree_proposal_apply (edit, kind, anchor, sources[p], targets[r], workspace, &info) == CRPX_OK);
        assert (crpx_tree_validate (trees[x]) == CRPX_OK);
        assert (info.source_count == ns && info.target_count == nt);
        assert (fabs (exp (info.log_forward) - 1.0 / ((double)ns * (double)nt)) < 1e-14);
        nrs = choices (trees[x], kind, anchor, CRPX_NODE_NONE, workspace, reverse);
        nrt = choices (trees[x], kind, anchor, info.inverse_first, workspace, reverse);
        assert (nrs == info.reverse_source_count && nrt == info.reverse_target_count);
        assert (fabs (exp (info.log_reverse) - 1.0 / ((double)nrs * (double)nrt)) < 1e-14);
        assert (crpx_tree_edit_get_changes (edit, &changes) == CRPX_OK);
        assert (changes.count && (changes.categories & CRPX_TREE_CHANGE_TOPOLOGY));
        node_key (trees[x], crpx_tree_root (trees[x]), key);
        for (y = 0; y < states && strcmp (key, keys[y]); ++y) {}
        if (y == states) {
          assert (states < STATES);
          strcpy (keys[states], key);
          assert (crpx_tree_clone (trees[x], &trees[states]) == CRPX_OK);
          ++states;
        }
        proposed_mass += exp (info.log_forward);
        flux[x][y] += fmin ((double)(x + 1) * exp (info.log_forward), (double)(y + 1) * exp (info.log_reverse));
        assert (crpx_tree_proposal_apply (edit, kind, anchor, info.inverse_first, info.inverse_second, workspace,
                                          &inverse) == CRPX_OK);
        assert (inverse.inverse_first == info.first && inverse.inverse_second == info.second);
        assert (fabs (inverse.log_forward - info.log_reverse) < 1e-14);
        assert (fabs (inverse.log_reverse - info.log_forward) < 1e-14);
        assert_snapshot (trees[x], &before, false);
        assert (crpx_tree_edit_rollback (edit) == CRPX_OK);
        assert_snapshot (trees[x], &before, true);
        ++descriptions;
      }
    }
    assert (fabs (proposed_mass - 1) < 1e-12);
  }
  assert (states == expected_states);
  for (size_t x = 0; x < states; ++x)
    for (size_t y = 0; y < states; ++y) assert (fabs (flux[x][y] - flux[y][x]) < 1e-12);
  printf ("kernel %d: %zu topologies, %zu reciprocal descriptions\n", (int)kind, states, descriptions);
  crpx_tree_edit_free (edit);
  crpx_tree_proposal_workspace_free (workspace);
  for (size_t i = 0; i < states; ++i) crpx_tree_free (trees[i]);
}

/*! Exercise every edge description on larger caterpillars, including targets below the prune and a stored root far from the anchor. Exact
   rollback retains the original root and child ordering; the inverse retains the undirected tree. */
static void
every_inverse_fixture (const char *newick, crpx_tree_proposal_kind kind, bool quartet)
{
  crpx_tree *tree = parse (newick);
  assert (crpx_tree_set_rooted (tree, kind == CRPX_TREE_PROPOSAL_ROOTED_SPR || kind == CRPX_TREE_PROPOSAL_ROOTED_NNI) ==
          CRPX_OK);
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_node_id sources[LIMIT], targets[LIMIT];
  crpx_node_id anchor = labelled (tree, "a");
  snapshot before = capture (tree);
  size_t ns, leaves = crpx_tree_leaf_count (tree);
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  assert (crpx_tree_edit_new (true, &edit) == CRPX_OK);
  ns = choices (tree, kind, anchor, CRPX_NODE_NONE, workspace, sources);
  if (quartet) assert (ns == 4); /* only the four pendant cut edges have targets */
  for (size_t p = 0; p < ns; ++p) {
    size_t nt = choices (tree, kind, anchor, sources[p], workspace, targets);
    if (quartet) assert (nt == 2);
    for (size_t r = 0; r < nt; ++r) {
      crpx_tree_proposal_info forward, reverse;
      assert (crpx_tree_edit_begin (edit, tree) == CRPX_OK);
      assert (crpx_tree_proposal_apply (edit, kind, anchor, sources[p], targets[r], workspace, &forward) == CRPX_OK);
      assert (crpx_tree_validate (tree) == CRPX_OK);
      assert (crpx_tree_leaf_count (tree) == leaves);
      assert (crpx_tree_proposal_apply (edit, kind, anchor, forward.inverse_first, forward.inverse_second, workspace,
                                        &reverse) == CRPX_OK);
      assert (reverse.inverse_first == forward.first && reverse.inverse_second == forward.second);
      assert_snapshot (tree, &before, false);
      assert (crpx_tree_edit_rollback (edit) == CRPX_OK);
      assert_snapshot (tree, &before, true);
    }
  }
  crpx_tree_edit_free (edit);
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_free (tree);
}

/*! Independently aggregate all descriptions reaching one topology. This is a small-tree check, not the production API's auxiliary proposal
   probability. */
static double
marginal_nni (crpx_tree *tree, const char *target)
{
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_node_id sources[LIMIT], targets[LIMIT], anchor = labelled (tree, "a");
  char key[KEY_SIZE];
  double probability = 0;
  size_t ns;
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  assert (crpx_tree_edit_new (true, &edit) == CRPX_OK);
  ns = choices (tree, CRPX_TREE_PROPOSAL_UNROOTED_NNI, anchor, CRPX_NODE_NONE, workspace, sources);
  for (size_t p = 0; p < ns; ++p) {
    size_t nt = choices (tree, CRPX_TREE_PROPOSAL_UNROOTED_NNI, anchor, sources[p], workspace, targets);
    for (size_t r = 0; r < nt; ++r) {
      crpx_tree_proposal_info info;
      assert (crpx_tree_edit_begin (edit, tree) == CRPX_OK);
      assert (crpx_tree_proposal_apply (edit, CRPX_TREE_PROPOSAL_UNROOTED_NNI, anchor, sources[p], targets[r],
                                        workspace, &info) == CRPX_OK);
      node_key (tree, crpx_tree_root (tree), key);
      if (!strcmp (key, target)) probability += 1.0 / ((double)ns * (double)nt);
      assert (crpx_tree_edit_rollback (edit) == CRPX_OK);
    }
  }
  crpx_tree_edit_free (edit);
  crpx_tree_proposal_workspace_free (workspace);
  return probability;
}

/*! A seven-tip example proves why neither a zero Hastings term nor one descriptor's probability may be advertised as marginal NNI
   probability. */
static void
nonuniform_marginal (void)
{
  crpx_tree *tree = parse ("(a,(b,c),(d,(e,(f,g))));"), *changed = NULL;
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_tree_proposal_info info;
  crpx_node_id first = crpx_tree_parent (tree, labelled (tree, "b"));
  crpx_node_id second = crpx_tree_parent (tree, labelled (tree, "e"));
  char old_key[KEY_SIZE], new_key[KEY_SIZE];
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  assert (crpx_tree_edit_new (true, &edit) == CRPX_OK);
  node_key (tree, crpx_tree_root (tree), old_key);
  assert (crpx_tree_edit_begin (edit, tree) == CRPX_OK);
  assert (crpx_tree_proposal_apply (edit, CRPX_TREE_PROPOSAL_UNROOTED_NNI, labelled (tree, "a"), first, second,
                                    workspace, &info) == CRPX_OK);
  node_key (tree, crpx_tree_root (tree), new_key);
  assert (crpx_tree_clone (tree, &changed) == CRPX_OK);
  assert (crpx_tree_edit_rollback (edit) == CRPX_OK);
  assert (fabs (marginal_nni (tree, new_key) - 5.0 / 44.0) < 1e-14);
  assert (fabs (marginal_nni (changed, old_key) - 17.0 / 132.0) < 1e-14);
  crpx_tree_edit_free (edit);
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_free (tree);
  crpx_tree_free (changed);
}

/*! Compare the historical parent/sister/grandchild selection rule with the new independent line-graph criterion. This guards the downstream
   RNG-law bridge; the test does not use the proposal implementation to construct expectations. */
static void
legacy_candidates (const char *newick)
{
  crpx_tree *tree = parse (newick);
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_node_id parent[LIMIT], left[LIMIT], right[LIMIT], sources[LIMIT], targets[LIMIT];
  crpx_node_id root = crpx_tree_root (tree), anchor = labelled (tree, "a");
  size_t count = crpx_tree_node_count (tree), leaves = crpx_tree_leaf_count (tree);
  assert (count <= LIMIT);
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  for (size_t i = 0; i < count; ++i) {
    crpx_node_id children[2];
    size_t n = 0;
    parent[i] = crpx_tree_parent (tree, (crpx_node_id)i);
    for (crpx_node_id child = crpx_tree_first_child (tree, (crpx_node_id)i); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling (tree, child)) {
      if (i == root && child == anchor) continue;
      assert (n < 2);
      children[n++] = child;
    }
    left[i] = n ? children[0] : CRPX_NODE_NONE;
    right[i] = n > 1 ? children[1] : CRPX_NODE_NONE;
  }
  parent[root] = anchor;
  parent[anchor] = CRPX_NODE_NONE;
  left[anchor] = root;
  right[anchor] = CRPX_NODE_NONE;
  for (unsigned which = 0; which < 2; ++which) {
    crpx_tree_proposal_kind kind = which ? CRPX_TREE_PROPOSAL_UNROOTED_NNI : CRPX_TREE_PROPOSAL_UNROOTED_SPR;
    size_t ns = choices (tree, kind, anchor, CRPX_NODE_NONE, workspace, sources);
    assert (ns == (leaves == 4 ? 4 : count - 1));
    for (size_t p = 0; p < ns; ++p) {
      unsigned char expected[LIMIT] = {0}, actual[LIMIT] = {0};
      crpx_node_id prune = sources[p], up = parent[prune], sister;
      size_t nt = choices (tree, kind, anchor, prune, workspace, targets);
      if (!which) {
        for (size_t i = 0; i < count; ++i) expected[i] = i != anchor;
        expected[prune] = 0;
        if (up != anchor) { expected[up] = 0; sister = left[up] == prune ? right[up] : left[up]; expected[sister] = 0; }
        if (left[prune] != CRPX_NODE_NONE) expected[left[prune]] = 0;
        if (right[prune] != CRPX_NODE_NONE) expected[right[prune]] = 0;
      } else {
        if (up != CRPX_NODE_NONE && parent[up] != CRPX_NODE_NONE) {
          crpx_node_id grandparent = parent[up];
          if (parent[grandparent] != CRPX_NODE_NONE) {
            expected[grandparent] = 1;
            expected[left[grandparent] == up ? right[grandparent] : left[grandparent]] = 1;
          }
          sister = left[up] == prune ? right[up] : left[up];
          if (left[sister] != CRPX_NODE_NONE) expected[left[sister]] = 1;
          if (right[sister] != CRPX_NODE_NONE) expected[right[sister]] = 1;
        }
        if (left[prune] != CRPX_NODE_NONE) {
          if (left[left[prune]] != CRPX_NODE_NONE) expected[left[left[prune]]] = 1;
          if (right[left[prune]] != CRPX_NODE_NONE) expected[right[left[prune]]] = 1;
        }
        if (right[prune] != CRPX_NODE_NONE) {
          if (left[right[prune]] != CRPX_NODE_NONE) expected[left[right[prune]]] = 1;
          if (right[right[prune]] != CRPX_NODE_NONE) expected[right[right[prune]]] = 1;
        }
      }
      for (size_t i = 0; i < nt; ++i) actual[targets[i]] = 1;
      assert (!memcmp (actual, expected, sizeof (actual)));
    }
  }
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_free (tree);
}

/*! Explicit streams reproduce new proposal choices; disabled journals permit forward edits without introducing hidden undo requirements or
   storage. */
static void
random_and_failures (void)
{
  crpx_tree *first = parse ("(a,b,(c,(d,e)));");
  crpx_tree *second = NULL, *empty = parse ("(a,b,c);");
  crpx_tree_proposal_workspace *workspace = NULL;
  crpx_tree_edit *a = NULL, *b = NULL;
  crpx_tree_proposal_info info, other, untouched;
  const crpx_node_id *ids = (const crpx_node_id *)1;
  size_t count = 123;
  stream one = {123, 0}, two = {123, 0};
  char key_one[KEY_SIZE], key_two[KEY_SIZE];
  assert (crpx_tree_clone (first, &second) == CRPX_OK);
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  assert (crpx_tree_edit_new (true, &a) == CRPX_OK);
  assert (crpx_tree_edit_new (false, &b) == CRPX_OK);
  for (size_t i = 0; i < 100; ++i) {
    assert (crpx_tree_edit_begin (a, first) == CRPX_OK);
    assert (crpx_tree_edit_begin (b, second) == CRPX_OK);
    assert (crpx_tree_proposal_apply_random (a, CRPX_TREE_PROPOSAL_UNROOTED_SPR, labelled (first, "a"), next_word, &one,
                                             workspace, &info) == CRPX_OK);
    assert (crpx_tree_proposal_apply_random (b, CRPX_TREE_PROPOSAL_UNROOTED_SPR, labelled (second, "a"), next_word,
                                             &two, workspace, &other) == CRPX_OK);
    assert (info.first == other.first && info.second == other.second && one.calls == two.calls);
    node_key (first, crpx_tree_root (first), key_one);
    node_key (second, crpx_tree_root (second), key_two);
    assert (!strcmp (key_one, key_two));
    assert (crpx_tree_edit_commit (a) == CRPX_OK);
    assert (crpx_tree_edit_commit (b) == CRPX_OK);
  }
  assert (crpx_tree_proposal_workspace_storage_size (workspace) > 0);
  assert (crpx_tree_edit_begin (a, empty) == CRPX_OK);
  count = one.calls;
  memset (&info, 0x4a, sizeof (info));
  untouched = info;
  assert (crpx_tree_proposal_apply_random (a, CRPX_TREE_PROPOSAL_UNROOTED_NNI, labelled (empty, "a"), next_word, &one,
                                           workspace, &info) == CRPX_ERROR_NOT_FOUND);
  assert (one.calls == count && !memcmp (&info, &untouched, sizeof (info)));
  assert (crpx_tree_edit_rollback (a) == CRPX_OK);
  assert (crpx_tree_set_branch_length (first, labelled (first, "b"), .1) == CRPX_OK);
  count = 123;
  assert (crpx_tree_proposal_list_candidates (first, CRPX_TREE_PROPOSAL_UNROOTED_SPR, labelled (first, "a"),
                                              CRPX_NODE_NONE, workspace, &ids, &count) == CRPX_ERROR_UNSUPPORTED);
  assert (count == 123 && ids == (const crpx_node_id *)1);
  crpx_tree_edit_free (a);
  crpx_tree_edit_free (b);
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_free (first);
  crpx_tree_free (second);
  crpx_tree_free (empty);
}

/*! Explicitly unrooted convenience moves also handle binary roots far from the anchor. */
static void
unrooted_moves (void)
{
  crpx_tree *tree = parse ("[&U] ((a,b),(c,(d,e)));");
  crpx_tree_proposal_workspace *workspace;
  assert (crpx_tree_proposal_workspace_new (&workspace) == CRPX_OK);
  const crpx_node_id *ids;
  size_t count;
  assert (!crpx_tree_is_rooted (tree));
  assert (crpx_tree_proposal_list_candidates (tree, CRPX_TREE_PROPOSAL_ROOTED_NNI, 0, CRPX_NODE_NONE, workspace, &ids,
                                              &count) == CRPX_ERROR_UNSUPPORTED);
  stream state = {42, 0};
  for (size_t i = 0; i < 20; i++) {
    assert (crpx_tree_random_nni (tree, next_word, &state) == CRPX_OK);
    assert (!crpx_tree_is_rooted (tree));
    assert (crpx_tree_random_spr (tree, .5, next_word, &state) == CRPX_OK);
    assert (!crpx_tree_is_rooted (tree));
  }
  crpx_tree_proposal_workspace_free (workspace);
  crpx_tree_free (tree);
}

/*! Enumerated finite examples check the actual Metropolis law, not one seeded trajectory: rooted four-tip and unrooted five-tip spaces each
   have 15 trees. */
int
main (void)
{
  unrooted_moves ();
  exhaustive_balance ("((a,b),(c,d));", CRPX_TREE_PROPOSAL_ROOTED_SPR, 15);
  exhaustive_balance ("((a,b),(c,d));", CRPX_TREE_PROPOSAL_ROOTED_NNI, 15);
  exhaustive_balance ("(a,b,(c,(d,e)));", CRPX_TREE_PROPOSAL_UNROOTED_SPR, 15);
  exhaustive_balance ("(a,b,(c,(d,e)));", CRPX_TREE_PROPOSAL_UNROOTED_NNI, 15);
  exhaustive_balance ("(a,(b,(c,(d,e))));", CRPX_TREE_PROPOSAL_UNROOTED_SPR, 15);
  exhaustive_balance ("(a,(b,(c,(d,e))));", CRPX_TREE_PROPOSAL_UNROOTED_NNI, 15);
  every_inverse_fixture ("(a,b,(c,d));", CRPX_TREE_PROPOSAL_UNROOTED_SPR, true);
  every_inverse_fixture ("(a,(b,(c,d)));", CRPX_TREE_PROPOSAL_UNROOTED_NNI, true);
  every_inverse_fixture ("((a,b),c,(d,(e,(f,(g,h)))));", CRPX_TREE_PROPOSAL_UNROOTED_SPR, false);
  every_inverse_fixture ("((a,b),c,(d,(e,(f,(g,h)))));", CRPX_TREE_PROPOSAL_UNROOTED_NNI, false);
  every_inverse_fixture ("(a,(b,(c,(d,(e,(f,(g,h)))))));", CRPX_TREE_PROPOSAL_UNROOTED_SPR, false);
  nonuniform_marginal ();
  legacy_candidates ("(a,b,(c,d));");
  legacy_candidates ("(a,b,(c,(d,e)));");
  legacy_candidates ("(a,(b,c),(d,(e,(f,g))));");
  legacy_candidates ("(a,(b,c),(d,(e,(f,(g,h)))));");
  random_and_failures ();
  return 0;
}
