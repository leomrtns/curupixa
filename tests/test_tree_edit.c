/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Verify opt-in canonical-tree undo, exclusivity and allocation-safe recovery. */
#include "tree_edit.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition) do { if (!(condition)) { fprintf (stderr, "%s:%d: %s\n", __FILE__, __LINE__, #condition); abort (); } } while (0)
#define OK(operation) CHECK ((operation) == CRPX_OK)

#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
static size_t allocation_calls, fail_allocation;
void *__real_malloc (size_t);
void *__real_calloc (size_t, size_t);
void *__real_realloc (void *, size_t);
void *__wrap_malloc (size_t size)
{ allocation_calls++; return fail_allocation == allocation_calls ? NULL : __real_malloc (size); }
void *__wrap_calloc (size_t count, size_t size)
{ allocation_calls++; return fail_allocation == allocation_calls ? NULL : __real_calloc (count, size); }
void *__wrap_realloc (void *pointer, size_t size)
{ allocation_calls++; return fail_allocation == allocation_calls ? NULL : __real_realloc (pointer, size); }
#endif

static const char *example = "(((a:1,b:-0)x:2,(c:3,d:4)y:5)q:6,(e:7,f:8)z:9)r:10;";

static crpx_node_id
node_named (const crpx_tree *tree, const char *name)
{
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    const char *label = crpx_tree_get_label (tree, (crpx_node_id)i);
    if (label && !strcmp (label, name)) return (crpx_node_id)i;
  }
  abort ();
}

/* Compare every stable-ID field, including ordered siblings and signed zero. */
static void
same_state (const crpx_tree *tree, const crpx_tree *original)
{
  CHECK (crpx_tree_node_count (tree) == crpx_tree_node_count (original));
  CHECK (crpx_tree_root (tree) == crpx_tree_root (original));
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    crpx_node_id node = (crpx_node_id)i;
    CHECK (crpx_tree_parent (tree, node) == crpx_tree_parent (original, node));
    CHECK (crpx_tree_first_child (tree, node) == crpx_tree_first_child (original, node));
    CHECK (crpx_tree_next_sibling (tree, node) == crpx_tree_next_sibling (original, node));
    const char *a = crpx_tree_get_label (tree, node), *b = crpx_tree_get_label (original, node);
    CHECK ((!a && !b) || (a && b && !strcmp (a, b)));
    double x, y;
    crpx_status sx = crpx_tree_get_branch_length (tree, node, &x),
                sy = crpx_tree_get_branch_length (original, node, &y);
    CHECK (sx == sy);
    if (sx == CRPX_OK) CHECK (!memcmp (&x, &y, sizeof x));
  }
  char *a, *b;
  OK (crpx_tree_to_newick (tree, &a));
  OK (crpx_tree_to_newick (original, &b));
  CHECK (!strcmp (a, b));
  crpx_tree_string_free (a); crpx_tree_string_free (b);
  OK (crpx_tree_validate (tree));
}

static void
exercise_edit (crpx_tree_edit *edit, int operation)
{
  crpx_tree *tree = crpx_tree_edit_get_tree (edit);
  crpx_node_id a = node_named (tree, "a"), b = node_named (tree, "b"), c = node_named (tree, "c");
  crpx_node_id d = node_named (tree, "d"), q = node_named (tree, "q"), root = crpx_tree_root (tree), added;
  switch (operation) {
    case 0:
      OK (crpx_tree_edit_set_label (edit, a, "changed"));
      OK (crpx_tree_edit_set_label (edit, a, "changed again"));
      OK (crpx_tree_edit_set_label (edit, root, NULL));
      break;
    case 1: OK (crpx_tree_edit_set_branch_length (edit, a, -0.)); break;
    case 2: OK (crpx_tree_edit_clear_branch_length (edit, b)); break;
    case 3: OK (crpx_tree_edit_swap_subtrees (edit, a, c)); break;
    case 4: OK (crpx_tree_edit_spr (edit, a, d, .3)); break;
    case 5: OK (crpx_tree_edit_spr (edit, a, root, .4)); break;
    case 6: OK (crpx_tree_edit_spr (edit, q, node_named (tree, "e"), .5)); break;
    case 7: OK (crpx_tree_edit_reparent (edit, a, node_named (tree, "y"))); break;
    case 8: OK (crpx_tree_edit_reroot (edit, q)); break;
    case 9: OK (crpx_tree_edit_reroot_edge (edit, a, .25, CRPX_TREE_REUSE_BINARY_ROOT, &added)); break;
    case 10: OK (crpx_tree_edit_reroot_edge (edit, a, .75, CRPX_TREE_KEEP_OLD_ROOT, &added)); break;
    case 11:
      OK (crpx_tree_edit_add_node (edit, root, &added));
      OK (crpx_tree_edit_set_label (edit, added, "new"));
      OK (crpx_tree_edit_set_branch_length (edit, added, 3));
      break;
  }
}

static void
check_roundtrips (const char *newick)
{
  for (int operation = 0; operation < 12; operation++) {
    crpx_tree *tree, *original;
    crpx_tree_edit *edit;
    OK (crpx_tree_new_from_newick (newick, &tree, NULL));
    OK (crpx_tree_clone (tree, &original));
    OK (crpx_tree_edit_new (true, &edit));
    size_t empty_storage = crpx_tree_edit_storage_size (edit);
    OK (crpx_tree_edit_begin (edit, tree));
    CHECK (crpx_tree_edit_storage_size (edit) == empty_storage);
    uint64_t before = crpx_tree_revision (tree);
    exercise_edit (edit, operation);
    uint64_t proposed = crpx_tree_revision (tree);
    CHECK (proposed > before);
    crpx_tree_edit_record record;
    OK (crpx_tree_edit_get_changes (edit, &record));
    CHECK (record.tree == tree && record.old_revision == before && record.new_revision == proposed && record.count);
    for (size_t i = 0; i < record.count; i++)
      for (size_t j = 0; j < i; j++) CHECK (record.nodes[i].node != record.nodes[j].node);
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
    allocation_calls = 0; fail_allocation = 1;
#endif
    OK (crpx_tree_edit_rollback (edit));
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
    CHECK (!allocation_calls); fail_allocation = 0;
#endif
    CHECK (crpx_tree_revision (tree) > proposed);
    same_state (tree, original);
    OK (crpx_tree_edit_get_changes (edit, &record));
    CHECK (record.rolled_back && record.new_revision == crpx_tree_revision (tree));
    OK (crpx_tree_edit_begin (edit, tree));
    exercise_edit (edit, operation);
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
    allocation_calls = 0; fail_allocation = 1;
#endif
    OK (crpx_tree_edit_commit (edit));
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
    CHECK (!allocation_calls); fail_allocation = 0;
#endif
    OK (crpx_tree_validate (tree));
    crpx_tree_edit_free (edit); crpx_tree_free (tree); crpx_tree_free (original);
  }
}

static void
check_bulk_and_guards (void)
{
  crpx_tree *tree, *original, *proposed;
  crpx_tree_edit *edit, *other;
  OK (crpx_tree_new_from_newick (example, &tree, NULL));
  OK (crpx_tree_clone (tree, &original));
  OK (crpx_tree_clone (tree, &proposed));
  OK (crpx_tree_reroot (proposed, node_named (proposed, "q")));
  size_t count = crpx_tree_node_count (tree);
  crpx_tree_links *links = malloc (count * sizeof *links);
  crpx_node_id *parents = malloc (count * sizeof *parents), *children = malloc (count * sizeof *children);
  crpx_node_id *siblings = malloc (count * sizeof *siblings);
  CHECK (links && parents && children && siblings);
  for (size_t i = 0; i < count; i++) {
    parents[i] = crpx_tree_parent (proposed, (crpx_node_id)i);
    children[i] = crpx_tree_first_child (proposed, (crpx_node_id)i);
    siblings[i] = crpx_tree_next_sibling (proposed, (crpx_node_id)i);
    links[i] = (crpx_tree_links){parents[i], children[i], siblings[i]};
  }
  OK (crpx_tree_edit_new (true, &edit));
  OK (crpx_tree_edit_new (true, &other));
  OK (crpx_tree_edit_begin (edit, tree));
  CHECK (crpx_tree_edit_begin (other, tree) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_edit_begin (edit, proposed) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_set_label (tree, 0, "blocked") == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_set_branch_length (tree, 0, 1) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_clear_branch_length (tree, 0) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_reserve (tree, count) == CRPX_ERROR_INVALID_ARGUMENT);
  CHECK (crpx_tree_swap_subtrees (tree, node_named (tree, "a"), node_named (tree, "c")) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_builder *builder;
  crpx_node_id unchanged = 42;
  OK (crpx_tree_builder_new (&builder));
  CHECK (crpx_tree_builder_append (builder, tree, 0, &unchanged) == CRPX_ERROR_INVALID_ARGUMENT && unchanged == 42);
  crpx_tree_builder_free (builder);
  crpx_tree_free (tree); /* Active edit rejects destruction and keeps tree live. */
  CHECK (crpx_tree_node_count (tree) == count);
  uint64_t revision = crpx_tree_revision (tree);
  crpx_node_id good_parent = links[0].parent;
  links[0].parent = 0; /* Invalid root/cycle must fail before publication. */
  CHECK (crpx_tree_edit_rewire (edit, links, count, crpx_tree_root (proposed)) == CRPX_ERROR_TOPOLOGY);
  CHECK (crpx_tree_revision (tree) == revision);
  same_state (tree, original);
  links[0].parent = good_parent;
  OK (crpx_tree_edit_replace_topology (edit, crpx_tree_root (proposed), parents, children, siblings, count));
  OK (crpx_tree_validate (tree));
  crpx_tree_edit_record record;
  OK (crpx_tree_edit_get_changes (edit, &record));
  CHECK (record.categories & CRPX_TREE_CHANGE_ROOT);
  CHECK (record.count < count); /* Only genuinely differing triples are recorded. */
  OK (crpx_tree_edit_rollback (edit));
  same_state (tree, original);
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_label (edit, 0, "committed"));
  OK (crpx_tree_edit_commit (edit));
  OK (crpx_tree_set_label (tree, 0, "later"));
  CHECK (crpx_tree_edit_get_changes (edit, &record) == CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_edit_free (edit); crpx_tree_edit_free (other);
  crpx_tree_free (tree); crpx_tree_free (original); crpx_tree_free (proposed);
  free (links); free (parents); free (children); free (siblings);
}

static void
check_opt_in_and_sidecars (void)
{
  crpx_tree *tree;
  crpx_tree_edit *edit;
  OK (crpx_tree_new_from_newick ("((,),);", &tree, NULL));
  CHECK (!crpx_tree_has_branch_lengths (tree));
  OK (crpx_tree_edit_new (true, &edit));
  size_t before = crpx_tree_storage_size (tree);
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_label (edit, 0, "transient"));
  OK (crpx_tree_edit_set_branch_length (edit, 0, -0.));
  CHECK (crpx_tree_has_branch_lengths (tree));
  crpx_tree_edit_free (edit); /* Active handle destruction rolls back. */
  CHECK (!crpx_tree_get_label (tree, 0));
  CHECK (!crpx_tree_has_branch_lengths (tree));
  CHECK (crpx_tree_storage_size (tree) == before);
  OK (crpx_tree_edit_new (false, &edit));
  CHECK (!crpx_tree_edit_is_enabled (edit));
  size_t storage = crpx_tree_edit_storage_size (edit);
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_label (edit, 0, "retained"));
  CHECK (crpx_tree_edit_storage_size (edit) == storage);
  CHECK (crpx_tree_edit_rollback (edit) == CRPX_ERROR_UNSUPPORTED);
  CHECK (crpx_tree_edit_is_active (edit));
  crpx_tree_edit_record record;
  CHECK (crpx_tree_edit_get_changes (edit, &record) == CRPX_ERROR_UNSUPPORTED);
  CHECK (crpx_tree_edit_reserve (edit, 100) == CRPX_ERROR_UNSUPPORTED);
  crpx_tree_edit_free (edit); /* No-journal forward changes are committed. */
  CHECK (!strcmp (crpx_tree_get_label (tree, 0), "retained"));
  crpx_tree_free (tree);
  OK (crpx_tree_new (&tree));
  OK (crpx_tree_edit_new (true, &edit));
  OK (crpx_tree_edit_begin (edit, tree));
  crpx_node_id root;
  OK (crpx_tree_edit_add_node (edit, CRPX_NODE_NONE, &root));
  OK (crpx_tree_edit_set_label (edit, root, "temporary root"));
  OK (crpx_tree_edit_rollback (edit));
  CHECK (!crpx_tree_node_count (tree) && crpx_tree_root (tree) == CRPX_NODE_NONE);
  crpx_tree_edit_free (edit); crpx_tree_free (tree);
}

/* Exhaust every node-pair representation on a labelled binary tree. Failed
   requests and successful inverse journals must both preserve its baseline. */
static void
check_all_local_moves (void)
{
  crpx_tree *tree, *original;
  crpx_tree_edit *edit;
  OK (crpx_tree_new_from_newick (example, &tree, NULL));
  OK (crpx_tree_clone (tree, &original));
  OK (crpx_tree_edit_new (true, &edit));
  size_t nodes = crpx_tree_node_count (tree);
  for (unsigned operation = 0; operation < 3; operation++)
    for (size_t a = 0; a < nodes; a++) for (size_t b = 0; b < nodes; b++) {
      OK (crpx_tree_edit_begin (edit, tree));
      uint64_t before = crpx_tree_revision (tree);
      crpx_status status;
      if (operation == 0) status = crpx_tree_edit_spr (edit, (crpx_node_id)a, (crpx_node_id)b, .375);
      else if (operation == 1) status = crpx_tree_edit_swap_subtrees (edit, (crpx_node_id)a, (crpx_node_id)b);
      else status = crpx_tree_edit_reparent (edit, (crpx_node_id)a, (crpx_node_id)b);
      if (status != CRPX_OK) {
        CHECK (status == CRPX_ERROR_TOPOLOGY);
        CHECK (crpx_tree_revision (tree) == before);
        same_state (tree, original);
      } else OK (crpx_tree_validate (tree));
      OK (crpx_tree_edit_rollback (edit));
      same_state (tree, original);
    }
  crpx_tree_edit_free (edit); crpx_tree_free (tree); crpx_tree_free (original);
}

/* A transaction records the first state, even when later edits revisit a node,
   grow the sparse lookup, or replace the canonical optional arrays. */
static void
check_composed_edits (void)
{
  crpx_tree *tree, *original;
  crpx_tree_edit *edit;
  OK (crpx_tree_new_from_newick (example, &tree, NULL));
  OK (crpx_tree_clone (tree, &original));
  OK (crpx_tree_edit_new (true, &edit));
  OK (crpx_tree_edit_begin (edit, tree));
  crpx_node_id a = node_named (tree, "a"), c = node_named (tree, "c"), added;
  for (size_t i = 0; i < 40; i++) {
    OK (crpx_tree_edit_swap_subtrees (edit, a, c));
    OK (crpx_tree_edit_set_label (edit, a, i % 2 ? "alternate" : "temporary"));
    OK (crpx_tree_edit_set_branch_length (edit, a, (double)i));
    OK (crpx_tree_edit_add_node (edit, crpx_tree_root (tree), &added));
    OK (crpx_tree_edit_set_label (edit, added, "added then removed"));
    OK (crpx_tree_edit_set_branch_length (edit, added, -0.));
    OK (crpx_tree_edit_clear_branch_length (edit, added));
  }
  OK (crpx_tree_validate (tree));
  crpx_tree_edit_record record;
  OK (crpx_tree_edit_get_changes (edit, &record));
  CHECK (record.count > 40 && record.count <= crpx_tree_node_count (tree));
  for (size_t i = 0; i < record.count; i++)
    for (size_t j = 0; j < i; j++) CHECK (record.nodes[i].node != record.nodes[j].node);
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
  allocation_calls = 0; fail_allocation = 1;
#endif
  OK (crpx_tree_edit_rollback (edit));
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
  CHECK (!allocation_calls); fail_allocation = 0;
#endif
  same_state (tree, original);
  /* Replacing all canonical arrays must retain earlier label undo pointers. */
  OK (crpx_tree_edit_begin (edit, tree));
  OK (crpx_tree_edit_set_label (edit, a, "before array replacement"));
  OK (crpx_tree_edit_reroot_edge (edit, a, .375, CRPX_TREE_KEEP_OLD_ROOT, &added));
  OK (crpx_tree_edit_set_label (edit, a, "after array replacement"));
  OK (crpx_tree_edit_set_label (edit, added, "new root"));
  OK (crpx_tree_edit_rollback (edit));
  same_state (tree, original);
  crpx_tree_edit_free (edit); crpx_tree_free (tree); crpx_tree_free (original);
}

#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
static void
check_allocation_failures (void)
{
  for (size_t fail = 1; fail <= 9; fail++) {
    crpx_tree *tree, *original;
    crpx_tree_edit *edit;
    OK (crpx_tree_new_from_newick (example, &tree, NULL));
    OK (crpx_tree_clone (tree, &original));
    OK (crpx_tree_edit_new (true, &edit));
    OK (crpx_tree_edit_begin (edit, tree));
    allocation_calls = 0; fail_allocation = fail;
    crpx_node_id root;
    crpx_status status = crpx_tree_edit_reroot_edge (edit, node_named (tree, "a"), .4,
                                                   CRPX_TREE_KEEP_OLD_ROOT, &root);
    fail_allocation = 0;
    if (status != CRPX_OK) {
      CHECK (status == CRPX_ERROR_ALLOCATION);
      same_state (tree, original);
    }
    OK (crpx_tree_edit_rollback (edit));
    same_state (tree, original);
    crpx_tree_edit_free (edit); crpx_tree_free (tree); crpx_tree_free (original);
  }
  for (size_t fail = 1; fail <= 6; fail++) {
    crpx_tree *tree, *original;
    crpx_tree_edit *edit;
    OK (crpx_tree_new_from_newick ("((,),);", &tree, NULL));
    OK (crpx_tree_clone (tree, &original));
    OK (crpx_tree_edit_new (true, &edit));
    OK (crpx_tree_edit_begin (edit, tree));
    allocation_calls = 0; fail_allocation = fail;
    crpx_status status = crpx_tree_edit_set_label (edit, 0, "allocated label");
    fail_allocation = 0;
    if (status != CRPX_OK) {
      CHECK (status == CRPX_ERROR_ALLOCATION);
      same_state (tree, original);
    }
    OK (crpx_tree_edit_rollback (edit));
    same_state (tree, original);
    crpx_tree_edit_free (edit); crpx_tree_free (tree); crpx_tree_free (original);
  }

}
#endif

int
main (void)
{
  check_roundtrips (example);
  check_roundtrips ("[&U](((a:1,b:2)x,(c:3,d)y:5)q,(e,f:8)z:9)r:10;");
  check_bulk_and_guards ();
  check_opt_in_and_sidecars ();
  check_all_local_moves ();
  check_composed_edits ();
#ifdef CRPX_TEST_EDIT_ALLOCATION_WRAPPERS
  check_allocation_failures ();
#endif
  return 0;
}
