/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#include "tree.h"
#include "tree_edit.h"
#include "newick_space.h"
#include "treespace_rooting.h"
#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#define OK(call) assert ((call) == CRPX_OK)
static unsigned warnings, errors, infos;
static void
message (void *data, crpx_diagnostic_level level, const char *file, int line, const char *function, const char *text)
{
  (void)data;
  assert (file && line > 0 && function && text && *text);
  if (level == CRPX_DIAGNOSTIC_WARNING) warnings++;
  if (level == CRPX_DIAGNOSTIC_ERROR) errors++;
  if (level == CRPX_DIAGNOSTIC_INFO) infos++;
}
/* Input interpretation is independent of degree: neither a binary root nor a polytomy supplies biological evidence. */
static void
check_reading_policy (void)
{
  crpx_tree *tree, *copy;
  OK (crpx_tree_new (&tree));
  assert (crpx_tree_is_rooted (tree));
  crpx_tree_free (tree);
  const char *rooted[] = {
      "((A,B),C);",   "(A,B,C);", "(A,B,C,D);", "A;", "[R] (A,B,C);", "[ &r ] (A,B,C);", "[nested[&U]] (A,B,C);",
      "('[&U]',B,C);"};
  for (size_t i = 0; i < sizeof (rooted) / sizeof (*rooted); ++i) {
    unsigned before = warnings;
    OK (crpx_tree_new_from_newick (rooted[i], &tree, NULL));
    assert (crpx_tree_is_rooted (tree));
    OK (crpx_tree_require_rooted (tree));
    if (i < 4) assert (warnings == before + 1);
    if (i == 1) {
      assert (crpx_tree_node_count (tree) == 4 && crpx_tree_leaf_count (tree) == 3);
      assert (crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_BINARY) == CRPX_ERROR_UNSUPPORTED);
      /* Unrooting preserves every ID, relationship, label and length, but invalidates prepared metadata. */
      OK (crpx_tree_set_branch_length (tree, 1, 2.5));
      OK (crpx_tree_clone (tree, &copy));
      uint64_t revision = crpx_tree_revision (tree);
      OK (crpx_tree_unroot (tree));
      assert (!crpx_tree_is_rooted (tree) && crpx_tree_revision (tree) > revision);
      revision = crpx_tree_revision (tree);
      OK (crpx_tree_unroot (tree));
      assert (crpx_tree_revision (tree) == revision);
      assert (crpx_tree_root (tree) == crpx_tree_root (copy));
      for (crpx_node_id node = 0; node < crpx_tree_node_count (tree); ++node) {
        assert (crpx_tree_parent (tree, node) == crpx_tree_parent (copy, node));
        assert (crpx_tree_first_child (tree, node) == crpx_tree_first_child (copy, node));
        assert (crpx_tree_next_sibling (tree, node) == crpx_tree_next_sibling (copy, node));
        const char *label = crpx_tree_get_label (copy, node);
        assert (!label || !strcmp (label, crpx_tree_get_label (tree, node)));
      }
      double length;
      OK (crpx_tree_get_branch_length (tree, 1, &length));
      assert (length == 2.5);
      crpx_tree_free (copy);
    }
    crpx_tree_free (tree);
  }
  const char *unrooted[] = {"[&U] ((A,B),C);", "[U] (A,B,C);", "[ &u ] (A,B,C);", "[note] [&U] (A,B,C);"};
  for (size_t i = 0; i < sizeof (unrooted) / sizeof (*unrooted); ++i) {
    unsigned before = warnings;
    OK (crpx_tree_new_from_newick (unrooted[i], &tree, NULL));
    assert (!crpx_tree_is_rooted (tree) && warnings == before);
    crpx_tree_free (tree);
  }
  unsigned before = warnings;
  OK (crpx_tree_new_from_newick_with_rooting ("(A,B,C);", CRPX_TREE_ROOTING_UNROOTED, &tree, NULL));
  assert (!crpx_tree_is_rooted (tree) && warnings == before);
  crpx_tree_free (tree);
  OK (crpx_tree_new_from_newick_with_rooting ("(A,B,C);", CRPX_TREE_ROOTING_ROOTED, &tree, NULL));
  assert (crpx_tree_is_rooted (tree) && warnings == before);
  crpx_tree_free (tree);
  size_t offset = 99;
  assert (crpx_tree_new_from_newick ("[&R] [&U] (A,B);", &tree, &offset) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (!tree && offset == 5);
  assert (crpx_tree_new_from_newick_with_rooting ("[&R] (A,B);", CRPX_TREE_ROOTING_UNROOTED, &tree, &offset) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !tree && offset == 0);
  assert (crpx_tree_new_from_newick_with_rooting ("[&U] (A,B);", CRPX_TREE_ROOTING_ROOTED, &tree, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !tree);
  assert (crpx_tree_new_from_newick_with_rooting ("(A,B);", (crpx_tree_read_rooting)99, &tree, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !tree);
  assert (crpx_tree_unroot (NULL) == CRPX_ERROR_INVALID_ARGUMENT);
}

static void
check_collection_reading (void)
{
  crpx_tree_space *space, *copy;
  OK (crpx_tree_space_new (&space));
  assert (crpx_tree_space_is_rooted (space));
  OK (crpx_tree_space_add_trees (space, "#NEXUS BEGIN TREES; TREE t = (A,B,C); END;", NULL));
  assert (crpx_tree_space_is_rooted (space) && crpx_tree_is_rooted (crpx_tree_space_get (space, 0)));
  /* Conflicting metadata never partially appends a stream. */
  assert (crpx_tree_space_add_trees (space, "(A,B,C);[&U] (A,B,C);", NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_space_size (space) == 1 && crpx_tree_space_is_rooted (space));
  crpx_tree_space_free (space);
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_trees (space, "#NEXUS BEGIN TREES; UTREE t = (A,B,C); END;", NULL));
  assert (!crpx_tree_space_is_rooted (space) && !crpx_tree_is_rooted (crpx_tree_space_get (space, 0)));
  OK (crpx_tree_space_add_trees_with_rooting (space, "((A,B),C);", CRPX_TREE_ROOTING_UNROOTED, NULL));
  assert (crpx_tree_space_size (space) == 2);
  crpx_tree_space_free (space);
  OK (crpx_tree_space_new (&space));
  const char *conflict = "#NEXUS BEGIN TREES; UTREE t = [&R] (A,B,C); END;";
  assert (crpx_tree_space_add_trees (space, conflict, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_space_size (space) == 0 && crpx_tree_space_is_rooted (space));
  assert (crpx_tree_space_add_trees_with_rooting (space, "#NEXUS BEGIN TREES; UTREE t = (A,B,C); END;",
                                                  CRPX_TREE_ROOTING_ROOTED, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  OK (crpx_tree_space_add_trees_with_rooting (space, "[comment only]", CRPX_TREE_ROOTING_UNROOTED, NULL));
  assert (crpx_tree_space_is_rooted (space));
  assert (crpx_tree_space_add_trees_with_rooting (space, "", (crpx_tree_read_rooting)-1, NULL) ==
          CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_space_free (space);

  /* Cross the streaming buffer boundary before the tree declaration, then verify both file-reader policies and round-trip metadata. */
  const char *path = "test_rootedness_input.nex";
  FILE *file = fopen (path, "wb");
  assert (file && fputc ('[', file) != EOF);
  for (size_t i = 0; i < 5000; ++i) assert (fputc ('x', file) != EOF);
  assert (fputs ("] #NEXUS BEGIN TREES; TREE t = (A,B,C); END;", file) >= 0 && fclose (file) == 0);
  OK (crpx_tree_space_read_file (path, &space, NULL));
  assert (crpx_tree_space_is_rooted (space));
  crpx_tree_space_free (space);
  OK (crpx_tree_space_read_file_with_rooting (path, CRPX_TREE_ROOTING_UNROOTED, &space, NULL));
  assert (!crpx_tree_space_is_rooted (space));
  OK (crpx_tree_space_write_file (space, path));
  OK (crpx_tree_space_read_file (path, &copy, NULL));
  assert (!crpx_tree_space_is_rooted (copy) && crpx_tree_space_size (copy) == 1);
  crpx_tree_space_free (copy);
  crpx_tree_space_free (space);
  assert (crpx_tree_space_read_file_with_rooting (path, CRPX_TREE_ROOTING_ROOTED, &space, NULL) ==
              CRPX_ERROR_INVALID_ARGUMENT &&
          !space);
  file = fopen (path, "wb");
  assert (file && fclose (file) == 0);
  OK (crpx_tree_space_read_file_with_rooting (path, CRPX_TREE_ROOTING_UNROOTED, &space, NULL));
  assert (!crpx_tree_space_is_rooted (space) && !crpx_tree_space_size (space));
  crpx_tree_space_free (space);
  assert (remove (path) == 0);
}

int
main (void)
{
  crpx_diagnostic_handler previous = crpx_diagnostic_set_handler (message, NULL);
  crpx_tree *tree = NULL, *copy = NULL;
  OK (crpx_tree_new_from_newick ("[&U] ((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL));
  assert (!crpx_tree_is_rooted (tree));
  assert (crpx_tree_require_rooted (tree) == CRPX_ERROR_UNSUPPORTED && errors == 1);
  uint64_t unchanged_root_revision = crpx_tree_revision (tree);
  OK (crpx_tree_reroot (tree, crpx_tree_root (tree)));
  assert (crpx_tree_is_rooted (tree) && crpx_tree_revision (tree) > unchanged_root_revision);
  OK (crpx_tree_set_rooted (tree, false));
  uint64_t revision = crpx_tree_revision (tree);
  OK (crpx_tree_set_rooted (tree, true));
  assert (crpx_tree_revision (tree) > revision);
  OK (crpx_tree_clone (tree, &copy));
  assert (crpx_tree_is_rooted (copy));
  char *text = NULL;
  OK (crpx_tree_to_newick (copy, &text));
  assert (!strncmp (text, "[&R]", 4));
  crpx_tree_free (copy);
  copy = NULL;
  OK (crpx_tree_new_from_newick (text, &copy, NULL));
  assert (crpx_tree_is_rooted (copy));
  free (text);
  crpx_tree_free (copy);
  copy = NULL;
  crpx_tree_edit *edit = NULL;
  OK (crpx_tree_edit_new (true, &edit));
  OK (crpx_tree_set_rooted (tree, false));
  OK (crpx_tree_edit_begin (edit, tree));
  crpx_node_id child = crpx_tree_first_child (tree, crpx_tree_root (tree)), root;
  OK (crpx_tree_edit_reroot_edge (edit, child, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
  assert (crpx_tree_is_rooted (tree));
  OK (crpx_tree_edit_rollback (edit));
  assert (!crpx_tree_is_rooted (tree));
  crpx_tree_edit_free (edit);
  OK (crpx_tree_reroot_edge (tree, child, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
  assert (crpx_tree_is_rooted (tree));
  OK (crpx_tree_reroot_edge (tree, child, .5, CRPX_TREE_REUSE_BINARY_ROOT, &root));
  assert (warnings > 0);
  crpx_tree_space *space = NULL, *rooted = NULL;
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_trees_with_rooting (space, "((A,B),(C,D));((A,C),(B,D));", CRPX_TREE_ROOTING_UNROOTED, NULL));
  assert (!crpx_tree_space_is_rooted (space));
  assert (crpx_tree_space_add (space, tree, 1) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_space_size (space) == 2);
  OK (crpx_tree_space_root_at_reference_tip (space, NULL, &rooted));
  assert (crpx_tree_space_is_rooted (rooted) && infos > 0);
  assert (!crpx_tree_space_is_rooted (space));
  OK (crpx_tree_space_set_rooted (rooted, false));
  for (size_t i = 0; i < crpx_tree_space_size (rooted); ++i)
    assert (!crpx_tree_is_rooted (crpx_tree_space_get (rooted, i)));
  crpx_tree_space_free (rooted);
  crpx_tree_space_free (space);
  OK (crpx_tree_space_new (&space));
  OK (crpx_tree_space_add_trees (space, "#NEXUS BEGIN TREES; TREE t = [&R] ((A,B),(C,D)); END;", NULL));
  assert (crpx_tree_space_is_rooted (space));
  assert (crpx_tree_is_rooted (crpx_tree_space_get (space, 0)));
  crpx_tree_space_free (space);
  crpx_tree_free (tree);
  check_reading_policy ();
  check_collection_reading ();
  crpx_diagnostic_set_handler (previous.callback, previous.user_data);
  return 0;
}
