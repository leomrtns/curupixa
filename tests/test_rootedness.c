/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
#include "tree.h"
#include "tree_edit.h"
#include "newick_space.h"
#include "treespace_rooting.h"
#include <assert.h>
#include <stdlib.h>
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
int
main (void)
{
  crpx_diagnostic_handler previous = crpx_diagnostic_set_handler (message, NULL);
  crpx_tree *tree = NULL, *copy = NULL;
  OK (crpx_tree_from_newick ("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL));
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
  OK (crpx_tree_from_newick (text, &copy, NULL));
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
  OK (crpx_tree_space_add_newick (space, "((A,B),(C,D));((A,C),(B,D));", NULL));
  assert (!crpx_tree_space_is_rooted (space));
  assert (crpx_tree_space_add (space, tree, 1) == CRPX_ERROR_INVALID_ARGUMENT);
  assert (crpx_tree_space_size (space) == 2);
  OK (crpx_tree_space_root_compact (space, NULL, &rooted));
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
  crpx_diagnostic_set_handler (previous.callback, previous.user_data);
  return 0;
}
