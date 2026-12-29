/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file tree_edit.h
 * \brief Optional sparse undo journals for exclusive edits of canonical trees.
 * Create an enabled handle to record reversible changes. While the edit is active
 * the handle borrows its tree exclusively. The journal belongs to this handle.
 *
 * The first write to a node stores its canonical ordered links, optional branch
 * value and original label pointer. Replaced labels stay owned by the journal
 * until commit frees them or rollback returns them to the tree. Open-addressed
 * lookup gives expected O(1) recording per node, with O(k) retained storage for
 * k touched nodes. A reserve failure precedes canonical writes. Resolution is
 * allocation-free O(k), and rollback restores root, node count, optional-array
 * presence and ordered fields while assigning a fresh monotonic revision.
 * Capacity reserved in the tree or journal may be retained after rollback.
 *
 * Reparent and SPR record affected list links. Reroot records its path and
 * adjacent child lists. Reroot-edge retains its existing transactional scratch
 * strategy. Stable node IDs carry all application annotations across edits.
 * Tree rearrangement terminology follows Semple and Steel (2003), Phylogenetics,
 * Oxford University Press. Use one handle at a time under caller synchronisation. */
#ifndef CURUPIXA_TREE_EDIT_H
#define CURUPIXA_TREE_EDIT_H
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_tree_edit crpx_tree_edit;
/*! Canonical ordered relationships, indexed by existing stable node IDs. */
typedef struct {
  crpx_node_id parent, first_child, next_sibling;
} crpx_tree_links;
enum {
  CRPX_TREE_CHANGE_TOPOLOGY = 1u,
  CRPX_TREE_CHANGE_LENGTH = 2u,
  CRPX_TREE_CHANGE_LABEL = 4u,
  CRPX_TREE_CHANGE_ROOT = 8u,
  CRPX_TREE_CHANGE_NODE_COUNT = 16u
};
typedef struct {
  crpx_node_id node;
  uint32_t categories;
} crpx_tree_node_change;
/*! Borrowed conservative changes relative to begin(). Repeated changes share
 * one node entry. old_revision is that baseline, new_revision the current tree
 * revision including rollback. Nodes added then rolled back may exceed the
 * current node count, indicated by NODE_COUNT. Arrays last until reserve(),
 * the next mutator, begin() or free(). Keep the tree alive while using them. */
typedef struct {
  const crpx_tree *tree;
  uint64_t old_revision, new_revision;
  uint32_t categories;
  const crpx_tree_node_change *nodes;
  size_t count;
  bool rolled_back;
} crpx_tree_edit_record;
/*! enabled=false allocates only the handle; rollback/changes return UNSUPPORTED.
 * begin/forward edits/commit remain usable. Journaling is opt-in. Freeing an
 * active enabled handle rolls it back; a disabled handle commits. The caller
 * keeps a bound tree alive until freeing the handle or beginning on another tree.
 * Constructors set *out=NULL on failure. */
crpx_status crpx_tree_edit_new (bool enabled, crpx_tree_edit **out);
void crpx_tree_edit_free (crpx_tree_edit *edit);
bool crpx_tree_edit_is_enabled (const crpx_tree_edit *edit);
bool crpx_tree_edit_is_active (const crpx_tree_edit *edit);
/* Borrow the tree associated with the most recent edit, or NULL before the first begin(). */
crpx_tree *crpx_tree_edit_get_tree (const crpx_tree_edit *edit);
size_t crpx_tree_edit_storage_size (const crpx_tree_edit *edit);
/* Reserve capacity for distinct changed nodes. Commit and rollback allocate nothing. */
crpx_status crpx_tree_edit_reserve (crpx_tree_edit *edit, size_t nodes);
crpx_status crpx_tree_edit_begin (crpx_tree_edit *edit, crpx_tree *tree);
crpx_status crpx_tree_edit_commit (crpx_tree_edit *edit);
crpx_status crpx_tree_edit_rollback (crpx_tree_edit *edit);
/* Query the active or most recently closed edit. A subsequent tree revision invalidates a closed record. */
crpx_status crpx_tree_edit_get_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record);

/* Mutation policies match tree.h. Direct legacy mutators on an actively edited
   tree are rejected. Wrappers reserve undo storage before writing; failure
   preserves the operation's tree state. Revisions never move backwards. */
crpx_status crpx_tree_edit_add_node (crpx_tree_edit *edit, crpx_node_id parent, crpx_node_id *node);
crpx_status crpx_tree_edit_set_label (crpx_tree_edit *edit, crpx_node_id node, const char *label);
crpx_status crpx_tree_edit_set_branch_length (crpx_tree_edit *edit, crpx_node_id node, double length);
crpx_status crpx_tree_edit_clear_branch_length (crpx_tree_edit *edit, crpx_node_id node);
crpx_status crpx_tree_edit_reparent (crpx_tree_edit *edit, crpx_node_id node, crpx_node_id parent);
crpx_status crpx_tree_edit_reroot (crpx_tree_edit *edit, crpx_node_id node);
crpx_status crpx_tree_edit_reroot_edge (crpx_tree_edit *edit, crpx_node_id child, double fraction,
                                       crpx_tree_edge_root_policy policy, crpx_node_id *root);
crpx_status crpx_tree_edit_swap_subtrees (crpx_tree_edit *edit, crpx_node_id first, crpx_node_id second);
crpx_status crpx_tree_edit_spr (crpx_tree_edit *edit, crpx_node_id prune, crpx_node_id regraft, double fraction);
/*! Replace relationships for a fixed node count, preserving node-attached
 * labels/lengths and exactly the same leaf IDs. Validate the full proposed tree
 * before writing. Only changed triples are journalled. O(nodes) validation scratch
 * is transient; retained undo storage is O(changed nodes). This supports
 * unrooted proposals with a fixed reference tip. */
crpx_status crpx_tree_edit_rewire (crpx_tree_edit *edit, const crpx_tree_links *links, size_t count,
                                  crpx_node_id root);
/* Parallel-array convenience form of rewire, with the same validation. */
crpx_status crpx_tree_edit_replace_topology (crpx_tree_edit *edit, crpx_node_id root,
                                            const crpx_node_id *parents, const crpx_node_id *first_children,
                                            const crpx_node_id *next_siblings, size_t count);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
bool crpx_tree_edit_enabled (const crpx_tree_edit *edit);
crpx_tree *crpx_tree_edit_tree (const crpx_tree_edit *edit);
crpx_status crpx_tree_edit_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record);

#ifdef __cplusplus
}
#endif
#endif
