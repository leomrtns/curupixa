# `<curupixa/tree_edit.h>`
Optional sparse undo journals for exclusive edits of canonical trees.

Include `<curupixa/tree_edit.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_tree_edit_add_node()`](#crpx_tree_edit_add_node), [`crpx_tree_edit_begin()`](#crpx_tree_edit_begin), [`crpx_tree_edit_changes()`](#crpx_tree_edit_changes), [`crpx_tree_edit_clear_branch_length()`](#crpx_tree_edit_clear_branch_length), [`crpx_tree_edit_commit()`](#crpx_tree_edit_commit), [`crpx_tree_edit_enabled()`](#crpx_tree_edit_enabled), [`crpx_tree_edit_free()`](#crpx_tree_edit_free), [`crpx_tree_edit_is_active()`](#crpx_tree_edit_is_active), [`crpx_tree_edit_new()`](#crpx_tree_edit_new), [`crpx_tree_edit_reparent()`](#crpx_tree_edit_reparent), [`crpx_tree_edit_replace_topology()`](#crpx_tree_edit_replace_topology), [`crpx_tree_edit_reroot()`](#crpx_tree_edit_reroot), [`crpx_tree_edit_reroot_edge()`](#crpx_tree_edit_reroot_edge), [`crpx_tree_edit_reserve()`](#crpx_tree_edit_reserve), [`crpx_tree_edit_rewire()`](#crpx_tree_edit_rewire), [`crpx_tree_edit_rollback()`](#crpx_tree_edit_rollback), [`crpx_tree_edit_set_branch_length()`](#crpx_tree_edit_set_branch_length), [`crpx_tree_edit_set_label()`](#crpx_tree_edit_set_label), [`crpx_tree_edit_spr()`](#crpx_tree_edit_spr), [`crpx_tree_edit_storage_size()`](#crpx_tree_edit_storage_size), [`crpx_tree_edit_swap_subtrees()`](#crpx_tree_edit_swap_subtrees), [`crpx_tree_edit_tree()`](#crpx_tree_edit_tree).
### crpx_tree_edit_add_node
Mutation policies match tree.h. Direct legacy mutators on an actively edited tree are rejected. Wrappers reserve undo storage before writing; failure preserves the operation's tree state. Revisions never move backwards.

```c
crpx_status crpx_tree_edit_add_node (crpx_tree_edit *edit, crpx_node_id parent, crpx_node_id *node);
```
### crpx_tree_edit_begin
```c
crpx_status crpx_tree_edit_begin (crpx_tree_edit *edit, crpx_tree *tree);
```
### crpx_tree_edit_changes
```c
crpx_status crpx_tree_edit_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record);
```
### crpx_tree_edit_clear_branch_length
```c
crpx_status crpx_tree_edit_clear_branch_length (crpx_tree_edit *edit, crpx_node_id node);
```
### crpx_tree_edit_commit
```c
crpx_status crpx_tree_edit_commit (crpx_tree_edit *edit);
```
### crpx_tree_edit_enabled
```c
bool crpx_tree_edit_enabled (const crpx_tree_edit *edit);
```
### crpx_tree_edit_free
```c
void crpx_tree_edit_free (crpx_tree_edit *edit);
```
### crpx_tree_edit_is_active
```c
bool crpx_tree_edit_is_active (const crpx_tree_edit *edit);
```
### crpx_tree_edit_new
enabled=false allocates only the handle; rollback/changes return UNSUPPORTED. begin/forward edits/commit remain usable. Journaling is opt-in. Freeing an active enabled handle rolls it back; a disabled handle commits. The caller keeps a bound tree alive until freeing the handle or beginning on another tree. Constructors set *out=NULL on failure.

```c
crpx_status crpx_tree_edit_new (bool enabled, crpx_tree_edit **out);
```
### crpx_tree_edit_reparent
```c
crpx_status crpx_tree_edit_reparent (crpx_tree_edit *edit, crpx_node_id node, crpx_node_id parent);
```
### crpx_tree_edit_replace_topology
Parallel-array convenience form of rewire, with the same validation.

```c
crpx_status crpx_tree_edit_replace_topology (crpx_tree_edit *edit, crpx_node_id root,
                                            const crpx_node_id *parents, const crpx_node_id *first_children,
                                            const crpx_node_id *next_siblings, size_t count);
```
### crpx_tree_edit_reroot
```c
crpx_status crpx_tree_edit_reroot (crpx_tree_edit *edit, crpx_node_id node);
```
### crpx_tree_edit_reroot_edge
```c
crpx_status crpx_tree_edit_reroot_edge (crpx_tree_edit *edit, crpx_node_id child, double fraction,
                                       crpx_tree_edge_root_policy policy, crpx_node_id *root);
```
### crpx_tree_edit_reserve
Reserve capacity for distinct changed nodes. Commit and rollback allocate nothing.

```c
crpx_status crpx_tree_edit_reserve (crpx_tree_edit *edit, size_t nodes);
```
### crpx_tree_edit_rewire
Replace relationships for a fixed node count, preserving node-attached labels/lengths and exactly the same leaf IDs. Validate the full proposed tree before writing. Only changed triples are journaled. O(nodes) validation scratch is transient; retained undo storage is O(changed nodes). This supports topology-only bridges and anchored unrooted proposals.

```c
crpx_status crpx_tree_edit_rewire (crpx_tree_edit *edit, const crpx_tree_links *links, size_t count,
                                  crpx_node_id root);
```
### crpx_tree_edit_rollback
```c
crpx_status crpx_tree_edit_rollback (crpx_tree_edit *edit);
```
### crpx_tree_edit_set_branch_length
```c
crpx_status crpx_tree_edit_set_branch_length (crpx_tree_edit *edit, crpx_node_id node, double length);
```
### crpx_tree_edit_set_label
```c
crpx_status crpx_tree_edit_set_label (crpx_tree_edit *edit, crpx_node_id node, const char *label);
```
### crpx_tree_edit_spr
```c
crpx_status crpx_tree_edit_spr (crpx_tree_edit *edit, crpx_node_id prune, crpx_node_id regraft, double fraction);
```
### crpx_tree_edit_storage_size
```c
size_t crpx_tree_edit_storage_size (const crpx_tree_edit *edit);
```
### crpx_tree_edit_swap_subtrees
```c
crpx_status crpx_tree_edit_swap_subtrees (crpx_tree_edit *edit, crpx_node_id first, crpx_node_id second);
```
### crpx_tree_edit_tree
```c
crpx_tree *crpx_tree_edit_tree (const crpx_tree_edit *edit);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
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
bool crpx_tree_edit_enabled (const crpx_tree_edit *edit);
bool crpx_tree_edit_is_active (const crpx_tree_edit *edit);
crpx_tree *crpx_tree_edit_tree (const crpx_tree_edit *edit);
size_t crpx_tree_edit_storage_size (const crpx_tree_edit *edit);
/* Reserve capacity for distinct changed nodes. Commit and rollback allocate nothing. */
crpx_status crpx_tree_edit_reserve (crpx_tree_edit *edit, size_t nodes);
crpx_status crpx_tree_edit_begin (crpx_tree_edit *edit, crpx_tree *tree);
crpx_status crpx_tree_edit_commit (crpx_tree_edit *edit);
crpx_status crpx_tree_edit_rollback (crpx_tree_edit *edit);
crpx_status crpx_tree_edit_changes (const crpx_tree_edit *edit, crpx_tree_edit_record *record);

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
 * before writing. Only changed triples are journaled. O(nodes) validation scratch
 * is transient; retained undo storage is O(changed nodes). This supports
 * topology-only bridges and anchored unrooted proposals. */
crpx_status crpx_tree_edit_rewire (crpx_tree_edit *edit, const crpx_tree_links *links, size_t count,
                                  crpx_node_id root);
/* Parallel-array convenience form of rewire, with the same validation. */
crpx_status crpx_tree_edit_replace_topology (crpx_tree_edit *edit, crpx_node_id root,
                                            const crpx_node_id *parents, const crpx_node_id *first_children,
                                            const crpx_node_id *next_siblings, size_t count);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
