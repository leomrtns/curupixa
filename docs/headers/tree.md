# `<curupixa/tree.h>`
Construct, traverse and rearrange trees with optional labels and branch lengths; analyses use separate workspaces.

Include `<curupixa/tree.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`status.h`](status.md) | Included automatically. |
## Public functions
[`crpx_tree_add_node()`](#crpx_tree_add_node), [`crpx_tree_branch_length()`](#crpx_tree_branch_length), [`crpx_tree_builder_append()`](#crpx_tree_builder_append), [`crpx_tree_builder_free()`](#crpx_tree_builder_free), [`crpx_tree_builder_new()`](#crpx_tree_builder_new), [`crpx_tree_builder_reset()`](#crpx_tree_builder_reset), [`crpx_tree_builder_storage_size()`](#crpx_tree_builder_storage_size), [`crpx_tree_clear_branch_length()`](#crpx_tree_clear_branch_length), [`crpx_tree_clone()`](#crpx_tree_clone), [`crpx_tree_first_child()`](#crpx_tree_first_child), [`crpx_tree_free()`](#crpx_tree_free), [`crpx_tree_from_newick()`](#crpx_tree_from_newick), [`crpx_tree_from_newick_with_rooting()`](#crpx_tree_from_newick_with_rooting), [`crpx_tree_has_branch_lengths()`](#crpx_tree_has_branch_lengths), [`crpx_tree_is_rooted()`](#crpx_tree_is_rooted), [`crpx_tree_label()`](#crpx_tree_label), [`crpx_tree_leaf_count()`](#crpx_tree_leaf_count), [`crpx_tree_new()`](#crpx_tree_new), [`crpx_tree_next_sibling()`](#crpx_tree_next_sibling), [`crpx_tree_node_count()`](#crpx_tree_node_count), [`crpx_tree_parent()`](#crpx_tree_parent), [`crpx_tree_reparent()`](#crpx_tree_reparent), [`crpx_tree_require_rooted()`](#crpx_tree_require_rooted), [`crpx_tree_reroot()`](#crpx_tree_reroot), [`crpx_tree_reroot_edge()`](#crpx_tree_reroot_edge), [`crpx_tree_reserve()`](#crpx_tree_reserve), [`crpx_tree_revision()`](#crpx_tree_revision), [`crpx_tree_root()`](#crpx_tree_root), [`crpx_tree_set_branch_length()`](#crpx_tree_set_branch_length), [`crpx_tree_set_label()`](#crpx_tree_set_label), [`crpx_tree_set_rooted()`](#crpx_tree_set_rooted), [`crpx_tree_spr()`](#crpx_tree_spr), [`crpx_tree_storage_size()`](#crpx_tree_storage_size), [`crpx_tree_string_free()`](#crpx_tree_string_free), [`crpx_tree_swap_subtrees()`](#crpx_tree_swap_subtrees), [`crpx_tree_to_newick()`](#crpx_tree_to_newick), [`crpx_tree_unroot()`](#crpx_tree_unroot), [`crpx_tree_validate()`](#crpx_tree_validate), [`crpx_tree_validate_policy()`](#crpx_tree_validate_policy), [`crpx_tree_workspace_depth()`](#crpx_tree_workspace_depth), [`crpx_tree_workspace_free()`](#crpx_tree_workspace_free), [`crpx_tree_workspace_get_updated()`](#crpx_tree_workspace_get_updated), [`crpx_tree_workspace_is_current()`](#crpx_tree_workspace_is_current), [`crpx_tree_workspace_new()`](#crpx_tree_workspace_new), [`crpx_tree_workspace_node_count()`](#crpx_tree_workspace_node_count), [`crpx_tree_workspace_postorder()`](#crpx_tree_workspace_postorder), [`crpx_tree_workspace_preorder()`](#crpx_tree_workspace_preorder), [`crpx_tree_workspace_refresh()`](#crpx_tree_workspace_refresh), [`crpx_tree_workspace_reset()`](#crpx_tree_workspace_reset), [`crpx_tree_workspace_set_updated()`](#crpx_tree_workspace_set_updated), [`crpx_tree_workspace_sisters()`](#crpx_tree_workspace_sisters), [`crpx_tree_workspace_storage_size()`](#crpx_tree_workspace_storage_size).
### crpx_tree_add_node
The first node uses parent=CRPX_NODE_NONE. Later nodes are appended to a parent's child list. Appending costs O(number of existing children); Newick construction remains O(number of nodes).

```c
crpx_status crpx_tree_add_node (crpx_tree *tree, crpx_node_id parent, crpx_node_id *result);
```
### crpx_tree_branch_length
```c
crpx_status crpx_tree_branch_length (const crpx_tree *tree, crpx_node_id node, double *length);
```
### crpx_tree_builder_append
```c
crpx_status crpx_tree_builder_append (crpx_tree_builder *builder, crpx_tree *tree, crpx_node_id parent,
                                      crpx_node_id *result);
```
### crpx_tree_builder_free
```c
void crpx_tree_builder_free (crpx_tree_builder *builder);
```
### crpx_tree_builder_new
Optional tail cache for bulk construction: O(nodes) initial/topology refresh, then amortised O(1) ordered appends, including wide polytomies. No tails are added to the backbone. External topology edits invalidate the cache safely; setting labels/lengths between appends preserves the constant-time tail path. The builder borrows its last tree: reset/rebind/free before destroying it. Reset drops that identity while retaining capacity; use one builder per worker.

```c
crpx_status crpx_tree_builder_new (crpx_tree_builder **result);
```
### crpx_tree_builder_reset
```c
void crpx_tree_builder_reset (crpx_tree_builder *builder);
```
### crpx_tree_builder_storage_size
```c
size_t crpx_tree_builder_storage_size (const crpx_tree_builder *builder);
```
### crpx_tree_clear_branch_length
```c
crpx_status crpx_tree_clear_branch_length (crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_clone
```c
crpx_status crpx_tree_clone (const crpx_tree *tree, crpx_tree **result);
```
### crpx_tree_first_child
```c
crpx_node_id crpx_tree_first_child (const crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_free
```c
void crpx_tree_free (crpx_tree *tree);
```
### crpx_tree_from_newick
Parse exactly one semicolon-terminated Newick tree. Supports polytomies, unary nodes, unnamed nodes, internal labels, nested bracket comments and single-quoted labels with doubled quotes. Rooting declarations are read; other comments are skipped. Unannotated trees default rooted regardless of root degree; this does not resolve polytomies. Underscores are preserved. Error offsets are zero-based byte positions. Numbers use a decimal point irrespective of the process locale. Parsing/writing use iterative traversal. An unannotated successful parse emits a WARNING explaining the rooted default. Construction takes O(input bytes + nodes) time and O(nodes) memory.

```c
crpx_status crpx_tree_from_newick (const char *newick, crpx_tree **result, size_t *error_offset);
```
### crpx_tree_from_newick_with_rooting
As from_newick, using the supplied reading policy. Explicit ROOTED/UNROOTED policies avoid the default-assumption warning. Conflicting declarations return INVALID_ARGUMENT at the conflicting comment offset. All failures set *result=NULL; successful results are owned.

```c
crpx_status crpx_tree_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting, crpx_tree **result,
                                                size_t *error_offset);
```
### crpx_tree_has_branch_lengths
Side-effect-free presence query, including a present root stem.

```c
bool crpx_tree_has_branch_lengths (const crpx_tree *tree);
```
### crpx_tree_is_rooted
Logical rootedness defaults to true: the supplied storage root is interpreted as the root unless explicitly declared otherwise. This input convention does not establish biological ancestry. Unrooted algorithms may ignore its location. Changing the flag invalidates prepared analyses through revision().

```c
bool crpx_tree_is_rooted (const crpx_tree *tree);
```
### crpx_tree_label
```c
const char *crpx_tree_label (const crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_leaf_count
```c
size_t crpx_tree_leaf_count (const crpx_tree *tree);
```
### crpx_tree_new
An empty tree has no root. Node indices remain stable for the lifetime of a tree. All allocation failures return a status; destruction accepts NULL. Trees own their labels and branch lengths. No global context is required. A read-only tree may be shared by threads; mutation and destruction require caller synchronisation. An active optional tree_edit handle requires its explicit mutation wrappers. Close that edit before destruction; free() reports INVALID_ARGUMENT and retains an actively edited tree.

```c
crpx_status crpx_tree_new (crpx_tree **result);
```
### crpx_tree_next_sibling
```c
crpx_node_id crpx_tree_next_sibling (const crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_node_count
```c
size_t crpx_tree_node_count (const crpx_tree *tree);
```
### crpx_tree_parent
The relationship queries return CRPX_NODE_NONE for an absent relationship or invalid node.

```c
crpx_node_id crpx_tree_parent (const crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_reparent
Reparenting rejects cycles and moving the root. A node's branch length follows its incoming edge. Rerooting at an internal node reverses path edges and shifts their lengths; the old root's stem length follows the new root. A tip target or a unary old root is rejected to preserve the leaf/taxon set. Rerooting may create a polytomy at the new root and a unary node at the previous root.

```c
crpx_status crpx_tree_reparent (crpx_tree *tree, crpx_node_id node, crpx_node_id parent);
```
### crpx_tree_require_rooted
Return UNSUPPORTED and emit an explanatory error diagnostic unless logically rooted.

```c
crpx_status crpx_tree_require_rooted (const crpx_tree *tree);
```
### crpx_tree_reroot
```c
crpx_status crpx_tree_reroot (crpx_tree *tree, crpx_node_id node);
```
### crpx_tree_reroot_edge
Root inside child's incoming edge, fraction measured from its parent in [0,1]. REUSE_BINARY_ROOT suppresses the old binary root and reuses its ID, preserving node count. KEEP_OLD_ROOT appends one node and preserves the old vertex, which may become unary. Existing IDs and labels remain attached to their nodes; reusing the artificial root moves its label with it. Reassess support metadata. Root stem follows the new root. Unary old-root chains return UNSUPPORTED; no nodes/labels are silently deleted. End fractions still insert a binary root with a zero edge when its length is known; use reroot() for an existing vertex. Zero edges and missing/signed lengths are supported; missing sums stay missing. Every taxon and pairwise path length is preserved. No reference-counted node pointers exist: arrays may move, but stable IDs survive. Transactional O(nodes) scratch (proportional to reserved capacity) protects the original tree on error; outputs change only on success.

```c
crpx_status crpx_tree_reroot_edge (crpx_tree *tree, crpx_node_id child, double fraction,
                                   crpx_tree_edge_root_policy policy, crpx_node_id *root);
```
### crpx_tree_reserve
```c
crpx_status crpx_tree_reserve (crpx_tree *tree, size_t capacity);
```
### crpx_tree_revision
```c
uint64_t crpx_tree_revision (const crpx_tree *tree);
```
### crpx_tree_root
```c
crpx_node_id crpx_tree_root (const crpx_tree *tree);
```
### crpx_tree_set_branch_length
Branch lengths may be any finite value. Missing lengths return CRPX_ERROR_NOT_FOUND. On failure, output arguments remain unchanged, except constructor outputs which become NULL.

```c
crpx_status crpx_tree_set_branch_length (crpx_tree *tree, crpx_node_id node, double length);
```
### crpx_tree_set_label
```c
crpx_status crpx_tree_set_label (crpx_tree *tree, crpx_node_id node, const char *label);
```
### crpx_tree_set_rooted
```c
crpx_status crpx_tree_set_rooted (crpx_tree *tree, bool rooted);
```
### crpx_tree_spr
Rooted binary SPR reuses prune's parent as the new graft node. regraft identifies the edge above a node outside the pruned subtree; graft_fraction splits that edge between the graft and regraft. Suppression adds the old parent/sister edge lengths, preserving paths amongst retained leaves. Missing lengths propagate as missing. At a root graft, the new edge to the old root has length zero; the stem follows the new root. Regrafting onto prune's parent/sister is rejected. Internal labels remain node-attached; callers must reassess support values after rearrangement.

```c
crpx_status crpx_tree_spr (crpx_tree *tree, crpx_node_id prune, crpx_node_id regraft, double graft_fraction);
```
### crpx_tree_storage_size
Includes owned capacities and strings, excluding allocator overhead.

```c
size_t crpx_tree_storage_size (const crpx_tree *tree);
```
### crpx_tree_string_free
```c
void crpx_tree_string_free (char *string);
```
### crpx_tree_swap_subtrees
Exchange disjoint non-root subtrees. Node-attached lengths/labels follow the exchanged nodes. Siblings yield a no-op because unordered topology is unchanged.

```c
crpx_status crpx_tree_swap_subtrees (crpx_tree *tree, crpx_node_id first, crpx_node_id second);
```
### crpx_tree_to_newick
```c
crpx_status crpx_tree_to_newick (const crpx_tree *tree, char **result);
```
### crpx_tree_unroot
Explicitly discard rooted interpretation without changing nodes, IDs, edge lengths or traversal orientation. Unrooted calculations suppress an artificial degree-two storage root when necessary; keeping that vertex preserves existing node references. This is O(1), emits INFO when the flag changes and is idempotent. As with set_rooted(), an active edit must be closed first.

```c
crpx_status crpx_tree_unroot (crpx_tree *tree);
```
### crpx_tree_validate
```c
crpx_status crpx_tree_validate (const crpx_tree *tree);
```
### crpx_tree_validate_policy
Operation-specific policy layered over structural validation. Unique tips also require nonempty names. Sign checks inspect present lengths; COMPLETE separately requires lengths. The root stem is excluded unless INCLUDE_ROOT_STEM is set. BINARY permits a one-tip tree and otherwise requires exactly two children per internal vertex (UNSUPPORTED on unary/polytomous trees). No inputs are retained.

```c
crpx_status crpx_tree_validate_policy (const crpx_tree *tree, uint32_t requirements);
```
### crpx_tree_workspace_depth
```c
const uint32_t *crpx_tree_workspace_depth (const crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_free
```c
void crpx_tree_workspace_free (crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_get_updated
```c
crpx_status crpx_tree_workspace_get_updated (const crpx_tree_workspace *workspace, const crpx_tree *tree,
                                             crpx_node_id node, uint8_t *flags);
```
### crpx_tree_workspace_is_current
```c
bool crpx_tree_workspace_is_current (const crpx_tree_workspace *workspace, const crpx_tree *tree);
```
### crpx_tree_workspace_new
Workspaces are separate, caller-owned analysis add-ons. Use one per concurrent analysis/thread. Refresh computes selected arrays and clears update flags after any tree revision; a no-op refresh preserves flags. Arrays are indexed by stable node ID, except preorder/postorder which contain IDs. A sister is defined only for a node with exactly one sibling; polytomies yield CRPX_NODE_NONE. Retain the bound tree until destroying or refreshing the workspace against a different live tree.

```c
crpx_status crpx_tree_workspace_new (uint32_t features, crpx_tree_workspace **result);
```
### crpx_tree_workspace_node_count
```c
size_t crpx_tree_workspace_node_count (const crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_postorder
```c
const crpx_node_id *crpx_tree_workspace_postorder (const crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_preorder
```c
const crpx_node_id *crpx_tree_workspace_preorder (const crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_refresh
```c
crpx_status crpx_tree_workspace_refresh (crpx_tree_workspace *workspace, const crpx_tree *tree);
```
### crpx_tree_workspace_reset
Release the borrowed tree identity while retaining allocated arrays for reuse. Call before freeing a bound tree if the workspace must survive; it then reports zero nodes and requires refresh.

```c
void crpx_tree_workspace_reset (crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_set_updated
```c
crpx_status crpx_tree_workspace_set_updated (crpx_tree_workspace *workspace, const crpx_tree *tree, crpx_node_id node,
                                             uint8_t flags);
```
### crpx_tree_workspace_sisters
```c
const crpx_node_id *crpx_tree_workspace_sisters (const crpx_tree_workspace *workspace);
```
### crpx_tree_workspace_storage_size
Retained object and array capacity, excluding allocator overhead.

```c
size_t crpx_tree_workspace_storage_size (const crpx_tree_workspace *workspace);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CRPX_TREE_H
#define CRPX_TREE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "status.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef uint32_t crpx_node_id;
#define CRPX_NODE_NONE UINT32_MAX
typedef struct crpx_tree crpx_tree;
typedef crpx_tree *crpx_tree_t;
typedef struct crpx_tree_workspace crpx_tree_workspace;
typedef struct crpx_tree_builder crpx_tree_builder;

/* An empty tree has no root. Node indices remain stable for the lifetime of a tree. All allocation failures return a status; destruction
   accepts NULL. Trees own their labels and branch lengths. No global context is required. A read-only tree may be shared by threads;
   mutation and destruction require caller synchronisation. An active optional tree_edit handle requires its explicit mutation wrappers.
   Close that edit before destruction; free() reports INVALID_ARGUMENT and retains an actively edited tree. */
crpx_status crpx_tree_new (crpx_tree **result);
void crpx_tree_free (crpx_tree *tree);
crpx_status crpx_tree_clone (const crpx_tree *tree, crpx_tree **result);
crpx_status crpx_tree_reserve (crpx_tree *tree, size_t capacity);
/* The first node uses parent=CRPX_NODE_NONE. Later nodes are appended to a parent's child list. Appending costs O(number of existing
   children); Newick construction remains O(number of nodes). */
crpx_status crpx_tree_add_node (crpx_tree *tree, crpx_node_id parent, crpx_node_id *result);
/* Optional tail cache for bulk construction: O(nodes) initial/topology refresh, then amortised O(1) ordered appends, including wide
   polytomies. No tails are added to the backbone. External topology edits invalidate the cache safely; setting labels/lengths between
   appends preserves the constant-time tail path. The builder borrows its last tree: reset/rebind/free before destroying it. Reset drops
   that identity while retaining capacity; use one builder per worker. */
crpx_status crpx_tree_builder_new (crpx_tree_builder **result);
void crpx_tree_builder_free (crpx_tree_builder *builder);
void crpx_tree_builder_reset (crpx_tree_builder *builder);
size_t crpx_tree_builder_storage_size (const crpx_tree_builder *builder);
crpx_status crpx_tree_builder_append (crpx_tree_builder *builder, crpx_tree *tree, crpx_node_id parent,
                                      crpx_node_id *result);
size_t crpx_tree_node_count (const crpx_tree *tree);
size_t crpx_tree_leaf_count (const crpx_tree *tree);
crpx_node_id crpx_tree_root (const crpx_tree *tree);
/* Logical rootedness defaults to true: the supplied storage root is interpreted as the root unless explicitly declared otherwise. This
   input convention does not establish biological ancestry. Unrooted algorithms may ignore its location. Changing the flag invalidates
   prepared analyses through revision(). */
bool crpx_tree_is_rooted (const crpx_tree *tree);
crpx_status crpx_tree_set_rooted (crpx_tree *tree, bool rooted);
/* Explicitly discard rooted interpretation without changing nodes, IDs, edge lengths or traversal orientation. Unrooted calculations
   suppress an artificial degree-two storage root when necessary; keeping that vertex preserves existing node references. This is O(1),
   emits INFO when the flag changes and is idempotent. As with set_rooted(), an active edit must be closed first. */
crpx_status crpx_tree_unroot (crpx_tree *tree);
/* Return UNSUPPORTED and emit an explanatory error diagnostic unless logically rooted. */
crpx_status crpx_tree_require_rooted (const crpx_tree *tree);
/* The relationship queries return CRPX_NODE_NONE for an absent relationship or invalid node. */
crpx_node_id crpx_tree_parent (const crpx_tree *tree, crpx_node_id node);
crpx_node_id crpx_tree_first_child (const crpx_tree *tree, crpx_node_id node);
crpx_node_id crpx_tree_next_sibling (const crpx_tree *tree, crpx_node_id node);
uint64_t crpx_tree_revision (const crpx_tree *tree);
/* Includes owned capacities and strings, excluding allocator overhead. */
size_t crpx_tree_storage_size (const crpx_tree *tree);
crpx_status crpx_tree_validate (const crpx_tree *tree);
enum {
  CRPX_TREE_REQUIRE_NAMED_TIPS = 1u,
  CRPX_TREE_REQUIRE_UNIQUE_TIPS = 2u,
  CRPX_TREE_REQUIRE_COMPLETE_LENGTHS = 4u,
  CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS = 8u,
  CRPX_TREE_REQUIRE_POSITIVE_LENGTHS = 16u,
  CRPX_TREE_INCLUDE_ROOT_STEM = 32u,
  CRPX_TREE_REQUIRE_BINARY = 64u,
  CRPX_TREE_REQUIRE_ROOTED = 128u
};
/* Operation-specific policy layered over structural validation. Unique tips also require nonempty names. Sign checks inspect present
   lengths; COMPLETE separately requires lengths. The root stem is excluded unless INCLUDE_ROOT_STEM is set. BINARY permits a one-tip tree
   and otherwise requires exactly two children per internal vertex (UNSUPPORTED on unary/polytomous trees). No inputs are retained. */
crpx_status crpx_tree_validate_policy (const crpx_tree *tree, uint32_t requirements);
/* Reparenting rejects cycles and moving the root. A node's branch length follows its incoming edge. Rerooting at an internal node reverses
   path edges and shifts their lengths; the old root's stem length follows the new root. A tip target or a unary old root is rejected to
   preserve the leaf/taxon set. Rerooting may create a polytomy at the new root and a unary node at the previous root. */
crpx_status crpx_tree_reparent (crpx_tree *tree, crpx_node_id node, crpx_node_id parent);
crpx_status crpx_tree_reroot (crpx_tree *tree, crpx_node_id node);
typedef enum { CRPX_TREE_REUSE_BINARY_ROOT, CRPX_TREE_KEEP_OLD_ROOT } crpx_tree_edge_root_policy;
/* Root inside child's incoming edge, fraction measured from its parent in [0,1]. REUSE_BINARY_ROOT suppresses the old binary root and
   reuses its ID, preserving node count. KEEP_OLD_ROOT appends one node and preserves the old vertex, which may become unary. Existing IDs
   and labels remain attached to their nodes; reusing the artificial root moves its label with it. Reassess support metadata. Root stem
   follows the new root. Unary old-root chains return UNSUPPORTED; no nodes/labels are silently deleted. End fractions still insert a binary
   root with a zero edge when its length is known; use reroot() for an existing vertex. Zero edges and missing/signed lengths are supported;
   missing sums stay missing. Every taxon and pairwise path length is preserved. No reference-counted node pointers exist: arrays may move,
   but stable IDs survive. Transactional O(nodes) scratch (proportional to reserved capacity) protects the original tree on error; outputs
   change only on success. */
crpx_status crpx_tree_reroot_edge (crpx_tree *tree, crpx_node_id child, double fraction,
                                   crpx_tree_edge_root_policy policy, crpx_node_id *root);
/* Exchange disjoint non-root subtrees. Node-attached lengths/labels follow the exchanged nodes. Siblings yield a no-op because unordered
   topology is unchanged. */
crpx_status crpx_tree_swap_subtrees (crpx_tree *tree, crpx_node_id first, crpx_node_id second);
/* Rooted binary SPR reuses prune's parent as the new graft node. regraft identifies the edge above a node outside the pruned subtree;
   graft_fraction splits that edge between the graft and regraft. Suppression adds the old parent/sister edge lengths, preserving paths
   amongst retained leaves. Missing lengths propagate as missing. At a root graft, the new edge to the old root has length zero; the stem
   follows the new root. Regrafting onto prune's parent/sister is rejected. Internal labels remain node-attached; callers must reassess
   support values after rearrangement. */
crpx_status crpx_tree_spr (crpx_tree *tree, crpx_node_id prune, crpx_node_id regraft, double graft_fraction);
crpx_status crpx_tree_set_label (crpx_tree *tree, crpx_node_id node, const char *label);
const char *crpx_tree_label (const crpx_tree *tree, crpx_node_id node);
/* Branch lengths may be any finite value. Missing lengths return CRPX_ERROR_NOT_FOUND. On failure, output arguments remain unchanged,
   except constructor outputs which become NULL. */
crpx_status crpx_tree_set_branch_length (crpx_tree *tree, crpx_node_id node, double length);
crpx_status crpx_tree_clear_branch_length (crpx_tree *tree, crpx_node_id node);
crpx_status crpx_tree_branch_length (const crpx_tree *tree, crpx_node_id node, double *length);
/* Side-effect-free presence query, including a present root stem. */
bool crpx_tree_has_branch_lengths (const crpx_tree *tree);

/* Reading policy only; tree objects continue to expose a single logical-rootedness boolean. FROM_INPUT honours an explicit leading
   [R]/[&R]/[U]/[&U] declaration and otherwise defaults rooted, including multifurcating roots. ROOTED/UNROOTED declare the input context
   without requiring annotation edits. A contradictory annotation is an error, rather than a silently discarded declaration. */
typedef enum {
  CRPX_TREE_ROOTING_FROM_INPUT = 0,
  CRPX_TREE_ROOTING_ROOTED,
  CRPX_TREE_ROOTING_UNROOTED
} crpx_tree_read_rooting;

/* Parse exactly one semicolon-terminated Newick tree. Supports polytomies, unary nodes, unnamed nodes, internal labels, nested bracket
   comments and single-quoted labels with doubled quotes. Rooting declarations are read; other comments are skipped. Unannotated trees
   default rooted regardless of root degree; this does not resolve polytomies. Underscores are preserved. Error offsets are zero-based byte
   positions. Numbers use a decimal point irrespective of the process locale. Parsing/writing use iterative traversal. An unannotated
   successful parse emits a WARNING explaining the rooted default. Construction takes O(input bytes + nodes) time and O(nodes) memory. */
crpx_status crpx_tree_from_newick (const char *newick, crpx_tree **result, size_t *error_offset);
/* As from_newick, using the supplied reading policy. Explicit ROOTED/UNROOTED policies avoid the default-assumption warning. Conflicting
   declarations return INVALID_ARGUMENT at the conflicting comment offset. All failures set *result=NULL; successful results are owned. */
crpx_status crpx_tree_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting, crpx_tree **result,
                                                size_t *error_offset);
crpx_status crpx_tree_to_newick (const crpx_tree *tree, char **result);
void crpx_tree_string_free (char *string);

enum {
  CRPX_TREE_WORKSPACE_TRAVERSAL = 1u,
  CRPX_TREE_WORKSPACE_DEPTH = 2u,
  CRPX_TREE_WORKSPACE_SISTERS = 4u,
  CRPX_TREE_WORKSPACE_UPDATED = 8u,
  CRPX_TREE_WORKSPACE_ALL = 15u
};
enum { CRPX_TREE_UPDATED_UP = 1u, CRPX_TREE_UPDATED_DOWN = 2u, CRPX_TREE_UPDATED_BOTH = 3u };

/* Workspaces are separate, caller-owned analysis add-ons. Use one per concurrent analysis/thread. Refresh computes selected arrays and
   clears update flags after any tree revision; a no-op refresh preserves flags. Arrays are indexed by stable node ID, except
   preorder/postorder which contain IDs. A sister is defined only for a node with exactly one sibling; polytomies yield CRPX_NODE_NONE.
   Retain the bound tree until destroying or refreshing the workspace against a different live tree. */
crpx_status crpx_tree_workspace_new (uint32_t features, crpx_tree_workspace **result);
void crpx_tree_workspace_free (crpx_tree_workspace *workspace);
/* Retained object and array capacity, excluding allocator overhead. */
size_t crpx_tree_workspace_storage_size (const crpx_tree_workspace *workspace);
/* Release the borrowed tree identity while retaining allocated arrays for reuse. Call before freeing a bound tree if the workspace must
   survive; it then reports zero nodes and requires refresh. */
void crpx_tree_workspace_reset (crpx_tree_workspace *workspace);
crpx_status crpx_tree_workspace_refresh (crpx_tree_workspace *workspace, const crpx_tree *tree);
bool crpx_tree_workspace_is_current (const crpx_tree_workspace *workspace, const crpx_tree *tree);
size_t crpx_tree_workspace_node_count (const crpx_tree_workspace *workspace);
const crpx_node_id *crpx_tree_workspace_preorder (const crpx_tree_workspace *workspace);
const crpx_node_id *crpx_tree_workspace_postorder (const crpx_tree_workspace *workspace);
const uint32_t *crpx_tree_workspace_depth (const crpx_tree_workspace *workspace);
const crpx_node_id *crpx_tree_workspace_sisters (const crpx_tree_workspace *workspace);
crpx_status crpx_tree_workspace_set_updated (crpx_tree_workspace *workspace, const crpx_tree *tree, crpx_node_id node,
                                             uint8_t flags);
crpx_status crpx_tree_workspace_get_updated (const crpx_tree_workspace *workspace, const crpx_tree *tree,
                                             crpx_node_id node, uint8_t *flags);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
