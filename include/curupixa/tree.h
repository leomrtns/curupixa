/* SPDX-License-Identifier: MIT
 * Copyright (C) 2022-today Leonardo de Oliveira Martins
 * General-purpose tree operations reimplemented from biomcmc-lib's topology and Newick modules. */
/*! \file tree.h
   \brief Construct, traverse and rearrange trees with optional labels and branch lengths; analyses use separate workspaces. */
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
   Close the edit before destruction. During an edit crpx_tree_free() reports INVALID_ARGUMENT
   through the status callback and leaves the tree allocated. */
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
   path edges and shifts their lengths; the old root's stem follows the new root. When a partly measured tree changes from unrooted to rooted,
   a missing half at its old binary root receives half a unit before reorientation. A tip target or a unary old root is rejected to
   preserve the leaf/taxon set. Rerooting may create a polytomy at the new root and a unary node at the previous root. */
crpx_status crpx_tree_reparent (crpx_tree *tree, crpx_node_id node, crpx_node_id parent);
crpx_status crpx_tree_reroot (crpx_tree *tree, crpx_node_id node);
typedef enum { CRPX_TREE_REUSE_BINARY_ROOT, CRPX_TREE_KEEP_OLD_ROOT } crpx_tree_edge_root_policy;
/* Root inside child's incoming edge, fraction measured from its parent in [0,1]. REUSE_BINARY_ROOT suppresses the old binary root and
   reuses its ID, preserving node count. KEEP_OLD_ROOT appends one node and preserves the old vertex, which may become unary. Existing IDs
   and labels remain attached to their nodes; reusing the artificial root moves its label with it. Reassess support metadata. Root stem
   follows the new root. Unary old-root chains return UNSUPPORTED; no nodes/labels are silently deleted. End fractions still insert a binary
   root with a zero edge when its length is known; use reroot() for an existing vertex. Zero edges and missing/signed lengths are supported;
   in a partly annotated tree, missing segments affected by splitting or joining receive the unit fallback with a warning.
   Trees with no measured edges retain missing annotations. Pairwise distances using that fallback are preserved on partly measured trees. No reference-counted node pointers exist: arrays may move,
   but stable IDs survive. Transactional O(nodes) scratch (proportional to reserved capacity) protects the original tree on error; outputs
   change only on success. */
crpx_status crpx_tree_reroot_edge (crpx_tree *tree, crpx_node_id child, double fraction,
                                   crpx_tree_edge_root_policy policy, crpx_node_id *root);
/* Exchange disjoint non-root subtrees. Node-attached lengths/labels follow the exchanged nodes. Siblings yield a no-op because unordered
   topology is unchanged. */
crpx_status crpx_tree_swap_subtrees (crpx_tree *tree, crpx_node_id first, crpx_node_id second);
/* Rooted binary SPR reuses prune's parent as the new graft node. regraft identifies the edge above a node outside the pruned subtree;
   graft_fraction splits that edge between the graft and regraft. Suppression adds the old parent/sister edge lengths, preserving paths
   amongst retained leaves. On partly measured trees, missing segments used in sums or subdivisions receive unit lengths with a warning.
   When the storage root of an unrooted tree moves, its unit metric is completed before changing the two half edges. At a root graft, the new edge to the old root has length zero; the stem
   follows the new root. Regrafting onto prune's parent/sister is rejected. Internal labels remain node-attached; callers must reassess
   support values after rearrangement. */
crpx_status crpx_tree_spr (crpx_tree *tree, crpx_node_id prune, crpx_node_id regraft, double graft_fraction);
/* Set a label by copying its text. Pass NULL to remove it. A lookup returns a borrowed pointer,
   or NULL for an unlabelled or invalid node. Copy the text before editing the label or freeing the tree. */
crpx_status crpx_tree_set_label (crpx_tree *tree, crpx_node_id node, const char *label);
const char *crpx_tree_get_label (const crpx_tree *tree, crpx_node_id node);
/* Branch lengths may be any finite value. Missing lengths return CRPX_ERROR_NOT_FOUND. On failure, output arguments remain unchanged,
   except constructor outputs which become NULL. */
crpx_status crpx_tree_set_branch_length (crpx_tree *tree, crpx_node_id node, double length);
crpx_status crpx_tree_clear_branch_length (crpx_tree *tree, crpx_node_id node);
crpx_status crpx_tree_get_branch_length (const crpx_tree *tree, crpx_node_id node, double *length);
/* Read an optional annotation without treating absence as an error: return fallback for an absent edge, otherwise its stored value.
   fallback may be NaN to retain missingness, or finite to explicitly impute a value. Invalid nodes/pointers/infinite fallback are errors. */
crpx_status crpx_tree_get_branch_length_or (const crpx_tree *tree, crpx_node_id node, double fallback, double *length);
/* True if any stored length is present, including a root stem. Check all required edges separately. */
bool crpx_tree_has_branch_lengths (const crpx_tree *tree);
/*! Stored incoming edges, excluding the root stem. The extrema include observed zeros and signed
   estimates. Both are NaN when present is zero. O(nodes) time, constant space. */
typedef struct {
  size_t present, missing;
  double minimum, maximum;
} crpx_branch_length_range;
crpx_status crpx_tree_get_branch_length_range (const crpx_tree *tree, crpx_branch_length_range *range);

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
crpx_status crpx_tree_new_from_newick (const char *newick, crpx_tree **result, size_t *error_offset);
/* As crpx_tree_new_from_newick(), using the supplied reading policy. Explicit ROOTED/UNROOTED policies avoid the default-assumption warning. Conflicting
   declarations return INVALID_ARGUMENT at the conflicting comment offset. All failures set *result=NULL; successful results are owned. */
crpx_status crpx_tree_new_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting,
                                                    crpx_tree **result, size_t *error_offset);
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

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
const char *crpx_tree_label (const crpx_tree *tree, crpx_node_id node);
crpx_status crpx_tree_branch_length (const crpx_tree *tree, crpx_node_id node, double *length);
crpx_status crpx_tree_branch_length_or (const crpx_tree *tree, crpx_node_id node, double fallback, double *length);
crpx_status crpx_tree_from_newick (const char *newick, crpx_tree **result, size_t *error_offset);
crpx_status crpx_tree_from_newick_with_rooting (const char *newick, crpx_tree_read_rooting rooting, crpx_tree **result,
                                                size_t *error_offset);

#ifdef __cplusplus
}
#endif
#endif
