# Trees and collections

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Start with the [first program](README.md#first-program) for one tree. A tree space is a collection in which each tree has a positive integer weight, typically the number of times it occurred in a sample. All trees in a collection must agree on whether to interpret the root biologically.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Read and check a tree](#logical-rootedness-and-downstream-migration) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_new_from_newick()`, `crpx_tree_validate_policy()` |
| [Names and edge lengths](#names-and-edge-lengths) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_get_label()`, `crpx_tree_get_branch_length_or()` |
| [Read a sample](#newick-and-nexus) | [newick_space.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/newick_space.h) | `crpx_tree_space_read_file()`, `crpx_tree_space_select_by_burnin_and_thinning()` |
| [Visit nodes](#traversal) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_workspace_refresh()`, `crpx_tree_workspace_postorder()` |
| [Query ancestors](#ancestry) | [ancestry_index.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ancestry_index.h), [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) | `crpx_tree_lca()`, `crpx_ancestry_index_new()`, `crpx_ancestry_index_lca()` |
| [Build a tree](#building-a-star) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_builder_append()` |
| [Change the root](rooting.md#rooting-inside-an-edge) | [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h), [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_root_mad()`, `crpx_tree_reroot_edge()` |

## Logical rootedness and downstream migration

Every stored tree has a top node from which you can visit its descendants. A separate flag records whether to interpret this node as the root of the evolutionary history. In plain Newick and NEXUS `TREE`, Curupixá assumes a rooted history unless told otherwise. This applies to both `((A,B),C)` with a binary root and `(A,B,C)` with a trifurcating root. If your source describes unrooted trees, declare that explicitly even when the top node has three children.

### Metadata and reading

Use `crpx_tree_is_rooted()` to inspect the flag and `crpx_tree_set_rooted()` to change it. `crpx_tree_unroot()` clears the flag and emits an informational message when it changes. The storage root, node IDs, labels and lengths stay in place. Refresh prepared analyses after changing the flag. Before an analysis that needs a biological root, check the tree with `crpx_tree_require_rooted()` or include `CRPX_TREE_REQUIRE_ROOTED` in a [validation policy](#reusable-policy-validation).

Leading `[R]` or `[&R]` comments declare a root. Leading `[U]` or `[&U]` comments and NEXUS `UTREE` declare unrooted input. The reader ignores such text inside nested comments. It warns when applying the default and rejects conflicting declarations such as `UTREE` with `[&R]`. Newick output records `[&R]` or `[&U]`.

Use `crpx_tree_new_from_newick_with_rooting()` for a single tree and `crpx_tree_space_add_trees_with_rooting()` or `crpx_tree_space_read_file_with_rooting()` for a collection. The `crpx_tree_read_rooting` policy is `CRPX_TREE_ROOTING_FROM_INPUT`, `CRPX_TREE_ROOTING_ROOTED` or `CRPX_TREE_ROOTING_UNROOTED`. Choose a declared policy when the source defines the interpretation, for example a file of unrooted samples.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_unrooted (const char *text, crpx_tree **out)
{
  /* An explicit rooted annotation conflicts with this input policy. */
  return crpx_tree_new_from_newick_with_rooting (text, CRPX_TREE_ROOTING_UNROOTED, out, NULL);
}
```

The first insertion sets the interpretation of an undeclared empty collection. Check it with `crpx_tree_space_is_rooted()`. Calling `crpx_tree_space_set_rooted()` updates every owned tree. Appending or merging a conflicting tree fails and leaves the collection unchanged. File reads return a complete collection or an error. Cloning, selection and compaction preserve the interpretation even for an empty result.

Trees built from merge histories or by hierarchical clustering, including average linkage (UPGMA) and single linkage, are rooted. Neighbour joining (NJ) and BioNJ produce unrooted trees. Cloning and resolving preserve the source flag. Selecting a root location leaves the input unchanged. Applying it sets the flag and warns when replacing an existing root. Rolling back an edit restores both the flag and connectivity.

### Downstream compatibility

Starting in 0.3.1 the default changed from unrooted to rooted. The tree reader signatures and opaque pointers stayed the same. If you relied on the 0.3.0 default, pass `CRPX_TREE_ROOTING_UNROOTED` or clear the flag before preparing analyses. See [public API migration](developer.md#public-api-naming-and-migration) for reconciliation function names.

Summaries, random moves, tree search and sampling use this flag to choose the relevant algorithm. Unrooted split and quartet comparisons ignore root location. Rebuild snapshots and fitted distributions after changing the interpretation.

### Implementation roots and biological roots

The storage root is the one vertex without a parent. The first-child/next-sibling orientation permits any degree, including a bifurcation, trifurcation or unary vertex. Parsing preserves the vertices in the Newick input.

A binary rooted tree has $2T-1$ vertices for $T$ tips. An unrooted binary tree with at least three tips can use a degree-three vertex as its storage root, giving $2T-2$ vertices. Inserting a storage root along an edge adds one vertex. Changing the logical flag alone preserves every vertex and polytomy.

For Robinson–Foulds (RF) distance, specify whether to compare descendant groups (rooted clades) or the two sets of tips on opposite sides of each edge (unrooted splits). Rooted comparisons require the flag to be set. Under a stationary reversible model with fixed edge lengths, the marginal likelihood stays the same when the root moves along an edge. This is the pulley principle ([Felsenstein, 1981](https://doi.org/10.1007/BF01734359)). See the [root-edge convention](characters.md#root-edge-convention) for a storage root inserted along an edge. Non-reversible models and time trees require a direction.

### Reusable policy validation

Validate each requirement that matters to your calculation. `crpx_tree_validate()` checks connectivity alone. A valid tree may contain missing or duplicate names and finite signed lengths. Combine the flags for `crpx_tree_validate_policy()` with bitwise OR (`|`). The root stem is the optional branch above the top node.

| Flag | Requirement |
| --- | --- |
| `CRPX_TREE_REQUIRE_NAMED_TIPS` | Non-empty tip names. |
| `CRPX_TREE_REQUIRE_UNIQUE_TIPS` | Non-empty, unique tip names with case-sensitive matching. |
| `CRPX_TREE_REQUIRE_COMPLETE_LENGTHS` | Every inspected edge has a length. |
| `CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS` | Present lengths are non-negative. |
| `CRPX_TREE_REQUIRE_POSITIVE_LENGTHS` | Present lengths are strictly positive. |
| `CRPX_TREE_INCLUDE_ROOT_STEM` | Apply the selected length checks to the root stem too. |
| `CRPX_TREE_REQUIRE_ROOTED` | The tree is logically rooted. |
| `CRPX_TREE_REQUIRE_BINARY` | Every internal node has exactly two stored children. A one-tip tree is allowed. |

A degree-three storage root fails this binary check even if the underlying unrooted tree is fully resolved. Choose a policy that matches the algorithm's requirements.

`crpx_tree_get_branch_length_range(tree, &range)` counts present and missing edges and returns the minimum and maximum observed lengths, including zero and signed estimates. A tree with only a stem has no observed edges and both extrema are `NAN`. The query scans the current tree once without allocating storage.

Sign checks and completeness are independent. For example, combine the complete and non-negative checks for a discrete likelihood using tree lengths. For a Brownian calculation requiring positive edges, combine completeness and positivity. The root stem is excluded by default.

Missing required lengths return `CRPX_ERROR_NOT_FOUND`, invalid names or signs return `CRPX_ERROR_INVALID_ARGUMENT` and unsupported degrees under the binary policy return `CRPX_ERROR_UNSUPPORTED`. Structural errors retain their original status. Check the signs of lengths estimated from a distance matrix before using them as evolutionary times.

Directed calculations such as [clocks](priors.md) require rooted inputs. [Unrooted comparisons](distances.md) use paths or splits independently of storage orientation. See the [likelihood conditions](characters.md#likelihood-and-reconstruction) for the reversible case, [tree summaries](summaries.md) for the shared reference tip and [reconciliation](gene_species.md) for gene-root optimisation.

## Names and edge lengths

| Read | Change | Meaning |
| --- | --- | --- |
| `crpx_tree_get_label()` | `crpx_tree_set_label()` | The tree copies each label. Pass `NULL` to clear it. A lookup returns a borrowed string until replacement or destruction, or `NULL` for a missing label or invalid node. |
| `crpx_tree_get_branch_length()` | `crpx_tree_set_branch_length()`, `crpx_tree_clear_branch_length()` | Incoming edge at a node ID. The root entry is a stem. An absent length gives `CRPX_ERROR_NOT_FOUND`. |
| `crpx_tree_get_branch_length_or()` | Supply a fallback for this read | Pass `NAN` to preserve missingness or a finite value for an explicit replacement. |
| `crpx_tree_has_branch_lengths()` | [Assign lengths to a copy](rooting.md#assigning-branch-lengths) | True if any length exists, including a stem. To test every edge use `crpx_tree_validate_policy()`. |

```c
#include <curupixa/phylogenetics.h>

crpx_status check_time_tree (const crpx_tree *tree)
{
  /* Require a root and strictly positive, complete edges. Leave the stem out.
     The model can still require a separate check of tip dates. */
  return crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED |
                                   CRPX_TREE_REQUIRE_COMPLETE_LENGTHS |
                                   CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
}
```

Use `crpx_tree_clone()` before destructive changes if you need both versions. `crpx_tree_reparent()` moves a node with its incoming length and rejects cycles. `crpx_tree_swap_subtrees()` exchanges disjoint subtrees. [Edit handles](moves.md#exclusive-reversible-tree-edits) support rollback.

## Newick and NEXUS

Newick input can contain multifurcations, unary nodes, missing or internal labels, finite signed lengths, nested bracket comments and quoted labels with doubled apostrophes. Terminate each tree with a semicolon. Underscores remain literal characters. Only rooting declarations have meaning among the comments. Parsing and writing are iterative, so deeply nested input avoids recursion.

Use a decimal point regardless of process locale. `crpx_tree_to_newick()` writes 17 significant digits with a decimal point as the separator. A length above the root survives a round trip but contributes to no path between nodes.

Use `crpx_tree_space_read_file()` to read a collection incrementally, including compressed input when the relevant codec is available. In NEXUS the reader handles `TREES` blocks, `TREE`, `UTREE` and `TRANSLATE` statements, quoted names and nested comments. Other blocks are skipped. The collection retains the supplied rooting and translated tip labels. Save tree names and posterior weights separately when importing NEXUS. For alignments use the [alignment reader](sequences.md).

Create a collection with `crpx_tree_space_new()` and call `crpx_tree_space_add()` to copy a tree with a positive integer weight. To append trees from text, use `crpx_tree_space_add_trees()` for automatic Newick or NEXUS detection. The convenience call `crpx_tree_space_add_newick()` uses the same reader.

`crpx_tree_space_get()` returns a borrowed tree. Use it before modifying or freeing the collection. `crpx_tree_space_size()` counts entries and `crpx_tree_space_total_weight()` sums their weights. Read the integer weight with `crpx_tree_space_get_entry_weight()` or the weight divided by the total with `crpx_tree_space_get_entry_frequency()`. Each value describes a single entry. For the frequency of a topology, first combine the weights of all matching entries.

For a sample from a Markov chain, discard the initial entries (burn-in) and optionally keep every $k$th entry (thinning) with `crpx_tree_space_select_by_burnin_and_thinning()`. Do this before merging duplicates because selection counts entries regardless of weight.

Use `crpx_tree_space_merge_identical_topologies(space, true)` to merge trees with identical rooted clades or pass `false` to compare unrooted splits. All trees need the same unique tip names. Merging sums the weights and retains the first matching tree's labels and lengths. To study length variation within a topology, preserve the original sample and merge an independent copy made with `crpx_tree_space_clone()`. Release each collection with `crpx_tree_space_free()`.

Grouping by topology can require a quadratic number of exact Robinson–Foulds comparisons. To append copies of entries from another collection while multiplying their integer weights, use `crpx_tree_space_merge()`. Appending text, merging collections and grouping identical topologies leave the destination unchanged on failure. `crpx_tree_space_write_file()` writes one Newick tree per entry. Save its weight separately.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_sample (const char *path, crpx_tree_space **kept)
{
  crpx_tree_space *all = NULL;
  *kept = NULL;
  crpx_status status = crpx_tree_space_read_file (path, &all, NULL);
  /* Skip ten entries and take every second entry, preserving weights. */
  if (status == CRPX_OK) status = crpx_tree_space_select_by_burnin_and_thinning (all, 10, 2, kept);
  crpx_tree_space_free (all);  /* The caller owns the independent selection. */
  return status;
}
```

## Tree design

For the storage costs and comparisons with binary trees in biomcmc-lib, see [connectivity and traversal](tree-algorithms.md#connectivity-and-traversal).

### Compact backbone

Each node stores three `uint32_t` indices for its parent, first child and next sibling. These occupy 12 bytes on the tested platform. `CRPX_NODE_NONE` denotes an absent index. A tree can contain at most `UINT32_MAX` nodes in one contiguous array. Vertex IDs remain stable through reparenting, rerooting, nearest-neighbour interchange (NNI) and subtree pruning and regrafting (SPR). Leaves and internal nodes can occur at any ID, and another vertex can become the root.

Label and length arrays are allocated on demand. Labels add one pointer per allocated node plus the strings. Lengths add one double per allocated node. Separate analysis objects store splits, traversal arrays, update flags, likelihood vectors, sister indices and reconciliation maps. A clone or a tree inserted in a collection has its own copy of the data.

Use `crpx_tree_storage_size()` to measure the bytes owned by the tree, including unused capacity and strings. Allocator overhead is excluded. Inserting a node scans its parent's existing children, which takes constant time on a binary tree. During Newick parsing, storing the last child of each open node keeps construction linear even for large polytomies.

### Changing size and retaining identities

`crpx_tree_reserve()` grows the arrays together. If an allocation fails, the original arrays remain valid. Appends use spare capacity and grow the arrays geometrically when full. NNI and SPR reuse vertices.

Retain the tree and its node IDs across reallocations. An ID continues to identify the same vertex after a rearrangement, but its ancestors, descendants and biological interpretation can change. Refresh workspaces and rebuild ancestry snapshots after topology changes.

## Traversal

Use `crpx_tree_root()` to obtain the storage root ID. Follow `crpx_tree_parent()` from any node towards this root, whose parent is `CRPX_NODE_NONE`. Visit its children with `crpx_tree_first_child()` and `crpx_tree_next_sibling()` until `CRPX_NODE_NONE`. A full traversal costs $O(V)$ for $V$ vertices. In postorder, each child's result is ready when its parent is visited.

```c
#include <curupixa/phylogenetics.h>

crpx_status count_tips (const crpx_tree *tree, size_t *out)
{
  crpx_tree_workspace *work = NULL;
  crpx_status status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &work);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (work, tree);
  if (status == CRPX_OK) {
    /* Borrow the order until refresh, reset or destruction of work. */
    const crpx_node_id *order = crpx_tree_workspace_postorder (work);
    size_t count = 0;
    for (size_t i = 0; i < crpx_tree_node_count (tree); ++i)
      if (crpx_tree_first_child (tree, order[i]) == CRPX_NODE_NONE) ++count;
    *out = count;  /* For the count alone use crpx_tree_leaf_count(). */
  }
  crpx_tree_workspace_free (work);
  return status;
}
```

### Optional analysis objects

Choose the arrays when creating a `crpx_tree_workspace`. Combine flags with bitwise OR. After refresh, use `crpx_tree_workspace_node_count()` for the number of valid entries and `crpx_tree_workspace_storage_size()` for the bytes retained, including spare capacity.

| Flag | When to use it |
| --- | --- |
| `CRPX_TREE_WORKSPACE_TRAVERSAL` | Visit parents before children with `crpx_tree_workspace_preorder()` or children before parents with `crpx_tree_workspace_postorder()`. The two arrays store node IDs in traversal order. |
| `CRPX_TREE_WORKSPACE_DEPTH` | Index `crpx_tree_workspace_depth()` by node ID to count edges from the storage root. |
| `CRPX_TREE_WORKSPACE_SISTERS` | Index `crpx_tree_workspace_sisters()` by node ID for its only sibling. If there is no unique sibling the value is `CRPX_NODE_NONE`. |
| `CRPX_TREE_WORKSPACE_UPDATED` | Record which directions of a calculation are current. Use `crpx_tree_workspace_set_updated()` to replace a node’s flags and `crpx_tree_workspace_get_updated()` to read them. Both directions share one byte per node. |

Read the 64-bit revision with `crpx_tree_revision()`. Refreshing a workspace preserves the flags if its tree and revision are unchanged. Otherwise it rebuilds the selected arrays and clears the flags. Incremental likelihood sessions track affected calculations separately.

Keep the tree alive until you destroy the workspace, bind it to another live tree or call `crpx_tree_workspace_reset()`. Reset releases the reference to the tree and retains the allocated arrays. Check `crpx_tree_workspace_is_current()` before using cached arrays after any mutation. The workspace owns those arrays.

### Threads, MPI and bindings

Several threads can read one tree with separate workspaces. In a program using the Message Passing Interface (MPI), each process owns its local objects. Synchronise mutation and destruction. For random trees and rearrangements, supply a callback that returns a random 64-bit word and keep separate generator state for each worker to obtain reproducible streams.

For [language bindings](developer.md#calling-curupixa-from-python-and-other-languages), preserve the widths of node IDs and use the exported destructors. Constructors set their output pointer to `NULL` on failure. Scalar output arguments otherwise remain unchanged on failure. Release Newick strings with `crpx_tree_string_free()`, leaf-order arrays with `crpx_tree_node_ids_free()`, and objects with their corresponding destructor. Borrowed label pointers and collection views become invalid after relevant mutation or destruction.

## Ancestry

Use `crpx_tree_lca()` to find the lowest common ancestor (LCA), the deepest node on both paths from the root to a pair of nodes. Like `crpx_tree_is_ancestor()`, this calculation follows the stored parent links even on a logically unrooted tree. In that case the result depends on the storage root and has no biological direction. Use `crpx_ancestry_index_is_rooted()` to check the interpretation recorded at index creation.

A parent walk takes $O(h)$ time for height $h$. For many queries, `crpx_ancestry_index_new()` stores the ancestor at each power-of-two distance in an immutable `crpx_ancestry_index`. This technique, called binary lifting, takes $O(V\log V)$ time and storage. `crpx_ancestry_index_lca()` then takes $O(\log V)$ time. Share the index across readers, rebuild after topology or interpretation changes and release with `crpx_ancestry_index_free()`. Branch lengths and labels play no part in these queries.

Use `crpx_ancestry_index_nodes()` as the upper bound on node IDs. For each ID, `crpx_ancestry_index_parent()` gives the stored parent and `crpx_ancestry_index_depth()` counts edges from the storage root. To restrict a calculation to tips, test `crpx_ancestry_index_is_leaf()`.

`crpx_ancestry_index_is_binary()` checks that every stored internal node has two children. It returns false for an unrooted binary tree stored at a vertex with three children. Use `crpx_ancestry_index_storage_size()` to budget the bytes retained per snapshot.

## Building a star

A star tree has all tips attached to the same root. `crpx_tree_add_node()` scans the parent's children to find the last sibling. For a star with thousands of tips, use a `crpx_tree_builder` to avoid scanning the growing list at each insertion.

```c
#include <curupixa/phylogenetics.h>

crpx_status build_star (crpx_tree **out)
{
  crpx_tree_builder *builder = NULL;
  crpx_tree *tree = NULL;
  crpx_node_id root, tip;
  *out = NULL;
  crpx_status status = crpx_tree_new (&tree);
  if (status == CRPX_OK) status = crpx_tree_builder_new (&builder);
  if (status == CRPX_OK) status = crpx_tree_reserve (tree, 4001);
  /* Append the root once. The builder remembers the last child. */
  if (status == CRPX_OK) status = crpx_tree_builder_append (builder, tree, CRPX_NODE_NONE, &root);
  for (size_t i = 0; i < 4000 && status == CRPX_OK; ++i)
    status = crpx_tree_builder_append (builder, tree, root, &tip);
  crpx_tree_builder_free (builder);
  if (status == CRPX_OK) *out = tree;
  else crpx_tree_free (tree);
  return status;
}
```

The builder validates the tree and records the last child of each node in $O(V)$ time. Appending then takes amortised constant time and preserves child order. A 64-bit topology counter tracks changes to connectivity. Reparenting, rerooting or rearranging the tree triggers a refresh. Adding labels or lengths between appends leaves the cached positions valid.

Keep the tree alive until you reset, rebind or free the builder. Call `crpx_tree_builder_reset()` to release the reference to the tree while retaining the builder's arrays for reuse. `crpx_tree_builder_storage_size()` reports the storage they occupy.

A star and a binary tree use the same three-index representation. Resolving a polytomy changes the topology, even when the inserted edges have length zero. Check the [binary requirement](#reusable-policy-validation) before using independent contrasts, binary reconciliation or a binary proposal.

### Checks

`test_tree_extensions` places roots at the ends and inside every edge of several binary and multifurcating trees. It checks all tip distances, original labels and IDs, stem transfer, revision changes, missing, signed and zero lengths and rejection of unary roots.

The same test builds stars of 1,000, 2,000 and 4,000 tips with reserved storage. It checks insertion order, labels, lengths and recovery after changes made outside the builder. Allocation counts distinguish occasional array growth from repeated reconstruction of the last-child index.

`test_tree_allocation` intercepts allocations in a local test build. It forces each allocation in the rooting operation to fail in turn, checking that the Newick output, storage, revision and output arguments remain unchanged. A failed builder expansion can be retried.
