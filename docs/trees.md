# Trees and collections

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Start with the [first program](README.md#first-program) for one tree. Use a tree space for a sample with integer multiplicities. Each tree has one storage orientation and a separate flag for its biological interpretation.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Read and check a tree](#logical-rootedness-and-downstream-migration) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_from_newick()`, `crpx_tree_validate_policy()` |
| [Names and edge lengths](#names-and-edge-lengths) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_label()`, `crpx_tree_branch_length_or()` |
| [Read a sample](#newick-and-nexus) | [newick_space.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/newick_space.h) | `crpx_tree_space_read_file()`, `crpx_tree_space_select()` |
| [Visit nodes](#traversal) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_workspace_refresh()`, `crpx_tree_workspace_postorder()` |
| [Query ancestors](#ancestry) | [ancestry_index.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ancestry_index.h), [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) | `crpx_tree_lca()`, `crpx_ancestry_index_new()`, `crpx_ancestry_index_lca()` |
| [Build a tree](#building-a-star) | [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_builder_append()` |
| [Change the root](rooting.md#rooting-inside-an-edge) | [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h), [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_root_mad()`, `crpx_tree_reroot_edge()` |

## Logical rootedness and downstream migration

Plain Newick and NEXUS `TREE` default to rooted. Curupixá treats the top node of `((A,B),C)` as a binary root and that of `(A,B,C)` as a trifurcating root. This default applies at any degree. To read an unrooted tree, use an explicit declaration or pass a reader policy.

### Metadata and reading

`crpx_tree_is_rooted()` and `crpx_tree_set_rooted()` query or declare interpretation. `crpx_tree_unroot()` clears the flag, reports INFO when it changes, and preserves every node ID, label and length. The storage root remains for traversal. Changing the flag invalidates prepared analyses. `crpx_tree_require_rooted()` and `CRPX_TREE_REQUIRE_ROOTED` provide checked entry conditions.

Leading `[R]` or `[&R]` comments declare a root. Leading `[U]` or `[&U]` comments and NEXUS `UTREE` declare unrooted input. The reader ignores such text inside nested comments. It warns when applying the default and rejects conflicting declarations such as `UTREE` with `[&R]`. Newick output records `[&R]` or `[&U]`.

Use `crpx_tree_from_newick_with_rooting()` for a single tree and `crpx_tree_space_add_trees_with_rooting()` or `crpx_tree_space_read_file_with_rooting()` for a collection. The `crpx_tree_read_rooting` policy is `CRPX_TREE_ROOTING_FROM_INPUT`, `CRPX_TREE_ROOTING_ROOTED` or `CRPX_TREE_ROOTING_UNROOTED`. Choose a declared policy when the source defines the interpretation, for example a file of unrooted samples.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_unrooted (const char *text, crpx_tree **out)
{
  /* An explicit rooted annotation conflicts with this input policy. */
  return crpx_tree_from_newick_with_rooting (text, CRPX_TREE_ROOTING_UNROOTED, out, NULL);
}
```

The first insertion sets the interpretation of an undeclared empty collection. Check it with `crpx_tree_space_is_rooted()`. Calling `crpx_tree_space_set_rooted()` updates every owned tree. Appending or merging a conflicting tree fails and leaves the collection unchanged. File reads return a complete collection or an error. Cloning, selection and compaction preserve the interpretation even for an empty result.

History constructors, UPGMA and single linkage produce rooted hierarchies. NJ and BioNJ return unrooted trees. Cloning and resolving preserve the source flag. Selecting a root location leaves the input unchanged. Applying it sets the flag and warns when replacing an existing root. Rolling back an edit restores both the flag and connectivity.

### Downstream compatibility

Version 0.3.1 supersedes 0.3.0's unrooted default while preserving the tree reader signatures and opaque pointers. Reconciliation API renames are separately listed in [public API migration](developer.md#public-api-naming-and-migration). Callers expecting unrooted bare input should use `CRPX_TREE_ROOTING_UNROOTED` or clear the flag before preparing analyses. Summaries, random moves, tree search and sampling dispatch from this interpretation. Explicit unrooted split/quartet comparisons and stationary reversible fixed-length marginal likelihoods ignore root location. Rebuild snapshots and fitted distributions after changing metadata.

### Implementation roots and biological roots

Every nonempty Curupixa tree has one ordinary vertex selected as its implementation root, with no parent. The first-child/next-sibling orientation permits any degree, including a bifurcation, trifurcation or unary vertex. Parsing preserves the vertices in the Newick input.

A binary rooted tree has $2T-1$ vertices for $T$ tips. An unrooted binary tree with at least three tips can use a degree-three vertex as its storage root, giving $2T-2$ vertices. Inserting a storage root along an edge adds one vertex. Changing the logical flag alone preserves every vertex and polytomy.

RF takes an explicit comparison mode and checks the logical flag for rooted comparisons. For stationary reversible likelihoods, the pulley principle permits a change of root along an edge ([Felsenstein, 1981](https://doi.org/10.1007/BF01734359)). The [root-edge convention](characters.md#root-edge-convention) specifies how to treat an artificial binary root. Non-reversible models and time trees require a direction.

### Reusable policy validation

`crpx_tree_validate()` checks connectivity alone. The general tree can legitimately retain missing names, duplicate names and finite signed lengths. Combine the flags for `crpx_tree_validate_policy()` with bitwise OR (`|`).

| Flag | Requirement |
| --- | --- |
| `CRPX_TREE_REQUIRE_NAMED_TIPS` | Nonempty tip names. |
| `CRPX_TREE_REQUIRE_UNIQUE_TIPS` | Nonempty, unique tip names with case-sensitive matching. |
| `CRPX_TREE_REQUIRE_COMPLETE_LENGTHS` | Every inspected edge has a length. |
| `CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS` | Present lengths are nonnegative. |
| `CRPX_TREE_REQUIRE_POSITIVE_LENGTHS` | Present lengths are strictly positive. |
| `CRPX_TREE_INCLUDE_ROOT_STEM` | Apply the selected length checks to the root stem too. |
| `CRPX_TREE_REQUIRE_ROOTED` | Logical-rootedness flag is true. |
| `CRPX_TREE_REQUIRE_BINARY` | Every internal vertex has exactly two children. A one-tip tree is allowed. |

Sign checks and completeness are independent. For example, combine complete/nonnegative lengths for discrete likelihood, or complete/positive lengths for a Brownian calculation that requires positive edges. The root stem is excluded by default. Missing required lengths return `NOT_FOUND`; naming/sign violations return `INVALID_ARGUMENT`; unsupported degrees under the binary policy return `UNSUPPORTED`. Structural errors retain the ordinary structural-validation status.

Likelihood and data-mapping entry points continue to validate their own modelling requirements. An application can use the shared policy validator to report unsuitable input earlier, without maintaining its own tree walk. General storage and operation-specific validation serve different purposes: accepting signed lengths for distance-based estimation does not make a probabilistic transition valid at a negative evolutionary time.

Directed calculations such as [clocks](priors.md) require rooted inputs. [Unrooted comparisons](distances.md) use paths or splits independently of storage orientation. See the [likelihood conditions](characters.md#likelihood-and-reconstruction) for the reversible case, [tree summaries](summaries.md) for the shared reference tip and [reconciliation](gene_species.md) for gene-root optimisation.

## Names and edge lengths

| Read | Change | Meaning |
| --- | --- | --- |
| `crpx_tree_label()` | `crpx_tree_set_label()` | The tree copies a label. Borrow it until replacement or destruction. |
| `crpx_tree_branch_length()` | `crpx_tree_set_branch_length()`, `crpx_tree_clear_branch_length()` | Incoming edge at a node ID. The root entry is a stem. An absent length gives `CRPX_ERROR_NOT_FOUND`. |
| `crpx_tree_branch_length_or()` | Supply a fallback for this read | Pass `NAN` to preserve missingness or a finite value for an explicit replacement. |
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

The iterative Newick parser and writer handle deep trees, multifurcations, unary nodes, missing labels, internal labels, finite signed lengths, nested bracket comments, and quoted labels with doubled apostrophes. Every tree requires a terminating semicolon. Underscores remain literal characters. Rooting declarations are interpreted; other comments are skipped. Decimal parsing uses a decimal point independently of process locale; writing uses 17 significant digits and normalises the decimal separator. Root stem lengths are retained separately from paths between nodes.

`crpx_tree_space` reads lists incrementally, including compressed input when the optional codec is available. It recognises common NEXUS `TREES`, `TREE`, `UTREE` and `TRANSLATE` statements, skips other blocks, and handles statement boundaries inside quoted names and nested comments. It retains the supplied rooting and translated tip labels. Save tree names and posterior weights separately when importing NEXUS. For alignments use the [alignment reader](sequences.md).

Collections store positive integer sample weights. Appending text, merging and compaction are transactional. Burn-in and thinning select original entry indices before compaction, preserving each selected entry's weight. Frequencies divide entry weights by total weight. Exact compaction merges rooted clades or unrooted splits and retains the first representative's labels and lengths; it performs up to a quadratic number of RF comparisons and suits modest collections. Writing Newick emits each representative once; callers save weights separately.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [newick_space.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/newick_space.h) | `crpx_tree_space_new()`, `crpx_tree_space_add_trees_with_rooting()`, `crpx_tree_space_read_file_with_rooting()`, `crpx_tree_space_select()`, `crpx_tree_space_compact()` | Collections own copies with integer multiplicities. Reading is transactional and supports NEXUS TRANSLATE; names/posterior-weight annotations are not retained. Compaction keeps the first representative and uses exact RF comparisons; selection counts entries before compaction, not expanded multiplicities. |

Call `crpx_tree_space_add()` to copy a tree with a specified positive weight. `crpx_tree_space_get()` borrows an entry. `crpx_tree_space_size()` counts entries and `crpx_tree_space_total_weight()` sums multiplicities. Select before compacting when discarding a burn-in period. Preserve the full sample if trees with identical topology have different lengths you need to study.

```c
#include <curupixa/phylogenetics.h>

crpx_status read_sample (const char *path, crpx_tree_space **kept)
{
  crpx_tree_space *all = NULL;
  *kept = NULL;
  crpx_status status = crpx_tree_space_read_file (path, &all, NULL);
  /* Skip ten entries and take every second entry, preserving weights. */
  if (status == CRPX_OK) status = crpx_tree_space_select (all, 10, 2, kept);
  crpx_tree_space_free (all);  /* The caller owns the independent selection. */
  return status;
}
```

## Tree design

### Compact backbone

Each node stores three `uint32_t` indices: parent, first child and next sibling. This occupies 12 bytes on the tested ABI. `CRPX_NODE_NONE` denotes an absent index; a tree can contain at most `UINT32_MAX` nodes. The tree owns one contiguous node allocation. IDs remain stable through reparenting, rerooting, NNI and SPR. Leaves and internal nodes can occur at any ID, and the root can change ID.

Labels and incoming-edge lengths use separate arrays allocated only when requested. Labels add one pointer per allocated node plus their strings; lengths add one double per allocated node. Analysis objects hold splits, traversal arrays, update flags, likelihood vectors, sister indices and reconciliation maps separately. Each tree has an explicit owner. Cloning copies its data, and collection insertion creates an independent copy.

`crpx_tree_storage_size()` reports the object's owned storage, including capacity and strings, without allocator overhead. `crpx_tree_reserve()` can avoid repeated growth. Incremental insertion appends to a child list, scanning existing siblings; binary construction costs constant work per insertion. Newick parsing keeps a temporary tail for each open node and constructs even large polytomies in linear time.

### Changing size and retaining identities

Trees own contiguous arrays with separate count and reserved capacity. `crpx_tree_reserve()` allocates replacement arrays only when capacity must grow, copies existing entries, and commits them together after all allocations succeed. Appending a node uses spare capacity when available and otherwise grows geometrically. Applications expecting fixed-size rearrangements can reserve once. Existing NNI and SPR rearrangements reuse vertices; they do not increase node count.

Node IDs remain stable even when arrays move. Downstream code retains IDs and the tree owner, rather than addresses of private nodes. A tree revision changes after semantic mutations; optional workspaces must be refreshed, and immutable ancestry snapshots must be rebuilt for new connectivity. Stable IDs identify vertices, not a guarantee that a vertex keeps the same ancestors, descendants or biological interpretation after a rearrangement. There is no need to increment a reference counter for each node. The caller keeps borrowed input objects alive and synchronises mutation/destruction across threads.

## Traversal

Use `crpx_tree_root()` to obtain the root ID. Visit its children with `crpx_tree_first_child()` and `crpx_tree_next_sibling()` until `CRPX_NODE_NONE`. A full traversal costs $O(V)$ for $V$ vertices. In postorder, each child's result is ready when its parent is visited.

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

`crpx_tree_workspace` allocates only selected arrays. Traversal order costs two indices per node; depth and binary sister lookup each cost one index per node; upstream/downstream update flags share one byte per node. A multifurcation has no unique sister, so the sister array contains `CRPX_NODE_NONE` there. The backbone's sibling list represents all children without resolving polytomies artificially.

Every semantic mutation increments the tree's 64-bit revision. A workspace records its bound tree and revision. Refresh preserves analysis flags when the revision is unchanged; after a change it rebuilds selected arrays and clears flags. This conservative invalidation provides a clear correctness boundary. Incremental likelihood sessions track affected calculations in their own workspace.

A workspace borrows its bound tree. Keep that tree alive until destroying the workspace, rebinding it to another live tree, or calling `crpx_tree_workspace_reset()`. Reset releases the borrowed identity while retaining array capacity. Arrays returned by workspace getters remain owned by the workspace; check `crpx_tree_workspace_is_current()` before using cached data after a mutation.

### Threads, MPI and bindings

Several threads can read the same tree using separate workspaces, and separate MPI ranks own ordinary local objects. The caller synchronises mutation and destruction. No tree operation modifies process-global caches or selects workers implicitly. Random tree/rearrangement functions accept a 64-bit RNG callback and caller-owned state, allowing the application to assign reproducible streams to ranks and threads.

The opaque C types, fixed-width indices, explicit status values and exported destructors provide a straightforward boundary for C++, Python and other bindings. Constructors set their output pointer to `NULL` on failure. Scalar output arguments otherwise remain unchanged on failure. Release Newick strings with `crpx_tree_string_free()`, leaf-order arrays with `crpx_tree_node_ids_free()`, and objects with their corresponding destructor. Borrowed label pointers and collection views become invalid after relevant mutation or destruction.

## Ancestry

`ancestry_index.c` stores a rootedness snapshot and exposes `crpx_ancestry_index_is_rooted()`. Its LCA, parent and depth queries refer to the computational storage orientation, so the index remains usable for unrooted path algorithms. The same convention applies to `crpx_tree_lca()` and `crpx_tree_is_ancestor()` in `topology_distance.c`; those queries by themselves do not establish a biological ancestor.

A parent walk takes $O(h)$ time for height $h$. For many queries, `crpx_ancestry_index_new()` copies connectivity into an immutable `crpx_ancestry_index` using binary lifting in $O(V\log V)$ time and storage. `crpx_ancestry_index_lca()` then takes $O(\log V)$ time. Share the immutable index, rebuild after topology or interpretation changes and release with `crpx_ancestry_index_free()`. Branch lengths and labels play no part in these queries.

## Building a star

Ordinary `crpx_tree_add_node()` remains convenient for bounded-degree construction; appending to a parent scans its siblings. Newick parsing already tracks construction tails and remains linear. For public bulk construction, use an optional `crpx_tree_builder`.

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

The first bind or external topology mutation requires an $O(V)$ validation/tail refresh. Appends through that builder then use the cached tail in constant sibling work, with amortised allocation growth. Child order is preserved. Geometric tail capacity belongs to the builder, never to every tree; `storage_size()` reports it. Keep the bound tree alive until resetting, rebinding or freeing the builder. Reset drops its borrowed identity while retaining tail capacity. A private topology generation (one 64-bit value per tree) separates connectivity changes from ordinary semantic revisions: interleaving label/length annotation with every append keeps the cached tail path. External reparenting/rerooting/rearrangement triggers a safe refresh. This adds no per-node storage.

Polytomies do not require a second tree class: the existing three-index representation also stores a binary node in 12 bytes, and traversing children across the whole tree remains $O(V)$. Optional sister lookup costs one index per node only when requested; a unique sister exists for binary parents. Binary-specific reconciliation/proposal/PIC algorithms may still enforce bifurcation. Automatically resolving polytomies with zero edges would change split-based distances and parsimony assumptions, and zero edges can make continuous-trait models singular. Curupixa therefore preserves the represented topology and lets each algorithm specify its biological requirements.

### Checks

`test_tree_extensions` roots on every edge at endpoint/interior fractions for several binary and polytomous topologies, and checks all taxon-pair distances, original labels/IDs, stem transfer, revision invalidation, missing/signed/zero lengths and unsupported unary roots. Reserved 1,000/2,000/4,000-tip star builds check ordered labelled/length-annotated tail appends and external-topology refresh. Allocation counts prove no validator/tail refresh occurs between annotated appends; only occasional geometric tail growth allocates. `test_tree_allocation` intercepts allocators only in its local implementation compilation and injects every allocation failure in the rooting transaction, checking unchanged Newick, storage, revision and output; failed builder growth can be retried.
