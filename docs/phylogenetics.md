# phylogenetics.h — general phylogenetics
Tree storage/rooting, distances, sequences, character models and optional logging support. This component includes core.h. Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. [Read the actual public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h). These guides document API use and methods alongside the linked headers, which provide declarations and detailed argument contracts.

| Public headers | Explanation |
| --- | --- |
| [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h), [ancestry_index.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/ancestry_index.h) | [Tree structure, traversal and reusable state](#tree-design) |
| [tree_lengths.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_lengths.h) | [Normalisation and optional edge-weight assignment](#tree_lengthsh--normalisation-and-optional-length-assignment) |
| [rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rooting.h) | [Rootedness and reader policy](#logical-rootedness-and-downstream-migration) |
| [topology_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h), [spr_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h), [splitset_distances.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/splitset_distances.h) | [Distances and their conventions](#choosing-a-distance) |
| [quartet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quartet_distance.h), [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h), [tree_comparison.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_comparison.h) | [Comparison indices](#comparisons-ancestral-states-and-comparative-methods) |
| [tree_summary.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h) | [Consensus, credibility and quartet summaries](#tree_summaryh) |
| [tree_representatives.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_representatives.h), [treespace_rooting.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h) | [Representative sets, agreement and shared rooting](#tree_representativesh) |
| [sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h), [topology_randomise.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h), [quasi_sequence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_sequence.h) | [Construction and random sources](#a-common-random-source) |
| [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h), [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h), [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | [Character likelihood and parsimony](#likelihood-and-parsimony) |
| [reconstruction.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/reconstruction.h), [continuous_traits.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/continuous_traits.h), [phylogenetic_regression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetic_regression.h) | [Reconstruction and comparative methods](#comparisons-ancestral-states-and-comparative-methods) |
| [clock.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/clock.h), [particle_weights.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/particle_weights.h) | [Date conversion and numerical weights](#dates-rates-and-likelihood) |
| [tree_edit.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h), [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | [Repeated calculations and proposals](#optional-state-for-repeated-phylogenetic-analyses) |
| [dtl.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/dtl.h) | [Dated and undated reconciliation kernel](#dtl-reconciliation) |
| [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h), [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | [Logging/context and hashing support](#runtime-and-hashing) |
| [graph.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/graph.h), [assignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/assignment.h), [kmedoids.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmedoids.h) | [Graphs, assignment and clustering](#graphs-assignment-and-clustering) |

## Tree design
The tree API consolidates the core operations in biomcmc-lib's `topology_common`, `read_newick_trees`, `topology_distance`, `topology_randomise`, `newick_space`, `topology_space` and `upgma` modules. It uses stable node indices and independent analysis objects. All public constructors and operations return `crpx_status` values, and no operation terminates the calling program or requires an MPI runtime.
### Compact backbone
Each node stores three `uint32_t` indices: parent, first child and next sibling. This occupies 12 bytes on the tested ABI. `CRPX_NODE_NONE` denotes an absent index; a tree can contain at most `UINT32_MAX` nodes. The tree owns one contiguous node allocation. IDs remain stable through reparenting, rerooting, NNI and SPR. Leaves and internal nodes can occur at any ID, and the root can change ID.

Labels and incoming-edge lengths use separate arrays allocated only when requested. Labels add one pointer per allocated node plus their strings; lengths add one double per allocated node. The core has no splits, traversal arrays, update booleans, likelihood vectors, sister pointers, reconciliation maps or reference counters. Each tree has an explicit owner. Cloning copies its data, and collection insertion creates an independent copy.

`crpx_tree_storage_size()` reports the object's owned storage, including capacity and strings, without allocator overhead. `crpx_tree_reserve()` can avoid repeated growth. Incremental insertion appends to a child list, scanning existing siblings; binary construction costs constant work per insertion. Newick parsing keeps a temporary tail for each open node and constructs even large polytomies in linear time.
### Repeated patristic calculations
[`topology_distance.h`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_distance.h) provides direct path queries and complete tip-distance matrices. Matrix construction merges descendant leaf lists in postorder and writes each pair once where its paths meet. Distances are accumulated with non-negative addition, without subtracting two potentially large root distances. Unary nodes and multifurcations remain supported, root stems are excluded, and logical rootedness does not change path distances. The returned leaf order still follows increasing node IDs. There is no extra storage in ordinary trees.

### Optional analysis objects
`crpx_tree_workspace` allocates only selected arrays. Traversal order costs two indices per node; depth and binary sister lookup each cost one index per node; upstream/downstream update flags share one byte per node. A multifurcation has no unique sister, so the sister array contains `CRPX_NODE_NONE` there. The backbone's sibling list represents all children without resolving polytomies artificially.

Every semantic mutation increments the tree's 64-bit revision. A workspace records its bound tree and revision. Refresh preserves analysis flags when the revision is unchanged; after a change it rebuilds selected arrays and clears flags. This conservative invalidation provides a clear correctness boundary. Incremental likelihood sessions track affected calculations in their own workspace.

A workspace borrows its bound tree. Keep that tree alive until destroying the workspace, rebinding it to another live tree, or calling `crpx_tree_workspace_reset()`. Reset releases the borrowed identity while retaining array capacity. Arrays returned by workspace getters remain owned by the workspace; check `crpx_tree_workspace_is_current()` before using cached data after a mutation.
### Threads, MPI and bindings
Several threads can read the same tree using separate workspaces, and separate MPI ranks own ordinary local objects. The caller synchronises mutation and destruction. No tree operation modifies process-global caches or selects workers implicitly. Random tree/rearrangement functions accept a 64-bit RNG callback and caller-owned state, allowing the application to assign reproducible streams to ranks and threads.

The opaque C types, fixed-width indices, explicit status values and exported destructors provide a straightforward boundary for C++, Python and other bindings. Constructors set their output pointer to `NULL` on failure. Scalar output arguments otherwise remain unchanged on failure. Release Newick strings with `crpx_tree_string_free()`, leaf-order arrays with `crpx_tree_node_ids_free()`, and objects with their corresponding destructor. Borrowed label pointers and collection views become invalid after relevant mutation or destruction.
### Newick and NEXUS
The iterative Newick parser and writer handle deep trees, multifurcations, unary nodes, missing labels, internal labels, finite signed lengths, nested bracket comments, and quoted labels with doubled apostrophes. Every tree requires a terminating semicolon. Underscores remain literal characters. Rooting declarations are interpreted; other comments are skipped. Decimal parsing uses a decimal point independently of process locale; writing uses 17 significant digits and normalises the decimal separator. Root stem lengths are retained separately from paths between nodes.

`crpx_tree_space` reads lists incrementally, including compressed input when the optional codec is available. It recognises common NEXUS `TREES`, `TREE`, `UTREE` and `TRANSLATE` statements, skips other blocks, and handles statement boundaries inside quoted names and nested comments. It retains the supplied rooting and translated tip labels. Logical rootedness is retained. NEXUS tree names and posterior-weight annotations are not retained. General NEXUS alignment parsing and a complete NEXUS metadata model remain separate work.

Collections store positive integer sample weights. Appending text, merging and compaction are transactional. Burn-in and thinning select original entry indices before compaction, preserving each selected entry's weight. Frequencies divide entry weights by total weight. Exact compaction merges rooted clades or unrooted splits and retains the first representative's labels and lengths; it performs up to a quadratic number of RF comparisons and suits modest collections. Writing Newick emits each representative once; callers save weights separately. Arbitrary real-valued sample weights, consensus/support summaries, credible-set export, and indexed compaction remain to be implemented.
### Topology and distances
The basic ancestry and LCA queries walk parent chains in `O(height)` time. For repeated LCA/reconciliation calls, an immutable `crpx_ancestry_index` snapshot instead uses `O(nodes log nodes)` storage and `O(log nodes)` queries, without changing the backbone or retaining its tree. Pairwise patristic distance sums the two paths to their LCA; the root stem is excluded. Callers choose whether missing lengths cause an error or use a finite default. Packed leaf-distance matrices require non-negative lengths and use `O(leaves × nodes)` traversal work and packed quadratic output storage.

RF comparison requires unique, matching tip labels. It ignores child ordering, internal labels, edge lengths, trivial splits and repeated unary clades. Rooted comparison counts rooted clades; unrooted comparison canonicalises complementary splits. This calculation allocates separate descendant bitsets in `O(nodes × ceil(leaves/64))` space. Large analyses should budget that optional workspace explicitly.

Subtree exchange, rooted binary NNI and rooted binary SPR preserve node IDs. SPR reuses the pruned node's binary parent. The explicit `graft_fraction` splits the target edge; suppressing the previous parent adds its two retained path lengths. Missing lengths propagate as missing. A graft above the root gives the edge to the old root length zero and transfers the stem to the new root. These rules preserve distances among the retained leaves. Internal support labels remain attached to their node IDs and require reassessment after rearrangement.

Rerooting at an internal node reverses path edges and transfers the root stem. Tip targets and unary previous roots are rejected so that the leaf/taxon set remains unchanged. Rerooting may create a multifurcation at the new root and a unary node at the previous root. The separate `crpx_tree_reroot_edge()` supports fixed-count binary-root reuse or explicit insertion of one new root, with stable IDs and transactional failure; see [tree extensions](phylogenetics.md#tree-rooting-builders-and-validation). Random binary trees coalesce uniformly sampled active pairs, so labelled topologies have unequal probabilities. Random NNI selects eligible internal edges uniformly. Random SPR selects a legal prune node uniformly and then a legal target for that prune; this defines the proposal distribution explicitly for MCMC callers.
### Distance-based construction
UPGMA and single linkage use nearest-neighbour chains with `O(n²)` time and distance storage. NJ and BioNJ use `O(n³)` time and `O(n²)` storage. Inputs remain unchanged, complete finite matrices are required, and tie selection is deterministic. UPGMA weighs clusters by their numbers of tips. NJ/BioNJ callers explicitly choose whether to retain negative estimated limbs or clamp them, redistributing a negative limb's pair distance to its partner where possible.

BioNJ follows the variance reduction in [Gascuel (1997)](https://academic.oup.com/mbe/article-pdf/14/7/685/11165731/1gasc.pdf), using the variance difference $V_{bk}-V_{ak}$ when weighting the $a$ distance by $\lambda$. This differs from the sign used in the local biomcmc-lib implementation. The final two-cluster distance is split equally over an artificial binary root, preserving the pair's path distance. These deliberate changes have focused regression examples in `tests/test_topology.c`.
### Remaining algorithms and likelihood support
The current core covers construction, parsing/writing, traversal, clone/validation, reparenting/rerooting, subtree exchange, rooted binary NNI/SPR, random rearrangements, RF, patristic distances, tree collections, UPGMA, single linkage, NJ and BioNJ. The separate `splitset_distances` module also provides gene/species mapped split RF and assignment-based edge disagreement; its unmatched-edge penalty uses the smaller split-side cardinality. Specialised weighted/short/unrooted move proposals, branch-length fitting and correction routines, and tripartition-based comparisons remain separate algorithms. The optional `spr_distance` module now provides greedy approximate SPR, and `reconciliation.h` provides prepared binary all-root DLI reconciliation; see [reconciliation](gene_species.md#dlils-reconciliation) and [cladistic distances](gene_species.md#mapped-tree-distances). Their precise status belongs in the migration inventory.

The likelihood implementation keeps character data, substitution models and partial buffers in separate objects indexed by tree node ID. Their ownership and backend boundary are described in the [likelihood design](phylogenetics.md#likelihood-design). This permits a shared read-only backbone with separate partitions, workers and alternative likelihood engines.

## Additional public phylogenetics headers
These interfaces are included by `phylogenetics.h` and link through `curupixa::phylogenetics`. Names abbreviated after a constructor retain that header's function prefix; read the linked declarations for individual argument layouts. The main constructors/operations and their scientific or ownership contracts are documented here rather than delegated to generated header copies.

| Header | Entry points | Contract and method |
| --- | --- | --- |
| [newick_space.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/newick_space.h) | `crpx_tree_space_new()`, `add_trees_with_rooting()`, `read_file_with_rooting()`, `select()`, `compact()` | Collections own copies with integer multiplicities. Reading is transactional and supports NEXUS TRANSLATE; names/posterior-weight annotations are not retained. Compaction keeps the first representative and uses exact RF comparisons; selection counts entries before compaction, not expanded multiplicities. |
| [bipartition.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/bipartition.h) | `crpx_bipartition_new()`, `combine()`, `canonicalise()`, `words()` | Packed uint64_t sets, zero padding, alias-safe bit operations. An unrooted split equals its complement; compatibility requires one empty intersection. Canonicalisation chooses the smaller side and clears bit zero on ties. Borrowed words last until resize/free. |
| [distance_matrix.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/distance_matrix.h) | `crpx_distance_matrix_new()`, `set()`, `get()`; `crpx_species_distances_add_genes()` | Packed off-diagonal nonnegative distances; diagonal zero and NaN missing. Species aggregation keeps means, minima and counts separately, skips NaNs and validates the complete map before mutation. SIZE_MAX excludes a gene. |
| [upgma.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/upgma.h) | `crpx_tree_upgma()`, `crpx_tree_single_linkage()`, `crpx_tree_neighbour_joining()`, `crpx_tree_bionj()` | Read-only complete finite matrices and copied labels. UPGMA/single linkage return rooted hierarchies in quadratic time/storage; NJ/BioNJ return unrooted trees in cubic time/quadratic storage. Negative-limb preservation or clamping is explicit; clamping can change patristic distances. |
| [tip_correspondence.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tip_correspondence.h) | `crpx_tip_correspondence_new()` / `free()` | Owned arrays match exactly the same unique named tips. Missing tips cause an error rather than automatic pruning; gene-copy identity uses explicit maps instead. |
| [triplet_distance.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/triplet_distance.h) | `crpx_triplet_index_new()`, `crpx_triplet_topology()`, `crpx_triplet_compare()` | Rooted triples require rooted input and explicit distinct tips. Topology codes distinguish unresolved and the three resolutions. Comparison is allocation-free cubic work; preparation stores pairwise MRCA depths. Use quartets for unrooted topology. |
| [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_parsimony_workspace_new()`, `crpx_parsimony_score()` and `score_alignment()` | Equal-cost unordered Sankoff scoring for 1–64 states, ambiguity masks and hard polytomies. Pattern-major masks and optional weights give checked weighted totals and optional unweighted pattern scores. One mutable worker buffer per concurrent call; unit costs are root invariant. |
| [char_vector.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/char_vector.h) | `crpx_char_vector_new()`, `set()`, `select()`, `sort()`, `deduplicate()` | Owns strings; empty slots read as empty strings. Selection may repeat indices and copies them. Sort ties preserve input order and can return old indices. Borrowed strings require no mutation until the reader finishes. |
| [empirical_frequency.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_frequency.h) | `crpx_empfreq_new()`, `merge()`, `mode()`; `crpx_rank_double()` | Owns weighted histograms, omits zero weights and permits empty input. Frequency ties choose the smaller value; ranks break ties by original index. Count overflow is reported; an empty mode has no result. |
| [quickselect_quantile.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quickselect_quantile.h) | `crpx_select_double()`, `crpx_quantile_double()`, `crpx_quantile_vector_double()` | Selection rearranges its input; quantiles copy it. Quantiles use rank min(floor(n*p),n-1), without interpolation. NaNs are rejected and infinities allowed. These are order statistics, not a fitted probability distribution. |
| [index_arrangement.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/index_arrangement.h) | `crpx_index_permutation_new()` / `free()`; `crpx_index_combination_new()` / `free()` | Worker-owned mutable permutations and k-subsets retain their context. Reset/next/prev traverse deterministic orders; ordinary iterator exhaustion and validity predicates are not errors. Checked mutation functions validate bounds; the explicitly unchecked swap requires caller validation. |
| [hashtable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/hashtable.h) | `crpx_hashtable_new()`, `put()`, `get()`, `find()`, `remove()`, `next()` | `find()` reports expected absence through a boolean without an error diagnostic. Open-addressed byte-key to uint64_t map with copied keys and an explicit seed. Embedded zeros are supported. Read-only sharing is safe between mutations; iterator keys are borrowed and order is unspecified. This is non-cryptographic scientific indexing. |
| [rolling_hash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/rolling_hash.h) | `crpx_rolling_hash_new()`, `reset()`, `next()` | A seeded polynomial byte-window hash has linear initialisation and constant-time updates. Input is borrowed, includes embedded zeros, and must remain unchanged. This interface differs from the separate split-rotation alternative described below. |
| [kmerhash.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/kmerhash.h) | `crpx_kmer_iterator_new()`, `reset()`, `next()` | Exact two-bit DNA words for k=1–32, with forward/reverse-complement/canonical encodings and a seeded hash. A/C/G/T/U are case insensitive; other bytes break the window. Input is borrowed; NOT_FOUND means exhaustion. |
| [suffix_tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/suffix_tree.h) | `crpx_suffix_index_new()`, `find()`, `position()`, `lcp()`, `longest_repeat()` | A copied-byte suffix-array/LCP index replaces the historical suffix tree. Construction uses linear memory and O(n log² n) time. Match positions follow suffix order, not coordinate order; overlapping repeats are allowed. Immutable queries can run concurrently. |
| [file_compression.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/file_compression.h) | `crpx_file_open()`, `read()`, `write()`, `getline()`, `close()` | One stream per worker. AUTO reads magic bytes and writes by suffix. Unsupported codecs fail before output creation; compressed readers handle concatenated members and reject truncation/trailing garbage. Headers distinguish EOF, IO and allocation errors. |
| [gff3_format.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gff3_format.h) | `crpx_gff3_read()`, `from_text()`, `query()`, `set_sequences()`, `write()` | Owned GFF3 records use zero-based half-open coordinates internally. Percent escapes and comma-separated attribute values are distinct; comments/directives preserve order. FASTA association uses exact identifiers. Syntax is checked, not the ontology or Parent graph; query views live until free. |
| [nexus_common.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/nexus_common.h) | `crpx_nexus_strip_comments()` | Strips nested comments while preserving newlines and quoted labels/doubled apostrophes. It returns an owned string; unmatched brackets or quotes report parse offsets. Tree readers interpret rooting annotations before discarding other comments. |
| [quasi_random.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/quasi_random.h) | `crpx_quasi_random_new()` / `free()`; `crpx_quasi_random_next_reverse_halton()` | Context-based random-slope additive sequences and historical Halton coordinate ordering remain available for those contracts. Prefer quasi_sequence.h for deterministic reset/seek, explicit dimensions and Sobol points; these are distinct construction laws, not interchangeable speed versions. |
| [global/random_number.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/random_number.h) | `crpx_random_64bits_checked()`, `crpx_random_range_checked()`, `crpx_set_random_generator_checked()` | Shared-context RNG calls serialise state; independent random_stream.h workers give scheduling-independent sequences. Checked forms return statuses; legacy scalar/void wrappers retain their documented fallback values and context logging. No claim of mathematically disjoint streams follows from different seeds. |
| [global/hash_functions.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/hash_functions.h) | `crpx_generate_bytesized_random_seeds_from_seed()`, `crpx_get_time_128bits_checked()` | Deterministic byte-seed expansion is separate from OS entropy. Short entropy reads report IO. Checked time/elapsed queries preserve outputs on error; mutable timestamp arrays belong to the worker. |

References for these interfaces are itemised in [source references](references.md): Gascuel for BioNJ, Sankoff for parsimony, the GFF3/NEXUS specifications for formats, and the retained algorithm/source attributions for selection, hashing and substring indexing. Header contracts and the sections below distinguish independent reimplementations from historical source influences.

## Tree rooting, builders and validation
The tree remains one compact connectivity object: each node has three 32-bit indices (parent, first child, next sibling), or 12 bytes on the tested ABI. Labels, lengths, traversal/sister arrays and analysis caches remain optional separate allocations. There are no exposed node pointers or per-node reference counters.
### Implementation roots and biological roots
Every nonempty curupixa tree has one ordinary vertex selected as its implementation root, with no parent. The first-child/next-sibling orientation permits any degree, including a bifurcation, trifurcation or unary vertex. Parsing preserves the root and vertices represented by Newick; it adds no fake tip, artificial vertex or three-struct representation per biological node.

Biological rootedness belongs to the analysis and the source interpretation. A binary rooted tree commonly has $2T-1$ vertices for $T$ tips, including its bifurcating root. The same unrooted binary topology can use an existing degree-three vertex as its implementation root, requiring $2T-2$ vertices. It can instead include an artificial binary root inserted along an edge. Each tree stores one boolean for logical rootedness, available through `crpx_tree_is_rooted()` and `crpx_tree_set_rooted()`. The default is rooted for all vertex degrees, so `(A,B,C)` is a rooted trifurcation unless explicitly declared unrooted. The flag does not change vertex counts or resolve polytomies. RF takes a rooted/unrooted comparison argument and checks the flag for rooted comparisons; likelihood has an explicit artificial-binary-root convention. Edge rerooting likewise requires an explicit structural policy.

`crpx_tree_unroot()` clears logical rootedness while retaining the storage root, node IDs and all edge lengths. Unrooted algorithms ignore that orientation and suppress an artificial degree-two root in their calculations where required. This preserves references held by other software and avoids silently merging annotated vertices. The function emits an informational diagnostic when it changes interpretation.
### Changing size and retaining identities
Trees own contiguous arrays with separate count and reserved capacity. `crpx_tree_reserve()` allocates replacement arrays only when capacity must grow, copies existing entries, and commits them together after all allocations succeed. Appending a node uses spare capacity when available and otherwise grows geometrically. Applications expecting fixed-size rearrangements can reserve once. Existing NNI and SPR rearrangements reuse vertices; they do not increase node count.

Node IDs remain stable even when arrays move. Downstream code retains IDs and the tree owner, rather than addresses of private nodes. A tree revision changes after semantic mutations; optional workspaces must be refreshed, and immutable ancestry snapshots must be rebuilt for new connectivity. Stable IDs identify vertices, not a guarantee that a vertex keeps the same ancestors, descendants or biological interpretation after a rearrangement. There is no need to increment a reference counter for each node. The caller keeps borrowed input objects alive and synchronises mutation/destruction across threads.
### Rooting inside an edge
`crpx_tree_reroot_edge(tree, child, fraction, policy, &root)` places a binary root inside the edge from `child`'s parent to `child`. The fraction is measured from the parent. The policies are:
- `CRPX_TREE_REUSE_BINARY_ROOT`: suppress the old bifurcating root, join its two incident lengths, and reuse that vertex ID as the new root. This keeps node count fixed and leaves a strictly binary tree binary. The root label remains attached to its reused ID and therefore moves with it.
- `CRPX_TREE_KEEP_OLD_ROOT`: append one new root, keeping the old root vertex and its label at their former location. The old root can become unary. This also handles an implementation root of degree three or higher; a degree-three root becomes bifurcating after edge reorientation.

Neither policy deletes or renumbers existing vertices. Leaves retain their IDs and names. Internal labels remain vertex-attached; the downstream application must reassess support values or other annotations whose biological meaning depends on the original topology. Root stem metadata follows the new root and is excluded from pairwise tip distances. Unknown lengths propagate through sums/splits as unknown; signed lengths remain supported by the general representation, and unrepresentable sums return `OVERFLOW`.

The old root must have at least two children. Unary root stem chains return `UNSUPPORTED`, allowing the application to decide whether to remove, annotate or retain those vertices. Reuse also returns `UNSUPPORTED` when the old root has more than two children; select `KEEP_OLD_ROOT` to represent the additional root explicitly. There is no silent dropping of labels or unary chains.

Fractions zero and one still place a binary root on the selected edge, adding a zero-length segment when the original length is known. This preserves a tip even when rooting exactly at its edge endpoint. To root at an existing internal vertex without inserting an extra zero segment, use `crpx_tree_reroot()` instead. A zero-length edge permits any fraction but supplies no unique geometric placement. No automatic midpoint or diameter choice is made by this primitive.

The function prepares replacement connectivity and optional length/label-pointer arrays in $O(\mathrm{capacity})$ scratch, preserving the original tree, capacity, revision and output argument if any check/allocation fails. It copies label pointers without duplicating their strings and commits only after reorientation succeeds. The old tree object remains the owner. Reuse keeps the node count fixed; this transactional implementation trades temporary capacity-proportional storage for a simple failure contract. Numerical analyses that do not root trees incur none of this scratch cost.
### Bulk appending without permanent per-node tails
Ordinary `crpx_tree_add_node()` remains convenient for bounded-degree construction; appending to a parent scans its siblings. Newick parsing already tracks construction tails and remains linear. For public bulk construction, use an optional `crpx_tree_builder`:
```c
crpx_tree_builder *builder;
crpx_tree *tree;
crpx_node_id root, tip;
/* Check all returned statuses in application code. */
crpx_tree_new(&tree);
crpx_tree_builder_new(&builder);
crpx_tree_reserve(tree, 4001);
crpx_tree_builder_append(builder, tree, CRPX_NODE_NONE, &root);
for (size_t i = 0; i < 4000; ++i)
  crpx_tree_builder_append(builder, tree, root, &tip);
crpx_tree_builder_free(builder);
crpx_tree_free(tree);
```
The first bind or external topology mutation requires an $O(V)$ validation/tail refresh. Appends through that builder then use the cached tail in constant sibling work, with amortised allocation growth. Child order is preserved. Geometric tail capacity belongs to the builder, never to every tree; `storage_size()` reports it. Keep the bound tree alive until resetting, rebinding or freeing the builder. Reset drops its borrowed identity while retaining tail capacity. A private topology generation (one 64-bit value per tree) separates connectivity changes from ordinary semantic revisions: interleaving label/length annotation with every append keeps the cached tail path. External reparenting/rerooting/rearrangement triggers a safe refresh. This adds no per-node storage.

Polytomies do not require a second tree class: the existing three-index representation also stores a binary node in 12 bytes, and traversing children across the whole tree remains $O(V)$. Optional sister lookup costs one index per node only when requested; a unique sister exists for binary parents. Binary-specific reconciliation/proposal/PIC algorithms may still enforce bifurcation. Automatically resolving polytomies with zero edges would change split-based distances and parsimony assumptions, and zero edges can make continuous-trait models singular. Curupixa therefore preserves the represented topology and lets each algorithm specify its biological requirements.
### Reusable policy validation
`crpx_tree_validate()` checks connectivity alone. The general tree can legitimately retain missing names, duplicate names and finite signed lengths. `crpx_tree_validate_policy()` adds explicitly selected requirements:
| Flag | Requirement |
| --- | --- |
| `CRPX_TREE_REQUIRE_NAMED_TIPS` | Nonempty tip names. |
| `CRPX_TREE_REQUIRE_UNIQUE_TIPS` | Nonempty, exactly unique tip names; case-sensitive. |
| `CRPX_TREE_REQUIRE_COMPLETE_LENGTHS` | Every inspected edge has a length. |
| `CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS` | Present lengths are nonnegative. |
| `CRPX_TREE_REQUIRE_POSITIVE_LENGTHS` | Present lengths are strictly positive. |
| `CRPX_TREE_INCLUDE_ROOT_STEM` | Apply the selected length checks to the root stem too. |
| `CRPX_TREE_REQUIRE_ROOTED` | Logical-rootedness flag is true. |
| `CRPX_TREE_REQUIRE_BINARY` | Every internal vertex has exactly two children; a one-tip tree is allowed. |

Sign checks and completeness are independent. For example, combine complete/nonnegative lengths for discrete likelihood, or complete/positive lengths for a Brownian calculation that requires positive edges. The root stem is excluded by default. Missing required lengths return `NOT_FOUND`; naming/sign violations return `INVALID_ARGUMENT`; unsupported degrees under the binary policy return `UNSUPPORTED`. Structural errors retain the ordinary structural-validation status.

Likelihood and data-mapping entry points continue to validate their own modelling requirements. An application can use the shared policy validator to report unsuitable input earlier, without maintaining its own tree walk. General storage and operation-specific validation serve different purposes: accepting signed lengths for distance-based estimation does not make a probabilistic transition valid at a negative evolutionary time.
### Checks
`test_tree_extensions` roots on every edge at endpoint/interior fractions for several binary and polytomous topologies, and checks all taxon-pair distances, original labels/IDs, stem transfer, revision invalidation, missing/signed/zero lengths and unsupported unary roots. Reserved 1,000/2,000/4,000-tip star builds check ordered labelled/length-annotated tail appends and external-topology refresh. Allocation counts prove no validator/tail refresh occurs between annotated appends; only occasional geometric tail growth allocates. `test_tree_allocation` intercepts allocators only in its local implementation compilation and injects every allocation failure in the rooting transaction, checking unchanged Newick, storage, revision and output; failed builder growth can be retried.

## Logical rootedness and downstream migration
Every tree and collection defaults to logically rooted unless explicitly declared unrooted. The supplied storage root is interpreted as the root, including when it has three or more children. Thus both `((A,B),C)` and `(A,B,C)` read as rooted; the latter remains a trifurcation. This is an interpretation convention, not an inference of ancestry from syntax. The reversible stationary likelihood pulley principle still applies to root-invariant calculations (Felsenstein, 1981, doi:10.1007/BF01734359); non-reversible models and time trees retain their directional requirements.
### Metadata and reading
`crpx_tree_is_rooted()` and `crpx_tree_set_rooted()` query or declare interpretation. `crpx_tree_unroot()` clears the flag, reports INFO when it changes, and preserves every node ID, label and length. The storage root remains for traversal. Changing the flag invalidates prepared analyses. `crpx_tree_require_rooted()` and `CRPX_TREE_REQUIRE_ROOTED` provide checked entry conditions.

Plain Newick and NEXUS TREE default to rooted, at every root degree. Leading `[R]`/`[&R]` and `[U]`/`[&U]` comments and NEXUS UTREE declare interpretation explicitly. The `*_with_rooting()` readers accept a caller-known context without editing input. Contradictory declarations return an error. Unannotated default reads issue a warning; output records `[&R]` or `[&U]`. Collections reject mixed rootedness transactionally; their setter applies to all owned trees.

Explicit rerooting marks its output rooted and warns when replacing an existing root. Node-indexed history constructors, UPGMA and single-linkage produce rooted hierarchies; NJ/BioNJ explicitly return unrooted trees. Clone, resolution and source-preserving transformations retain the source flag. Changing rootedness directly declares the meaning of the existing storage root; it does not infer a root or alter connectivity. `crpx_tree_unroot()` preserves IDs, labels, lengths and traversal orientation and emits INFO when interpretation changes. Root-location queries leave input unchanged; applying a root sets the flag and warns when replacing one. Tree-edit rollback restores the previous flag along with connectivity.

`crpx_tree_space_is_rooted()` and `crpx_tree_space_set_rooted()` provide collection semantics. The first insertion establishes the interpretation of an empty undeclared collection; later entries must agree. Explicitly changing the collection flag applies to all owned trees. Mixed-rootedness appends and merges fail transactionally. Clone, selection and compaction preserve the interpretation, including for empty outputs. Leading rooting comments are supported Newick conventions, not mandatory Newick syntax; nested annotation-like text does not declare a root. NEXUS `UTREE` conflicts with `[&R]`, and declared reader contexts also reject contradictory annotations. Failed file reading returns no partial collection.

### Downstream compatibility
Version 0.3.1 supersedes 0.3.0's unrooted default while preserving the tree reader signatures and opaque pointers. Reconciliation API renames are separately listed in [public API migration](developer.md#public-api-naming-and-migration). Callers expecting unrooted bare input should use `CRPX_TREE_ROOTING_UNROOTED` or clear the flag before preparing analyses. Summaries, random moves, tree search and sampling dispatch from this interpretation. Explicit unrooted split/quartet comparisons and stationary reversible fixed-length marginal likelihoods ignore root location. Rebuild snapshots and fitted distributions after changing metadata.
### Directional algorithms and safe limitations
Prepared `crpx_dli_reconcile()` uses two passes for an unrooted gene against a rooted species tree; `crpx_dli_reconcile_all_roots()` additionally returns the complete candidate vector. It accumulates directional messages once and scores edge roots without rerooting the gene tree for each candidate. The directional recurrence is preserved in the recommended prepared implementation. Its near-linear gene-tree work differs from optimising a summary over the graph of divisions gathered from many trees.

Storage LCA, parent, depth and traversal queries can be used to implement root-independent paths and quartets. Their returned direction does not assert biological ancestry. Scientific calculations that interpret that direction must inspect the logical flag or receive a previously validated rooted snapshot. Root-invariant outputs must be checked under alternate storage roots.

Rooted-only models reject unrooted input through a reported status. Rooting an unrooted tree to improve a numerical objective requires an explicit operation and diagnostic; it does not infer a biological root. Date models require explicit ancestry. A non-reversible root distribution cannot invoke the pulley principle. Stationary reversible marginal likelihoods can use either interpretation; integration over storage-root subdivisions can require additional restrictions. The module-specific sections below and their public headers give exact supported conditions.

### Common rooting of a treespace
`crpx_tree_space_root_compact()` explicitly creates rooted copies at a common reference-tip edge. The alphabetical first taxon is the default reference, or the caller can supply one. For pendant anchors each unrooted split maps bijectively to its side excluding the anchor. All anchors therefore tie in the number of distinct non-trivial clades, with the same additional all-but-reference root clade. This is an exact compactness tie within the declared pendant-anchor family; it does not claim an unrestricted optimum over arbitrary internal rootings or biological evidence. The function reports that limitation. Inputs and their weights are preserved.

### Diagnostics and concurrency
Register `crpx_status_set_handler(crpx_logger_status_callback, context)` for status reports and `crpx_diagnostic_set_handler(crpx_logger_diagnostic_callback, context)` for explanatory ERROR/WARNING/INFO messages in each worker. Restore both previous bindings before releasing callback data. Their storage is thread local; a shared live runtime context serialises output. No library method calls `exit()` or `abort()`. Unsupported scientific cases return an error. Keep per-worker random streams and mutable workspaces independent, and retain immutable prepared distributions until all readers finish.

### Likelihood and reconstruction
`likelihood.c` checks rootedness in the shared evaluator and in incremental session kernel preparation. A logically unrooted tree is accepted for marginal pruning only when `crpx_substitution_model_is_reversible()` confirms detailed balance with the model's actual root frequencies. Analytic Poisson/F81/HKY models satisfy this property; a general `rates4` or dependent binary-pair model must pass the numerical balance test. This is the pulley principle of Felsenstein (1981), doi:10.1007/BF01734359. Symmetry of selected rate parameters alone is insufficient if the supplied root frequencies are not stationary.

Fixed edge transitions obey the semigroup property, so insertion of an artificial binary storage root does not change the likelihood when its two lengths sum to the original edge length. Integrating the two lengths independently under sitewise exponential distributions does not have that property. On a logically unrooted tree with a binary storage root, `CRPX_BRANCH_SITEWISE_EXPONENTIAL` therefore requires the existing `collapse_binary_root` option and an explicit combined `root_edge_value`. Other degree-two vertices remain explicit model edges, as documented in `likelihood.h`.

`reconstruction.c` obtains marginal node-state probabilities through the same guarded likelihood evaluator. Those probabilities may describe internal vertices of an unrooted tree under a reversible stationary model; calling them biological ancestors still requires external rooting information. Joint ancestral maximum-likelihood states require explicit rootedness because maximising an extra artificial root state differs from marginalising it. Prepared likelihood bindings preserve rootedness by cloning the tree. Sessions recheck the live tree and model rather than caching an unchecked interpretation.

`character_analysis.c` delegates likelihood to the same evaluator. Its unordered unit-cost parsimony, `parsimony.c`, and ordered parsimony in `reconstruction.c` are root invariant. A custom cost matrix on an unrooted tree must be symmetric and satisfy the triangle inequality. Symmetry makes reversal harmless; the triangle inequality makes insertion/suppression of an artificial root harmless. Directed or non-metric matrices require explicit rootedness. The shared check is in `parsimony_internal.h`; the transformation kernels themselves remain private.

### Comparative methods
`continuous_traits.c` requires explicit rootedness for Brownian root-mean estimation, ancestral reconstruction and signed independent contrasts. The existing result contracts refer to that root, so the implementation does not choose one silently. `phylogenetic_regression.c` similarly requires rootedness for root-to-MRCA Brownian covariance, but allows stationary OU covariance/prediction on unrooted trees: its covariance uses patristic distance only. See Felsenstein (1985), doi:10.1086/284325, and the formulae in `phylogenetic_regression.h`.

`trait_association.c` allows edge-disjoint contrasting pairs on either interpretation: pairing paths does not use a biological ancestral state. Binary nodal dispersion requires a rooted tree because it accumulates changes through directed mergers. `stochastic_mapping.c` samples a bridge along an explicitly ordered branch between two supplied endpoint states; it accepts no tree and therefore has no tree-root assumption to test.

### Topology, distances and visualisation
`ancestry_index.c` stores a rootedness snapshot and exposes `crpx_ancestry_index_is_rooted()`. Its LCA, parent and depth queries refer to the computational storage orientation, so the index remains usable for unrooted path algorithms. The same convention applies to `crpx_tree_lca()` and `crpx_tree_is_ancestor()` in `topology_distance.c`; those queries by themselves do not establish a biological ancestor.

Rooted RF in `topology_distance.c` and rooted preparations in `tree_comparison.c` require explicit rootedness. Kendall–Colijn comparisons additionally require rooted preparations. Unrooted RF, weighted splits, branch scores, patristic distances and path differences remain available for either logical interpretation. `quartet_distance.c` uses computational ancestry to obtain root-independent paths. Rooted triple preparation in `triplet_distance.c` requires a biological root; use quartets for unrooted topology comparison.

`splitset_distances.c` and `spr_distance.c` compare canonical unrooted bipartitions. The former uses the existing packed `uint64_t` bipartition representation, and the latter accepts either those splitsets or packed input. Their results do not change when only the storage root changes. `upgma.c` declares UPGMA and single-linkage hierarchies rooted; neighbour joining and BioNJ produce logically unrooted trees.

`tanglegram.c` currently optimises child orders while preserving rooted subtree blocks. It now requires explicitly rooted inputs. An optimiser over all unrooted embeddings/root choices remains separate work; the present implementation returns an error rather than silently restricting an unrooted tree according to an arbitrary storage root.

### Stable path coordinates and repeated comparisons
Prepared comparison indices and stationary OU covariance share one selected-node postorder pair accumulator. It forms paths by adding the two descendant-side distances at their storage LCA, rather than subtracting root-to-node distances. Thus a short path below a very long shared ancestral edge remains representable. Requested pairs are visited once; subtrees without requested tips are skipped and edges above their common ancestor add no coordinates. Stored annotations are still validated according to the public operation's contract. Explicit missing-length fallbacks are ordinary reads and do not emit ERROR diagnostics on successful calculations. Standalone patristic matrices retain their measured direct-write hot loop; forcing them through the general pair collector caused regressions. A unary storage-root prefix uses the selected-node collector so irrelevant prefix sums cannot overflow valid local paths.

Comparison indices pack off-diagonal pair coordinates, omit rooted KC coordinates for unrooted preparations, and omit weighted coordinates when `with_lengths=false`. All scientific scores keep their definitions. The classification of trivial splits is stored once with each prepared split, so repeated RF/branch-score calls do not recount mask bits. There is no mutable global cache and no change to tree connectivity or public call signatures. See the [calculation review measurements](../benchmarks/tree-pairs-2026-12-21/REPORT.md#calculation-review) for timings, allocations and limitations.

Stationary OU covariance uses dimensionless sums $\alpha\,d(i,j)$ along actual paths and evaluates $\exp[-\log(2)-\log(\alpha)-\alpha\,d(i,j)]$. Zero distances use the directly computed variance $0.5/\alpha$. Scaling each edge before summation avoids raw-distance overflow when alpha is small; saturating an unrepresentably large dimensionless sum is safe because its covariance is already numerically zero. Combining variance and decay in log space preserves covariances that would disappear if `exp(-distance)` underflowed first. OU covariance and prediction remain available on unrooted trees, with root stems ignored; Brownian covariance retains its explicit biological-root requirement and root-to-MRCA interpretation.

## tree_lengths.h — normalisation and optional length assignment
Include `<curupixa/tree_lengths.h>` or `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. These functions treat branch lengths as mechanical edge weights; their biological units remain the caller's responsibility. No statistical test or topology optimisation is bundled into length fitting. Topology-only RF, greedy dSPR, quartet objectives and combinatorial DL/ILS reconciliation intentionally ignore lengths under their documented scoring contracts; supplying or fitting lengths does not change those objectives. Weighted RF and branch-score comparisons are separate existing APIs. Length-weighted reconciliation requires a separately defined event objective; it is recorded in the roadmap rather than silently changing current event counts.

### Normalisation and missing lengths
`crpx_tree_lengths_normalise(tree,&copy,&original_total)` returns an independent tree whose non-root edges sum to one. The original remains unchanged, the stem annotation is preserved unchanged, and the optional total permits restoration of the original edge scale. No permanent original-scale field is added to the tree. Complete finite nonnegative edge lengths and a positive representable total are required; zero or partial totals return recoverable errors. Missing annotations differ from zero-length edges. `crpx_tree_lengths_uniform(tree,1,&copy)` explicitly replaces every non-root edge by one in a copy, retaining the stem and other annotations; it can supply unit weights before an analysis requiring complete lengths. This is a deliberate transformation, including when the input has existing weights. For optional reads, `crpx_tree_branch_length_or()` returns an explicit finite default or NaN without reporting absence as an error.

`crpx_tree_length_options_init()` enables per-input normalisation and requires supplied lengths. Set `missing=CRPX_LENGTHS_UNIT_IF_ABSENT` to explicitly use one per non-root stored edge for an entirely unannotated observation; an INFO diagnostic reports this choice. Partial annotations still fail. A unit edge is defined by storage: inserting a degree-two vertex and assigning one to both segments changes path lengths. Unit-edge patristic distances count stored edges and are not invariant to such subdivisions. Existing `crpx_tree_patristic_distance()` and `crpx_tree_patristic_matrix()` retain their explicit `missing_length` argument: pass NaN for strict checking or 1 to impute missing edges. A matrix of these distances is a path-length matrix; the path-difference distance is a subsequent comparison of two such matrices.

### Prepared distribution and assignment
`crpx_tree_length_model_new()` prepares either `CRPX_LENGTHS_FEATURE_MEAN` or `CRPX_LENGTHS_OLS`. Inputs need the same unique taxa and logical rootedness. Multiplicity times an optional nonnegative likelihood factor defines each observation's mass; zero-mass observations are excluded. Normalisation divides each observation by its own total before pooling. Disable it only when raw input scales are comparable. A posterior sample ordinarily already includes likelihood through its sampling frequency; extra likelihood weighting is a deliberate change of distribution. The preparation owns its names and statistics and retains no input pointers. It is immutable and shareable; assignment scratch belongs to each call.

`crpx_tree_length_model_assign(model,target,&copy)` clones the target, retaining its labels, logical rootedness and root stem. The supplied topology is never changed. This can be applied to consensus, HIPSTR, sampled topologies or representatives after their scores have been calculated. To fit a medoid to its cluster, build a tree space from the members identified by the representative's `assignments`, with their original weights, and fit only that cluster. An unmodified medoid is an observed member with its source lengths; an optionally fitted copy retains that topology but has derived lengths.

For feature means, sum all segments of an identical feature within each observation, then average those totals conditional on that feature occurring. Features are clades for rooted collections and canonical bipartitions for unrooted collections; terminal features are included. Two root-child edges of an unrooted binary storage root represent one split, so their weights are summed. The conditional mean is $\bar l_f=\sum_{t:f\in t}w_t l_{tf}/\sum_{t:f\in t}w_t$. Duplicate segments in a target share this identifiable total equally. An unseen feature stays missing and generates a WARNING; it never inherits an arbitrary target annotation. Expected preparation work is $O(\sum_t V_t\lceil T/64\rceil)$ plus name lookup costs, with hash-indexed exact 64-bit feature masks. Retained statistics require $O(F\lceil T/64\rceil)$ storage for $F$ distinct features. Conditional means on different splits need not sum to one on an arbitrary target; call normalisation afterwards if that is wanted.

For OLS, first average the observations' patristic matrices on the common named taxa. On a fixed target topology fit $\min_l\sum_{i<j}(\bar d_{ij}-\sum_{e\in P(i,j)}l_e)^2$. The path-incidence matrix uses unrooted splits regardless of the target's biological rootedness. Root position and unary subdivisions cannot be separately identified from tip distances: identical columns are grouped and their fitted total shared equally. A unary edge above all taxa has zero contribution and receives zero; the root stem itself remains untouched. Multifurcations are supported. Pivoted Householder QR (`crpx_lstsq`) avoids normal equations and reports numerical rank failure. This is unconstrained OLS: negative estimates are allowed, reported with a WARNING and never silently clipped; algorithms requiring nonnegative weights may reject them. Nonnegative least squares is future work.

OLS preparation computes weighted mean patristic distances without retaining a clade/split union in $O(\sum_t V_t T)$ work with $O(T^2)$ retained matrix storage. The current dense reference fit uses $O(T^2 E^2)$ work and $O(T^2 E)$ storage for $E$ distinct target splits, so it is optional fitting, not a calculation to repeat inside every fast score. All failures return statuses; constructors/assignment leave a NULL output. Use one preparation for repeated target assignments rather than rebuilding its observations.

```c
crpx_tree_length_options options;
crpx_tree_length_options_init(&options); /* normalise observations, require lengths */
crpx_tree_length_model *model = NULL;
crpx_tree *annotated = NULL;
crpx_status status = crpx_tree_length_model_new(space, NULL, CRPX_LENGTHS_OLS,
                                               &options, &model);
if (status == CRPX_OK)
  status = crpx_tree_length_model_assign(model, representative, &annotated);
/* annotated is an independent fitted copy on success. */
crpx_tree_free(annotated);
crpx_tree_length_model_free(model);
```

- Cavalli-Sforza and Edwards (1967), *Phylogenetic analysis: models and estimation procedures*, Evolution 21:550–570, doi:[10.1111/j.1558-5646.1967.tb03411.x](https://doi.org/10.1111/j.1558-5646.1967.tb03411.x): least-squares tree estimation.
- [Numerical foundation](core.md#numerical-foundation): the full-column-rank pivoted QR contract used by the fixed-topology fit.
- [Development roadmap](developer.md#outstanding-algorithms-and-scale-limits): tree-specific minimum-evolution improvements, nonnegative fitting, rogue taxa and diversity-preserving pruning.

## Root selection from branch lengths
`rooting.h` provides midpoint, minimum-variance and minimal ancestor deviation (MAD) root selection in `curupixa_phylogenetics`. Each function reads a tree and returns an edge, a position along that edge and the value of its objective. Root selection leaves the tree unchanged. A separate call to `crpx_tree_reroot_edge()` applies the selected location.

The stored root supplies an orientation for traversal. These calculations search the entire metric tree, treating an existing binary root as a subdivision of an edge. The resulting location is an estimate of the biological root under the assumptions of the selected method. Applying that location preserves the topology and distances between tips; it does not impose a clock or make the branch lengths ultrametric.
### Input and output
Supply a structurally valid tree with at least two tips and complete, finite, non-negative lengths on every edge. The root stem is ignored. Multifurcations and unary internal vertices are accepted. A unary storage root is rejected with `CRPX_ERROR_UNSUPPORTED`, because traversing its stem would add a terminal vertex without a taxon. Remove that stem or supply a different representation before selecting a root.

A `crpx_root_location` contains `child`, `fraction` and `score`. The selected edge joins `child` to its parent in the input tree. If its length is $l$, the returned position is $x=l\,\mathtt{fraction}$ from the parent. Fractions zero and one denote existing vertices; a zero-length edge is represented with fraction zero. The location refers to the input node IDs and orientation, so calculate it again after editing the tree.

The methods minimise different quantities. Midpoint returns the maximum distance from its root to a tip, in the input length units. Minimum variance returns the population variance of root-to-tip distances, in squared input units. MAD returns a dimensionless root-mean-square deviation between zero and one. These scores describe clock-likeness according to their respective definitions; they are not posterior root probabilities.

Exactly equal calculated scores are resolved by the smallest child ID, with the smallest fraction on a constant edge. Floating-point rounding can resolve mathematically tied candidates differently after changing the representation. Several adjacent edges can represent the same optimal vertex, and a connected set of zero-length edges can represent the same metric point. The interface returns one representative rather than enumerating tied locations.
### Using a selected location
```c
#include <rooting.h>

crpx_root_location location;
crpx_status status = crpx_tree_root_mad (tree, NULL, &location);
if (status == CRPX_OK) {
  crpx_node_id root;
  status = crpx_tree_reroot_edge (tree, location.child, location.fraction,
                                 CRPX_TREE_KEEP_OLD_ROOT, &root);
}
```
`CRPX_TREE_KEEP_OLD_ROOT` preserves the old vertex and appends a new root; the old vertex can become unary. For an existing binary root in a tree with more than two tips, `CRPX_TREE_REUSE_BINARY_ROOT` instead suppresses that subdivision and reuses its node ID. Choose the policy according to how internal labels and external arrays should be handled. The existing rerooting operation moves the old root label when reusing it; reassess support annotations after rerooting.

Passing `NULL` as the calculation workspace allocates temporary storage. For repeated calculations, construct a `crpx_rooting_workspace` with `crpx_rooting_workspace_new()`, pass it to any of the three methods, and release it with `crpx_rooting_workspace_free()`. Capacity is retained between calls, including calls on unrelated trees. No tree pointer is retained. Concurrent calculations may share a read-only tree when each uses a separate workspace. Outputs remain unchanged on failure, and no worker threads or global mutable state are introduced.
### Midpoint
Let $d(u,v)$ be the sum of edge lengths on the path between two points. Find a pair of tips $a,b$ attaining the diameter
$$
D=\max_{i,j}d(i,j).
$$
The midpoint root lies halfway along their path. Equivalently, it minimises
$$
M(r)=\max_i d(r,i),\qquad M(r_*)=D/2.
$$
Two traversals identify diameter endpoints. Distances from both endpoints then locate the centre by examining the edges. This requires $O(v)$ time and storage for $v$ stored vertices, including multifurcations. An all-zero tree has score zero and an arbitrary representative root determined by the tie rule.

Midpoint rooting uses equality of accumulated evolutionary distance as a guide to ancestry. Strong rate differences can displace the selected root even when the topology and branch lengths are known accurately. Mai, Sayyari and Mirarab give a linear-time treatment alongside their minimum-variance method [1].
### Minimum variance
For $n$ tips, define
$$
\bar d(r)=\frac{1}{n}\sum_i d(r,i),\qquad
V(r)=\frac{1}{n}\sum_i\bigl(d(r,i)-\bar d(r)\bigr)^2.
$$
Consider an edge of length $l$ directed from its stored parent $p$ to child $c$, and let $C$ be the tips on the child side. Moving the root a distance $x$ along this edge increases distances to tips outside $C$ by $x$ and decreases distances to tips inside $C$ by $x$. Write $s_i=-1$ for $i\in C$ and $s_i=1$ otherwise. Then
$$
d(r(x),i)=d(p,i)+s_i x,
$$
so
$$
V(r(x))=V(p)+B x+A x^2,
$$
where
$$
A=1-\bar s^2,\qquad
B=2\left[\frac{1}{n}\sum_i s_i d(p,i)-\bar s\,\bar d(p)\right],\qquad
\bar s=1-\frac{2|C|}{n}.
$$
For $A>0$, the minimum on this edge is
$$
x_* = \min\left(l,\max\left(0,-\frac{B}{2A}\right)\right).
$$
Subtree tip counts and distance sums provide the coefficients in constant time per edge. Propagating the quadratic to the child supplies the variance needed for the next edge. The global minimum is found in $O(v)$ time with $O(v)$ storage. This is the objective introduced by Mai, Sayyari and Mirarab [1]. Every tip has equal weight; the denominator is $n$, rather than the sample-variance denominator $n-1$.
### Minimal ancestor deviation
For a candidate root $r$, let $\alpha_r(i,j)$ be the last common ancestor of tips $i,j$ under the induced orientation. For a positive-distance pair, define
$$
\delta_{ij}(r)
=\frac{d(\alpha_r(i,j),i)-d(\alpha_r(i,j),j)}{d(i,j)}.
$$
The common path from the root to the ancestor cancels, giving the useful identity
$$
\delta_{ij}(r)=\frac{d(r,i)-d(r,j)}{d(i,j)}.
$$
The implemented MAD objective is the A1-B1 definition of Tria, Landan and Dagan [2]: the root-mean-square relative deviation over tip pairs,
$$
R(r)=\left[\frac{1}{|P|}\sum_{(i,j)\in P}\delta_{ij}(r)^2\right]^{1/2}.
$$
For strictly positive tip distances, $P$ contains all $\binom n2$ unordered pairs. On trees containing zero-length paths, Curupixa omits pairs with $d(i,j)=0$ from both the numerator and denominator. If no positive-distance pair remains, MAD returns `CRPX_ERROR_INVALID_ARGUMENT`. No small positive constant is substituted for a zero length. This convention makes the treatment of coincident tips explicit and need not match packages that regularise lengths before calculating MAD.

On an edge, pairs on the same side have constant deviations. For a pair straddling the edge, the difference of root-to-tip distances changes linearly with root position, so its squared deviation is quadratic. Summing these contributions gives
$$
S(r(x))=S(p)+B_e x+A_e x^2,\qquad S(r)=|P|R(r)^2.
$$
We minimise this quadratic on each edge, including endpoints. Its constant term includes same-side pairs as well as straddling pairs. Omitting same-side contributions would compare different objectives between candidate edges.

To accumulate coefficients efficiently, traverse from each tip $i$. For a directed edge away from $i$, let $u$ be its near endpoint, $q=d(i,u)$, and $J$ the tips beyond its far endpoint. Accumulate the subtree sums
$$
H_1=\sum_{j\in J,\ d(i,j)>0}\frac{1}{d(i,j)},\qquad
H_2=\sum_{j\in J,\ d(i,j)>0}\frac{1}{d(i,j)^2}.
$$
The contribution to the quadratic along this direction is
$$
A_i=4H_2,\qquad B_i=4(2qH_2-H_1).
$$
If this direction reverses the stored edge, substitute $y=l-x$, giving coefficients $A_i$ and $-B_i-2A_i l$ in the stored direction. Each straddling pair is encountered from both tips; dividing accumulated coefficients by two counts it once. The initial value of $S$ is calculated at the stored root and propagated across edges. Each source-tip traversal takes $O(v)$ time and reuses the same arrays, giving $O(nv)$ time and $O(v)$ scratch. For ordinary phylogenetic trees, $v=O(n)$ and the time is quadratic in tip count.

The original MAD formulation assumes contemporaneous taxa. It evaluates departures from equal ancestral distances without changing the supplied branch lengths. Applying it to serially sampled taxa would require a separate justification or an extension incorporating sampling times.
### Numerical calculations and validation
Lengths are internally divided by the maximum edge length, and accumulated quantities use `long double`. Scores for midpoint and minimum variance are converted back to their original units. A score exceeding the finite `double` range returns `CRPX_ERROR_OVERFLOW`; conversion to `double` can underflow for extremely small variance. Long double precision and range depend on the platform, and nearly tied minima should be interpreted accordingly.

`test_rooting` compares selected locations and scores with independent numerical minimisation on every edge. Its reference distances come from all-pairs shortest paths, and MAD is calculated directly from pairwise root-to-tip differences. Tests also apply the selected roots and check preservation of tip identities and pairwise distances. Fixtures cover ultrametric and non-ultrametric trees, two-tip trees, multifurcations, unary internal vertices, zero lengths and invalid inputs.
### References

- [1] Mai U, Sayyari E, Mirarab S (2017). Minimum variance rooting of phylogenetic trees and implications for species tree reconstruction. *PLOS ONE* 12: e0182238. [doi:10.1371/journal.pone.0182238](https://doi.org/10.1371/journal.pone.0182238).

- [2] Tria FDK, Landan G, Dagan T (2017). Phylogenetic rooting using minimal ancestor deviation. *Nature Ecology & Evolution* 1: 0193. [doi:10.1038/s41559-017-0193](https://doi.org/10.1038/s41559-017-0193). The [authors' manuscript](https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad-preprint.pdf) includes the detailed algorithm and alternative definitions.

## Choosing a distance
| Entry point | Result and assumptions |
| --- | --- |
| `crpx_tree_rf_distance()` in `topology_distance.h` | Exact rooted or unrooted RF for two trees with unique matching tip labels. |
| `crpx_splitset_compare()` in `splitset_distances.h` | Exact unrooted split RF and/or assignment h-distance on explicitly matched taxon bits. Positive smaller-side penalties for unmatched splits. Request RF alone to avoid assignment work. |
| `crpx_gene_species_split_distances()` | Same RF/positive-penalty assignment, with species leaves expanded into the gene-copy taxon space. |
| `crpx_tree_spr_distance()` in `spr_distance.h` | Unrooted greedy dSPR, exact RF, historical h-distance, common-cherry-reduced h-distance and a separate crossing-prune diagnostic. Unique matching labels. |
| `crpx_splitset_spr_distance()` | Same heuristic on precomputed splitsets sharing an explicit taxon bit order. Useful for repeated comparisons. |
| `crpx_gene_species_spr_distance()` | Same heuristic with an explicit gene-leaf to species-leaf map and expanded gene-copy taxon space. |

All distances ignore branch lengths, root stems and internal labels. Split extraction ignores trivial edges, deduplicates identical splits and handles polytomies without resolving them. One expanded species tip represents a multifurcation among its gene copies; absent species contribute no bits. Within-species gene relationships can consequently remain unresolved in the expanded species tree.

## Greedy dSPR and hdist conventions
The heuristic removes common splits, compresses common cherries, finds a minimum-cost matching between remaining splits, chooses a small matched disagreement, prunes it, and repeats. `spr` counts these pruning rounds. `spr_extra` counts rounds in which the selected prune straddles both sides of a remaining gene split. The caller decides whether and how to use that diagnostic.

This greedy estimate has no guarantee of equalling, bounding or defining a metric for exact SPR distance. Equal-cost assignment ties, taxon bit order and comparison direction can affect it. The tree adapter uses the first tree's leaf node order for bits; the explicit splitset interface gives the caller control of that order. It stops when either disagreeing split list is empty. An unresolved tree can therefore have positive RF and zero dSPR against a resolved tree.

The `hdist` and `reduced_hdist` fields preserve the historical **zero dummy-edge penalty** used within genefam-dist's dSPR algorithm. In contrast, `crpx_splitset_compare()` charges the smaller-side cardinality for an unmatched split. These agree when both trees have the same number of unique splits, including ordinary strictly binary trees with the same taxa. Use the positive-penalty interface when unequal resolution should incur a cost. Neither interface applies an implicit normalisation.

Curupixa corrects the reference's skipped one-pair assignment: discordant quartets have RF 2, h-distance 2 and dSPR 1. Tests against 160 seeded random pairs of binary trees with 4–12 taxa matched every RF result and every non-degenerate h-distance; the reference returned zero in 18 one-pair cases. SPR counts matched in 134 pairs. The remaining counts and crossing-prune diagnostics can differ because the new assignment solver and split processing choose different ties. These comparisons establish a semantic successor, with the changes stated here.

Tree-derived splitsets batch unmatched-row restriction across common-cherry collapse. The smallest canonical cherry is still selected at each step; sorting/deduplication happens once after a non-empty collapse sequence. When no cherry collapses, unmatched row order remains intact because it breaks assignment ties. The packed interface retains eager reduction for arbitrary, potentially incompatible rows. This improves repeated tree comparisons without changing their reported scores or pruning traces or allocating more workspace.

## Memory and parallel use
Construct one `crpx_spr_workspace` per concurrent worker. Construction allocates only its small control object. Subsequent calls reuse capacity; `crpx_spr_workspace_storage_size()` reports owned bytes excluding allocator overhead, and `clear()` releases retained capacity. No borrowed tree or splitset pointers survive a call. Multiple threads may read shared input trees/splitsets with separate workspaces; mutation and destruction require caller synchronisation.

For $a,b$ input splits and $T$ taxon bits, scratch costs $O((a+b)\lceil T/64\rceil + \max(a,b)^2)$ storage. It stores scalar assignment costs and recomputes bitsets only for selected matches, replacing the reference's all-pairs disagreement bitsets. One square assignment costs $O(\max(a,b)^3)$ time; pruning may require several assignments. This remains an optional expensive calculation. Tree adapters additionally extract descendant bitsets in $O(V\lceil T/64\rceil)$ storage. Precompute splitsets when appropriate, and use RF alone when assignment/SPR is unnecessary.

## Ordinary quartet comparisons
`crpx_quartet_index_new()` prepares topological pairwise distances between selected, distinct tips. The arrays for two trees must list corresponding tips in the same order. Extra unselected tips are permitted; labels and branch lengths are ignored. `crpx_quartet_topology()` returns the induced topology of one quartet, including unresolved topology. `crpx_quartet_compare()` returns resolved agreement, resolved conflict, one-sided resolution and jointly unresolved counts. `crpx_quartet_disagreements()` counts unequal topologies, treating two unresolved quartets as agreement. The separate counts permit another weighting or normalisation without repeating enumeration.

Preparation uses an ancestry index and costs $O(V\log V+N^2\log V)$ time and $O(N^2)$ retained storage for $V$ nodes and $N$ selected tips. Repeated comparison allocates no memory and enumerates all $\binom{N}{4}$ quartets. This is an exact reference implementation for modest taxon counts, not the subquartic counting machinery of large-scale quartet-distance packages.

## Tanglegrams with unequal sizes
`crpx_tanglegram_workspace_new()` snapshots two rooted ordered trees and an array of explicit tip links. The trees may have different numbers of tips. Unlinked tips, multiple links sharing a tip and multifurcations are supported. Duplicate links retain their multiplicity. Links sharing either endpoint do not cross. These rules permit several gene copies to link to one species without expanding the species tree merely to draw or score those links.

`crpx_gene_species_tanglegram_new()` in the gene/species library prepares one link per gene copy from the explicit species map and calls the same general constructor. Species without gene copies remain unlinked.

`crpx_tanglegram_optimise()` changes child orders on both sides while preserving the supplied rooted subtrees. It first tries improving swaps, then enumerates child permutations while the caller's evaluation budget remains. A Fenwick counter counts crossings in $O(V+E\log L)$ per evaluation, where $V$ is the combined node count, $E$ the number of links and $L$ the second tree's leaf count. Repeated optimisation reuses all storage; input trees are neither retained nor changed.

The search space is the product of child-degree factorials, so exhaustive minimisation is expensive. Set `max_evaluations=0` to request exhaustive search. A positive limit returns the best orders found within that budget. `result.exact` is true only after exhaustive completion or attainment of zero crossings. Otherwise the returned count is an upper bound on the minimum. The result arrays contain every tip, including unlinked ones, and remain valid until the next call or workspace destruction. The supplied storage roots determine the permitted embeddings; root selection is a separate problem.

## `tree_summary.h`
[Public functions and declarations](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_summary.h). `crpx_tree_summary_new()` creates an immutable snapshot with a common alphabetical taxon order. Its effective entry weight is integer multiplicity multiplied by an optional finite non-negative likelihood factor. A posterior MCMC sample ordinarily already represents posterior mass through frequency and needs no additional likelihood weighting. Applying another likelihood factor changes that target distribution.

The model records relationships in packed 64-bit masks. A rooted clade is the set of descendants of a node. An unrooted split is an unordered bipartition of the complete tip set; its canonical mask excludes the alphabetical reference tip. Complementary representations therefore identify the same unrooted edge. A relationship contributes at most once per input tree, including across the two children of an artificial storage root. Public mask, size and support queries expose the fitted scientific quantities without exposing allocation or lookup internals.

| Method passed to `crpx_tree_summary_estimate()` | Objective and output |
| --- | --- |
| `CRPX_SUMMARY_MAJORITY` | Retain relationships with weighted support strictly greater than 0.5. The score is the sum of retained relationship supports. |
| `CRPX_SUMMARY_EXTENDED` | Consider positive-support relationships in decreasing support order and retain those compatible with the relationships already selected. Lexical mask order resolves ties. The score is summed retained support. |
| `CRPX_SUMMARY_MAP` | Merge duplicate topology weights and select the observed topology with greatest empirical mass. The score is that probability mass. |
| `CRPX_SUMMARY_MCC` | Select an observed topology with the largest sum of log relationship supports. Rooted inputs use clades; unrooted inputs use each non-trivial bipartition once, giving maximum bipartition credibility. |
| `CRPX_SUMMARY_HIPSTR` | Reconstruct the highest-credibility binary tree permitted by the observed directional-division graph. Recombination can produce a topology absent from the sample. The score is log credibility. |
| `CRPX_SUMMARY_MRHIPSTR` | First maximise the number of majority-supported relationships, then maximise log credibility. This lexicographic objective expresses majority preference without an arbitrary large numerical bonus. The returned numerical score is log credibility. |
| `CRPX_SUMMARY_QUARTET_OBSERVED` | Select the observed candidate with greatest weighted resolved-quartet agreement. The score is the expected agreeing-quartet count. |
| `CRPX_SUMMARY_QUARTET` | Start from that observed candidate and apply steepest-improvement binary NNI until a local optimum. The result can be absent from the original sample and is always logically unrooted; its score is expected resolved-quartet agreement. |

Consensus can retain multifurcations. Credibility reconstruction requires supported binary divisions and returns a recoverable unsupported status where the required division is unavailable. Summary trees own their labels and retain every taxon. Consensus and credibility methods inherit the model's logical rootedness. Reconstructed `QUARTET` results are always logically unrooted because the quartet objective supplies no biological root constraint; rooted input models receive an INFO diagnostic explaining this change. `QUARTET_OBSERVED` preserves the selected sample's rootedness. Consensus/HIPSTR reconstruction does not estimate branch lengths. Quartet reconstruction retains node-attached starting-tree weights through its swaps; their interpretation is restricted to inherited weights, not fitted lengths on the new topology. MAP, MCC and observed-quartet output retain the selected sample's lengths. Optional assignment through `tree_lengths.h` is separate from topology scoring. Scores from different objectives have different meanings and must not be compared as though they measured one universal quality.

For a rooted clade $C$, HIPSTR maximises $S(C)=\log f(C)+\max_{A\mathbin{\dot\cup}B=C}\{S(A)+S(B)\}$ over the available divisions, with tip contributions zero. This uses marginal relationship support $f(C)$. A CCP distribution instead multiplies conditional division probabilities, so its most probable tree can differ from HIPSTR. The unrooted summary uses a common computational reference orientation to express directional components; returned unrooted results do not acquire a biological root. The permitted graph and explicit tie policy are part of the estimator's definition.

`crpx_tree_summary_quartet_search()` provides an accepted-move budget for the same NNI search. A zero limit continues until local optimality; otherwise `local_optimum=false` means that the move budget ended before optimality was checked. Neither a finished NNI search nor a high quartet score certifies a globally optimal quartet tree. Binary observations are required for quartet reconstruction.

`crpx_tree_summary_from_features()` constructs a topology from explicitly selected compatible relationships. This supports downstream selection strategies without requiring access to private model storage. `crpx_tree_summary_diagnose()` reports compacted topology counts, leading mass, entropy in nats, $\exp(H)$ as an effective number of topologies, and the number and retained mass of an empirical credible-set prefix. These describe empirical diversity. Preparation caches topology masses, entropy and cumulative mass prefixes; a diagnostic call performs an allocation-free binary search. A mass-one request includes all positive-weight topology groups even if tiny probabilities underflow in ordinary normalised arithmetic. These quantities neither estimate temporal MCMC effective sample size nor decide universally whether one summary suffices for a later calculation.

Clade and division interning use open-addressed hash tables with full packed-mask collision checks. Preparation sorts masks and per-entry feature signatures; complete-signature topology hashing aggregates duplicate masses without pairwise entry comparison. Sorting the $U$ unique masses costs $O(U\log U)$. Empirical diagnostics then reuse cached mass prefixes in $O(\log U)$ time, and MAP reuses its cached winner. Consensus compatibility and reconstruction can still require quadratic feature comparisons. Quartet scoring enumerates all four-tip subsets for every candidate; NNI multiplies that cost by the number of neighbours evaluated. Hashing improves preparation without removing those separate search costs.

Majority-rule consensus follows Margush and McMorris (1981). HIPSTR follows [Baele et al. (2025), *HIPSTR: highest independent posterior subtree reconstruction in TreeAnnotator X*](https://doi.org/10.1093/bioinformatics/btaf488). The unrooted directional construction and the explicit lexicographic majority preference are documented adaptations; the paper's benchmark timings do not apply to this implementation.

## `tree_representatives.h`
Include `<curupixa/tree_representatives.h>` and link `curupixa::phylogenetics`. The umbrella `<curupixa/phylogenetics.h>` also exposes these methods. This header provides collections of representative trees, agreement subtrees and posterior-supported skeletons. Point summaries and fitted generative distributions are documented with their own headers.


| Method | Representative score | Current search |
| --- | --- | --- |
| Weighted medoids | Assigned cluster probability mass | Weighted RF PAM; zero `k` chooses up to two representatives. |
| MAST | Retained taxon count | Exact small-input enumeration; polynomial common-triple pair dynamic programming for larger binary inputs; bounded exhaustive fallback for multifurcations. |
| KAST | Kernel taxon count | Intersect every optimal subsolution; capped MAST witness output does not truncate the kernel calculation. |
| MAPminer | Projected modal probability | Exact small removal layers and warned reproducible multistart exchange search for larger layers. |
| Empirical credible set | Merged topology probability | Exact topology hashing and a deterministic mass-ranked prefix. |
### Inputs, ownership and rootedness
Every collection entry must have the same uniquely named taxon set and the same logical rootedness as its collection. Labels are compared exactly and placed in lexical order in the result's `taxon_labels`. Trees default to rooted, including multifurcating roots. Declare unrooted interpretation when agreement should compare splits: use an explicit input annotation, a reader policy or the collection setter. The stored flag determines which agreement relationships are compared; it does not provide evidence of ancestry.

The implementation prepares descendant taxon sets in 64-bit words. For unrooted comparisons, each projected edge split is oriented away from the first retained taxon, and exact duplicates are removed. Thus a different storage root, a degree-two artificial root, and a reversed edge direction do not change a topology signature. Rooted comparisons retain directed descendant clades. Removing taxa contracts unary paths in either representation. Multifurcations remain unresolved; agreement means equality of the restricted topology, rather than compatibility with an arbitrary binary refinement.

Successful calls return an owned `crpx_tree_representatives`; release it with `crpx_tree_representatives_free()`. Full observed representatives preserve their source tree, including lengths, internal labels and node IDs. Restricted witnesses retain surviving labels and sum lengths along contracted paths; a missing segment leaves the contracted path missing. Root stem annotations follow the contracted root path. These are source-tree edge weights and labels, not estimates of support or mean lengths over the reduced distribution. Kernel edge weights come from the source witness used to construct the kernel, not a fitted kernel model. The result retains no input pointers. Concurrent callers can share a read-only collection; all masks, grouping tables and output trees belong to the individual call.

For medoids, credible sets and MAPminer, entry mass is its integer collection multiplicity multiplied by an optional finite non-negative likelihood factor. Omit the factors to use multiplicity alone. The total mass must be positive. Factors are rescaled before multiplication and normalised without expanding repeated samples. A posterior MCMC sample already represents posterior probability through multiplicity; multiplying by likelihood again generally changes the target distribution. Likelihood factors are an explicit caller choice.

### Results and work limits
`trees`, `scores`, `masses` and `source_indices` have `count` entries. `retained` contains `count * taxa` byte flags in `taxon_labels` order. The row order gives the representative rank. Higher scores rank first; method-specific score meanings appear below. A source index identifies the original collection entry from which the returned topology was restricted; a kernel uses `SIZE_MAX` because it summarises all optimal agreement subtrees.

`exact` states whether the claimed global optimum or complete optimal subset layer was established. `converged` records completion of the relevant subset layer, or attainment of a medoid local optimum. For multiple medoids, convergence establishes only a PAM local optimum, and `exact` remains false. `truncated` states that the output cap omitted eligible results, or that a binary MAST witness list is not certified to enumerate the entire optimum DAG. An exact search can return a truncated list of optima; these are different limitations.

An omitted options structure uses at most 1,000,000 subset/candidate evaluations and retains at most 1024 output rows; medoids return `k` rows instead. MAPminer uses exact layers of at most 4096 subsets and otherwise defaults to eight reproducible exchange-search starts. Set `max_evaluations` and `max_results` explicitly for a reproducible larger search. Limits on expensive combinatorial searches are part of the public contract. A usable partial result emits a warning through the diagnostic handler. An operation that cannot establish any usable result returns a recoverable error.

### Weighted medoids
`crpx_tree_space_medoids()` uses exact RF distances, with rooted or unrooted semantics supplied by the collection. Set `k=0` to select up to two distinct topology representatives; explicit `k` must not exceed the number of unique topologies. Duplicate topologies are eligible only once as medoids, but all original entries contribute their mass to assignments.

The objective is the weighted mean distance from a sampled tree to its closest medoid. Deterministic BUILD selects initial medoids, followed by best-improvement PAM swaps. Ties use input-entry order, and a medoid assigns itself. The algorithm minimises a weighted objective directly, so compacting a highly repeated topology does not silently reduce its importance. This implementation evaluates full weighted swap costs; it does not claim the FastPAM1 acceleration used by the separate generic `kmedoids.h` interface.

Each output score and mass is the probability mass assigned to that cluster. Outputs are ranked by decreasing cluster mass; `assignments` maps every original entry to its ranked representative. `objective` is the weighted mean RF distance and `covered_mass` is one. A distance matrix requires quadratic storage in the number of entries. Preparation and topology deduplication avoid expanding integer multiplicities.

```c
crpx_tree_representatives *representatives = NULL;
crpx_status status = crpx_tree_space_medoids(space, 0, NULL, NULL, &representatives);
if (status == CRPX_OK) {
  /* representatives->trees[0] represents representatives->masses[0] of the sample. */
  crpx_tree_representatives_free(representatives);
}
```

The objective and exchange procedure follow PAM; see Schubert and Rousseeuw (2021), *Fast and eager k-medoids clustering: O(k) runtime improvement of the PAM, CLARA, and CLARANS algorithms*, doi:[10.1016/j.is.2021.101804](https://doi.org/10.1016/j.is.2021.101804).

### MAST and KAST
`crpx_tree_space_mast()` searches retained taxon sets from largest to smallest. Each candidate projects the precomputed split vectors and checks exact agreement across every input topology. Once it finds an agreeing set, it completes that entire taxon-count layer. The returned trees are maximum agreement subtrees when `exact=true`; score is retained taxon count, and mass is one. Tied retained sets are returned separately, subject to the output cap.

`crpx_tree_space_kast()` intersects the retained taxa across **all** maximum agreement subtrees in the completed optimal layer, including solutions omitted by the output cap. The output tree is their kernel agreement subtree. The kernel can contain fewer taxa than any MAST and can even be empty. An empty kernel is returned as an empty tree with score zero.

Small problems, up to `exhaustive_taxa_limit` taxa (default16), use retained-subset enumeration to return the complete tied list when the output cap permits. Multifurcating inputs also use this bounded exponential fallback. For larger binary inputs, the implementation instead uses a polynomial common-triple pair dynamic programme. For a pair `(a,b)`, the independent sides are defined by the triples `ax|b` and `by|a` common to every tree. Each side takes its maximum subsolution; tied kernels intersect before the two disjoint sides unite. Pairs are processed in increasing component size in the first input tree, ensuring dependencies are already computed. This follows the binary recurrence underlying Swenson et al.'s kernel construction.

For unrooted input, each retained taxon is considered as an anchor. Storage-orientation LCAs identify the three-terminal median of `(a,b,anchor)` and the component towards each terminal. These components define common rooted triples without declaring a biological root. Maximising over anchors covers every unrooted optimum; intersecting all global tied kernels preserves taxa present in every unrooted MAST. The implementation stops checking further sample trees for a pair once both common sides contain only their mandatory terminal. This can save substantial work in dispersed tree collections.

Binary preparation takes at most `O(samples * taxa² * height)` work per anchor; the pair recurrence takes `O(taxa³ * words)` work, with `words=ceil(taxa/64)`, and retains `O(taxa² * words)` scratch. Unrooted input repeats this for each anchor. The evaluation budget counts solved pair states; preparing common component masks for an anchor is additional polynomial work and is not a wall-clock deadline. Identical full topologies take a direct agreement path without building the pair table. The polynomial method returns a bounded collection of distinct witnesses from the optimal-solution DAG, with `truncated=true` whenever completeness of the witness list is not established. The exact KAST is computed from all tied subsolutions and does not depend on which witnesses were returned.

A work-limited MAST search can return candidates with `exact=false`; their maximality has not been proved. KAST instead returns `CRPX_ERROR_CONVERGENCE` before an incomplete kernel could be mistaken for the intersection of all optima.

References:

- Finden and Gordon (1985), *Obtaining common pruned trees*, Journal of Classification 2:255–276: maximum agreement subtrees.
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*, IEEE/ACM TCBB 9:1023–1030: kernels across tied MASTs and the ambiguity hidden by choosing one witness.

### MAPminer objective
`crpx_tree_space_mapminer()` searches removal counts from zero to `maximum_removed`. For a retained taxon set, identical restricted topologies are grouped and their original masses are summed. The modal group mass is the projected MAP probability. The search stops at the first completely searched removal count whose best projected modal mass reaches `target`; it returns the highest-scoring retained sets at that removal count. Tied modal topologies on the same retained set are also eligible results.

Set `protected_taxa` to preserve specified labels; the flags follow the result's lexical label order. If the probability target is unattainable within the requested removal range, the function returns the best results from the largest permitted removal count. Check `objective` against `target` to distinguish this outcome. A budget limit can return a usable candidate with `exact=false`, but cannot establish that its removal count is minimal.

The method preserves all original taxon data during initial phylogenetic inference and only projects the resulting tree sample. Its mass is the summed probability of complete projected topologies, rather than a product of marginal clade supports. Several retained sets can have the same optimal score. Layers with at most `max_exact_subsets` candidate removal sets (default4096) are searched exhaustively. Larger layers use a reproducible multistart one-for-one exchange search: the first start extends the preceding layer's best removal set, and further starts use local deterministic SplitMix schedules. Each pass considers swapping a removed taxon with an unprotected retained taxon and accepts the best strict improvement. This avoids requiring an exhaustive scan of every four- or five-taxon removal set in an 85-taxon sample. `search_restarts` defaults to eight; all candidate evaluations count towards the total work limit. The heuristic fallback emits a warning and sets `exact=false`, because local optima cannot establish the globally smallest removal count. Protected taxa are excluded from combination generation, so skipped invalid subsets cannot evade the evaluation budget.

This implements the original posterior-supported pruning objective with a different search strategy from the paper's Metropolis–Hastings optimiser and threshold accepting. The public result distinguishes a proved optimum from a usable bounded or heuristic result.

- Cranston and Rannala (2007), *Summarizing a Posterior Distribution of Trees Using Agreement Subtrees*, Systematic Biology 56:578–590, doi:[10.1080/10635150701485091](https://doi.org/10.1080/10635150701485091).

### Empirical credible sets
`crpx_tree_space_credible_set()` groups exact topology duplicates using a hash index with exact bit-vector collision checks. It orders groups by decreasing mass and retains the smallest deterministic prefix reaching `target`. Equal masses use the earliest original source index. The last selected topology can cause the covered mass to exceed the target. This is an empirical ranked credible set, with a deterministic tie convention; it is not a CCD-based credible set over previously unseen topologies.

Scores and masses are merged topology probabilities. `covered_mass` reports the mass actually returned. If the result cap prevents reaching the target, `truncated=true` and a warning is emitted. A credible set describes sampled topology mass; it neither measures MCMC autocorrelation nor establishes that one topology is a sufficient summary for a downstream calculation.

## `treespace_rooting.h`
[Public function and declaration](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_rooting.h). `crpx_tree_space_root_compact()` gives independent copies a shared reference-tip rooting. It preserves input trees, labels and weights, reports existing biological roots through a warning, and marks the returned collection rooted because a common rooting was explicitly requested.

Compactness alone cannot distinguish pendant reference tips. Every unrooted non-trivial split has exactly one side excluding any fixed anchor, giving a bijection to oriented clades. Apart from the shared all-but-anchor root clade, the number of distinct clades is therefore the same for every pendant anchor. The function reports this degeneracy and selects a caller-specified reference tip or the alphabetical first tip. Its exactness is restricted to this pendant-anchor family; it does not establish a biological root or optimise arbitrary internal edge choices. The [root-selection guide](phylogenetics.md#root-selection-from-branch-lengths) describes midpoint, minimum-variance and MAD criteria when branch information is available.

## A common random source
All new samplers take a `crpx_uniform_function` callback and its `void *state`. The callback must return a finite value in [0,1). You can pass a Curupixa random stream or your own generator; its state determines reproducibility. Each mutable stream belongs to one concurrent calculation. Invalid draws return an error. A failed operation may have consumed draws, so retrying does not restore the random stream.

`crpx_sample_log_weights()` samples a categorical outcome from log weights without underflowing their common scale. `crpx_sample_permutation()` fills an index permutation for shuffling observations. Both are available without linking inference. Constructors copy labels and return an owned tree through `out`; free it with `crpx_tree_free()`.

## Constructing trees and resolving constraints
`crpx_tree_from_parents()` constructs a tree in linear time from a parent array, optional labels and optional lengths. Input node indices can be in any order. `crpx_tree_from_binary_history()` accepts a merge history and optional node ages; it derives each incoming length from the age difference. Neither constructor assigns a biological model. Returned node IDs need not match input indices.

`crpx_tree_resolve_random()` resolves every multifurcation uniformly over its labelled rooted binary resolutions. It retains each original clade, label and incoming length; new edges have length zero. Each resolution is uniform conditional on the supplied clades. The implementation inserts edges in arrays, then constructs the tree once, avoiding repeated edits to a wide polytomy. Unary vertices survive in the lower interface.

The inference interface `crpx_tree_resolution_sample()` uses this constructor and rejects unary constraints. Its matching `crpx_tree_resolution_log_density()` evaluates the topology probability: a node with d children contributes `-log((2d-3)!!)`. A candidate violating a constraint has log probability minus infinity. Explicit tip arrays identify the correspondence. These probabilities assign no prior to new branch lengths.

For a degree-$d$ unrooted storage-root polytomy there are $(2d-5)!!$ distinct binary resolutions. Local rooted resolution generates each with the same $2d-3$ artificial-root multiplicity. The matching construction density uses that unrooted count at the storage root and the rooted $(2d-3)!!$ count at other polytomies. Rooted constraints use the rooted count everywhere; compatibility is checked as clades or splits according to logical rootedness. The explicit count explains why an implementation can resolve storage children without treating its root as a biological ancestor.

Unrooted random NNI/SPR convenience functions use the transactional directed-edge kernels and require topology-only inputs: a general branch-length transport law for unrooted SPR is not silently supplied. Unsupported lengths return a diagnostic and leave the tree unchanged. `crpx_tree_nni()` is a specific local node exchange; it does not enumerate a complete unrooted neighbourhood by itself.

## Sampling from an existing collection
The [treespace sampling header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/treespace_sampling.h) adds weighted empirical resampling, rooted or unrooted CCP models and explicit compatible-split/quartet heuristics. See [their probability contracts and limitations](inference.md#treespace_samplingh). The lower-level `amalgamation.h` interface below accepts logically rooted binary trees.

Use `crpx_amalgamation_new()` to prepare a collection of rooted binary trees with a common explicit tip order and optional tree weights. `crpx_amalgamation_sample()` draws a tree and `crpx_amalgamation_log_probability()` evaluates a candidate under that model. Compatible clade splits are sampled conditional on their parent clade, so a sample may be an amalgamation absent from the input collection. This is the existing empirical conditional-clade distribution, not a DTL-conditioned ALE inference procedure.

Independent bipartition frequencies do not generally define a distribution over compatible trees. The conditional-clade representation retains the needed conditioning instead. A maximum-clade-credibility tree is a point summary; drawing from this distribution is a separate operation. Constraints expressed as a multifurcating tree use the resolution interface above.

## Low-discrepancy numbers
`quasi_sequence.h` provides deterministic, seekable Halton, reverse Halton and Sobol sequences in the lower library. No random context is required. `crpx_quasi_sequence_new()` chooses the kind and dimension; `crpx_quasi_sequence_seek()` sets the next point index; `crpx_quasi_sequence_next()` writes one point into a supplied array. The default first point has index 1; seek to 0 to include the origin. Indices run through 2^53-1.

Halton uses distinct prime bases for up to 2048 dimensions; Sobol uses the Bratley–Fox direction numbers for up to eight dimensions. Unsupported dimensions return an error rather than repeating coordinates. These are unscrambled sequences: high-dimensional Halton projections can correlate, and there is no scrambled-QMC error estimate. Sobol support can later be extended with a documented direction-number table. The older `quasi_random.h` API remains available, but new code should use this interface rather than its randomly initialised additive sequence. No quasi-random tree generator is implemented.

The context-based sequence API uses `crpx_quasi_random_next_additive()` for independent random slopes, `crpx_quasi_random_next_reverse_halton()` for the reversed-digit construction, and `crpx_quasi_random_next_halton_reversed_coordinates()` for standard Halton with reversed coordinate order. These names replace the misleading Korobov/original labels without changing point laws. `crpx_quasi_random_randomise()` draws new slopes and resets the point/iteration; it is not the deterministic rewind available through `quasi_sequence.h`. Operations return `crpx_status` and preserve context logging; callers should check that status. The context RNG's `crpx_random_normal_polar32()` names its 32-bit uniform coordinates explicitly; the default `crpx_random_normal()` uses 53-bit coordinates. Both use the polar method and can return a second draw through the optional output pointer.

## Likelihood and parsimony
`crpx_character_data` gives likelihood and parsimony one immutable input representation. `crpx_character_analysis` owns reusable numerical workspaces and exposes both calculations with the same tree/data arguments and status convention. The [binary example](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) constructs a three-taxon data set, evaluates fixed-length likelihood and calculates unordered parsimony with the same objects.
### Constructing data
Names are unique, nonempty taxon names. Tree leaves must match these names exactly, independently of their node IDs or ordering. Constructors copy input arrays and return an opaque owned object; constructor failure sets its output pointer to `NULL`. The tree, data, model and analysis workspace have separate destructors.

Use `crpx_character_data_from_states()` for arbitrary discrete state indices `0..states-1`, with `SIZE_MAX` for an unknown observation. `from_binary()` accepts `0`, `1` and `UINT8_MAX` for unknown. `from_masks()` accepts nonzero sets of allowed states for up to 64 states; the low bit denotes state zero. `from_tip_likelihoods()` accepts nonnegative finite observation weights for any positive state count, including counts above 64. At least one state per taxon/site must have positive weight. `from_alignment_dna()` converts an existing DNA alignment and preserves IUPAC ambiguities.

State and mask inputs have site-major layout `[site][taxon]`. General observation-weight inputs have layout `[site][taxon][state]`. An unknown observation has weight one for every state. These are likelihood weights for the observation conditional on the true state; normalising an ambiguous observation to sum to one changes its likelihood by a constant and is unnecessary.

Optional compaction combines exactly equal columns and sums their nonnegative integer site weights with overflow checks. Pattern values use `[pattern][taxon][state]` layout. The data object exposes borrowed read-only pattern values, pattern weights and original-site-to-pattern indices. Their lifetimes end when the object is freed. Zero site weights are permitted. Empty alignments with zero sites evaluate to zero total log likelihood or parsimony score after taxon/model validation.

Dense pattern storage costs $O(PNS)$ doubles for $P$ patterns, $N$ taxa and $S$ states. Construction can temporarily reserve space for every input column before shrinking to the distinct patterns. Large alphabets therefore have an explicit data-memory cost; the tree backbone remains independent of the alphabet.
### One analysis workspace per worker
Create an unbound `crpx_character_analysis`, then call `crpx_character_analysis_likelihood()` or `crpx_character_analysis_parsimony()`. Each call validates the taxon mapping. No input ownership transfers to the workspace, and it retains no borrowed input references between calls. Immutable data/models and a read-only tree can be shared across workers with separate analysis workspaces. Mutating or freeing a shared tree requires application-level synchronisation.

The likelihood method accepts an immutable substitution model and branch options. NULL branch options use each non-root node's stored incoming-edge length. The numerical likelihood workspace is available through a borrowed accessor for per-pattern log likelihoods and scaled partial-vector inspection. Refreshing an evaluation invalidates previous borrowed numerical views.

The branch options also support analytically averaging individual transition matrices under exponential length priors. This is a sitewise model: it averages each transition independently for each site. It differs from integrating the complete alignment likelihood with one random branch length shared across all sites. A sitewise calculation has the form
$$
\sum_p w_p\log\left[\sum_{\text{ancestral states}}\pi_{\text{root}}\prod_e\mathbb E_{t_e}\{P_e(t_e)\}\right].
$$
The model/likelihood headers specify parameter units, root treatment and explicit per-edge options. A caller should choose that statistical interpretation deliberately before using the exponential mode as a score for a tree without fixed lengths.

`crpx_likelihood_options_init()` sets fixed-length defaults. Set `branch_mode=CRPX_BRANCH_SITEWISE_EXPONENTIAL` and `mean_branch_length` to average each supplied edge with the same exponential mean. Alternatively, `edge_values` gives one nonnegative value per node: fixed lengths or exponential means according to the selected mode. The root entry is ignored.

An artificial binary root splits one unrooted edge into two supplied edges. For fixed lengths their sum determines the transition along that edge. With independent exponential priors, those two edge lengths instead sum to a different prior from one exponential length. Set `collapse_binary_root=true` and provide `root_edge_value` to treat the two root-child edges as one kernel with the supplied length or prior mean; this requires exactly two root children. Their original two edge parameters are then ignored. Other degree-two vertices remain explicit edges. The example shows both prior choices so the score's statistical meaning is visible in downstream code.

Likelihood work uses logs and per-node scales. `crpx_likelihood_workspace_log_partial()` provides normalised log partials and a log scale; adding that scale recovers their unnormalised logs. The ordinary partial accessor exponentiates into a borrowed scratch vector and can underflow very small state contributions. Workspaces retain their largest allocated capacity for reuse; free and recreate a workspace to release earlier large allocations. Retaining every partial costs $O(PVS)$ doubles for $V$ nodes; `retain_partials=false` reuses $O(VS)$ working storage and disables partial queries, while retaining per-pattern log likelihoods.
### Parsimony models
NULL change costs with a zero cost count selects unordered, equal-cost Sankoff parsimony. A change costs one and an unchanged state costs zero. Hard polytomies and unary nodes are handled directly. The implementation takes $O(EPS)$ work for $E$ edges and $P$ patterns, with $S$ states; it uses the minimum child cost to avoid an extra state loop.

For general Sankoff costs, provide a row-major matrix `cost[parent_state][child_state]` containing finite nonnegative entries and a zero diagonal. Directed/asymmetric costs are supported, so changing the root can change the result. This mode takes $O(EPS^2)$ work. Parsimony treats each positive observation weight as an allowed state and ignores its magnitude; use an explicit cost matrix to represent unequal change costs.

The returned total uses pattern weights; the per-pattern score accessor returns unweighted scores. Unit-cost totals are checked exactly up to $2^{53}$, the range of consecutive integers in `double`; larger totals return `CRPX_ERROR_OVERFLOW`. General floating-point costs use checked floating-point accumulation. Scalar outputs remain unchanged on failure, and a failed parsimony call clears the pattern-score view.

`parsimony.h` remains available for the existing compact 64-state-mask API. The new wrapper shares the arbitrary-state data representation with likelihood and provides the additional cost-matrix interface.
### Example and concurrency validation
The example includes the public `curupixa.h` umbrella. It was compiled with strict C17 warnings and run from a separate consumer of a freshly installed package through the exported target:
```cmake
find_package(curupixa CONFIG REQUIRED)
add_executable(discrete_example /path/to/curupixa/examples/discrete_characters.c)
target_link_libraries(discrete_example PRIVATE curupixa::curupixa)
```
The example reports fixed-length log likelihood `-5.39209264`, sitewise exponential log likelihood `-6.49189976`, collapsed-root sitewise log likelihood `-7.68647685` and parsimony `3`. Its three likelihood scores use different explicit branch assumptions.

The character-analysis regression suite also runs four POSIX workers against the same read-only tree, data and model, with one analysis workspace per worker. Each worker repeats fixed-length likelihood, streaming sitewise likelihood and parsimony 100 times and compares the results with independently calculated serial scores. This passes under AddressSanitizer and UndefinedBehaviourSanitizer; those tools check memory/undefined behaviour, rather than proving the absence of every possible thread race.

### Repeated evaluation and reconstruction
Use `crpx_likelihood_binding_new()` plus `crpx_likelihood_evaluate_prepared()` to amortise tip mapping, validation and traversal over repeated fitting. The binding owns a tree snapshot and shares immutable data; rebuild it to adopt input edits. The ordinary scorer constructs no snapshot. Workspaces expose `clear()` and owned-storage reporting for retained numerical capacities.

The separate [reconstruction module](phylogenetics.md#discrete-ancestral-reconstruction) supplies full-data marginal ASR and coherent/global-state parsimony reconstructions without adding work to score-only calls. [Continuous traits](phylogenetics.md#continuous-traits) provide linear-memory PIC and Brownian fitting with optional ancestral marginals. The [trait example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) composes these interfaces.

## Likelihood design
The current implementation uses the mathematical models in biomcmc-recomb and guenomu with new ownership, arbitrary-state data and recoverable errors. The [reference audit](phylogenetics.md#likelihood-reference-audit) identifies the original formulas and assumptions; the [developer guide](phylogenetics.md#likelihood-and-parsimony) gives the public calling interface and a complete binary example.
### Models and statistical assumptions
Poisson/equal-rates and F81 support arbitrary positive state counts; HKY supports DNA in A,C,G,T order. The stationary mean substitution rate is one, except for the constant one-state process. Frequency weights must be positive and finite. Constructors normalise them with checked arithmetic. Fixed transition matrices use analytic exponential decays; the sitewise exponential-prior mode replaces each decay by its analytic Laplace transform. No numerical eigensystem is used.

The exponential parameter is a mean length in expected substitutions per site. Integration is independent per supplied edge and per site. Integer pattern weights remain exact repetitions of that sitewise model. An alignment-wide integral with one length per edge shared by all sites defines a different statistical model and is not implemented by averaging transition matrices.

Fixed mode uses each edge's own tree length or an explicit per-node override. Sitewise mode accepts distinct edge means or a common mean without adding branch lengths to the tree. The stem above the root is ignored. An explicit binary-root collapse parameter chooses one process for the edge divided by an artificial root; otherwise both supplied child edges retain their own processes. Other degree-two vertices remain explicit. No topology is modified during scoring.
### Workspaces and partials
Character data and substitution models are immutable and separately owned. A numerical workspace borrows no tree, data or model after returning. Re-evaluating validates the leaf-name mapping and rebuilds analytic edge kernels, traversal and downward partials. This conservative full refresh prevents stale model/length/topology caches. Independent workers can share read-only inputs while retaining separate workspaces; MPI communication and work partitioning belong to the application.

Likelihood calculation uses log-space conditional vectors. Every child is incorporated with log-sum-exp; per-node normalisation and scales bound the stored vectors. Impossible data return negative infinity with a successful status. Zero-weight patterns contribute nothing. Scalar outputs remain unchanged on error, and failed calls invalidate cached views. Getters expose per-pattern logs, normalised downward log partials and corresponding scales. Ordinary partials use a separate exponentiated scratch vector whose tiny components can underflow; the log accessor preserves those contributions.

Retaining all partials uses $O(PVS)$ doubles for patterns $P$, nodes $V$ and states $S$. Streaming reuses $O(VS)$ working storage, retains $O(P)$ pattern logs and disables node-partial getters. Input pattern storage separately uses $O(PNS)$ doubles for taxa $N$. The current data representation prioritises an explicit common interface; sparse-tip encodings can be added later without changing the tree backbone.

Poisson/F81 projection uses a stationary weighted sum and one state-wise combination, giving $O(PES)$ work for $E$ edges. HKY uses a cached four-state log transition per edge. Kernels are prepared once per evaluation, rather than per pattern. Tiny-time HKY series avoid cancellation at low transition rates; the integrated kernel uses positive algebra. Extended-range intermediates retain sub-double transitions on the tested Linux platform. Extremely ill-conditioned HKY inputs on platforms without a wider `long double` range can return a recoverable overflow status; no such runtime was tested here.
### Parsimony through the same interface
The common analysis wrapper consumes the same names, patterns, ambiguity and site weights for likelihood and Sankoff parsimony. Equal change costs use $O(PES)$ work; a general directed state-cost matrix uses $O(PES^2)$. Parsimony interprets positive tip observation weights as allowed states, ignoring their magnitude. Branch lengths and likelihood models do not affect parsimony. The existing compact mask-based parsimony API remains available independently.
### Validation and remaining extensions
Tests compare pruning with complete state enumeration, model matrices with independent generator uniformisation and resolvent inversion, and compressed with expanded weights. They cover binary and larger alphabets, polytomies, zero/short/long branches, single root-edge semantics, huge state-likelihood ratios, concurrent worker-local workspaces and failure outputs. The [validation report](history.md#local-validation) records build and codec checks.

GTR, numerical matrix backends, site-rate mixtures, upward/outside partials, derivatives, incremental invalidation, proposal rollback buffers and joint shared-edge integration remain separate extensions. GTR would need a cached numerical factorisation or another matrix-exponential implementation; it does not enter the simple models' hot paths. A future optional [libPLL adapter](https://github.com/xflouris/libpll-2) can map stable node IDs and traversal operations into backend buffers without changing the backbone. Select and pin that backend only when its scaling, error, threading and licence requirements can be validated.

### General four-state generators
`crpx_substitution_model_rates4()` adds supplied, potentially non-reversible generators and an explicit root distribution. Uniformisation with scaling and squaring computes fixed-length transitions; a four-by-four resolvent computes sitewise exponential integration. The analytic model paths above retain their specialised kernels. Joint reconstruction switches the same pruning traversal to max-product; marginal ASR and conditional sampling reuse its prepared kernels. See [comparative methods](phylogenetics.md#comparisons-ancestral-states-and-comparative-methods) for reconstruction and correlated binary-trait models.

## Likelihood reference audit
The local biomcmc-recomb and guenomu implementations both calculate an HKY transition averaged over an exponential branch-length distribution, then use pruning and weighted site-pattern log likelihoods. Guenomu adds scaling and equal-weight site categories. Curupixa uses these mathematical ideas with explicit immutable models, separate worker-owned workspaces and recoverable errors.
### Sources and implemented assumptions
| Local reference | Relevant code |
| --- | --- |
| `../biomcmc-recomb/src/likelihood.c:46–80` | HKY normalisation, analytic decay rates and exponential-averaged transitions. |
| `../biomcmc-recomb/src/likelihood.c:94–134` | Pruning and weighted site likelihoods using the same averaged matrix on each edge. |
| `../biomcmc-recomb/src/update_chain_params.c:156–179` | Proposed segment mean branch length updates the transition matrix; individual edge lengths are absent from this calculation. |
| `../guenomu/lib/phylogeny.c:285–304` | Empirical frequencies, discrete gamma category means and initial averaged matrices. |
| `../guenomu/lib/phylogeny.c:332–378` | Closed-form HKY projectors, decay rates and exponential averaging. |
| `../guenomu/lib/likelihood.c:64–134` | Per-pattern/category scaling, root-edge evaluation and log-space category averaging. |
| `../guenomu/src/main.c:168` | The importance-sampling path selects the constant likelihood implementation. |
| `../guenomu/src/test/main_likelihood.c:31–47` | The standalone test invokes the actual likelihood engine. |

The model in [Martins, Leal and Kishino (2008), DOI 10.1371/journal.pone.0002651](https://pmc.ncbi.nlm.nih.gov/articles/PMC2440540/) explicitly assumes independent branch lengths across edges and alignment positions, conditional on the segment's mean. This supports the sitewise interpretation of the executable reference code. Guenomu's category mixture makes the mean vary between site categories; its matrices still integrate exponential branches within each category.
### Transition model and units
Use A,C,G,T state order, stationary frequencies $\pi$, $\pi_R=\pi_A+\pi_G$ and $\pi_Y=\pi_C+\pi_T$. For HKY, the unnormalised off-diagonal generator entries are $q_{ij}=\pi_j\kappa$ for A↔G or C↔T, and $q_{ij}=\pi_j$ otherwise. Divide by
$$
D=2\left[\kappa(\pi_A\pi_G+\pi_C\pi_T)+\pi_R\pi_Y\right]
$$
and set each diagonal to the negative row sum. This gives stationary mean substitution rate one, so fixed lengths and exponential means use expected substitutions per site. The positive analytic decay rates are $0$, $1/D$, $(\kappa\pi_R+\pi_Y)/D$ and $(\kappa\pi_Y+\pi_R)/D$. Writing the associated projectors as $\Pi_k$, the fixed and averaged transitions are
$$
P(t)=\sum_k\Pi_k e^{-a_k t},\qquad
\bar P(\mu)=\int_0^\infty P(t)\mu^{-1}e^{-t/\mu}\,dt
=\sum_k\frac{\Pi_k}{1+a_k\mu}=(I-\mu Q)^{-1}.
$$
Here $\mu$ is an exponential **mean**, rather than its reciprocal rate. The zero-mean boundary is the identity. The reference documentation has an erroneous positive sign in the exponential density; the executable denominator uses the proper negative-density integral.

For arbitrary-state F81, $Q_{ij}=\pi_j/(1-\sum_s\pi_s^2)$ for $i\ne j$. Uniform frequencies give the equal-rates/Poisson model; with $K>1$ states its decay rate is $K/(K-1)$. The binary equal-rates case therefore has $P_{00}(t)=(1+e^{-2t})/2$. Curupixa handles the one-state constant process separately.
### Sitewise and shared-edge marginal likelihoods
Curupixa's `CRPX_BRANCH_SITEWISE_EXPONENTIAL` matches the reference's independent-edge, independent-site integration. Pattern compression remains valid: each pattern's averaged likelihood can be raised to its integer weight. Each supplied edge may have a distinct exponential mean. An alignment-wide shared-edge integral defines a different model:
$$
\prod_h\int L_h(\mathbf t)p(\mathbf t)\,d\mathbf t
\quad\hbox{versus}\quad
\int\prod_h L_h(\mathbf t)p(\mathbf t)\,d\mathbf t.
$$
The first expression is the implemented sitewise model. The second uses one random length per edge shared by all positions and requires a separate integration method; averaged edge matrices alone do not compute it.

For a binary process with a stationary root and two observed zero states joined by one edge, one site's joint likelihood is $f(T)=(1+e^{-2T})/4$. With two repeated sites and $T\sim\mathrm{Exp}(\text{mean }\mu)$,
$$
\mathbb E[f(T)^2]=\frac{1+2/(1+2\mu)+1/(1+4\mu)}{16},\qquad
\mathbb E[f(T)]^2=\left[\frac{1+1/(1+2\mu)}{4}\right]^2.
$$
At $\mu=0.5$, these equal $7/48$ and $9/64$ respectively. The distinction concerns the model, rather than a numerical approximation.
### Root-edge convention
The references treat an artificial binary root as superfluous. Guenomu directly connects its two root children with one transition matrix. A fixed process satisfies $P(t_1)P(t_2)=P(t_1+t_2)$, so splitting an edge preserves its path likelihood. Independently averaged exponential edges generally satisfy $\bar P(\mu_1)\bar P(\mu_2)\ne\bar P(\mu_1+\mu_2)$.

The default curupixa convention attaches one process to each supplied non-root edge. The explicit binary-root collapse option instead uses one specified effective root-edge parameter and an identity process on the other half. This preserves the reference's single root-edge interpretation without silently inferring an exponential prior from two supplied half-edges. A root at a degree-three internal node avoids artificial edge splitting naturally. The root stem never contributes an additional transition.
### Implementation hazards avoided
- Biomcmc-recomb stores loop indices and partial-vector pointers at file scope (`likelihood.c:29–32`), so concurrent evaluations share mutable scratch state. Its pruning lacks scaling and can underflow on large trees.
- Guenomu allocates `lnmax` arrays with `malloc` (`phylogeny.c:200–203`), then initialises tip scales only for category indices greater than zero (`phylogeny.c:49–55`). Category-zero tip scales are read uninitialised by likelihood evaluation.
- Guenomu exposes a nominal state-count argument but requires four states (`phylogeny.h:60`). Generic state handling requires new loops and storage contracts.
- Zero purine or pyrimidine mass causes division by zero in the legacy analytic projectors. Curupixa requires positive finite frequency weights and checks representability after normalisation.
- Global real/dummy likelihood function pointers and cyclic proposal-vector ownership belong to the original applications. Curupixa keeps scoring mode, data ownership and cache validity in explicit objects.

Both reference sources credit Leonardo de Oliveira Martins and carry GPL-2.0-or-later notices (2006 and 2009 respectively). Derived Curupixa sources retain that attribution and are now offered under MIT with the author’s confirmed rights.

## Discrete ancestral reconstruction
Include `reconstruction.h` for full-data marginal likelihood reconstructions and optimal parsimony reconstructions. These functions move the upward/outside contributions and ambiguity-set calculations from branchtraits into curupixa. Score-only callers continue using `likelihood.h` or `character_analysis.h`; their calls allocate no reconstruction arrays or run upward/traceback passes.
### Ownership and basic use
Construct a `crpx_reconstruction_workspace` for each concurrent worker. Construction allocates only a small control object. Each call returns an independently owned opaque result, with its own destructor. The result remains valid after another call, after destroying the workspace, or after destroying the input tree/data/model. Result node indices refer to the input tree at the time of calculation; labels are not copied into results. Rebuild a result after changing topology, observations or model parameters.

Workspaces retain capacities but no borrowed tree/data/model identities between calls. `crpx_reconstruction_workspace_clear()` releases all retained buffers and nested workspaces without invalidating owned results; the next call allocates lazily again. All immutable inputs may be shared read-only by workers using separate mutable workspaces. Calls set their output pointer to `NULL` on failure, and leave previously returned results intact. As with other curupixa functions, the caller synchronises mutations and destruction of shared inputs.
```c
crpx_reconstruction_workspace *worker = NULL;
crpx_likelihood_reconstruction *result = NULL;
crpx_status status = crpx_reconstruction_workspace_new(&worker);
if (status == CRPX_OK)
  status = crpx_likelihood_reconstruct(tree, data, model, &options, worker, &result);
if (status == CRPX_OK) {
  const double *probability = crpx_likelihood_reconstruction_probabilities(result, node, pattern);
  /* probability[state] uses data/model state ordering. */
}
crpx_likelihood_reconstruction_free(result);
crpx_reconstruction_workspace_free(worker);
```
The [character-analysis guide](phylogenetics.md#likelihood-and-parsimony) describes constructing immutable data/models and choosing branch options. Sites refer to compact patterns through `crpx_character_data_site_patterns()`. Reconstruction results use pattern indices, avoiding repeated ancestral vectors for identical columns.
### Marginal likelihood ASR
`crpx_likelihood_reconstruct()` returns $P(X_v=s\mid\text{all tip observations})$ for every node, state and pattern. It combines downward subtree likelihoods with an upward message containing the root prior and observations outside that subtree. Downward partials alone provide a different conditional quantity at non-root nodes. The supplied root distribution, finite-state model, ambiguity weights, fixed versus sitewise-exponential edges and artificial binary-root collapse have exactly the same interpretation as `crpx_likelihood_evaluate()`. Root stems remain excluded. The function ignores the retention flag because reconstruction requires downward partials.

Poisson/F81 and HKY models are reversible. Their upward transition uses detailed balance, preserving linear work per state for Poisson/F81. HKY uses its four-state analytic log kernel. Supplied four-state generators may be non-reversible; their upward pass applies the transition transpose directly. Pruning and reconstruction share private transition-kernel code: adding a backend or improving its numerical implementation requires no corresponding downstream implementation of an upward transition. The public contract specifies probabilities and conditioning rather than exposing traversal order or numerical buffer layout.

Messages remain in log space, and sibling exclusion counts impossible contributions explicitly rather than subtracting negative infinity. Zero-length edges, unary nodes and arbitrary polytomies are supported. An impossible pattern has no conditional distribution, so reconstruction returns `INVALID_ARGUMENT`, including for a zero-weight pattern. Scoring alone continues to allow impossible data with log likelihood `-INFINITY`. Marginal vectors do not identify a single joint maximum-posterior history; choosing each node's most probable state independently need not maximise a joint probability. For a coherent joint assignment, conditional ancestral draws and branch histories, see [the additional reconstruction interfaces](phylogenetics.md#discrete-ancestral-states-and-histories).

The result score equals the likelihood scorer's weighted log likelihood. Pattern weights affect that score; they do not change a pattern's conditional node probabilities. Full output and retained likelihood partials require $O(PVK)$ memory, with $O(VK)$ extra worker scratch for $P$ patterns, $V$ nodes and $K$ states. Poisson/F81 passes use $O(PVK)$ time; no dense arbitrary-state transition matrices are allocated. A single-state model and alphabets above 64 states are supported.
### Parsimony reconstruction
`crpx_parsimony_reconstruct()` computes the hard-polytomy Sankoff objective. Select `CRPX_PARSIMONY_UNORDERED` for unit change costs, `CRPX_PARSIMONY_ORDERED` for $|i-j|$, or `CRPX_PARSIMONY_CUSTOM` with an explicit row-major directed cost matrix. The first two use linear min-plus transforms, so ordered reconstruction needs no dense $K\times K$ matrix. Custom finite nonnegative costs require zero diagonal, allow asymmetry, and make rooting relevant. Branch lengths have no role in this objective. Positive observation entries identify allowed states; their magnitudes do not change parsimony costs.

The result provides two different forms of reconstruction:
- `assignment()` gives one jointly coherent optimal assignment, choosing the smallest state on exact local ties. Its selected edge costs sum to the reported pattern score.
- `optimal_states()` gives, for each node, every state that occurs in some globally optimal assignment for that pattern. This uses downward plus outside costs. Choosing each node independently from these sets need not produce a jointly optimal assignment.

Each pattern minimises its own unweighted objective, even when its weight is zero; weights affect the total score only. Globally admissible here refers to that full-tree pattern objective, rather than the local subtree objective. Integer unit/ordered scores are exact up to the checked $2^{53}$ weighted-total limit. With fractional custom costs, accumulation and sibling subtraction can introduce floating-point round-off. The explicit relative tolerance controls only the ambiguity-set comparison:
$$
|c_s-c_{\min}|\leq\epsilon\max(1,|c_s|,|c_{\min}|).
$$
Choose zero for exact representable integer costs, or a small tolerance appropriate to the number and scale of fractional operations. A larger tolerance can deliberately admit near-optimal states; it does not alter the optimum or coherent traceback. Output storage costs $O(PVK)$ for admissibility bytes and $O(PV)$ for the selected states, plus $O(VK)$ worker scratch. Ordered/unordered time costs $O(PVK)$; arbitrary directed costs require $O(PEK^2)$ for $E$ edges.
### Validation and downstream stability
The reconstruction tests enumerate complete state assignments on tiny trees independently of pruning/messages. They compare every node probability for Poisson, F81 and HKY under fixed and sitewise-exponential branches, including collapsed roots, unary nodes, polytomies, unknown/weighted observations and zero edges. They separately enumerate every optimum under unordered, ordered and directed parsimony, checking all admissible states and the cost of the coherent assignment. Additional cases cover subnormal edges, impossible data, independent result lifetime, single-state models and 70-state characters.

Downstream applications can replace their private upward/parsimony passes with these functions while retaining application-specific fitting, output formatting and model choices. Curupixa can change its numerical implementation while preserving this mathematical/API contract; regression comparisons also check agreement with the public score-only interfaces. Scientific bug fixes may intentionally change erroneous outputs and should be documented as such.

## Continuous traits
`continuous_traits.h` adapts the compact Gaussian-pruning and independent-contrast core from branchtraits into a general curupixa module. It adds no node fields, external dependencies or dense tip-covariance matrix. Each call uses linear work/storage, and its opaque result owns all returned arrays independently of the tree. The application can release its tree after the call. Concurrent calls can read the same immutable tree; mutation and destruction remain caller-synchronised.
### Explicit observations and edge requirements
Pass parallel arrays `tip_nodes[i]` and `values[i]`, with one finite observation for every tip. Node IDs identify the mapping, so names, duplicate names and internal labels are irrelevant. The functions validate count, uniqueness and tip identity. Missing/nonfinite observations are rejected. Each non-root edge must have a finite, strictly positive length; root stem values are ignored. Zero or negative lengths return an error because the current contrast/Gaussian recursions require positive evolutionary variances. A future treatment of exact equality constraints would require an explicit model extension.
### Brownian likelihood and reconstruction
`crpx_brownian_fit()` estimates the root mean and diffusion variance by maximum likelihood, with variance estimate $\hat\sigma^2=\mathrm{SSE}/n$ for $n$ tips. This is the Gaussian tip density at fitted parameters. The diffusion parameter has trait-squared per branch-length units. Constant data have a boundary estimate with no finite optimum density and return `CRPX_ERROR_INVALID_ARGUMENT`.

Default options perform only the downward fit. They allocate no result arrays for ancestors and skip the outside-subtree pass. Set `crpx_brownian_options.reconstruct=true` to obtain each node's marginal mean and variance, conditional on all tip observations under a flat prior on the root state and plug-in fitted diffusion variance. The reconstruction integrates the root state rather than fixing it at the fitted mean, so it includes root-state uncertainty; diffusion-rate and tree uncertainty remain excluded. These variances have trait-squared units. The tip means equal the observations and tip variances are zero. Polytomies and unary vertices are supported. Gaussian prefix/suffix products exclude each child's contribution in constant work per edge, without subtracting almost equal precisions.

The result getters return owned read-only views indexed by the original tree's node IDs. Score-only results return `NULL` and count zero for the ancestral arrays. The summary scalars remain available in both modes; the result does not borrow tree/workspace identities.
### Independent contrasts
`crpx_pic_calculate()` calculates standardised phylogenetically independent contrasts on a strictly bifurcating rooted tree. Nonbinary trees return `CRPX_ERROR_UNSUPPORTED`. Constant data are valid and produce zero contrasts. Each contrast uses first-child minus second-child sign, divided by the square root of their adjusted branch-length sum. Signs can therefore change when child order changes; squared contrasts and their interpretation remain unchanged. Output arrays give the internal node, standardised contrast and pre-standardisation variance in postorder. Non-ultrametric trees are supported.
### Validation and deferred models
Tests independently construct the dense Brownian tip covariance on small trees to verify ML means, rates and likelihoods. A separate conditional Gaussian precision matrix verifies every ancestral mean and variance. Binary examples also compare the sum of squared contrasts with the independent covariance-based residual sum of squares. Tests cover unary vertices, polytomies, unequal tip depths, negative root stems, exact contrast examples, score-only allocation policy, invalid mappings, missing data, zero/missing lengths and result ownership after tree destruction.

Dense PGLS, stationary-root OU, Pagel lambda, relative measurement error and conditional Gaussian prediction are available through `phylogenetic_regression.h` and the shared `gaussian.h` functions. They allocate covariance matrices only when explicitly requested; Brownian fitting and PIC keep their linear-time implementation. See [regression and assumptions](phylogenetics.md#continuous-traits-and-regression). Automatic root placement, multivariate diffusion and parameter-search policies remain separate extensions.

## Comparisons, ancestral states and comparative methods
These interfaces belong to `curupixa_phylogenetics`, except the mapping adapter in `gene_species_distances.h`. They accept ordinary trees, including gene trees whose copies have distinct tip IDs. A species map is needed only when comparing gene copies with a species tree.
### Shared calculations
Likelihood marginal reconstruction in `reconstruction.h` uses the evaluator in `likelihood.h`, including its prepared transition kernels and downward partials. Joint maximum-probability reconstruction uses the same traversal with maximisation in place of summation. Conditional ancestral sampling uses the summed partials and samples states from the root towards the tips. It therefore returns one coherent assignment; independently sampling each marginal would give a different distribution.

Parsimony scoring in `character_analysis.h`, reconstruction in `reconstruction.h` and the integer scoring interface in `parsimony.h` share the private state-cost transformations in `parsimony_internal.h`. Unit costs and ordered costs have linear state transforms; custom costs retain the quadratic transform. The integer interface preserves its exact integer arithmetic. Brownian fitting and binary-trait dispersion share the Gaussian message calculation in `gaussian_internal.h`.

Create a mutable workspace once for repeated evaluations. Its temporary arrays grow when necessary and are reused. Returned reconstruction, history and regression objects own their result arrays; release them with their matching destructor. Each concurrent calculation needs its own mutable workspace.
### Tree comparisons
`tree_comparison.h` prepares a tree with an explicit array of distinct tip IDs. The same position must identify the same taxon in the other tree's array. The object copies the numerical representation, so changes to the original tree require a new preparation. `crpx_tree_comparison_distance()` returns RF, weighted RF and branch score together. RF counts nontrivial split differences; weighted RF sums absolute edge-length differences; branch score takes their Euclidean norm. The length measures include pendant edges. Sorted split rows are prepared once; repeated comparisons merge them in linear work in the number of stored words, without allocation. Repeated splits from unary vertices have their lengths added; an unrooted binary storage root contributes a single combined edge. Root stems are ignored.

The result reports the number of taxa, the original tip counts and the split counts. You can divide RF by the sum of the two split counts, weighted RF by `length_scale`, or branch score by `branch_scale` when the denominator is positive. The library does not choose a normalisation. Branch score's denominator is the square root of the sum of squared edge lengths from both trees. These denominators describe the chosen comparison coordinates; they do not penalise missing species automatically.

Kendall–Colijn comparison interpolates each pair's root-to-MRCA edge count and root-to-MRCA length, with pendant coordinates, before taking a Euclidean distance. Its `lambda` lies in [0,1]. It cannot be obtained by adding RF and path difference. Path difference compares pairwise tip distances directly, using lengths or edge counts; in unrooted comparisons a degree-two storage root is suppressed. Other unary vertices contribute to edge counts. The one-off wrappers match complete, unique label sets through `tip_correspondence.h`; mismatched sets return an error.

`triplet_distance.h` follows the prepared-index and result conventions of `quartet_distance.h`. Triplets use the supplied root, quartets are unrooted. Both return agreement, disagreement and unresolved counts without picking a treatment of unresolved cases. Exact enumeration costs O(n³) for triplets and O(n⁴) for quartets. Neither routine searches for a species tree.
### Missing species and repeated copies
There is no automatic intersection of tip labels. For example, trees on {A,B,C,D} and {A,B,C,E} fail complete-label matching rather than silently becoming two three-tip trees. If your analysis deliberately compares A,B,C, supply those three tip IDs to the prepared interface; the original tip counts remain available. Splits with no selected tips disappear from the representation and repeated induced splits combine. KC and path coordinates retain distances through the supplied root and unary vertices rather than rerooting or silently contracting the input.

For gene/species comparisons, `crpx_gene_species_comparison_new()` uses every gene copy. Several copies mapped to one species expand that species tip into a zero-length polytomy once during preparation. All scores then call the lower comparison implementation. The object reports `gene_copies`, `represented_species` and `total_species`. An absent gene supplies no observation for its species; it cannot supply a split coordinate. Keep these coverage counts alongside a normalised score when comparing gene families. This explicit copy-expansion distance has different semantics from the ASTRAL-Pro quartet objective.
### Discrete ancestral states and histories
`crpx_likelihood_joint_states()` returns one state per node and pattern. Set `sample=false` for a joint maximum-probability assignment, or `true` for a conditional draw given the observations. A sampled assignment uses the same observation weights and root distribution as the likelihood. Pattern weights describe repeated observations of that pattern; the result contains one assignment per distinct pattern, so call again for independent histories of repeated sites.

`crpx_substitution_model_rates4()` accepts a four-state rate generator and a root distribution. Rows of the generator must sum to zero; off-diagonal rates are nonnegative. It need not be reversible. `crpx_substitution_model_binary_pair()` builds the four states 00,01,10,11 with eight conditional single-bit transition rates. Equal rates for a character across the other character's states give an independent model. Evaluating such models uses the ordinary likelihood interface; fitting parameters or comparing models belongs to your program.

For stochastic histories, first sample ancestral endpoints, then call `crpx_substitution_bridge_sample()` for each branch and pattern. It returns real change times and visited states, omitting virtual self transitions. With likelihood overrides or a collapsed root, use the effective branch parameters from that likelihood rather than the original stored lengths. Uniformisation truncation has an explicit conditional error bound. Choose a tolerance and a virtual-event limit; insufficient capacity or numerical accuracy returns `CRPX_ERROR_CONVERGENCE`, without a history. Rare endpoints can require a larger limit or looser tolerance. This routine conditions on a fixed length; it does not sample a branch length integrated out by another likelihood calculation. See [Hobolth and Stone (2009)](https://doi.org/10.1214/09-AOAS247).
### Continuous traits and regression
The existing `continuous_traits.h` retains its linear-time Brownian fitting, flat-root ancestral reconstruction and independent contrasts. General regression in `gaussian.h` works with any supplied positive-definite covariance. `crpx_phylogenetic_covariance()` constructs one from a tree under Brownian motion or a stationary-root OU process, with optional Pagel lambda and tip error variances. It uses the tree's supplied root and ignores its stem. OU needs positive alpha. Error variances are relative to the diffusion scale subsequently fitted by Gaussian regression.

Prepare the covariance factor once, then use `crpx_gaussian_regression()` for responses or design matrices. Supply an intercept column when wanted. The function fits coefficients, residual variance and their covariance by whitening and Householder QR. Choose ML or REML explicitly. A rank-deficient design is rejected; an exact zero-residual fit has variance zero and an infinite boundary log likelihood. This is a dense calculation: factoring the covariance costs O(n³), and a factor stores O(n²) numbers. The specialised Brownian messages remain preferable when their narrower model is sufficient.

`crpx_phylogenetic_prediction()` prepares conditional ancestral means and marginal variances using the same covariance constructor, then `crpx_gaussian_predict()` evaluates responses with supplied mean vectors without allocation. Brownian prediction here conditions on a fixed root mean; it therefore has different assumptions from the flat-root Brownian fitter. Supply covariance and means at the intended diffusion scale; this predictor does not estimate them.

`crpx_logistic_mixed_fit()` fits a binary response with a supplied Gaussian random-effect covariance, using penalised quasi-likelihood (PQL). A phylogenetic covariance gives a phylogenetic logistic regression. Its covariance scale is supplied rather than estimated. The working regressions call the general Gaussian fitter. Following [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687), PQL is an approximation, and the reported penalised log likelihood is not an integrated marginal likelihood. Non-convergence or separation returns an error. Parameter optimisation and significance testing remain separate operations.
### Bacterial trait association
`crpx_trait_contrasting_pairs()` finds the maximum number of edge-disjoint tip pairs differing in both binary traits. It reports the minimum and maximum number supporting association among all maximum pairings, as used in [Scoary](https://doi.org/10.1186/s13059-016-1108-8). The exact dynamic programme takes O(nodes) time on a rooted binary tree and ignores branch lengths. Supply every leaf; `UINT8_MAX` explicitly excludes an observation. No association model is imposed on the result, and p-values or corrections for multiple testing are separate calculations.

`crpx_trait_binary_dispersion()` computes the raw sum of changes with inverse adjusted-branch-length nodal means, following the `caper::phylo.d` convention. It needs complete binary observations and strictly positive lengths. `crpx_trait_d_statistic()` scales this score with supplied Brownian-threshold and randomly shuffled reference means to obtain [Fritz and Purvis D](https://doi.org/10.1111/j.1523-1739.2010.01455.x). Those reference means are necessary to define D; permutations are not hidden inside the function. Your program can reuse the workspace while shuffling tip values and simulating Brownian-threshold traits, and can reuse the reference means for the same tree and prevalence.

## Downstream trait API improvements
This update follows the five observations in `branchtraits/docs/curupixa-issues.md`. It changes curupixa on the local `improve-downstream-trait-api` branch. Branchtraits remains an independent downstream consumer; its application and Python interfaces are unchanged.
### 1. Roots, tree size and references
Curupixa uses a rooted **orientation** of a graph: one ordinary node ID identifies the root, whose parent is `CRPX_NODE_NONE`. It has no special implementation tip, three-struct biological nodes, or per-node reference counters. An artificial binary root can represent an unrooted edge for reversible likelihoods; a biological root uses the same storage. A rootedness boolean alone would not express the necessary connectivity or split edge lengths.

The backbone stores parent, first-child and next-sibling indices, totalling 12 bytes per allocated node on the tested ABI. The tree owns contiguous allocations and optionally reserves capacity. Growing can move those allocations, while existing **node IDs** remain stable. Clients hold IDs rather than node-struct pointers. Borrowed array views belong to their workspaces; mutations invalidate derived workspaces through revisions. No node reference count is needed.

`crpx_tree_reroot_edge()` explicitly chooses between reusing the existing artificial binary root (fixed node count) and appending one new root (existing IDs preserved). It preserves taxon labels and pairwise taxon distances. The existing-node `reroot()` remains available. Node labels stay attached to IDs; moving an artificial root also moves its label, so applications must reassess root/support annotations. Root stems follow the new root. Unary root chains are rejected rather than silently deleting nodes. See [tree extensions](phylogenetics.md#tree-rooting-builders-and-validation) for zero edges, end fractions and failure guarantees.
### 2. Binary and polytomous trees
A binary tree already uses the same three indices per node as a polytomous tree; retaining sibling lists adds no per-node storage. Traversals visit each node/edge a bounded number of times. Binary algorithms can explicitly check degree two and request the optional sister array. A second backbone class would duplicate APIs and conversions without reducing these three indices.

Automatic zero-edge resolution is inappropriate as a universal library policy. It preserves a standard fixed-length likelihood when the inserted edge has an identity transition, but unweighted parsimony ignores branch lengths: a binary refinement can change its score. Reconciliation assumptions can also change under a forced resolution. Curupixa therefore keeps genuine polytomies, with explicit binary requirements in algorithms such as PIC and current reconciliation.

For bulk construction, `crpx_tree_builder` keeps child tails outside the tree and provides amortised constant-time ordered appends after preparation. The small existing append API remains available for bounded-degree trees. The builder can be discarded after construction, so all downstream tree users avoid permanent tail arrays.
### 3. Complete reconstruction belongs upstream
The separate [reconstruction API](phylogenetics.md#discrete-ancestral-reconstruction) returns full-data likelihood marginals and complete parsimony reconstructions. It shares private transition kernels with likelihood scoring and documents state order, conditioning, root priors, ties and impossible observations. Applications use the mathematical result contract rather than assembling messages from the layout of numerical workspaces.

Score-only likelihood/parsimony retain their existing APIs and skip the outside pass and reconstruction arrays. Marginal node probabilities, one coherent parsimony optimum and globally admissible parsimony states have different meanings and separate accessors. The contract does not freeze an implementation or promise bitwise-identical floating-point results after future algorithm improvements; regression tests enforce the stated calculations within numerical tolerances.

The compact continuous-trait port adds PIC and Brownian ML, with optional ancestral Gaussian marginals; see [continuous traits](phylogenetics.md#continuous-traits). These use explicit tip-node/value arrays and linear storage, without a dense tip covariance matrix. Dense regression and explicit subsets of continuous observations are now available through [the separate covariance interface](phylogenetics.md#continuous-traits-and-regression). Application-specific rate-search policies remain downstream.
### 4. One-off versus repeated likelihoods
`crpx_likelihood_evaluate()` retains the convenient one-off interface and no tree/data pointers between calls. Its workspace reuses numerical capacities, now including kernels and stationary-frequency scratch. No prepared snapshot is constructed implicitly.

For repeated fitting, construct `crpx_likelihood_binding_new(tree,data,&binding)` once, then call `crpx_likelihood_evaluate_prepared(binding,model,&options,workspace,&score)`. The binding owns a tree snapshot and retains the immutable character data through one object-level reference count; observations are shared rather than copied. The original tree/data can be freed. Changing the original tree does not silently alter the binding: construct a new binding to adopt edits. This prevents stale pointer-identity caches, address-reuse mistakes and destruction hazards without global registries.

A binding can be shared read-only by workers with independent numerical workspaces. After warm-up for fixed dimensions and retention mode, rate-only evaluations require no mapping, structural validation, traversal construction or capacity allocations. Models and edge arrays are read afresh on every evaluation, so interleaving models/bindings cannot reuse stale parameters. `crpx_likelihood_workspace_clear()` explicitly releases retained capacity; the storage-size getter includes that capacity and excludes allocator overhead.

Other modules already follow the same principle: no reconciliation, splitset, likelihood, SVD or ancestral buffers attach themselves to a tree. Constructing a tree does not allocate them. `crpx_ancestry_index` is an optional shareable snapshot; `crpx_spr_workspace` reuses capacities and has an explicit clear. Character-analysis score storage grows on request; the Brownian fit defaults to skipping ancestral outputs. Future prepared reconciliation/continuous fitting can use the same explicit lifetime model when benchmarks justify it.
### 5. Representation and validation policy
The broad tree representation remains consistent: finite signed or missing lengths and arbitrary labels are useful during construction, distance fitting and transformations. Each algorithm validates the properties it actually consumes. Name-based likelihood mapping requires unique matching tips; fixed-edge likelihoods reject missing/negative lengths unless valid overrides supply the actual model edges. Parsimony ignores lengths. Brownian/PIC require positive edges and explicit observations. Root stems are excluded from these trait calculations.

The reusable `crpx_tree_validate_policy()` adds opt-in checks for nonempty/unique tip names, complete/nonnegative/positive lengths, binary degree, and inclusion of the root stem. It makes application preflight checks convenient while algorithm entry points retain responsibility for their own requirements. A successful general tree validation alone never promises suitability for every statistical model.

The [complete C/C++ example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) composes prepared likelihood, marginal ASR, parsimony, Brownian fitting and PIC using only public headers.
### Validation and downstream migration
The regression suites include allocation-free repeated likelihood evaluation (100 warmed calls: zero allocations/maps/validations, versus 1,000/100/100 for the ordinary interface in the instrumented static test), snapshot destruction/interleaving/thread tests, exhaustive discrete-state enumeration, independent Gaussian covariance/precision checks, pairwise-distance invariance under root changes, allocator failures and wide-tree construction. Installed headers are checked separately as C17 and C++17. Existing branchtraits regressions run against the updated library without changing branchtraits source.

Branchtraits can progressively replace its edge reconstruction, discrete outside/Sankoff passes and continuous PIC/Brownian core with these public functions. Its rate optimiser can prepare one binding before searching, then request full reconstruction only at the fitted rate. Application-specific table parsing, model selection, result formatting and CLI/Python bindings remain in branchtraits; its regression can use the general Gaussian interface.

## Dates, rates and likelihood
`crpx_clock_lengths()` accepts node ages increasing into the past, plus either absolute branch rates or a single positive rate. It returns `(parent_age-child_age)*rate` for every incoming edge. Supply the resulting array through `crpx_likelihood_options.edge_values`; the tree can keep its time lengths. The root stem has no substitution length. Arrays use node IDs, and the conversion supports multifurcations, unary nodes and dated tips. Zero durations give zero substitution lengths. No rate is estimated or rescaled implicitly.

`crpx_tree_ages()` reconstructs ages from time lengths and supplied leaf ages. Omit leaf ages for contemporary tips at zero. Every path to the tips must imply a consistent age for an internal node, within the supplied tolerance. Supply a traversal workspace once and reuse it. The function resets its borrowed tree identity after each call, allowing the input tree to be freed safely.

Likelihood uses substitution lengths, whereas a dated tree prior uses time lengths. Retain the distinction when preparing data or proposals. A rate has substitutions/site/time units; changing the time unit requires a corresponding change in rates and prior parameters. Rate–time confounding is a property of the model, and the converter does not resolve it. A downstream analysis must provide suitable scale information or assumptions.

## Numerical SMC primitives
`crpx_particle_normalise()` converts log importance weights to ordinary probabilities, returning the log normaliser and effective sample size. It supports zero weights represented by minus infinity. All-zero mass returns `CRPX_ERROR_NOT_FOUND`. `crpx_particle_temperature()` chooses a likelihood-power increment by conditional ESS using bisection, with explicit current weights and finite scores. Neither function owns a particle population or decides when to resample.

`crpx_particle_resample()` returns ancestor indices under systematic or stratified resampling. Your program owns the particle states and decides how to copy them. The functions allocate no memory. Random callbacks follow the existing checked `crpx_uniform_function` convention.

`crpx_tree_insert_tip()` inserts a tip into a supplied edge or above the root, retaining old path lengths when splitting an edge. It is a deterministic operation, and therefore defines no proposal distribution. The input tree is unchanged, but returned node IDs can differ. Root stem metadata is omitted. Online algorithms must include the chosen edge, new lengths and split-coordinate Jacobian in their proposal probability; phyloSMC provides one such implementation.

## Optional state for repeated phylogenetic analyses

Edit journals, incremental likelihood sessions, pruning traces and NEXUS metadata are selected by the calling program. Existing entry points retain their defaults. The APIs belong to the phylogenetics component in ordinary static and shared builds. Each mutable handle belongs to one worker. Read-only inputs can be shared according to their ownership contracts. [Library organisation](developer.md#library-organisation) · [Source map](README.md)

| Facility | Default | State selected by the caller |
| --- | --- | --- |
| Tree edits | Ordinary mutators retain their existing interfaces. `crpx_tree_edit_new(false, ...)` creates a forward-only handle. | An enabled handle journals changed nodes for rollback and inspection. |
| Likelihood sessions | Initialised or null session options select full recomputation. | `enable_incremental=true` retains accepted/trial partials and refreshes the affected dependency closure. |
| SPR pruning trace | A new workspace has recording disabled. | Recording retains original taxon indices for each pruning round. |
| Alignment metadata | Existing readers pass zero flags and ignore `CHARSET` declarations. | Flags select captured intervals or historical `MISSING=-` compatibility. |

### Exclusive reversible tree edits

Create a separate `crpx_tree_edit` and pass `true` to enable journaling. `begin()` borrows the tree exclusively. Use edit wrappers to change connectivity, labels or lengths, then commit or roll back. IDs stay stable, and the caller keeps the tree alive while its handle is bound. Direct tree mutators reject an actively edited tree, so mutations follow the selected policy. [Tree edit interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h)

```c
#include <curupixa/tree_edit.h>

int main(void)
{
  crpx_tree *tree = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_status status = crpx_tree_from_newick("((A:0.1,B:0.2):0.3,C:0.4);", &tree, NULL);
  if (status == CRPX_OK) status = crpx_tree_edit_new(true, &edit);
  if (status == CRPX_OK) status = crpx_tree_edit_begin(edit, tree);
  if (status == CRPX_OK) {
    crpx_node_id child = crpx_tree_first_child(tree, crpx_tree_root(tree));
    status = crpx_tree_edit_set_branch_length(edit, child, 0.75);
  }
  if (status == CRPX_OK) status = crpx_tree_edit_rollback(edit);
  crpx_tree_edit_free(edit);
  crpx_tree_free(tree);
  return status == CRPX_OK ? 0 : 1;
}
```

The journal saves original values once per changed node. `reserve()` prepares capacity before a proposal. Commit and rollback allocate nothing. Some mutators also use transient validation or rooting scratch. A disabled handle allocates its handle alone and supports forward edits and commit. Rollback and change inspection return `CRPX_ERROR_UNSUPPORTED`. Freeing an active enabled handle rolls back, while freeing an active disabled handle commits.

| Functions | Contract |
| --- | --- |
| `crpx_tree_edit_new()`, `crpx_tree_edit_free()` | Own edit state. Construction clears the output pointer on failure. |
| `crpx_tree_edit_enabled()`, `crpx_tree_edit_is_active()`, `crpx_tree_edit_tree()` | Inspect policy, transaction state and borrowed tree. |
| `crpx_tree_edit_storage_size()`, `crpx_tree_edit_reserve()` | Report retained bytes or reserve distinct changed-node capacity. |
| `crpx_tree_edit_begin()`, `crpx_tree_edit_commit()`, `crpx_tree_edit_rollback()` | Open and finish an edit. Revisions advance through rollback so numerical consumers detect the change. |
| `crpx_tree_edit_changes()` | Borrow conservative change categories and node IDs relative to the baseline. |
| `crpx_tree_edit_add_node()`, `crpx_tree_edit_set_label()`, `crpx_tree_edit_set_branch_length()`, `crpx_tree_edit_clear_branch_length()` | Apply metadata and size changes under the selected policy. |
| `crpx_tree_edit_reparent()`, `crpx_tree_edit_reroot()`, `crpx_tree_edit_reroot_edge()`, `crpx_tree_edit_swap_subtrees()`, `crpx_tree_edit_spr()` | Apply the corresponding tree operation with checked undo registration. |
| `crpx_tree_edit_rewire()`, `crpx_tree_edit_replace_topology()` | Replace fixed-node relationships using link records or separate adjacency arrays. Leaf IDs and node metadata are retained. Full validation uses transient linear scratch, and the journal stores changed triples. |

A `crpx_tree_edit_record` borrows its node list until the next mutation, reserve, begin or free. Categories distinguish topology, length, label, root and node-count changes. A rollback record may mention an added node beyond the restored node count. Interpret that entry through its node-count category and `rolled_back` flag.

### Accepted and trial likelihoods

A `crpx_likelihood_session` borrows a live canonical tree and retains immutable character data. Model and branch options are borrowed only during evaluation. The first successful evaluation establishes an accepted baseline. Later evaluations create one pending trial, which the caller commits or rejects before another trial. Passing an active edit connects numerical acceptance to that tree transaction. [Session interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h)

```c
/* tree, data and model are valid inputs. edit is an enabled edit handle. */
crpx_likelihood_session_options options;
crpx_likelihood_session_options_init(&options);
options.enable_incremental = true;
crpx_likelihood_session *session = NULL;
crpx_status status = crpx_likelihood_session_new(tree, data, &options, &session);
double baseline = 0.0, trial = 0.0;
if (status == CRPX_OK)
  status = crpx_likelihood_session_evaluate(session, model, NULL, NULL, &baseline);
if (status == CRPX_OK) status = crpx_tree_edit_begin(edit, tree);
if (status == CRPX_OK) {
  crpx_node_id child = crpx_tree_first_child(tree, crpx_tree_root(tree));
  status = crpx_tree_edit_set_branch_length(edit, child, 0.75);
}
if (status == CRPX_OK)
  status = crpx_likelihood_session_evaluate(session, model, NULL, edit, &trial);
/* Reject the numerical trial and its tree edit. */
if (session) crpx_likelihood_session_reject(session);
if (crpx_tree_edit_is_active(edit)) crpx_tree_edit_rollback(edit);
crpx_likelihood_session_free(session);
```

Enabled sessions retain accepted and trial numerical banks and reuse the existing scaled pruning and transition kernels. The evaluator refreshes the dependency closure affected by edges, model parameters and the edit record. `recomputed_nodes()` reports the node-partial work per pattern for the last successful evaluation. Broad changes can still require full-tree work. Retained partial storage scales with patterns, nodes and states. [Likelihood design](phylogenetics.md#likelihood-design) · [Felsenstein (1981)](https://doi.org/10.1007/BF01734359)

With $P$ patterns, $N$ nodes and $S$ states, the two partial banks require $O(PNS)$ storage. Relationship/kernel validation still visits $O(N)$ nodes. Dirty-node contractions visit the affected closure for each pattern, with state-alphabet costs set by the numerical kernel. Incoming-kernel or sibling-link changes can conservatively invalidate extra nodes. Default full-mode construction uses one ordinary workspace and allocates its optional node arrays, traversal, tip map and second bank only when incremental mode is enabled.

Incremental mode requires tracked tree revisions and rejects node-count and label edits. Full mode invalidates its single numerical bank on rejection. With no supplied edit, the full-mode caller restores any untracked tree mutation. Failed evaluations preserve the scalar output. Incremental mode also preserves accepted numerical buffers; full mode uses one workspace whose contents may be overwritten. Reject a failed tracked trial to restore its tree. Failed trials cannot be committed. Models can be freed after evaluation because the cached state stores transition values.

| Functions | Contract |
| --- | --- |
| `crpx_likelihood_session_options_init()` | Initialise full-recomputation defaults. |
| `crpx_likelihood_session_new()`, `crpx_likelihood_session_free()` | Own session state, retain data and borrow the tree. Keep pending edits alive until the trial closes. |
| `crpx_likelihood_session_storage_size()`, `crpx_likelihood_session_pending()` | Inspect retained bytes and pending state. |
| `crpx_likelihood_session_evaluate()` | Establish a baseline or prepare a trial with the current model, branch options and optional edit. |
| `crpx_likelihood_session_commit()`, `crpx_likelihood_session_reject()` | Finish the numerical trial and any supplied edit. Either is a successful no-op without a pending trial. |
| `crpx_likelihood_session_recomputed_nodes()` | Report node partials recomputed per pattern. |

The session evaluates the supplied tree and observation/branch model. Applications define proposal probabilities, prior terms and acceptance rules. The existing prepared-binding interface continues to own its immutable snapshot. [Branch-model interpretation](phylogenetics.md#likelihood-and-parsimony) · [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97)

### Proposal representations and exact reverse accounting

The additive `crpx_tree_proposal_*` interfaces work through an active tree edit. The four kinds select rooted or anchored-unrooted NNI/SPR. They require absent branch lengths, including the root stem. Existing `crpx_tree_random_*` functions retain their sampling laws and random-word sequences. [Proposal interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h)

| Functions | Contract |
| --- | --- |
| `crpx_tree_proposal_workspace_new()`, `crpx_tree_proposal_workspace_free()`, `crpx_tree_proposal_workspace_storage_size()` | Own and inspect worker-local candidate storage. |
| `crpx_tree_proposal_candidates()` | Enumerate first IDs with `first=CRPX_NODE_NONE`, or legal second IDs for one first ID. Borrowed ascending arrays expire on the next workspace call. |
| `crpx_tree_proposal_apply()` | Apply one eligible representation through the edit and report its inverse and forward/reverse probabilities. Failure preserves the tree and information output. |
| `crpx_tree_proposal_random()` | Choose first and second uniformly with bounded rejection draws from the supplied stream. Empty neighbourhoods return `NOT_FOUND` before consuming a word. |

The reported probabilities apply to the selected auxiliary representation. Several descriptors can produce the same topology. The inverse representation defines a bijection, so an augmented Metropolis step uses `log_reverse-log_forward` together with the log target ratio. Marginal topology probabilities would sum over all descriptors yielding that topology. The caller commits or rolls back the edit after its acceptance decision. Enumeration uses linear retained storage and includes linear topology validation. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

Unrooted descriptors orient edges away from an explicit leaf anchor. A real trifurcating root can occupy any location. An artificial binary root is supported when the anchor is one of its children. Labels remain attached to stable vertex IDs. Applications reassess internal annotations whose meaning depends on the topology after a rearrangement. [Tree conventions](phylogenetics.md#tree-design)

#### A seven-tip NNI balance example

Consider `(a,(b,c),(d,(e,(f,g))));` with anchor `a`. Around its central edge, write the four branches as `A=(b,c)`, `B=a`, `C=(e,(f,g))` and `D=d`. The rearrangement `AB|CD` to `AC|BD` has four eligible descriptions. With 11 first choices, the forward second-choice counts are `(2,4,4,4)` and the reverse counts are `(4,2,6,2)`. Summing these representations gives marginal probabilities `5/44` and `17/132`, with reverse/forward ratio `17/15`.

A zero proposal correction therefore fails for this selection law. The new API reports the chosen representation's log probabilities and inverse descriptor. The application uses `log_reverse-log_forward` for that augmented proposal. The ratio `17/15` describes the summed topology pair in this example. It need not equal one selected descriptor's ratio. Tests enumerate and sum all descriptors independently to check the distinction. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

The biomc2 integration applies this correction to its inner NNI Metropolis step while retaining its candidate draws. Compound birth/death initial proposals retain their historical selection and separate proposal accounting. Those terms require their own derivation and validation. The existing Curupixa `random_*` functions continue to use their established laws.

### Original taxa in approximate SPR pruning

Enable `crpx_spr_workspace_set_record_pruned_taxa(workspace, true)` before a comparison to retain its history. Traces follow original taxa through collapsed groups and reduced bit positions. Returned indices use the input splitset bit order or the first tree's leaf-node order. [SPR interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) · [Distance conventions](gene_species.md#mapped-tree-distances)

| Functions | Contract |
| --- | --- |
| `crpx_spr_workspace_set_record_pruned_taxa()` | Enable lazy allocation or disable recording and release its arrays. Clear preserves the setting. |
| `crpx_spr_workspace_prune_count()` | Return available rounds after a successful recorded comparison. |
| `crpx_spr_workspace_pruned_taxa()` | Borrow original indices for one zero-based round. An unavailable round returns `NULL` and zero count. |
| `crpx_spr_compare_packed()` | Compare packed split arrays in a shared taxon-bit order through the selected RF, historical Hdist or approximate dSPR measure. |

Recording adds linear storage in taxa and retains each original taxon at most once per trace. Consume borrowed views before the next comparison, setting change, clear or free. Scalar results use the same algorithm with recording enabled or disabled. The greedy estimate and trace depend on input order and assignment ties and describe one reconstruction. [Algorithm provenance](references.md#split-distances-and-all-root-reconciliation)

The packed measure `CRPX_SPR_COMPARE_DSPR` follows Curupixa's existing heuristic policy. `CRPX_SPR_COMPARE_DSPR_BIOMC2` explicitly preserves biomc2's cherry-collapse order, split restriction and cached assignment convention while sharing the implementation. A zero-taxon compatibility round can contribute to that policy's scalar count and is omitted from the taxon trace. The trace-round count therefore need not equal the reported dSPR count. RF and Hdist retain their declared units and padding conventions.

### NEXUS metadata and compatibility flags

The `_with_options()` readers take an explicit mask. Zero selects the existing policy. `CRPX_ALIGNMENT_CAPTURE_CHARSETS` retains contiguous intervals from `SETS` or `ASSUMPTIONS` blocks in file order. `CRPX_ALIGNMENT_ALLOW_MISSING_GAP` accepts historical `MISSING=-` input. Combine flags when both behaviours are needed. Unsupported disjoint or stepped intervals return `CRPX_ERROR_UNSUPPORTED`, while malformed coordinates return `CRPX_ERROR_PARSE`. [Alignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h)

```c
#include <curupixa/alignment.h>

int main(void)
{
  const char *text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\n"
                     "FORMAT DATATYPE=DNA;\nMATRIX\na ACGT\nb TGCA\n;\nEND;\n"
                     "BEGIN SETS;\nCHARSET first = 1-2;\nEND;\n";
  crpx_alignment *alignment = NULL;
  crpx_status status = crpx_alignment_from_text_with_options(
    text, true, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &alignment);
  if (status == CRPX_OK && crpx_alignment_charset_count(alignment)) {
    const char *name = NULL;
    size_t start = 0, end = 0;
    status = crpx_alignment_charset(alignment, 0, &name, &start, &end);
  }
  crpx_alignment_free(alignment);
  return status == CRPX_OK ? 0 : 1;
}
```

| Functions | Contract |
| --- | --- |
| `crpx_alignment_from_text_with_options()`, `crpx_alignment_read_with_options()` | Select capture and missing/gap compatibility. Unknown flags return `CRPX_ERROR_INVALID_ARGUMENT`. |
| `crpx_alignment_charset_count()` | Count declarations, with zero for a null alignment or disabled capture. |
| `crpx_alignment_charset()` | Borrow a name and zero-based half-open `[start,end)` interval. Output pointers are required and stay unchanged on failure. A single site has `end=start+1`. |

The example retains `first` with `[0,2)`, corresponding to NEXUS's inclusive one-based sites 1–2. Coordinates index original sites even when equal columns share a compact pattern. Names and intervals last until the alignment is freed. Capture preserves sequence data, pattern ordering and DNA ambiguity masks. [NEXUS, Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590)


## DTL reconciliation
Include `<curupixa/dtl.h>` or `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. `crpx_dtl_workspace_new()` creates worker storage for the recommended `crpx_dtl_reconcile()` evaluator, using the same immutable `crpx_dtl_species` preparation and nonnegative finite event costs. Every gene copy is distinct; several copies may map to one species. There is no likelihood or probability interpretation in this API.

The logical gene flag controls the search: rooted genes retain their supplied root; unrooted genes examine all edges using shared directional component rows. A binary unrooted topology can have a degree-two or degree-three storage root. Singleton genes are supported; other multifurcations and unary nodes return `UNSUPPORTED`. Species must be logically rooted and binary. Branch lengths are ignored. Optional explicit species ages enable the existing dated preparation; they must be strictly consistent with ancestry and contemporaneous extant tips.

### Event space and optimisation
For a gene component $g$ entering species state $s$, the dynamic programme minimises the costs of speciation, duplication, transfer and descent with loss. A transfer combines one child continuing in $s$ and the other entering an admissible recipient. Undated recipients are incomparable species branches. Dated recipients lie in the same open time interval; species branches are sliced at species divergence ages. Each duplication/transfer consumes an observed gene branching. Hidden duplication subtrees and transfer-loss chains along an unsplit gene edge are excluded. The answer is exact within this specified finite event space, not a claim about every possible DTL convention. Undated solutions need not admit one globally consistent chronology. The finite-history log-partition calculation below uses exactly the same event restrictions.

For undated inputs, a recipient incomparable to $s$ lies in a sibling subtree of one of its ancestors. One subtree-minimum pass followed by one outside-minimum pass therefore gives the best recipient for every donor in linear work. For dated inputs, the two lowest values per interval give the best recipient other than the donor itself. This replaces a scan of all recipients at every cell. Two directional gene passes share the component calculations across all candidate roots. With $K$ prepared species states, work and storage are $O(GK)$; dated slicing can make $K$ substantially greater than the number of species nodes. Score cells retain doubles, with $O(G+K)$ auxiliary storage, rather than a traceback record at every cell.

The origin remains the top of the species root stem. Losses between that origin and the gene root are included, unlike LCA DL scores that start at the family's MRCA. Thus disabling transfers does not automatically make scores from these differently conditioned interfaces identical. Equal-cost histories retain a deterministic first-encountered tie; several optimal histories can have different event counts.

`crpx_dtl_result` returns one optimum's `cost`, `counts`, edge endpoints and candidate-root count together. The counts satisfy `cost = duplication_cost*D + transfer_cost*T + loss_cost*L`; they do not combine separate event-count minima. The original supplied/storage root is unchanged. Prepared species may be shared; every simultaneous evaluation requires its own workspace. Errors leave the caller's result unchanged and invalidate old traceback information.

### Optional best mappings
Only allocate a mapping array if needed: query `crpx_dtl_mapping_size()` after success, then call `crpx_dtl_get_mapping()` with an optional counts output (or `NULL`). Entries use original gene IDs and identify event, species branch and transfer recipient. The virtual-root convention matches the [DL/ILS alternative](gene_species.md#ownership-mappings-and-cost): reuse the suppressed degree-two root ID, or append one entry for a degree-three storage root. Choices are recomputed from the retained score rows in $O(GK)$ work, avoiding permanent per-cell traceback storage. Keep the prepared species snapshot alive until mapping extraction or the next evaluation/free; gene trees and tip-map arrays are not retained. One mutable workspace per worker is required.

```c
crpx_dtl_species *prepared = NULL;
crpx_dtl_workspace *worker = NULL;
crpx_dtl_result result;
crpx_dtl_costs costs = {2.0, 3.0, 1.0}; /* duplication, transfer, loss */
crpx_status status = crpx_dtl_species_new(species, NULL, 0, &prepared); /* undated */
if (status == CRPX_OK) status = crpx_dtl_workspace_new(&worker);
if (status == CRPX_OK)
  status = crpx_dtl_reconcile(gene, prepared, tip_map, &costs, worker, &result);
/* Inspect result, or optionally extract mappings, only on success. */
crpx_dtl_workspace_free(worker);
crpx_dtl_species_free(prepared);
```

- Doyon, Scornavacca, Gorbunov, Szöllősi, Ranwez and Berry (2010), *An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses, Duplications and Transfers*, WABI, describe dated DTL dynamic programming. This implementation's directional sharing, recipient minima, event restrictions and origin convention are specified above. The [saved benchmark](../benchmarks/reconciliation-alternatives/README.md) compares minimum costs with explicit rerooting and the original recipient-enumerating recurrence, including paralogs and missing species. The duplicated slower minimum-cost recurrence has been removed; the current workspace serves reconciliation, mapping and a separately named partition calculation.

### Fixed-root log partition
`crpx_dtl_log_partition()` returns $\log Z$, where
$$
Z = \sum_h \exp(-C(h)).
$$
The sum ranges over the finite histories described above. This API requires a rooted gene, evaluates that fixed input, and does not search root positions. It shares `crpx_dtl_workspace` capacity with reconciliation and invalidates its preceding mapping preparation. It retains double-valued cells without a per-cell traceback table. Its recipient-enumerating sum recurrence has worst-case $O(GK^2)$ work and $O(GK)$ storage. Dated histories distinguish event segments, rather than continuous event times; changing species slicing can change the partition. The finite partition is not a continuous-time birth–death likelihood. Call `crpx_dtl_reconcile()` again if you need minimum-cost mappings after computing a partition.


## Rolling sequence hashes
The polynomial byte iterator in `rolling_hash.h` remains available, with unchanged hash values (26,740 windows were compared before and after the shared seed-helper change). The current implementation uses a seeded symbol table and a polynomial recurrence modulo $2^{64}$. Its first window takes linear time and each subsequent window constant time. The MMseqs2/linclust reference in the bibliography describes earlier work; the current source contains no MMseqs2 implementation. Its seed-table setup now calls the existing integer mixer instead of maintaining another copy of it.
### Split-rotation alternative
`sequence_hash.h` adds `crpx_sequence_hash_*`, using the 33/31-bit split rotation of [ntHash2 (Kazemi et al., 2022)](https://doi.org/10.1093/bioinformatics/btac564). Rotating the two subwords separately increases the rotation period from 64 to 1023. The initial window costs $O(k)$ and later valid windows $O(1)$, with fixed-size tables rather than a window-sized buffer. These remain finite 64-bit hashes with possible collisions; applications requiring exact identities should compare the underlying words when hashes match.

Choose `CRPX_HASH_DNA`, `CRPX_HASH_PROTEIN` or `CRPX_HASH_BYTES` at construction. DNA accepts A/C/G/T/U in either case, treats U as T and breaks a window at any other byte. It updates forward and reverse-complement hashes together; their sum is invariant to strand orientation. The returned orientation flag records which strand hash is smaller, with ties assigned to forward. DNA windows can exceed 32 bases, whereas `kmerhash.h` retains its exact two-bit encoding for $k\leq32$.

Protein mode maps ASCII letters to 26 case-insensitive codes. Other bytes, including gaps and stops, break the window. Byte mode accepts all 256 values literally, including zero. `crpx_sequence_hash_set_map` can define a reduced alphabet: equal codes share a symbol-table entry, and code 256 breaks the window. This allows protein grouping without embedding a particular biological scoring scheme. DNA maps retain the four complementary codes `0..3`; the complement is `3-code`.

Like the existing rolling and k-mer iterators, the new iterator borrows the input. Keep it unchanged until reset or destruction and give each worker its own iterator. `next` returns `CRPX_ERROR_NOT_FOUND` at exhaustion and leaves the supplied result unchanged. All positions refer to the original byte sequence, including positions after an invalid character.
```c
#include <curupixa/sequence_hash.h>

crpx_sequence_hash *iterator = NULL;
crpx_status status = crpx_sequence_hash_new (51, 0, CRPX_HASH_DNA, &iterator);
if (status == CRPX_OK) status = crpx_sequence_hash_reset (iterator, sequence, sequence_length);
crpx_sequence_hash_value word;
while (status == CRPX_OK && (status = crpx_sequence_hash_next (iterator, &word)) == CRPX_OK) {
  /* word.position and word.hash identify this contiguous window. */
}
crpx_sequence_hash_free (iterator);
/* NOT_FOUND is the ordinary end of iteration; handle other statuses in your application. */
```
With DNA seed zero, the new iterator uses ntHash 2.4.0's original base constants and canonical sums. Other seeds and alphabets use Curupixa's reproducible SplitMix-derived symbol tables; those outputs have their own format. Protein mode uses the generic split-rotation recurrence and a supplied alphabet map; it does not claim aaHash's particular hash values or reduced-alphabet tables. [aaHash (Wong et al., 2023)](https://doi.org/10.1093/bioadv/vbad162) is a related protein-specific method.
### Provenance and checks
The one-step rotations and DNA constants follow the MIT-licensed [ntHash source](https://github.com/bcgsc/ntHash), commit `c26bd4572a19de81e30d55042dbd33c1fd21d4b6`. Its notice is retained in `LICENSES/ntHash-MIT.txt` and installed with the library. The arbitrary-distance rotation, iterator, maps and protein/byte interfaces were written for Curupixa. No MMseqs2 source or GPL rolling-hash implementation was imported.

Tests compare incremental updates with freshly initialised windows for all three alphabets, reverse-complement invariance, invalid-character gaps and reduced alphabets. Window lengths include 1, 2, 31–33, 64–65 and 1023–1024. A separate local comparison compiled the original ntHash implementation and checked 75,591 DNA hash values for tested lengths 3..2050. The ntHash API crashed at length one in that comparison; lengths one and two were checked from the recurrence and Curupixa's direct-window tests instead. This limitation of the external check does not restrict the Curupixa constructor.

## Runtime and hashing
### Ownership and parallel execution
New data containers return `crpx_status`, hold their own storage and expose opaque types. Their constructors initialise the output pointer to `NULL` and publish an object only after successful allocation. A mutable object belongs to one worker at a time; callers may share immutable objects and give each worker a separate iterator or analysis workspace. Curupixa does not initialise MPI or select a process/thread scheduling policy.

The legacy `crpx_global_t` remains available for the existing random, logging and combinatorial interfaces. Its RNG and logger use C11 atomics internally, including callers from POSIX threads and nested OpenMP regions. Context construction returns `NULL` on failure. Each context holds one serialised RNG state rather than allocating a vector sized from OpenMP's current thread count. Holding a shared context reference keeps it alive; use `crpx_global_retain()` before publishing that reference and `crpx_global_free()` once for each owner. Direct context field access requires caller synchronisation. Logger calls record an error even when its message is filtered out.

The context layout and corrected RNG algorithms differ from the old experimental version. Recompile downstream code against this version. Corrected seeding and algorithm defects also change historical random sequences.
### Recoverable errors and logging

No library API calls `exit()` or `abort()`. Calculation APIs return `crpx_status`; check it before using their outputs. Scalar compatibility APIs keep their documented sentinels (`NULL`, `NAN`, or false). Predicate results, iterator exhaustion, absent optional values, and ordinary distribution support boundaries are not failures. Raw state-transform primitives retain their documented valid-buffer preconditions.

Failures in status-returning APIs and numerical or legacy error paths pass through `CRPX_REPORT_STATUS`. The macro records a thread-local diagnostic and invokes any installed callback with the status, source file, line and function. Use `crpx_status_report_completion()` to report the final status of a higher-level operation, including success. A successful completion preserves the previous thread-local error. Without a callback, reporting is quiet and needs only the portable core.

Bind both handlers once in each worker to send status reports and explanatory ERROR/WARNING/INFO messages from all components to the same logging context. Warning and information messages do not overwrite the last failure status. The configured logger level still controls which severities are printed.

```c
#include <curupixa/phylogenetics.h>

crpx_global_t context = crpx_global_new (123, "info");
if (!context) return crpx_status_last_error ();
crpx_status_handler previous =
  crpx_status_set_handler (crpx_logger_status_callback, context);
crpx_diagnostic_handler previous_message =
  crpx_diagnostic_set_handler (crpx_logger_diagnostic_callback, context);
crpx_tree *tree = NULL;
crpx_status status = crpx_tree_from_newick ("(A,B);", &tree, NULL);
/* Inspect status before using tree. Failures are logged automatically. */
crpx_tree_free (tree);
crpx_status_set_handler (previous.callback, previous.user_data);
crpx_diagnostic_set_handler (previous_message.callback, previous_message.user_data);
crpx_global_free (context);
return status;
```

Each thread installs its own handler; bindings do not propagate to newly created threads. A handler borrows its user data. Retain a live context reference for each worker and restore or disable its handler before releasing that reference. A callback may call other library routines on independent objects; recursive reporting is suppressed and cannot replace the original failure. It must not throw, `longjmp`, or mutate objects involved in the interrupted calculation. Reporting preserves `errno` across the callback. These are synchronous diagnostics, not async-signal-safe handlers.

Propagation may produce several diagnostics for one failed operation. Algorithms may also report failed internal attempts that they subsequently recover from. Use the returned status as the authoritative outcome. For a legacy sentinel call, `crpx_status_clear_error()` followed by `crpx_status_last_error()` distinguishes a reported failure on the current thread; success does not clear earlier failures. This diagnostic state is separate from the logger's context-wide sticky flag. Use `crpx_logger_get_error()` / `crpx_logger_clear_error()` to access that flag safely while workers share a context. ERROR and FATAL record it even when output is filtered, and FATAL never terminates the host application.

The runtime status adapter uses INFO for success, WARNING for iteration limits or objective increases, and ERROR for other failures. Its severity thresholds apply to these records in the same way as direct logger calls.

`crpx_logger_set_file_checked()` returns an I/O status and keeps the old destination when opening a replacement fails. The historical void setter remains a wrapper. Checked timestamp helpers return I/O statuses instead of reading a failed clock result. A zero-seed RNG request now fails recoverably if OS entropy is unavailable; it no longer silently uses a fixed seed. Use an explicit nonzero seed for reproducible work. Compatibility allocation and context operations can also log directly to their explicit context; registering the same context as a status handler may therefore produce an additional diagnostic.

### Reproducible worker and MPI streams
`crpx_rng_stream` stores a xoshiro256++ state in four 64-bit words. Give each worker its own stream and initialise it with a user seed and a stable worker/rank identifier. Seed zero is deterministic in this API. The legacy `crpx_global_new(0, ...)` instead requests OS entropy. Distinct stream identifiers yield distinct starting states for a fixed seed, while the same seed/identifier reproduces the same sequence. These initialisations do not guarantee non-overlapping substreams. The [random-generator guide](phylogenetics.md#random-generators-and-hashes) describes how to assign disjoint blocks with `crpx_rng_stream_jump()` and records the changed sequences and retired generators.
```c
crpx_rng_stream stream;
uint64_t stream_id = ((uint64_t)rank << 32) | (uint32_t)worker;
crpx_rng_stream_init(&stream, user_seed, stream_id);
uint64_t choice;
crpx_status status = crpx_rng_stream_range(&stream, number_of_choices, &choice);
if (status != CRPX_OK) return status;
double uniform = crpx_rng_stream_double(&stream); /* [0, 1) */
```
The example reserves 32 bits each for rank and worker. Assign identifiers independently of execution order. Shared-context RNG draws are safe, but their assignment to workers depends on scheduling. Separate worker-owned streams avoid that scheduling dependency and shared RNG lock contention.
### Hashing and indexes
`sequence_hash.h` adds split-rotation DNA, protein and byte windows, including custom reduced alphabets; see [sequence hashing](phylogenetics.md#rolling-sequence-hashes) for conventions and compatibility.

`kmerhash.h` provides an exact two-bit canonical DNA iterator for `k=1..32`. Each step returns the original sequence position, forward and reverse-complement encodings, the canonical encoding, orientation and a seeded final hash. A/C/G/T/U are case-insensitive; other bytes break the contiguous window. The iterator borrows the input sequence and never joins bases across an ambiguous character or gap. Spaced seeds, longer k-mers and the legacy one-bit/four-bit encodings remain future work.

`rolling_hash.h` provides a seeded polynomial hash for arbitrary byte windows, including embedded zero bytes. It computes the first window in linear time and updates successive windows in constant time. It borrows the input; keep the bytes unchanged until reset or destruction. Hashes are non-cryptographic.

`hll.h` provides classic HyperLogLog with 64-bit hashes, precision 4..18, reset/clone, checked merging and a stable little-endian serialisation. Build separate sketches per worker/rank and merge them after synchronisation. Merge requires identical precision and seed. `crpx_hll_add_hash()` accepts an already uniform hash; all participating callers must use the same hashing convention. Estimates follow the [original HyperLogLog estimator](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf), including linear counting for small cardinalities; theoretical relative standard error is approximately $1.04/\sqrt{m}$ for $m$ registers. HLL++ bias corrections and sparse representations remain future work.

`suffix_tree.h` provides an immutable suffix-array/LCP index through `crpx_suffix_index_*`. It copies arbitrary input bytes and supports exact substring ranges, suffix coordinates, longest common prefixes and longest repeated substrings. Construction uses linear memory and $O(n\log^2 n)$ time; matching returns positions in suffix order. This API replaces the older pointer-heavy suffix-tree representation. General tree-node enumeration and specialised suffix-tree algorithms remain future work.
### GFF3 annotations and compressed input
`gff3_format.h` owns parsed annotations and returns read-only feature views. It converts GFF3 one-based closed coordinates to zero-based half-open intervals, so a feature written as `1..10` has `start=0,end=10`. All overlap queries use that convention and include nested and overlapping features. Comma-separated attribute values remain distinct from percent-escaped commas within one value. The writer preserves comments and unknown directives in the annotation section; embedded FASTA is normalised by the alignment parser. External FASTA attachment copies data and links the exact first identifier in each description to the decoded sequence identifier. Duplicate first identifiers fail without replacing the existing sequences.

The parser follows the [Sequence Ontology GFF3 format specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) for field syntax, escaping, strands, phases and sequence regions. It requires `##gff-version 3` and a phase for `CDS`. Ontology validation, Parent-graph validation and specialised alignment interpretation of `Target`/`Gap` remain future work; their attribute values are retained. `%00` returns `UNSUPPORTED` because public strings are NUL-terminated. Features crossing a circular origin may extend beyond a declared sequence region, as permitted by GFF3. Overlap queries currently scan the feature array and do not assume non-overlapping intervals.

`file_compression.h` gives each worker an independent file handle. Raw files need no extra dependency; gzip, bzip2 and XZ support are optional build features. Compressed readers detect the format from magic bytes, process concatenated members, and report errors for truncation or trailing garbage when read to EOF. XZ permits standard stream padding. Opening an explicit compressed format requires valid compressed headers. Early close does not validate unread compressed input; callers requiring whole-file integrity should read to EOF and check every read and close status. A failed backend remains failed, so a later close cannot hide an earlier read/write error.

## Random generators and hashes
Include `curupixa/global/random_number.h` for worker streams, or `curupixa/global/global_variable.h` for context-based draws. These functions belong to `curupixa_phylogenetics`; the higher libraries use the same implementation. Sampling accepts explicit random state and does not start threads.
### Random streams
The default context generator and `crpx_rng_stream` now use Blackman and Vigna's xoshiro256++ 1.0. SplitMix64 expands the seed into four 64-bit words. Worker streams occupy 32 bytes, require no allocation or lock, and reproduce the same sequence for the same seed, stream identifier and calls. Seed zero is a reproducible worker-stream seed; the context constructor retains its convention that zero requests operating-system entropy. Context draws are locked when several threads share a context; the assignment of those draws to threads depends on scheduling.

The stream structure has grown, so rebuild downstream applications. Existing drawing functions retain their parameters, but sequences have changed. The context's explicit generator selectors retain IDs 0..20 except 2, 13 and 19. IDs 2 and 13 were retired during the MIT transition (see [integer mixers](phylogenetics.md#integer-mixers-and-small-state-generators)); ID 19, the GPL-derived Xorgens implementation, is retired and returns `CRPX_ERROR_INVALID_ARGUMENT` from the checked selector. The default is now ID 17. The low-level Abyssinian generator and its seeding helper have also been removed because their permissive provenance was unresolved. No retired name or identifier silently selects another algorithm.

Different stream identifiers give different starting states for a fixed seed, without guaranteeing disjoint sequences. For disjoint blocks, initialise one stream, copy it for a worker, then jump the original before making each further copy:
```c
crpx_rng_stream next_worker;
crpx_rng_stream_init (&next_worker, seed, 0);
for (size_t i = 0; i < worker_count; i++) {
  workers[i].random = next_worker;
  crpx_rng_stream_jump (&next_worker);
}
```
Each jump advances by $2^{128}$ draws. Each worker must consume fewer than that many raw draws; distribution samplers can consume several draws per result. Jumping does not allocate or draw entropy. The historical `crpx_xoroshiro_pp_seed256` and `crpx_xoroshiro_star_seed256` names refer to `xoshiro256++` and `xoshiro256**` respectively; their names predate this distinction in Curupixa.

Bounded integers now use multiply-high reduction with rejection, following [Lemire (2019)](https://doi.org/10.1145/3230636). Both context and worker APIs call the same reduction helper. The 32-bit context draw now takes the high 32 bits directly. These are generators for simulation and numerical algorithms; use an operating-system cryptographic generator for secrets.
### Byte hashes and integer mixers
The public declarations remain in `curupixa/global/hash_functions_generators.h`. Integer mixers are implemented in `hash_functions_generators.c`, ordinary byte hashes in `hash_bytes.c`, and MetroHash in `hash_metro.c`. The private byte-reading helpers accept unaligned keys and define little-endian key words. Seeds are native integers at the supplied addresses; they may also be unaligned. For 128-bit hashes, the optional output contains two native `uint64_t` words. Serialise those words explicitly if a persistent file format needs a fixed byte order.

FastHash, the MetroHash variants and SuperFastHash have been replaced from verified permissive sources rather than their previous GPL intermediary. FNV-1 is implemented from its multiply-then-XOR definition. The historical Mailund-named functions now call the original public-domain Jenkins one-at-a-time and lookup2 algorithms. The unused rotating hash has been removed; no verified permissive source was established for that adaptation.

Several corrections change outputs. FastHash now reads `length / 8` complete words rather than `length * 8`. Fletcher treats its argument as a byte count, sums little-endian 16-bit words modulo 65535 and zero-pads an odd final byte. Jenkins lookup2 uses the correct word offsets and total length. Pearson handles an empty key and shifts 64-bit lanes without integer-promotion errors. The two multiplication mixers now fold the full 128-bit product by addition or XOR; this also changes the convenience 64-bit returns from the 128-bit hashes. The underlying MurmurHash, MetroHash and SipHash 128-bit output words retain their specified values on little-endian hosts. Rebuild stored hashes produced by affected functions.

For ordinary table keys, FastHash or MurmurHash3 are available without adding a dependency. SipHash-2-4 accepts a 128-bit key when a keyed hash is required. FNV is retained for compatibility. Checksums, integer permutations and statistical RNGs serve different purposes; the old comments about passing randomness tests should not be interpreted as collision-resistance claims.
### Original sources and licence notices
The repository is now offered under MIT, with retained third-party notices. The replacements below import no third-party GPL implementation. Their notices are shipped in `LICENSES/` and installed with the library; an original algorithm appearing in a GPL repository was not treated as evidence that every implementation is GPL.
| Source | Verified version and terms |
| --- | --- |
| [Blackman and Vigna](https://prng.di.unimi.it/) | Authors' xoshiro/xoroshiro and SplitMix sources, retrieved 22 November 2026. Public-domain grants, including the fallback permission notice, are retained in `Blackman-Vigna.txt`. xoshiro256++ source SHA-256: `c60fa97279fea9da87b0ffa047eccb6f85d66102ce559aaed8bb5a7217809919`; SplitMix64: `920282fcf60da413d5d823b4049b4962db16816de59d5cc63507d816f2938742`. |
| [TestingRNG](https://github.com/lemire/testingRNG) | `fad0d619806292ad4afaf9ea9b460a168a0ca099`, Apache-2.0, with original generator notices retained. Sources for the existing Lehmer, Wyhash/Wyrand, PCG and Widynski alternatives were checked here. |
| [PCG](https://github.com/imneme/pcg-c) | `83252d9c23df9c82ecb42210afed61a7b42402d7`, MIT option. Curupixa retains its historical SplitMix seeding. |
| [Romu](https://www.romu-random.org/) | Mark Overton's published RomuQuad/Trio/Duo recurrences (2020); the author's [licence statement](https://www.romu-random.org/blog.html) places the code in the public domain. Curupixa uses explicit state arrays. |
| [MT19937-64](https://www.math.sci.hiroshima-u.ac.jp/m-mat/MT/emt64.html) | Nishimura and Matsumoto's 2004 source, BSD-3-Clause. Source SHA-256: `7a42a33ed3327c5dc2785afa5d3508ebb67343ba2c360767a8f5799e6c3d0cfe`. Curupixa retains its historical SplitMix seeding. |
| [MetroHash](https://github.com/jandrewrogers/MetroHash) | `690a521d9beb2e1050cc8f273fdabc13b31bf8f6`, Apache-2.0. Original four v1/v2 functions adapted to C17; Curupixa's full-width 64-bit seeds are retained, extending the original 32-bit seed parameter. |
| [FastHash](https://github.com/ztanml/fast-hash) | `ae4eca6490866a8a14225c843ea239e912737821`, Zilong Tan's MIT source. Reads were adapted for alignment and byte order. |
| [SuperFastHash in Chromium](https://chromium.googlesource.com/chromium/src/+/main/base/third_party/superfasthash/superfasthash.c) | Paul Hsieh's BSD-3-Clause source, SHA-256 `a7b8bf1fddf565815dfc6804cbb4d874005c9bbd231e388e6f6ca29c49da9305`. Curupixa retains explicit seeds and unsigned-byte tails. |
| [Jenkins](https://burtleburtle.net/bob/hash/doobs.html), [FNV](http://www.isthe.com/chongo/tech/comp/fnv/) | Jenkins lookup2 and one-at-a-time: public domain. FNV reference: CC0; Curupixa's functions implement FNV-1. Jenkins' small-state RNGs are also [public domain](https://burtleburtle.net/bob/rand/smallprng.html). |
| [SMHasher](https://github.com/aappleby/smhasher), [SipHash](https://github.com/veorq/SipHash) | SMHasher `07bb4de10a63e8cc2e1724865454eba635742383`, Austin Appleby's public-domain MurmurHash3. SipHash `32d067603b93b47828700880649198e0bfbbcffa`, CC0. Their existing adaptations were checked and alignment assumptions removed. |
| [Hash-prospector](https://github.com/skeeto/hash-prospector), [Sarong](https://github.com/tommyettinger/sarong) | Hash-prospector `ddb158c3ca12e00baf0fb25b719bf29f236a3c1d`, Unlicense, for the Wellons/Degski permutations and inverses. Sarong `13d64f73d8fd5a6638e7ce4bb31c39e60e837898`, Apache-2.0, for Pelican. Curupixa's existing offsets are retained. |

The [historical provenance audit](history.md#mit-relicensing-feasibility-audit) records the earlier portable-lib, Mailund, Xorgens and mixer permission questions. The following section identifies excluded variants and the retained source notices; a grant for one algorithm does not establish a grant for unrelated helpers.
### Validation
The dependency-free `test_rng_hash` suite uses upstream hash and jump fixtures, exact-size allocations over input lengths 0..257 and alignment offsets 0..7, checksum identities and bounded-draw checks. Runtime tests exercise every retained context selector and concurrent drawing. Static, shared and sanitizer builds exercise the same tests.

A separate local comparison compiled the original sources and checked 31,440 hash results across lengths, seeds and alignments, plus 30,000 xoshiro, jumped-xoshiro and Mersenne Twister outputs. These comparisons establish agreement with those algorithms; they are not a new statistical certification of any RNG family.

Repeated local shared-library runs of ten million draws per case put worker-stream draws around 2.5–3.0 ns and direct xoshiro kernel calls around 2.2–2.6 ns, compared with 2.5–4.2 ns for direct SplitMix calls. Context timings varied substantially (roughly 9–27 ns), and neither the former default nor its replacement was consistently faster. These measurements support no blanket context-speedup claim.

## Integer mixers and small-state generators
Integer mixers permute the bits of a fixed-width word. Multiplication by an odd number and XOR with a shifted copy are individually invertible modulo $2^w$. Composing these operations can disperse changes in the input across the output. A mixer used after incrementing a counter gives a small-state pseudo-random generator; this construction does not establish cryptographic security.

Curupixa retains SplitMix/Stafford Mix13, Murmur finalisers, Wellons/hash-prospector permutations and Pelican among its integer transformations. Their public-domain, Unlicense or Apache grants are recorded in `LICENSES/` and [the RNG/hash guide](phylogenetics.md#random-generators-and-hashes). The default worker generator remains xoshiro256++; no default generator changed in the MIT transition.
### Variants removed pending permission
The following implementations have been removed because their original permission could not be established from the cited publications. No third-party GPL derivation was established for these snippets; absence of an explicit grant was sufficient to exclude them from the permissive release.
| Variant | Algorithmic structure and original description |
| --- | --- |
| RRMixer, published as rrmxmx | Combine the input with two rotated copies, followed by two multiplication stages and intervening right-XOR shifts. [Evensen, July 2018](https://mostlymangling.blogspot.com/2018/07/). |
| NASAM | Combine two rotated input copies, then alternate multiplication with a combination of two right-XOR shifts. Curupixa formerly added a fixed XOR offset before that pipeline. [Evensen, January 2020](https://mostlymangling.blogspot.com/2020/01/nasam-not-another-strange-acronym-mixer.html). |
| Moremur | Alternate two odd multiplications with right-XOR shifts, with a final right-XOR shift. [Evensen, December 2019](https://mostlymangling.blogspot.com/2019/12/stronger-better-morer-moremur-better.html). |
| Curupixa's `entropy` variant | A historical offset followed by a Stafford multiply/XOR-shift variant distinct from retained SplitMix/Mix13. [Stafford, September 2011](https://zimbry.blogspot.com/2011/09/better-bit-mixing-improving-on.html). |

The following pseudocode describes the class of transformations, without reproducing any removed implementation or its exact parameter schedule:

```text
mix_word(word, stages, word_width):
  for stage in stages:
    if stage is ROTATED_XOR:
      word = word XOR rotate_right(word, stage.rotation_a)
                  XOR rotate_right(word, stage.rotation_b)
    if stage is ODD_MULTIPLICATION:
      word = (word * stage.odd_multiplier) modulo 2^word_width
    if stage is SHIFTED_XOR:
      previous = word
      word = previous XOR (previous shifted right by stage.shift_a)
      if stage has a second shift:
        word = word XOR (previous shifted right by stage.shift_b)
  return word

counter_generator(state, increment, permitted_mixer):
  state = (state + increment) modulo 2^word_width
  return permitted_mixer(state)
```
A future implementation could use the original parameter schedules if an adequate original grant is established. That step requires recording the author, applicable permission and exact source version, followed by output and state-consumption tests. The pseudocode above is a description of mathematical operations, not a claim that translating retained source would remove its licence obligations.
### Removed interfaces and identifiers
Removed integer functions are `crpx_hashint_rrmixer64`, `crpx_hashint_nasam64`, `crpx_hashint_moremur64` and `crpx_hashint_entropy`. Removed generator functions are `crpx_rng_rrmixer_seed64` and `crpx_rng_moremur_seed64`. Context generator IDs 2 (Moremur) and 13 (RRMixer) now return `CRPX_ERROR_INVALID_ARGUMENT`; previously retired ID 19 remains invalid. No replacement algorithm silently takes their names or IDs. Existing clients using these functions must select an explicitly named retained alternative and rebuild.

## Graphs, assignment and clustering
These interfaces belong to `curupixa_phylogenetics`. Include the header for the calculation you need and link that library; `phylogenetics.h` collects them all. They accept graph edges, byte sequences or supplied distances, so they can also be used outside phylogenetics. No routine starts worker threads or changes a tree.
| Header | Public calculation | Shared implementation |
| --- | --- | --- |
| `assignment.h` | `crpx_assignment_jv`, with an optional retained workspace | Modified Jonker–Volgenant shortest augmenting paths. The existing Hungarian `crpx_assignment_solve` in `lowlevel_algorithms.h` remains available. |
| `graph.h` | `crpx_dijkstra`, `crpx_prim`, `crpx_kruskal`, `crpx_prim_dense` | CSR graph storage; private heap shared with OPTICS; union–find shared with the density hierarchy. |
| `clustering_goptics.h` | OPTICS ordering and DBSCAN extraction, from a distance generator or radius-query callback | One ordering kernel for both interfaces, with an indexed minimum heap and the existing selection primitive. |
| `hdbscan.h` | HDBSCAN* labels, membership strengths, selected-cluster stabilities and condensed hierarchy | Core-distance selection, dense Prim on mutual reachability, hierarchy condensation and excess-of-mass/leaf selection. An external MST can enter at the condensation step. |
| `kmedoids.h` | PAM BUILD and FastPAM1 optimisation | The distance generator and cached nearest/second-nearest medoid distances. No coordinate representation is required. |

All constructors initialise their output pointer to `NULL`; release successful results with the corresponding `free` function. Workspaces and iterators belong to one calculation at a time. Graphs and completed results can be read concurrently. The distance generator serialises its callback; different generators can run concurrently when their callback data permits it. An uncached generator now retains one component buffer and performs no allocation for each distance query.
### Assignment
`crpx_assignment_jv` has the same matrix parameters and output convention as `crpx_assignment_solve`: a finite non-negative row-major cost matrix with rows no greater than columns, one selected column per row, and the minimum total. Neither function modifies the matrix. Equal-cost optima can produce different assignments. Both take worst-case $O(r^2c)$ time and $O(r+c)$ scratch space.

For repeated calculations, create a `crpx_assignment_workspace` with the largest required dimensions, then call `crpx_assignment_jv_with_workspace`. Each call resets the matching and potentials, so it can accept unrelated matrices and smaller dimensions without reallocating. The workspace is not a warm-start approximation; the returned matching is solved for the new costs. Invalid input or an unrepresentable total leaves the supplied outputs unchanged.

The implementation adapts PM Larsen's BSD-licensed SciPy `rectangular_lsap.cpp`, commit `2dd345a7824adb2af902d939a7ba9385c4de4351`, to C17 and reusable storage. It follows [Crouse (2016)](https://doi.org/10.1109/TAES.2016.140952). The retained notice is `LICENSES/Assignment-SciPy-BSD-3-Clause.txt`.
### Shortest paths and spanning forests
Construct a graph with `crpx_graph_new` from edges whose endpoints are integer IDs. The constructor copies the edges into compressed adjacency arrays. Directed and undirected graphs, parallel edges, loops and zero weights are accepted. Weights are finite; Dijkstra additionally requires non-negative values.

Dijkstra minimises the distance from one source to every reachable vertex. `distances` and `predecessors` are supplied by your program; unreachable distances are `INFINITY`, and missing predecessors are `SIZE_MAX`. A predecessor chain gives the path. The source has no predecessor. Negative weights return an error, including in disconnected components.

Prim and Kruskal minimise the **total edge weight** of an undirected spanning forest. Negative weights are valid here. A connected graph produces a tree; a disconnected graph produces one tree per component. The returned `crpx_spanning_forest` exposes its edges, component count and total weight. Graph storage does not change during either calculation. Heap-based Prim takes $O((V+E)\log V)$ time; Kruskal sorts edges in $O(E\log E)$ time.

`crpx_prim_dense` accepts a symmetric pair-weight callback, without constructing graph adjacency or a distance matrix. It takes $O(V^2)$ time and $O(V)$ extra memory. Return `INFINITY` for an absent edge; finite negative weights are accepted. This interface also builds HDBSCAN's mutual-reachability MST. If your distances are expensive, retain them in the existing distance generator or compute/cache suitable graph edges upstream.

The mathematical references are [Dijkstra (1959)](https://doi.org/10.1007/BF01386390), [Prim (1957)](https://doi.org/10.1002/j.1538-7305.1957.tb01515.x) and [Kruskal (1956)](https://doi.org/10.1090/S0002-9939-1956-0078686-7). These graph kernels were written for Curupixa; no third-party implementation was imported.
### OPTICS
The original `crpx_optics_run` still accepts a distance generator. It now uses a heap for reachability updates and reuses distance-query storage. Its full scan makes $O(n^2)$ distance queries and uses $O(n)$ scratch space. Heap updates add $O(M\log n)$ work, where $M$ is the number of reported neighbourhood links; this does not remove the quadratic distance cost of an unindexed search.

`crpx_optics_run_neighbours` accepts a radius-query callback instead. Supply all other samples within the inclusive radius, once each, as sample IDs and distances. The query point itself is implicit and counts towards `min_points`. This permits a downstream k-d tree, metric index or precomputed neighbourhood graph to avoid the full scan. The callback need not sort its output. Equal reachability values use sample ID, so callback output order does not change the ordering. Both entry points return the same result type and use the same DBSCAN extraction function.

The existing leading-border-point correction remains: extraction can attach a point that appeared before its first adjacent core point. Neighbour-query failure propagates to the calling program. The reference is [Ankerst et al. (1999)](https://doi.org/10.1145/304182.304187).
### HDBSCAN*
`crpx_hdbscan_run` takes the density parameter `min_points`, a minimum cluster size, the selection method and `allow_single_cluster`. As in OPTICS, `min_points` **includes the query itself**. Core distance is the corresponding neighbour distance. Mutual reachability between two samples is the maximum of their ordinary distance and both core distances. The implementation obtains an MST of those weights using `crpx_prim_dense`, then constructs and condenses its hierarchy. Generic distance input needs $O(n^2)$ queries and $O(n)$ extra memory; optional distance-generator caching has a separate quadratic storage cost.

`crpx_hdbscan_from_mst` accepts a connected mutual-reachability MST computed elsewhere. This permits external nearest-neighbour indexes or a previously stored MST to be reused. The function checks the tree's structure and weights; the supplied MST and core-distance convention must describe the intended calculation. An ordinary distance MST generally gives a different hierarchy.

Excess-of-mass selection (`CRPX_HDBSCAN_EOM`) chooses non-overlapping clusters that maximise their summed stability. Leaf selection (`CRPX_HDBSCAN_LEAF`) chooses non-root leaves of the condensed hierarchy. EOM can select the root only when `allow_single_cluster` is true; then points that left before its last density level remain noise. Labels index the returned `selected_clusters` and `stabilities` arrays. Noise is `SIZE_MAX` with membership zero. Membership strength is survival density relative to the selected cluster's maximum density, capped at one; it is not a calibrated posterior probability.

Condensed edges identify parent cluster, child cluster or point, child size and density $\lambda=1/d$. Point IDs use `0..n-1`; cluster IDs start at `n`. Zero distances can produce infinite densities and stabilities. Membership strengths remain finite, including for identical observations. Internal density arithmetic uses `long double`; returned density/stability doubles may overflow to infinity when the corresponding mathematical value exceeds their range. **Tied merges occur simultaneously.** All equal-weight edges are processed as one split before the minimum-size rule is applied. A point leaving at that split belongs to the parent history, rather than being attached arbitrarily to one child. This avoids zero-lifetime clusters and makes results independent of edge ordering at ties. Implementations that process tied merges one at a time can return different boundary labels or membership normalisations, even on otherwise continuous data because mutual-reachability weights repeat core distances. Curupixa does not promise identical outputs to every package's tie convention. The mathematical reference is [Campello et al. (2015)](https://doi.org/10.1145/2733381). The implementation was written from the hierarchy and stability definitions; it imports no HDBSCAN package source.
### K-medoids
`crpx_kmedoids_run` accepts a distance generator, $k$, optional initial medoid sample IDs and a maximum number of accepted swaps. With no initial IDs it uses deterministic PAM BUILD. Each cluster representative is an observed sample, and the objective is the sum of distances to the nearest representative. The result exposes medoids, labels, distances, objective cost, swap count and convergence flag. Representatives label themselves, including when observations coincide.

FastPAM1 evaluates a candidate against every possible removal using shared sums and each point's nearest two distances. Each swap search takes $O(n^2+nk)$ work and $O(n+k)$ scratch memory; deterministic BUILD takes $O(kn^2)$ work. Accepted swaps decrease the objective. Changes below a scale-dependent bound for summation round-off are ignored. A result with `converged=false` is usable, but the supplied swap limit was reached before a local optimum was established. A limit of zero evaluates the initial medoids. Multiple starts or a different search strategy can call this function with different initial IDs; no stochastic search is imposed by the library.

This is an implementation of [Schubert and Rousseeuw's FastPAM1 equations (2021)](https://doi.org/10.1016/j.is.2021.101804), written for Curupixa. It shares no code with GPL R clustering packages.
### Validation and measured costs
The C tests compare rectangular assignment with exhaustive enumeration and the retained Hungarian solver, Dijkstra with Floyd–Warshall on directed and undirected random graphs, and FastPAM1 with brute-force PAM swap searches. They also exercise negative MST weights, zero edges, disconnected graphs, callback failures, duplicate observations, indexed/full-scan OPTICS equivalence and a 10,000-point hierarchy without recursion.

The optional `tests/check_graph_clustering_reference.py` needs NumPy, SciPy and scikit-learn in its Python environment. It checks 500 assignments against SciPy and 480 HDBSCAN configurations against a separate calculation that repeatedly cuts a SciPy MST and finds connected components. In the recorded run all 480 agreed with the simultaneous-cut calculation; 401 also agreed exactly with scikit-learn's labels and membership strengths. Differences occurred at tied splits. All tested configurations without tied core-distance merges agreed, including both selection methods. The reference packages used were SciPy 1.18.1 and scikit-learn 1.9.1.

Local release-build timings, after warm-up, put 256-by-256 integer-cost assignments at about 4.5–4.6 ms for the retained Hungarian solver and 2.7 ms for JV with a retained workspace. On 2,500 evenly spaced one-dimensional points, radius two and `min_points=3`, the previous uncached OPTICS implementation took about 172–179 ms and the revised full scan 88–91 ms. A direct indexed radius callback took about 0.14–0.29 ms. These timings describe those inputs and this machine; index construction and other distance functions can change the comparison.
