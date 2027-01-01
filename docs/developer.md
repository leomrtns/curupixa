# Development and migration

[Capability map](README.md) · [Build and install](build-systems.md) · [Memory](#headers-and-memory-footprint) · [Python](#calling-curupixa-from-python-and-other-languages) · [Migration](#public-api-naming-and-migration) · [Roadmap](#development-roadmap)

When upgrading a client, start with the [version changes](#public-api-naming-and-migration). When porting from biomcmc-lib, use the [header inventory](#header-coverage) to find the equivalent operations. The appendices explain design decisions for readers extending the library.

The [repository instructions](https://github.com/leomrtns/curupixa/blob/main/AGENTS.md) describe maintenance conventions. To inspect every source and header dependency, run `python3 docs/dependency_graph.py` in a checkout and open `build/dependencies.svg`. The [component diagram](README.md#dependencies) shows the public entry points.

## Technical appendices

- [Subset selection methods](selection-methods.md) derives the objectives and exchange updates, explains the assumptions behind sampling and compares search costs.
- [Tree algorithms and performance](tree-algorithms.md) covers storage, rooting, likelihood integration, topology proposals, tree distances, reconciliation and taxon selection. It includes derivations and comparisons with earlier implementations.
- [Parallelism and vectorisation](performance.md) compares serial calls, reusable batches, worker budgets and compiler optimisations, with timings and allocation counts.

## Library organisation

Curupixá groups its C functions into five libraries. Each source file belongs to one build target. Choose the library that provides the functions you call, or select all enabled components with the CMake target `curupixa::curupixa` or pkg-config package `curupixa`.

| Component | CMake target | Library | Scope |
| --- | --- | --- | --- |
| Core | `curupixa::core` | `libcurupixa_core` | Numerics, statistics, random streams, hashing, containers, files, distances, assignment, graphs, clustering and subset selection. |
| Runtime | `curupixa::runtime` | `libcurupixa_runtime` | Logging, terminal formatting, allocation, random generators with shared settings, index iterators, entropy and timers. |
| General phylogenetics | `curupixa::phylogenetics` | `libcurupixa_phylogenetics` | Trees, sequence data, likelihood, comparative methods, ancestral reconstruction, parsimony, tree distances and reconciliation with transfer. |
| Gene/species methods | `curupixa::gene_species` | `libcurupixa_gene_species` | Mapping gene copies to species, reconciliation using lowest common ancestors and comparison of trees containing paralogs. |
| Inference | `curupixa::inference` | `libcurupixa_inference` | Sampling and scoring trees, searching topologies, specifying priors and evaluating molecular clocks. |

Inference depends on Gene and species trees, which in turn depends on General phylogenetics. General phylogenetics links to Core and Runtime. Runtime also links to Core. The [header diagram](README.md#dependencies) shows the corresponding includes under `include/curupixa`. In a full build `curupixa.h` includes `inference.h` and reaches all five components.

### Trees and biological interpretation

A tree records connectivity, optional names and optional lengths. Treat gene copies as distinct tips for likelihood, parsimony, ancestral reconstruction or comparative analyses. Supply a correspondence between copies and species when the calculation needs species membership. You can construct it from [whole labels or delimited fields](reconciliation.md#explicit-taxon-mapping).

Every tree has a storage root to give traversals a starting point. The logical rootedness flag determines whether that position also represents a biological ancestor. Unrooted Robinson–Foulds (RF) distances, split comparisons and quartet comparisons ignore storage orientation. Rooted reconciliation and rooted conditional clade models use the supplied root.

For unrooted trees the [conditional clade model](tree-distributions.md#conditional-clade-probabilities) uses a temporary root on the terminal edge of the same reference tip in each tree. In a [tanglegram](tanglegrams.md), the leaves of a rooted subtree stay consecutive. On an unrooted side you can choose where to start reading a circular tip order.

Tree storage accepts multifurcations, nodes with a single child and missing lengths. Check the method's requirements before preparing data. For example, duplication, transfer and loss (DTL) reconciliation and the conditional clade distribution called CCD1 require binary branching after orientation. RF uses topology alone. A [likelihood calculation](characters.md#branch-length-grids-and-independent-gamma-lengths) can read lengths from the tree, take external parameters or average over a common distribution of lengths.

### Shared distances without duplicate implementations

To compare a gene tree with its species tree, give each gene copy one bit position. `crpx_gene_species_splitsets_new()` returns one owned collection of bipartitions per tree, with bits in order of increasing gene tip ID. If several tips map to one species, its position in a species split expands to all the corresponding gene copies. Species with no sampled copy contribute no bits.

Keep both collections for repeated calls to `crpx_splitset_compare()` or `crpx_splitset_spr_distance()`. Rebuild the affected collection after changing a topology or mapping. In the source, `gene_species_distances.c` prepares these inputs and calls the general comparison functions in `splitset_distances.c` and `spr_distance.c`. The latter estimates the number of subtree prune and regraft (SPR) moves.

These distances assume a specified correspondence. Finding the correspondence that minimises RF or quartet distance for repeated labels requires a separate optimisation. [Paralogy-aware quartets](paralogs.md#paralogy-aware-quartet-objective) use equivalence classes defined by duplication and speciation tags.

### Existing functions by component

Use this table to locate related declarations when extending the library. The [capability map](README.md#capability-map) links to examples for each component.

| Functions or headers | Component | Shared dependencies |
| --- | --- | --- |
| `numerics.h`, `ctmc.h`, `quasi_sequence.h`, `random_stream.h` | Core | Dense numerical methods, finite Markov chains and caller-owned streams. |
| [`centroids.h`](centroids.md), [`reduction.h`](reduction.md), [`transforms.h`](transforms.md), [`affine.h`](affine.md) | Core | Numerical rows, pairwise distances, time series and arbitrary ordered observations. |
| `hashtable.h`, `global/hash_functions_generators.h`, `file_compression.h` | Core | Byte keys, integer mixers and streams with optional codecs. |
| `distance_matrix.h`, `assignment.h`, `graph.h`, `dendrogram.h` | Core | Packed distances, explicit costs and numbered observations. |
| [`diversity.h`](diversity.md), `neighbours.h` | Core | Distance callbacks, bit sets, similarity matrices, feature rows, positive semidefinite kernels and worker-owned random streams. |
| `global/global_variable.h`, `index_arrangement.h`, `quasi_random.h` | Runtime | Logging, generators and iterators with a context. |
| `tree.h`, `ancestry_index.h`, `topology_randomise.h`, `newick_space.h` | General phylogenetics | Status codes, tree traversals and temporary arrays. |
| `topology_distance.h`, `splitset_distances.h`, `spr_distance.h`, `quartet_distance.h`, `triplet_distance.h`, `tree_comparison.h`, `tanglegram.h`, `taxon_scores.h` | General phylogenetics | Tree links, operations on sets of tips, assignment and ancestor queries. |
| `alignment.h`, `character_data.h`, `length_grid.h`, `substitution_model.h`, `sequence_models.h`, `site_models.h`, `likelihood.h`, `character_analysis.h` | General phylogenetics | Data storage, mappings from observations to tips and caller-owned numerical workspaces. |
| `continuous_traits.h`, `reconstruction.h`, `parsimony.h` | General phylogenetics | Tree traversals and observations indexed by tip. |
| `gaussian.h`, [`regression.h`](regression.md) (core), `phylogenetic_regression.h`, `trait_association.h` (phylogenetics) | Core or general phylogenetics as indicated | Covariance factors, generalised linear and mixed models, Gaussian prediction and preparation of tree processes. |
| `sampling.h`, `stochastic_mapping.h` | General phylogenetics | Random draws supplied by the application, tree construction and substitution models. |
| `clock.h`, `particle_weights.h` | General phylogenetics | Node ages, branch rates and particle weights stored in caller-supplied arrays. |
| `molecular_clock.h` | Inference | Tree traversals and lognormal densities for branch rates. |
| `tree_prior.h` | Inference | General tree constructors, draws and comparison indices. |
| `dtl.h` | General phylogenetics | A map from gene copies to species and precomputed species relationships. |
| `reconciliation.h` | `reconciliation.h`, `ancestry_index.h` | Supply a tip map for binary LCA reconciliation. For one rooted tree, obtain detailed counts. For repeated comparisons, prepare the species tree once, score a fixed gene root or try every edge, and request all scores or selected mappings as needed. An existing ancestry index can be shared. |
| `taxon_map.h`, `species_projection.h`, `gene_species_distances.h`, `paralog_quartets.h` | Gene/species methods | Exact label matching, user-supplied maps, species bipartitions and approximate SPR distance (dSPR). |
| `tree_distribution.h`, `tree_search.h`, `inference.h` | Inference | Tree summaries, caller-supplied scoring functions and reconciliation with transfer. |

For examples, see [regression and association](traits.md), [drawing trees under a prior](priors.md#tree-priors) and [comparing quartets with paralogs](paralogs.md#paralogy-aware-quartet-objective). To optimise numerical parameters use `minimiser_simplex.h` in Core. An application searching species trees can provide its own scoring function to the [topology search](tree-search.md).

### Repeated evaluations and ownership

Prepare common inputs once. Workers may share read-only trees, immutable character data, substitution models, ancestry and quartet indices, conditional clade models and prepared likelihood bindings. Give each job its own workspace, random stream, output arrays and mutable results. Use [batch calls](parallelism.md) to limit the number of workers per call or run individual operations in an application thread pool. [File compression](files.md#codec-workers-and-memory) has a separate limit per stream.

Wait for all affected jobs to finish before editing the tree, reusing their workspaces or releasing the last reference to their input. The library updates character-data reference counts atomically. Those counts protect the lifetime of the data while each worker holds a reference.

A Runtime context has separate locks for its generator and logger. Retain a reference before passing the context to another thread. Use `crpx_logger_get_error()` and `crpx_logger_clear_error()` when sharing it. Direct access to mutable fields such as `error` requires exclusive ownership. To reproduce a job's draws across different schedules, assign it a private stream. With a shared context the order of draws depends on scheduling.

Error handlers and the last reported error belong to the calling thread. Install `crpx_status_set_handler()` in each application worker and restore its previous handler before releasing the callback data. For logging through `crpx_logger_status_callback`, keep one live context reference per worker. The callback runs before the reporting call returns. It can call library functions on independent objects. Curupixá suppresses recursive delivery to preserve the original error. Protect shared application data that the callback modifies.

The [concurrency tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_concurrency.c) compare serial and parallel calculations on shared inputs. They cover incremental likelihoods with a gamma table, sampled histories of character changes and subset sampling with a determinantal point process. Other cases check thread-local errors in simultaneous batches, shared context lifetimes, generator replacement during draws, caching distances and rejecting cycles in callbacks.

Stochastic mapping computes the sign of the gamma function locally to avoid changing the C library's process-wide `signgam`. Set the process locale before starting workers. Concurrent calls to `setlocale()` can affect character classification and formatted input or output.

For repeated [gene reconciliation](reconciliation.md), use `crpx_dli_reconcile()`. It minimises three counts separately, one each for duplications, losses and extra lineages associated with incomplete lineage sorting (ILS). It uses the given gene root on rooted trees and tries each edge on unrooted trees. To inspect every candidate, call `crpx_dli_reconcile_all_roots()` and read the borrowed `crpx_dli_root_scores` before reusing the workspace. The `best` field contains the separate optima. Use `crpx_dli_get_root_mapping()` for one candidate.

Structural validation can allocate temporary arrays even with a prepared workspace. For a single fixed root, `crpx_dli_reconcile_detailed()` uses less memory and reports duplication and loss counts at each gene node and lineage counts on species edges.

A prepared likelihood binding saves the tip correspondence and traversal order. Each call recomputes the conditional probabilities below each node. To retain these partial likelihoods across edits use a [likelihood session](moves.md#accepted-and-trial-likelihoods) from `likelihood_session.h` with an edit from `tree_edit.h`. In a tree-search callback, refresh any stored results that depend on the trial topology.

### Building components

```sh
cmake -S . -B build/shared -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/shared --parallel
(cd build/shared && ctest --output-on-failure)
```

For General phylogenetics and its prerequisites, add `-DCURUPIXA_BUILD_GENE_SPECIES=OFF -DCURUPIXA_BUILD_INFERENCE=OFF`. Inference requires Gene and species trees. After [installation](build-systems.md#install-with-cmake), link an existing application target with the following lines.

```cmake
find_package(curupixa CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE curupixa::phylogenetics)
```

Use `curupixa::gene_species`, `curupixa::inference` or `curupixa::curupixa` when those interfaces are needed. The pkg-config packages are `curupixa-core`, `curupixa-runtime`, `curupixa-phylogenetics`, `curupixa-gene-species`, `curupixa-inference` and the umbrella `curupixa`. Replace the former `-lcurupixa` with the flags from pkg-config or list component libraries in dependency order.

Use `curupixa::core` for [graphs, assignment and clustering](graphs.md). The [phylogenetic constructors](distances.md#distance-based-construction) turn Core merge rows into labelled trees. The [sequence-hashing guide](sequences.md#rolling-sequence-hashes) covers the additional split-rotation iterator and its shared integer mixer.

## Headers and memory footprint

Including a header declares functions. The executable’s references and linker options determine which shared libraries the loader maps. File-backed code pages can be shared across processes. Account separately for the arrays allocated by each worker, especially [dense branch-length fits](rooting.md#fitting-a-fixed-topology). [Single linkage from a minimum spanning tree](graphs.md#single-linkage-from-a-minimum-spanning-tree) can use linear working storage with a distance callback.

In the 0.5.0 Linux x86-64 Release build (GCC 14.2, default options), the shared objects occupied approximately 237 KiB for Core, 54 KiB for Runtime, 438 KiB for general phylogenetics, 49 KiB for gene and species trees and 66 KiB for inference. Together they occupied 845 KiB on disk, compared with 842 KiB in the 0.4.0 build. The main difference is which functions a client can use with Core alone.

The footprint measurements below include an earlier monolithic build. The [five component libraries](#library-organisation) have different file sizes and dependency mappings.

Analysis objects own their buffers. For example, a traversal workspace allocates arrays when the caller requests a traversal. The tree stores connectivity separately.

### Public dependency structure

Each public header includes the declarations it needs. Include guards permit repeated inclusion, and the dependency graph is acyclic.

For example, `reconciliation.h` includes `ancestry_index.h`, which includes `tree.h`. The latter supplies the tree types and includes `status.h`. Similarly, `spr_distance.h` includes `splitset_distances.h`, which includes `tree.h` and `bipartition.h`. These paths keep likelihood, matrix decomposition, compression and Runtime dependencies separate. `global/context_types.h` declares the context type for hashing and random number interfaces. Implementation files include the additional headers they need.

A full installation includes a generated configuration header. After [installing under `build/install`](build-systems.md#install-with-cmake), run the optional check below to compile each header alone and included twice under C17 and C++17 with strict warnings. It also checks forward, reverse and seeded shuffled orders, missing includes and cycles.

```sh
python3 tests/check_headers.py build/install/include/curupixa
```

Python is needed for this check. CMake can configure, build and run the C regression suite directly.

### Static and shared linking

A static archive contains one object file per source file. The linker selects the objects that define the functions the application uses. For example, including `curupixa.h` in a program that only reads trees leaves unrelated likelihood and regression objects out of the executable. Calling one function can bring in other functions from the same source file. See [GNU linker archive selection](https://www.sourceware.org/binutils/docs/ld/Options.html).

On Linux, the loader maps a shared object into virtual memory. The resident set consists of pages currently in physical memory. Private dirty pages have been modified by the process. Disk size, virtual size and resident size therefore answer different questions. The loader uses space for mappings, relocations and bookkeeping. The maths and optional compression libraries have their own mappings. Your program allocates trees, random contexts and workspaces when it constructs them.

To remove unused functions within a selected object, check whether your compiler supports a separate section per function or variable and whether the linker can discard unused sections.

The four [vector and signal APIs](core.md#vectors-and-ordered-observations) increased the combined text, data and zero-initialised sections of the Core shared object by 62,744 bytes (61.3 KiB) relative to [ad039d5](https://github.com/leomrtns/curupixa/commit/ad039d5). GNU `size` reported 397,206 and 459,950 bytes on Linux x86-64 with GCC 14.2, CMake Release, `BUILD_SHARED_LIBS=ON` and default hardware options. Scratch space and fitted parameters are allocated on demand. The [clustering benchmark](centroids.md#measurements-and-references) measures heap storage for actual fits.

### Protein matrix storage and construction

Moving 12 of the 14 [protein matrices](sequences.md#paml-matrix-files) to text files removed 20,160 bytes of embedded doubles and left 3,360 bytes for LG and WAG. Relative to [cae3de5](https://github.com/leomrtns/curupixa/commit/cae3de5), the complete change including genetic codes, estimation and file handling reduced the Phylogenetics sections from 598,309 to 589,619 bytes and increased Core from 470,076 to 478,081 bytes. These are sums of text, data and zero-initialised sections measured with GNU `size` on Linux x86-64, GCC 14.2, CMake Release with shared libraries. The external PAML files occupy 26,244 bytes of text. Each matrix constructor returns an independent model. File buffers and the temporary exchangeabilities are released before it returns.

The table gives median CPU microseconds per construction and release, over five batches of 1,000 calls on an AMD EPYC 9V74. For each model, call `crpx_substitution_model_new_protein(id, NULL, &m)` and `crpx_substitution_model_free(m)` once before timing. Use `clock()` around each batch of the same two calls. These measurements include parsing and allocation with a warm filesystem cache. First access and network storage can cost more.

| Model | Previously embedded | Current | Current source |
| --- | ---: | ---: | --- |
| LG | 3.74 | 3.85 | Built in |
| WAG | 3.57 | 4.10 | Built in |
| JTT | 4.68 | 24.40 | File |
| Q.PFAM | 5.46 | 34.88 | File |

Reusing the model removes this construction cost from repeated likelihood evaluations. All 400 rate matrix entries and 20 frequencies per model matched the previous build byte for byte across all 14 models. For a separate comparison of the 190 exchangeabilities per model, Pearson correlations range from 0.707 (Dayhoff and Q.BIRD) to 0.995 (Q.PFAM and Q.PFAM_GB). LG and WAG give 0.961. This comparison omits the equilibrium frequencies and the effect of branch lengths on transition probabilities.

### Trait-API update measurement

An earlier build with the branchtraits additions retained the 12-byte node layout and added a 64-bit revision counter per tree. In that build the single Release shared library measured 381,760 bytes on disk (about 373 KiB), mapping 336 KiB virtual, 120 KiB resident and 8 KiB private dirty immediately after loading in the measured process. These figures exclude optional codec libraries and other process dependencies.

Two static clients used only tree functions. One included `tree.h` and the other included `curupixa.h`. Both had 22,572 bytes of text, 712 bytes of initialised data and 8 bytes of zero-initialised data. The files differed by eight bytes of metadata (35,320 and 35,328 bytes). The linker omitted the unused likelihood, ancestral reconstruction, Brownian motion, independent contrast and reconciliation functions in both cases. The tree code itself grew relative to the earlier build below.

In a test of 100 rates, reusing a prepared binding after initial setup required zero further allocations, tip mappings or validations. Calling the ordinary interface 100 times required 1,000 allocations, 100 mappings and 100 validations. The counters measured calls within the static library. They exclude the initial cost of preparing a binding and work inside the loader and maths library.

### Measured earlier footprint

Before the addition of trait analysis, the measurements on 7 November 2026 used Linux x86-64, GCC 13.3.0, Release `-O3 -DNDEBUG`, default hardware options and uncompressed files only.

| Measurement | Value |
| --- | --- |
| Unstripped shared-library file | 345,624 bytes (about 338 KiB) |
| `.text` section | 199,921 bytes |
| Read-only `.rodata` | 17,360 bytes |
| `.data` / `.bss` | 8 / 8 bytes, excluding relocation/dynamic-loader sections |
| Library mappings immediately after `ctypes.CDLL(..., RTLD_NOW)` | 308 KiB virtual, 120 KiB resident and 8 KiB private dirty |
| Static tree-constructor/destructor client, individual header | 30,752-byte executable with 17,540 bytes of code, 704 bytes of initialised data and 8 bytes of zero-initialised data |
| Same static client, umbrella header | Identical executable and section sizes. The linker omitted unused algorithms. |

The figures from `size -A` and `/proc/self/smaps` cover the shared object before construction of any analysis objects. They exclude Python, libm and loader bookkeeping. Compiler settings, instrumentation, optional dependencies, loader policy and page use affect the measured sizes.

### Where working memory grows

For the estimates below, $S$ and $G$ count species and gene tree nodes respectively, $V$ counts tree nodes, $T$ counts tips and $n$ counts observations. A packed distance matrix stores each unordered pair once.

| Object or calculation | Memory required |
| --- | --- |
| Tree connectivity | 12 bytes per allocated node on the tested platform. Optional labels and lengths have separate allocations. |
| Tree traversal/sister/depth/update workspace | Choose the traversal, sibling, depth and update arrays with flags. The workspace retains capacity between calls. |
| Ancestry snapshot | $O(S\log S)$ indices, immutable and shareable across gene-family workers. |
| Gene duplication, loss and extra lineages (DLI) over all roots | Shared species preparation plus $O(S+G)$ per worker for species counts and depths, gene topology and directional summaries. Requesting all candidate scores adds $O(G)$ records. |
| Split extraction | $O(V\lceil T/64\rceil)$ descendant bitsets. |
| RF-only split comparison | `crpx_splitset_compare()` scans two sorted lists of splits together without allocating temporary storage. |
| Assignment / greedy dSPR | For $m$ splits in the larger set, the assignment costs occupy $O(m^2)$ space. The greedy dSPR calculation also stores each split as a bit set and computes differences as needed. |
| Likelihood and parsimony | Character data, substitution model or change costs and temporary arrays per worker. See [character analysis](characters.md#likelihood-and-parsimony) for the cost of retaining partial likelihoods. |
| Dendrogram | $n-1$ merge records. Direct linkage and neighbour joining (NJ) use quadratic scratch space. Dense Prim followed by single linkage uses linear scratch space. |
| OLS and NNLS branch lengths | One packed distance matrix plus two dense arrays of $T(T-1)E/2$ doubles each for $E$ distinct splits and complete distances. Both ordinary and non-negative least squares (OLS and NNLS) can omit rows for missing pairs. |
| Dense SVD, packed distances, NJ/BioNJ and collections | Singular value decomposition (SVD) uses a dense matrix. NJ and BioNJ use a packed distance matrix and temporary storage. Tree collections retain the stored trees. |

With the Message Passing Interface (MPI), each process owns local objects. Workers within the process can share immutable data, models and ancestry indices. Multiply workspace size by the number of simultaneous calculations to estimate the extra memory. Storage queries include retained capacity and exclude allocator overhead. `crpx_spr_workspace_clear()` releases large buffers between uses. Free each object with its destructor when finished.

## Calling Curupixa from Python and other languages

Use `ctypes`, CFFI or a compiled extension to call the exported C functions. The example below uses `ctypes` and a shared build.

### Build shared libraries

```sh
cmake -S . -B build/shared -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/shared --parallel
python3 examples/python_api.py build/shared
```

The [complete Python example](https://github.com/leomrtns/curupixa/blob/main/examples/python_api.py) loads Core and the three phylogenetic libraries. It constructs trees, maps two gene copies to one species and evaluates the probability of a tree under a conditional clade model. On Linux the files are `libcurupixa_core.so`, `libcurupixa_phylogenetics.so`, `libcurupixa_gene_species.so` and `libcurupixa_inference.so`. For context-based calls, load `libcurupixa_runtime.so` explicitly. A linker can omit that dependency when the other libraries use no Runtime symbols. On macOS the file names end in `.dylib`. For an installed package, make sure the loader can find the installation directory.

### Declare types and check errors

Declare `argtypes` and `restype` before calling C. The default integer result in `ctypes` can truncate a pointer. Use `c_void_p` for a pointer to an opaque object, `c_size_t` for `size_t` and `c_uint32` for a node ID. Pass the address of an output pointer with `byref()`.

This Linux example reads three tips from Newick and prints `3`. Run it from the root of the checkout after building the shared libraries above.

```python
import ctypes as c

lib = c.CDLL("build/shared/libcurupixa_phylogenetics.so")
lib.crpx_tree_new_from_newick.argtypes = [c.c_char_p, c.POINTER(c.c_void_p), c.POINTER(c.c_size_t)]
lib.crpx_tree_new_from_newick.restype = c.c_int
lib.crpx_tree_leaf_count.argtypes = [c.c_void_p]
lib.crpx_tree_leaf_count.restype = c.c_size_t
lib.crpx_tree_free.argtypes = [c.c_void_p]
lib.crpx_tree_free.restype = None

tree = c.c_void_p()
# The second argument receives the allocated tree. The byte offset is optional.
status = lib.crpx_tree_new_from_newick(b"((A,B),C);", c.byref(tree), None)
if status:
    raise ValueError(f"Newick reader returned status {status}")
try:
    print(lib.crpx_tree_leaf_count(tree))
finally:
    lib.crpx_tree_free(tree)  # Release the tree even if processing fails.
```

For functions returning `crpx_status`, `CRPX_OK` (zero) means success. On failure use `crpx_status_string()` from Core to obtain a description for the exception. Interpret numerical results according to their own contracts. For example, the log probability of a tree with an unsupported clade division can legitimately be minus infinity.

### Release memory and retain inputs

Match each allocation to the corresponding C destructor. For example, both `crpx_tree_new()` and `crpx_tree_new_from_newick()` give you a tree to release with `crpx_tree_free()`. For longer analyses, a wrapper class with an explicit `close()` method and context-manager support can take care of this step.

Some accessors return a view of arrays that belong to a workspace. Copy these arrays into Python if they must survive another evaluation or destruction of that workspace. Keep Python arrays and callbacks alive for as long as C may use them. In particular, a tree sampler's callback must remain alive throughout the sampling call. The individual headers state whether an input is copied or retained.

### Repeat calculations and use threads

A workspace is an object storing temporary arrays for a calculation. Create it once, reuse it for successive evaluations and destroy it when finished. Prepared indices can similarly avoid repeating tree setup. Reconciliation and likelihood arrays are allocated separately when requested.

Use a different mutable workspace for each simultaneous calculation. Share a read-only model or index only where its interface allows this. Python's `ctypes.CDLL` calls can release the interpreter lock, so the Python interpreter does not protect a shared C workspace from concurrent access. Pass serial options to batches in a Python worker pool. For a single call from Python, a typed C batch can use several workers internally and deliver its status on the calling thread.

## Migration coverage

When porting from biomcmc-lib, check types, ownership and failure handling for each call. The table groups replacements by header. [The symbol inventory](https://github.com/leomrtns/curupixa/blob/main/docs/api-migration.csv) lists every parsed function declaration from the legacy public headers and identifies direct name successors separately from interfaces that need manual migration.

The [comparative methods](traits.md) and [tree sampling](priors.md#tree-priors) guides describe additions beyond this legacy inventory.

### Object and error conventions

Most constructors return `crpx_status` and write a pointer through an output argument. Check the status before using that pointer. Small result structures expose fields directly. Use accessors for opaque objects and the documented destructor for owned results. Call `crpx_status_string()` to obtain an error description. Pure numerical distribution functions can return `NAN` for invalid parameters. Infinity can be a valid endpoint.

Share read-only objects where the header permits it. Give each worker exclusive access to objects it changes, including trees, alignments, hash tables, workspaces and streams. A distance generator serialises cache updates and callback execution. Use separate generators to run independent callbacks concurrently.

### Header coverage

The migration CSV records the choices and temporary workarounds made during the original port. Later releases added capabilities, including unrooted SPR, four-point distance completion and fixed-tree OLS and NNLS. For current availability use the component guides and installed headers. Future development can revisit any migration decision.

The first column names the old header. The second gives the headers to include today, or a dash for an external or omitted facility. Where the interface changed, the last column explains how to adapt the data or calls. See [tree distances](distances.md) for Robinson–Foulds (RF) distance, split matching cost (h-distance) and the approximate number of subtree prune and regraft moves (dSPR). For gene trees, [reconciliation](reconciliation.md) counts duplications, losses and extra lineages under a lowest common ancestor (LCA) mapping.

| biomcmc-lib header | Current header | How to adapt the calculation |
| --- | --- | --- |
| `alignment.h` | `alignment.h` | Read FASTA and the documented NEXUS subset. Access names, patterns, site mappings, DNA ambiguity and tip observations. Compute the proportion of differences and Jukes–Cantor or Kimura two-parameter distances. Replace format-specific legacy calls with the documented readers. |
| `argtable3.h` | — | The initial port left Argtable as a separate dependency. |
| `bipartition.h` | `bipartition.h` | Each bit set owns its storage. Resize it, combine it with another set, take complements, count members or test containment. For splits, compare either orientation, check compatibility or store a canonical side. Padding bits stay zero. |
| `char_vector.h` | `char_vector.h`, `alignment.h`, `file_compression.h` | Resize, set, append, select, sort, deduplicate and find strings. The vector copies the strings. Replace borrowed writable buffers and reference counting with owned vectors. Use separate interfaces for sequence parsing and file access. |
| `clustering_goptics.h` | `clustering_goptics.h` | Use [OPTICS](graphs.md#optics) to order observations by density and extract DBSCAN clusters. The core distances, reachability distances and predecessors use $O(n)$ space for $n$ points. A full scan takes $O(n^2)$ distance queries. |
| `constant_random_lists.h` | — | Use the public random generators and hash functions. The tables in `src/global/internal_random_constants.h` and the probability coefficients are private. |
| `distance_generator.h` | `distance_generator.h` | Supply a callback for one or more symmetric distances per pair. Choose the component to read on each query. Optional caching stores successful calculations. Reset the cache when the data change or replace the callback. |
| `distance_matrix.h` | `distance_matrix.h` | Store each distance once in a packed symmetric matrix. Keep species means, minima and counts in separate fields in place of reusing the upper and lower triangles. |
| `empirical_frequency.h` | `empirical_frequency.h` | Rank integer or floating-point observations by index. Build and merge weighted histograms of `int64_t` values and query modes and ranges. The `uint64_t` frequency counts have overflow checks. |
| `file_compression.h` | `file_compression.h` | Use the same stream API for raw, gzip, bzip2, XZ and Zstandard files. It detects compression from the file signature, reads lines of variable length and reports errors to the caller. Enable each codec separately at build time. |
| `fortune_cookies.h` | — | The initial port omitted the fortune reader and quotation selection. |
| `genetree.h` | `tree.h`, `taxon_map.h`, `gene_species_distances.h`, `reconciliation.h`, `spr_distance.h` | Keep gene and species trees as separate objects. Map exact names or delimited fields to species and calculate RF, h-distance or dSPR on that map. Reconcile at a given root or search all edges. The best edge can differ between objectives. |
| `gff3_format.h` | `gff3_format.h` | Owned GFF3 features, attributes, sequence regions, embedded FASTA and accessors. Coordinates use checked zero-based half-open intervals. See the header for semantic-validation limits. |
| `hashfunctions.h` | `global/hash_functions.h`, `global/hash_functions_generators.h` | Choose the algorithm and seed explicitly. Byte keys can start at any address. Variants and names differ from biomcmc-lib, so regenerate stored hashes when migrating. |
| `hashtable.h` | `hashtable.h` | Store byte strings as owned keys with a given seed and `uint64_t` values. Use the byte interface for encoded bipartitions. |
| `hll.h` | `hll.h` | Add keys to a HyperLogLog sketch, estimate the distinct count or reset the sketch. Merge sketches with matching precision, hash and seed. |
| `kmerhash.h` | `kmerhash.h` | Iterate over canonical DNA words of 1 to 32 bases. Read positions, both strand encodings and seeded hashes. The legacy parameter structures for multiple hashes and heuristic comparisons have no direct replacements. |
| `likelihood.h` | `likelihood.h`, `substitution_model.h`, `character_analysis.h`, `site_models.h` | Fixed and discretised lengths, independent gamma, exponential and discrete integration, arbitrary generators through 512 states, branch models, site mixtures and ascertainment. The [character guide](characters.md) describes the analytic models, pruning, derivatives and partials. |
| `lowlevel.h` | `global/lowlevel.h`, `status.h`, `lowlevel_algorithms.h`, `assignment.h` | Configure logging and allocation separately from status reporting. Use the numerical routines for rectangular minimum-cost assignment, edit distances and string comparisons. |
| `newick_space.h` | `newick_space.h`, `tree.h` | Read, write, clone and append weighted collections. Merge repeated topologies under the chosen rootedness. Stream Newick or read NEXUS `TREES` blocks with `TRANSLATE`, `TREE` and `UTREE`, including nested comments and quoted labels. |
| `nexus_common.h` | `nexus_common.h`, `alignment.h`, `tree.h` | Use the common comment and quotation rules with [NEXUS alignments](sequences.md#alignments) and iterative Newick parsing. |
| `parsimony.h` | `parsimony.h`, `character_analysis.h` | For equal change costs, encode allowed states as 64-bit masks. The general character interface supports larger alphabets and directed cost matrices. Both support unresolved nodes and ambiguity. |
| `phylogeny.h` | `character_data.h`, `substitution_model.h`, `likelihood.h` | Share immutable character data and models. Each worker supplies reusable numerical buffers. Ordinary evaluations recompute partial likelihoods. Use `likelihood_session.h` for incremental trials. |
| `prob_distribution.h` | `prob_distribution.h` | Evaluate densities, cumulative distribution functions (CDFs) and quantiles for normal, lognormal, gamma, Poisson and truncated exponential distributions. Use gamma categories, random streams, Walker alias sampling and stable calculations on the log scale. |
| `prob_distribution_aux.h` | `prob_distribution.h` | Use the public distribution functions. The replacements in `prob_distribution.c`, `probability_special_internal.c` and `probability_coefficients_internal.h` include private helpers and coefficient tables. See [source provenance](probability.md#probability-kernels-and-provenance). |
| `quickselect_quantile.h` | `quickselect_quantile.h` | Select one observation in place or request quantiles without changing the input. The checked rank is `floor(n*p)` capped at `n-1`. NaN observations give an error. |
| `random_number.h` | `global/random_number.h`, `random_stream.h` | Use synchronised context draws or create a reproducible stream per job with a seed and stream ID. Assign stream IDs explicitly across MPI processes and threads. |
| `random_number_gen.h` | `global/random_number_generators.h` | Supply state words of the documented size for each [generator](generators.md#generators-and-hashes). Algorithm names, state layouts and sequences can differ from biomcmc-lib. |
| `read_newick_trees.h` | `tree.h`, `newick_space.h` | Read and write Newick directly using node IDs. The parser supports polytomies, comments and quoted labels. |
| `reconciliation.h` | `reconciliation.h` | Explicit-map, fixed-root binary LCA reconciliation with duplication/loss/extra-lineage results. The same header now provides prepared fixed/all-root DL/ILS, complete root vectors and optional mappings. `ancestry_index.h` provides generic immutable LCA snapshots. |
| `rolling_hash.h` | `rolling_hash.h` | Choose a window length and seed. Each iterator maintains its own state for arbitrary bytes. For DNA see [sequence hashing](sequences.md#rolling-sequence-hashes). |
| `splitset_distances.h` | `splitset_distances.h`, `lowlevel_algorithms.h`, `gene_species_distances.h`, `spr_distance.h` | Prepare the two sets of splits in the same taxon order. For paralogs, expand each species to its gene copies. Calculate RF exactly or minimise the cost of matching splits. Each unmatched split costs its smaller side’s size. The greedy dSPR heuristic uses the historical zero penalty for unmatched splits in `hdist`. It estimates the number of moves. |
| `suffix_tree.h` | `suffix_tree.h` | Search a suffix array with a table of longest common prefixes. The indexed bytes may include zeros. Reassess [build and query costs](files.md#substring-and-edit-distance) when porting code that uses suffix-tree nodes. |
| `svd.h` | `svd.h` | Convert dense and compressed sparse column matrices and multiply them by vectors. Transpose matrices, compute a thin or truncated singular value decomposition (SVD) and reconstruct matrices. The scaled Jacobi method first converts sparse input to dense storage. Sparse LAS2, SVDLIBC file formats, BLAS helpers and printing have no direct equivalents. |
| `topology_common.h` | `tree.h`, `topology_distance.h` | Use node IDs and accessors to read connections, labels and lengths. Clone, validate, traverse, query ancestors or reroot a tree using separate workspaces as needed. |
| `topology_distance.h` | `topology_distance.h`, `tree_comparison.h`, `tree_lengths.h` | Query ancestors or the sum of lengths along a path. Compute a matrix of all such distances, or exact rooted or unrooted RF on matching unique labels. Prepare path differences, normalise lengths or fit them to a fixed topology. Descendant-leaf vectors and general correction of negative lengths have no direct equivalents. |
| `topology_randomise.h` | `topology_randomise.h`, `tree.h` | Supply a generator for binary trees, nearest-neighbour interchange (NNI) and subtree prune and regraft (SPR). For unrooted proposals use a reference tip to identify edges. Check [which moves accept lengths](moves.md#changing-an-existing-topology). Legacy weighted, short and subtree-restricted SPR laws and quasi-random construction lack direct successors. |
| `topology_space.h` | `newick_space.h`, `tree_summary.h`, `tree_representatives.h` | Read NEXUS translations, discard initial samples, keep every $n$th sample, merge repeated topologies and obtain frequencies. Multiplicities are integers. For consensus, support and credible sets, you can supply additional real weights. |
| `upgma.h` | `upgma.h` | Build a tree by [average linkage (UPGMA), single linkage, neighbour joining or BioNJ](graphs.md#binary-merges-and-linkage). Input distances remain unchanged. Select a policy for negative limb lengths in neighbour joining. |

Use `curupixa.h` in place of `biomcmc.h`. The legacy `_header.h` served as a source template. For maximum agreement subtrees and the tips common to every optimum, use [tree_representatives.h](summaries.md#mast-and-kast).

### Intentional API and behaviour changes

- A node ID is a `uint32_t`. Three indices per node record its parent, first child and next sibling. Labels, lengths, traversal order, depths, sibling links and update flags use separate optional arrays. Edits increment the tree revision. Refresh analysis workspaces before using derived arrays.
- Check constructor status before using an output pointer. Free owned objects with their matching destructors. Check the header for how long each borrowed view remains valid.
- Statistical rankings break ties by original index. Histogram mode ties select the smallest value. In biomcmc-lib, decreasing order favoured the larger value. Histogram operations report arithmetic overflow and accept an empty sample. Its mode query returns `CRPX_ERROR_NOT_FOUND`.
- In [OPTICS](graphs.md#optics), `min_points` counts the query point itself and can be as small as one. Points exactly at the search radius are neighbours. Index the core and reachability distances by original sample ID. The array `order` gives the sample ID at each position. Undefined distances have value `INFINITY`. The value `SIZE_MAX` denotes noise in cluster labels or an absent predecessor in the predecessor array.
- Choose the distance component on each query. Invalid indices now return an error. Earlier code reduced them modulo the component count. Each callback must return a status and fill every component. Incomplete or non-finite values give an error and leave the cache unchanged.
- The Poisson CDF equals the upper tail of a gamma distribution. For log output, Curupixá calculates this tail on the log scale. Earlier code subtracted a log probability from one. For example, if $X$ has Poisson mean 1,000, $\log P(X=0)=-1000$ even though the probability underflows. For Poisson quantiles `crpx_qpois()` converts a supplied probability to its logarithm if needed, then compares log probabilities throughout the search. The permitted mean is at most $2^{52}$.
- Test for NaN with `isnan()`. The legacy comparison `x == NaN` always returned false. Standard C17 `log1p()`, `expm1()` and `tgamma()` replace earlier implementations. The log-gamma calculation keeps the sign locally to avoid changing the shared `signgam` variable.
- Gamma and Poisson samplers keep state locally. The gamma sampler uses Marsaglia–Tsang proposals. A seed and stream ID reproduce draws for a fixed generator and call sequence. Different IDs alone do not guarantee disjoint intervals. Use [jumps](generators.md#random-streams) to allocate separate blocks of one sequence.
- General split assignment charges each unmatched split the number of tips on its smaller side. The `spr_distance.h` heuristic retains the legacy zero penalty in its matching step. It now solves the assignment even when only a single pair remains. Equal-cost choices can affect the estimate. See [comparisons with gene copies](paralogs.md#distances-between-a-gene-tree-and-a-species-tree).
- Dense SVD returns `CRPX_ERROR_CONVERGENCE` if it reaches the sweep limit and `CRPX_ERROR_OVERFLOW` for unrepresentable singular values. It returns sorted thin factors and uses local workspaces. Budget space for every row and column of a dense matrix, even when porting a sparse LAS2 analysis.
- Unsupported codecs return `CRPX_ERROR_UNSUPPORTED` before file creation. Raw input and output work without optional libraries.

### Likelihood implementation

Start with [fixed lengths, sitewise exponential lengths and parsimony](characters.md#likelihood-and-parsimony). The [reference comparison](characters.md#likelihood-reference-audit) explains why a repeated alignment column gives different likelihoods under independent and shared edge lengths. See [independent gamma lengths and grids](characters.md#branch-length-grids-and-independent-gamma-lengths) for alternatives, and [likelihood design](characters.md#likelihood-design) for costs and four-state calculations.

### Guenomu and genefam-dist algorithms

See the [dSPR and hdist conventions](distances.md#greedy-dspr-and-hdist-conventions), [gene–species distances](paralogs.md#distances-between-a-gene-tree-and-a-species-tree) and [reconciliation recurrence](reconciliation.md#recurrence-and-lineage-identity). The prepared evaluator finds each lowest common ancestor from the minimum depth between visits to two nodes during a traversal (Euler tour). Callers can reuse an existing ancestry index that stores ancestors at distances of one, two, four and successive powers of two edges (binary lifting). Supply the loss scope and read the root of each optimum separately. The [footprint guide](#headers-and-memory-footprint) describes header dependencies and loading.

For guenomu branch integration, site patterns and phylogeny buffers, see [character models and likelihoods](characters.md#likelihood-and-parsimony) and the [reference likelihood audit](characters.md#likelihood-reference-audit). For tree collections and indexed deduplication see [trees](trees.md). Use [general phylogenetics](summaries.md) for consensus, support and credible sets and [inference](tree-distributions.md) for fitted distributions.

For Markov chain Monte Carlo (MCMC), use the [proposal probabilities](moves.md#proposing-a-tree-topology) to calculate the Hastings ratio for a random move. The initial port retained configuration parsing, model structure, chain state and checkpoints in guenomu.

### Trait-analysis additions

Use [trees](trees.md) for identifiers, construction and validation. The [discrete character guide](characters.md) covers repeated likelihood calculations. See [ancestral reconstruction](traits.md) for marginal probabilities and Sankoff assignments. `continuous_traits.h` provides phylogenetically independent contrasts and maximum likelihood under Brownian motion. Both use linear memory in the number of nodes for one trait. Request ancestral distributions only when needed.

## Public API naming and migration

Use the notes for each release newer than the version you are upgrading from. Check both the function signatures used in source code and the application binary interface (ABI) used by existing executables. An ABI change can require rebuilding a client even when its source compiles unchanged.

### Updating calls to the descriptive names

The [symbol table](https://github.com/leomrtns/curupixa/blob/main/docs/api-migration.csv) pairs each earlier name with its current spelling. Search the `legacy_symbol` column. Rows marked `compatible_rename` preserve the arguments, return value, ownership and library. The corresponding earlier entry points still link. Clients can migrate one call at a time. Use the updated headers and libraries together when adopting the new names. Diagnostics can report the current function name.

| Earlier call | Current call | Purpose |
| --- | --- | --- |
| `crpx_transition_estimate()` | `crpx_markov_fit_probabilities_from_pair_counts()` | Fit probabilities from pairs of observations. |
| `crpx_ctmc_estimate_generator()` | `crpx_markov_fit_rates_from_jump_counts_and_times()` | Fit rates from fully observed paths. |
| `crpx_ctmc_new()` | `crpx_markov_new()` | Copy the supplied rates and prepare a chain. The types `crpx_markov` and `crpx_ctmc` denote the same object. |
| `crpx_ctmc_generator()` | `crpx_markov_get_rate_matrix()` | Borrow the chain’s rate matrix. |
| `crpx_substitution_model_generator()` | `crpx_substitution_model_copy_rate_matrix()` | Write the rate matrix to caller storage. |
| `crpx_rank_double()` | `crpx_argsort_double()` | Return the original indices in sorted order. |
| `crpx_tree_from_newick()` | `crpx_tree_new_from_newick()` | Parse a string and return an owned tree. |
| `crpx_likelihood_reconstruct()` | `crpx_likelihood_reconstruct_marginals()` | Compute state probabilities at each node. |
| `crpx_likelihood_joint_states()` | `crpx_likelihood_reconstruct_joint_states()` | Find the most likely joint assignment or sample one conditional on the observations. |

The [Markov examples](numerics.md#estimating-markov-matrices) show the two data requirements. The [reconstruction guide](traits.md) explains how marginal probabilities and joint assignments differ.

The Runtime display names for generator IDs 9, 10 and 14 now read `9.xoroshiro128+_2016`, `10.xoroshiro128+_2018` and `14.xoroshiro128++`. Use the numeric IDs when saving configuration. The recurrences and seeds are unchanged.

### Parallel execution and random streams

The [batch APIs](parallelism.md) add optional entry points. Existing scalar calls and public object layouts remain compatible. For a static OpenMP build, downstream programs need the [OpenMP runtime link](build-systems.md#optional-parallel-execution). The serial build keeps the same link requirements. File workers require explicit [stream options](files.md#codec-workers-and-memory).

Initialise every random stream before use. Adding jump and buffer operations preserved the four-word xoshiro256++ layout and the sequence produced by a given seed and stream ID. Restoring an all-zero stream now produces an argument error on use. The [SplitMix normal and gamma routines](probability.md#random-streams-and-reproducibility) fix the order of successive uniforms. Floating-point output can change on builds that previously chose the opposite order.

### Tanglegram search update

The tanglegram constructors and result layout remain available. `crpx_tanglegram_optimise()` and `CRPX_TANGLEGRAM_AUTO` now use alternating local search. To request the earlier search, pass `CRPX_TANGLEGRAM_CERTIFY` to `crpx_tanglegram_search()`. A zero budget permits exhaustive search only in that mode. Use `crpx_tanglegram_score()` for the supplied order. Logically unrooted inputs now permit circular leaf orders. A positive budget counts the initial order, whole passes and search bounds. Recheck limits designed for individual swaps. Tied solutions and heuristic scores can change. See [search modes](tanglegrams.md#optimising-the-orders) and [measurements](tanglegrams.md#benchmark).

### Moving to 0.6.0

Rebuild clients using General phylogenetics, Gene and species trees or Inference. Their shared-library ABI advances to 3 because of public structure and function changes. Core retains ABI 0 and Runtime retains ABI 2. The existing build targets, umbrella headers, tree layout and logical rooting conventions remain available. Use a clean installation prefix to avoid obsolete headers.

| Previous API | Replacement |
| --- | --- |
| `crpx_species_split_project()`, `crpx_species_splits_project()` | [`crpx_species_projection_new_from_gene_split()` and `crpx_species_projection_new_from_gene_splitset()`](paralogs.md#species-splits). Drop the shared-species policy. Use `crpx_species_projection`, its shared `present` mask and each row’s `side`. Free with `crpx_species_projection_free()`. |
| `amalgamation.h`, `treespace_sampling.h` | Include [`tree_distribution.h`](tree-distributions.md) or `inference.h`. One `crpx_tree_summary` owns the observations, marginal weights and binary divisions. Free with `crpx_tree_summary_free()`. |
| `crpx_treespace_distribution_new()` | `crpx_tree_summary_new()` for linear factors or `crpx_tree_summary_new_from_log_factors()` for logs. Query `crpx_tree_summary_entries()`, `crpx_tree_summary_is_rooted()` and `crpx_tree_summary_has_ccp()`. |
| `crpx_amalgamation_new()`, `crpx_amalgamation_new_weighted()` | `crpx_tree_summary_new_from_mapped_trees()` takes multiplicities and weights in adjacent arguments. Supply at most one non-null array for these two arguments. It accepts unrooted and unresolved trees. Check `crpx_tree_summary_has_ccp()` before using conditional clade probabilities (CCP). |
| `crpx_amalgamation_clade_*`, `crpx_amalgamation_split*` | `crpx_tree_summary_component()` and `crpx_tree_summary_division()`. Use `crpx_tree_summary_component_count()`, `crpx_tree_summary_taxa()`, `crpx_tree_summary_sample_count()` and `crpx_tree_summary_total_weight()` for totals. |
| `crpx_treespace_distribution_*` sampling and evaluation | `crpx_tree_distribution_sample()`, `crpx_tree_distribution_log_probability()` and `crpx_tree_distribution_entry_probability()`. Use `CRPX_TREE_SAMPLE_*`, `crpx_tree_sample_mode` and `crpx_tree_sampling_options_init()`. |
| `crpx_amalgamation_sample()`, `crpx_amalgamation_log_probability()` | Use `CRPX_TREE_SAMPLE_CCP` for draws. For repeated mapped scoring use `crpx_tree_ccp_log_probability_oriented()` with `crpx_tree_ccp_workspace_*`. Generated combinations follow the same factorisation. The order of random draws can change. |
| `CRPX_SUMMARY_MAJORITY` | Choose `CRPX_SUMMARY_EXTENDED` explicitly. Enum value zero is invalid. To reproduce a majority-only tree from complete observations, assemble the features with support strictly above 0.5. |
| `crpx_representative_options` | Zero-initialise all fields, then set [`medoid_distance`](summaries.md#medoids-and-distance-choice). Select `CRPX_MEDOID_RF` for an explicit Robinson–Foulds distance. |
| `masses[i]`, `covered_mass` | Use `scores[i]` for the [method-specific count or frequency](summaries.md#sets-of-trees) and `coverage` for the combined relative frequency. MAPminer has overlapping groups and sets coverage to NaN. |
| `leading_mass`, `retained_mass` in summary diagnostics | `leading_frequency`, `coverage`. The credible-set threshold is cumulative coverage. The MAPminer threshold applies to one topology. |

The additional [linkages](graphs.md#additional-linkage-rules) and [Zstandard format](files.md#compressed-streams) extend public enums. Update exhaustive switches when recompiling. At the end of a complete stream, `crpx_file_getline()` still returns `CRPX_ERROR_NOT_FOUND` and now leaves the thread's last error and callback untouched. Check read status directly.

### Moving to 0.5.0

Rebuild downstream binaries against a single installation. Existing calls through `phylogenetics.h` and higher headers retain their signatures. CMake targets and pkg-config packages supply the new dependencies. For hand-written link lines, place `-lcurupixa_core` after the libraries that use it. Bindings that look up a symbol in one specific library should use the provider below.

| API family | Provider in 0.5.0 |
| --- | --- |
| Byte and integer hashes, rolling byte hashes, bit sets, hash tables and string containers | `curupixa::core` |
| File streams and optional codecs, suffix arrays and edit distances | `curupixa::core` |
| Frequencies, quantiles, simplex minimisation and deterministic quasi-random points | `curupixa::core` |
| Distance matrices and callbacks, graph algorithms, assignment, density clustering, k-medoids and numbered merges | `curupixa::core` |
| Context-based permutations and randomised points | `curupixa::runtime` with `index_arrangement.h` or `quasi_random.h` |
| Sequence parsers, biological hashes, tree construction and branch-length fitting | `curupixa::phylogenetics` |

Core retains ABI 0 and adds entry points. Some functions moved to Core from Runtime and General phylogenetics. The other four libraries advanced together to ABI 2 so that both versions could remain installed.

### Moving to 0.4.0

Version 0.4.0 introduced the prepared reconciliation APIs. The shared libraries for Runtime, General phylogenetics, Gene and species trees, and Inference moved to ABI 1. Core retained ABI 0. Recompile downstream programs after updating the calls listed below. For versions before 1.0, CMake package compatibility requires the same minor version. Trees remain opaque and the rootedness flags and CMake target names are unchanged.

| Operation | Naming rule and current examples |
| --- | --- |
| Create/destroy | Match `*_new()` with `*_free()`. Use `*_clear()` to release workspace buffers for later reallocation. Some constructors specify the source, as in `*_new_from_index()` and `crpx_tree_new_from_newick()`. |
| Evaluate/score | Evaluate the supplied tree and model parameters. For instance, a parsimony score minimises over ancestral assignments on that fixed topology. |
| Search/optimise | Identify what varies, for example topology in a nearest-neighbour interchange (NNI) search or child order in a tanglegram. Check the stopping rule, optimality guarantee and treatment of ties. |
| Reconcile | `crpx_dli_reconcile()` and `crpx_dtl_reconcile()` use the supplied root for a rooted gene tree and search all edges for an unrooted gene tree. `crpx_dli_reconcile_all_roots()` searches every edge even on rooted input and warns when overriding a supplied root. |
| Retrieve mappings | `crpx_dli_get_mapping()` and `crpx_dtl_get_mapping()` copy the chosen mapping into caller storage. Pointers returned by the `crpx_dli_details_*` accessors belong to the detailed result. |
| Partition/probability | Given a fixed gene root, `crpx_dtl_log_partition()` sums the weights of the allowed histories and returns the logarithm of the sum. `crpx_dtl_minimum_cost_history_log_probability()` returns the log probability of one minimum-cost history. |

The table maps the former entry points to their replacements. Historical benchmark sources retain the names used at the measured revisions.

| Removed/renamed interface | Replacement / caller change |
| --- | --- |
| `crpx_global_init()` / `crpx_global_finalise()` | Allocate a context with `crpx_global_new()` and release one reference with `crpx_global_free()`. Initialisers that fill existing storage retain `*_init()`. |
| `crpx_dli_evaluate()` | `crpx_dli_reconcile()` takes the same arguments and returns the same fields. |
| `crpx_dli_mapping()` | `crpx_dli_get_mapping()`. |
| `crpx_reconcile_lca()` and `crpx_reconciliation_*` | Call `crpx_dli_reconcile_detailed()` for node-level results and lower memory use on one calculation. Inspect the returned `crpx_dli_details` with `crpx_dli_details_*`. |
| `reconciliation_roots.h` | Include `reconciliation.h` or `gene_species.h`. The prepared API now handles the search over gene roots. |
| `crpx_reconcile_all_roots()` / `crpx_reconcile_all_roots_into()` | Prepare `crpx_dli_species` and `crpx_dli_workspace` once. Call `crpx_dli_reconcile_all_roots()` to borrow the result from the workspace. |
| A caller-owned ancestry index passed to all-root reconciliation | `crpx_dli_species_new_from_index()` borrows an index for the lifetime of the species preparation. Use `crpx_dli_species_new()` for an independent table of minimum depths. |
| `crpx_reconciliation_workspace_*` | `crpx_dli_workspace_*`. |
| `crpx_root_reconciliation_score` / `crpx_root_reconciliations` | Use `crpx_dli_root_score` and `crpx_dli_root_scores`. Read `view->scores`, `view->count` and `view->best`. Identify a root by edge endpoints, since row indices can change. |
| `crpx_root_reconciliations_scores/minima/free()` | Read the optima in `best`. Copy any records needed after the next call. The workspace owns the original arrays. For a singleton, the endpoints are the tip ID and `CRPX_NODE_NONE`. |
| `crpx_reconciliation_root_mapping()` | `crpx_dli_get_root_mapping()` with the selected edge endpoints. |
| `CRPX_RECONCILE_*` / `crpx_reconciliation_scope` | `CRPX_DLI_*` / `crpx_dli_loss_scope`. |
| `crpx_dtl_optimise()` / `crpx_dtl_optimum` | `crpx_dtl_reconcile()` / `crpx_dtl_result`. |
| `crpx_dtl_optimiser_*` | Use `crpx_dtl_workspace_*`. The same workspace supports both minimisation and summation over histories. |
| `crpx_dtl_evaluate(...MINIMUM_COST...)` | Read the cost and event counts from the result of `crpx_dtl_reconcile()`. This replaces the earlier minimum-cost recurrence. |
| `crpx_dtl_evaluate(...LOG_PARTITION...)` | Call `crpx_dtl_log_partition()` without a mode argument for the same sum over histories. |
| `crpx_dtl_traceback()` / `crpx_dtl_optimum_mapping()` | `crpx_dtl_get_mapping(workspace, mapping, capacity, counts_or_NULL)`. |
| `crpx_dtl_optimum_mapping_size()` | `crpx_dtl_mapping_size()`. |
| `crpx_dtl_minimum_log_probability()` | Use `crpx_dtl_minimum_cost_history_log_probability()` with the same fixed gene root. |
| `crpx_random_normal_fast()` | `crpx_random_normal_polar32()` uses the same polar calculation with 32-bit coordinates and consumes the same number of random words. `crpx_random_normal_polar53()` uses two words per attempt. |
| `crpx_index_permutation_swap_no_checks()` | Validate both indices before calling `crpx_index_permutation_swap_unchecked()`. |
| `crpx_quasi_random_*_checked()` and void wrappers | Use the corresponding `crpx_quasi_random_*` operation. Check the returned status. The context logger still records errors. |
| `crpx_quasi_random_reset*()` | `crpx_quasi_random_randomise()` draws new slopes and resets the current point and iteration. To revisit a deterministic point use `crpx_quasi_sequence_seek()` with the Core sequence type. |
| `crpx_quasi_random_next_korobov*()` | `crpx_quasi_random_next_additive()` advances each coordinate by an independently chosen slope. The earlier Korobov name implied slopes given by powers of one generator. |
| `crpx_quasi_random_next_halton*()` / `*_halton_original*()` | Use `crpx_quasi_random_next_reverse_halton()` for reversed digits and `crpx_quasi_random_next_halton_reversed_coordinates()` for reversed coordinates. The sequences are unchanged. The `ko` field is now `slopes`. |
| `new_crpx_quasi_random()` / `del_crpx_quasi_random()` | `crpx_quasi_random_new()` / `crpx_quasi_random_free()`. |
| `del_crpx_index_permutation()` / `del_crpx_index_combination()` | `crpx_index_permutation_free()` / `crpx_index_combination_free()`. |

To obtain just the independent minima, call `crpx_dli_reconcile()`. If you need every candidate, copy the borrowed vector before reusing the workspace. The [gene/species example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) demonstrates that path.

### Branch-length validity and numerical scale

The [branch-length distance study](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/branch-length-distances) records the zero-terminal-path failure and its subsequent fixes. The earlier fixed cap and fixed positive export floor were temporary conventions. The public fixed-cap macro was removed. `CRPX_LENGTH_FLOOR` now denotes the smallest representable positive double. Callers with observed scales should provide their own scale-derived zero replacement to transition tables. They were replaced by measured-range and bounded quartet weights and by input-scale rounding of estimated joining lengths. The experimental comparison is exploratory. Choice of a branch weighting requires evidence across the intended scientific inputs.

| Operations reviewed | Validity and remaining limits |
| --- | --- |
| Weighted splits, H-distance, cophenetic and path distances, quartets, their gene–species adapters | Retain observed zeros, fill missing edges with unit weights and warn. Check the original and six transformed length conventions. Raw squared weights may exceed double precision on deliberately extreme inputs. A finite score is now returned with an infinite bound and a warning when only the auxiliary bound overflows. H matching uses a feasible whole-matching cost to bound unused pairings without changing the minimum. Subtree summaries and the retained assignment calculation must remain representable. Bounded quartet fractions avoid this particular growth. |
| Tree normalisation, branch-length fitting, diversity and representatives | Validate non-negative metrics, exclude the stem and combine an unrooted binary storage root. All-zero total/average normalisation assigns equal biological edge weights with a warning. OLS may report signed estimates when explicitly requested. |
| Rooting, pruning, insertion and reversible edits | Conserve the lengths of split and joined paths and keep missing annotations distinguishable. Midpoint/minimum-variance rooting accept zero paths. MAD requires some positive tip-to-tip separation. Existing edit tests compare paths before and after rerooting and SPR. Splits compute one segment by multiplication and the other as the remainder, conserving subnormal edges that would otherwise round both halves to zero. |
| Discrete-state likelihoods, rate categories, Poisson indels, Brownian/PIC and comparative covariance | Shared readers now supply missing unit durations with a warning. Exact observed zeros retain identity transitions in discrete models. Brownian/PIC require positive edge variances under their current density implementation. Singular covariances require an explicitly chosen measurement-error or variance model. |
| Clocks and time-tree priors | Calendar constraints remain explicit. Arbitrarily replacing a missing duration cannot ensure ultrametricity. The prior's age-consistency tolerance follows the actual ages and floating-point rounding. Zero durations and unequal tip ages remain outside its documented continuous-time density. |
| Reconciliation, topology-only moves, parsimony and minimum-evolution scores | Their topology-only definitions omit edge weights. Tree reconstruction, state likelihoods and weighted-distance APIs provide separate length-aware operations. |

The original benchmark checked only five quartet weights and three H configurations. The expanded study covers all current quartet and H weighting choices, both logical rooting interpretations where defined, source alignments and reproducible modifications. The minimum is measured on complete paths between branching points and tips. Unary subdivisions and a prefix above all tips therefore preserve the same quartet weights. The subnormal tests also retain the measured minimum if taking its predecessor would change it by more than a machine-precision fraction, preventing a spurious change under conversion of length units. Further work should assess the effect of uncertain estimated short edges, common calibration across a tree distribution, and genuinely singular Brownian histories without introducing an arbitrary positive variance.

## Development roadmap

Read this roadmap after each pull and when resuming work. Record ideas from discussions here when deferring them, along with the question still open, any blocker and the next concrete step. At the end of a round, update what remains and link completed work to its guide or technical appendix.

Discussion notes should retain the maintainer’s question, examples and alternative interpretations, with attribution when the exact wording matters. For instance, “Mapped to what?” applies both to “Mapped tree distances” and to “Mapped entry point”. The former meant distances between a gene tree and a species tree. The latter meant the API function for that comparison. The concern about “For a leaf use its mapped species” was that an account of an algorithm read like a series of demands. The suggested imperative-writing rule was declined. These examples record the reasoning for future manual revisions.

<a id="gene-family-reconciliation-and-quartets"></a>

### Gene families, their loci and species trees

- High priority for reproducing earlier models: restore the short SPR sweep, its per-node weighted variant, the subtree-restricted SPR proposal and correlated quasi-random tree construction. Modern single-move SPR supplies a different proposal law. Compare eligible moves, transition frequencies and length handling on exhaustively enumerable trees before substituting a new proposal in guenomu. [Original rearrangements](https://github.com/leomrtns/biomcmc-lib/blob/d3cfbfe997b352e5c1a195d113131ce9ea81dbd9/lib/topology_randomise.c)
- Develop a SimPhy-like application for simulating locus trees with duplication and loss within species trees and gene genealogies within loci. The [finite-population branch APIs](priors.md#finite-population-branches) now provide lineage-count probabilities, ordinary and endpoint-conditioned merger times, and a bounded whole-tree coalescent prior. They are independently implemented under MIT, with explicit pairwise time scale and caller-owned random streams. Keep species, locus and gene identifiers, population sizes and time units explicit when composing these components. The remaining work includes propagating lineage-count distributions through a locus tree, selecting conditioned daughter-locus counts, recording forward duplication/loss histories and validating complete three-tree simulations against SimPhy. Profile specialised sparse count evaluation and prepared branch samplers when many branches repeat the same parameters; full-vector probabilities currently cost much more than drawing merger times at large counts. A whole-tree reconstructed birth–death prior supplies a different conditioning from a forward locus history. Review the proposal work above alongside simulation, since older downstream models depend on the move laws. [SimPhy](https://github.com/adamallo/SimPhy)

- Compare DLCpar’s labelled coalescent tree with the existing separate minimum duplication/loss and extra-lineage scores on a fixed species tree. A gene copy has both a species and a locus assignment. Locus history can separate a duplication from coalescence within a locus. Use SimPhy families with known species, locus and gene trees to check which reconciliations and counts are recoverable, including after removing the gene root. Measure the extra cost of inferring loci and the possibility of sharing work across root placements. [DLCpar](https://github.com/wutron/dlcpar) · [Wu et al. (2014)](https://doi.org/10.1101/gr.161968.113) · [SimPhy](https://github.com/adamallo/SimPhy)
- For each edge of an unrooted gene tree, retain the species present on both sides before canonicalising species bipartitions. At a degree-three vertex compare the two sets pointing away from each possible root direction. Check which apparent duplications depend on the rooting, and what information about candidate root edges and ancestral orthogroups survives differential loss. Return the per-family evidence before designing an accumulator across families. [Species projection](paralogs.md#species-splits) · [FastOMA](https://github.com/DessimozLab/FastOMA)
- Weight excess gene lineages crossing each original species branch by its length, first at a selected gene root, then across all roots using directional path sums. Compare optima with unit lengths and with missing species. This reconciliation uses the original species tree. The species MUL-tree with zero-length copy branches serves a different calculation. Also compare mean and minimum gene-copy patristic paths with the species path, giving each represented species pair equal weight and optionally fitting a common length scale.
- For other branch-length comparisons, examine weighting the evidence from each projected species bipartition by its originating gene edge. Distinguish this from a weight assigned to an entire family. Explore induced branch lengths for rooted triples and explicit costs for an SPR move or a reconciliation event only after defining which edge supplies the weight. Dated DTL already constrains transfers using species-node ages. Profile the cost of building a species MUL-tree for length comparisons, particularly when a family has one copy per species and the current preparation still clones the species tree.
- Keep the proposed tanglegram geometry at low priority. The maintainer suggests treating the two drawings as touching, using the longest root-to-tip extent to place their facing boundaries. Alternatives include contrasting longest and shortest root paths, or comparing shared paths in the optimised tip order in place of matching labels. Define the units, the placement of tips short of the boundary and the effect of offsets before interpreting a score.
- Study the relationship between alignment columns and the trees on which they have low parsimony cost. Check precisely when excess changes for a character bound or equal the minimum number of tree-changing recombinations, including the permitted SPR moves, rooting, character alphabet and treatment of homoplasy. [Suggested character–tree paper](https://www.sciencedirect.com/science/article/pii/S0196885825001149)
- Compare the published minimum-weight matching variants and the [suggested 2026 preprint](https://www.biorxiv.org/content/10.64898/2026.06.29.734822v1.abstract) with the [split-matching H-distance](distances.md#matching-splits-with-branch-lengths). In the maintainer’s words, reducing the matching was “good for SPR, bad for H-distance”. The question was whether even the first assignment collapsed common cherries. The [seven-tip example](distances.md#greedy-dspr-and-hdist-conventions) distinguishes the two quantities. Check the papers’ pair costs, padding of unmatched splits, side orientation and units before attributing an equivalence. The current H, quartet and cophenetic routines give bounds for optional normalisation. A random-pair baseline would need a specified distribution of topologies, lengths and copy counts.


The [reconciliation guide](reconciliation.md#losses-and-lineages-for-missing-species) covers the three loss conventions, lineage counts on full or contracted species trees, and recovery of near-optimal roots. The [technical appendix](tree-algorithms.md#directional-reconciliation) gives the edge-count identity, selected-root reconstruction and comparison with DynaDup.

For the next quartet investigation, compare two reusable operations on tagged gene families with paralogs. One would emit eligible species quartets incrementally. The other would score a supplied species bipartition directly from the tagged family tree. The explicit Q variant of wQFM-GDL allocates a four-dimensional species count table. Its T variant calculates aggregate scores without enumerating quartets. Establish how each weights repeated copies and compare counts on hand-enumerated families with Curupixá’s [ASTRAL-Pro quartet classes](paralogs.md#paralogy-aware-quartet-objective). Measure peak memory and time separately for emitting quartets and scoring a bipartition. The quartet score measures agreement with the proposed partition, whereas reconciliation supplies duplication and loss counts. [Rafi et al. (2026)](https://doi.org/10.1007/978-3-032-26891-4_8) · [wQFM-GDL implementation](https://github.com/abdur-rafi/wQFM-GDL)

### Subset selection, distances and sequences

For [Sumaúma](https://github.com/leomrtns/sumauma), compare full pairwise alignments with those obtained after projecting residue vectors, learning a shared alphabet with spherical e-means or selecting a band by cross-correlation. Start with the [vector-align application](https://github.com/leomrtns/curupixa-apps/blob/main/docs/vector-align.md). Record agreement of paired positions, score on the original vectors, time and peak memory. Compare several promising offsets or widen bands when long gaps change the offset. Test generalisation to held-out families before reusing an alphabet across families. Keep embedding generation, profile merging and biological interpretation in Sumaúma.

Before adapting Sumaúma to [Core alignment](affine.md), compare scores and paths on real families. Use the separated gap modes and check semi-global endpoints, tied paths and the sign of the score offset. Measure how often a packed target is reused and how much memory survives a profile merge. Compare [local minimisers](files.md#local-minimisers) with sequence-wide bottom-k matches as candidate filters. Verify retained matches against the original symbols. Assess affine wavefront traceback in the application if long, closely related sequences dominate the workload.

Compare [Core subset selection](diversity.md) and [landmarks](graphs.md#nearest-neighbours-and-landmarks) with three ways of choosing representatives. In genefam-dist, the reference points can come from outside the sample. Cumaru selects reference sequences from length classes. On a phylogenetic tree, diversity can be measured by the total length of the subtree joining selected tips.

Assess multiple starting sets and choices of projection on Itauba data. Evaluate canopy clustering, Kohonen maps and landmark multidimensional scaling for large samples of trees. Compare the estimated distances with the full matrix. Test whether subsampling preserves rare groups of trees and the rankings of representatives.

Investigate whether the contribution of each reference tip to unrooted cophenetic distances can inform rogue taxon rankings or diversity selection.

Compare `NJ*` and `BioNJ*`, which reconstruct trees directly from incomplete distance matrices, with first estimating the missing pairs. For a known topology, compare this approach with fitting branch lengths by least squares using only observed pairs. Test noisy, non-additive distances and families missing an entire clade.

For species trees, investigate a search over the bipartitions supported by gene families. Curupixá already scores [quartets with paralogs](paralogs.md#paralogy-aware-quartet-objective) using the ASTRAL-Pro criterion. Test the search independently of that scoring function.

Compare SetSketch, HyperLogLog and samples of the smallest $k$ hashes for estimating both the number of distinct observations and the similarity of two sets. Review how Tatajuba represents runs of identical bases. Use Core for pairwise affine scoring and traceback. Keep biological alphabets, sequence formats and multiple alignment workflows in the application.

### Outlier scores and cluster assessment

Compare [local scores](graphs.md#neighbour-scores-and-prediction) with robust covariance estimation by minimum covariance determinant, copula tails and isolation trees using random hyperplanes or pivot distances. Evaluate supervised forests and proximity kernels separately. Investigate label propagation, diffusion coordinates and density-based cluster validity (DBCV). For adjusted mutual information, expose the cost of computing the fixed-margin expectation separately from the observed [partition comparison](partitions.md).

Study how sampling relatives affects [conformal calibration](outliers.md#calibrating-a-score) and how selecting long branches by phylogenetic diversity changes the representation of dense groups. Compare diversity shares with deletion effects and rogue taxon ranks.

### Context and reporting

Consider a read-only description of a run that records the original seed, generator choice and stream identifiers alongside user settings. `crpx_global_t` already stores the active generator state and logger. The original seed and an application's independent stream assignments currently live with the caller. Keep creation optional for numerical and tree operations.

Consider a tree description function for bindings that need a common report of rootedness, tip count, degree, length coverage and validation status. The [first program](README.md#first-program) uses accessors directly. Newick export already covers topology and labels.

### Outstanding algorithms and scale limits

The original migration left the following capabilities for reassessment. The CSV remains a record of that migration. The high-priority tree proposal work is listed [with gene-family simulation](#gene-families-their-loci-and-species-trees).

| Earlier capability | What a downstream developer can do today, and what remains open |
| --- | --- |
| Negative-length redistribution and simultaneous patristic scalings | Current transforms and patristic matrices cover the six individual scales. Check the legacy redistribution rule and whether producing six packed vectors together saves work. |
| Sparse singular value decomposition | Sparse matrix products are available. Current SVD densifies its input. Sparse LAS2 and SVDLIBC file interchange remain open for large inputs. |
| Grouped multi-$k$ sequence hashing and GC counts | The current iterator handles one $k$ at a time. Assess the grouped iterator and its GC summary together against separate passes. |
| Binary-parsimony pair distances and gene-family matrix completion | Compare the older character-distance scalings and the completion of a family matrix from pooled minima, means and counts against today’s general distance routines. |
| Tree probability files | Tree collections and credible sets exist. The legacy NEXUS `.trprobs` writer would simplify interchange with older clients. |
| Command-line configuration and fortunes | Revisit Argtable-style parsing with command-line values taking precedence over the configuration file. The maintainer identifies the fortune collection as public domain. Its omission was a utility choice. |
| Retired generators and mixers | Xorgens, Abyssinian, Moremur, RRMixer, NASAM and the historical Stafford entropy mixer have separate provenance histories. Keep permissions and sequence compatibility visible when considering reinstatement. [Recorded origins](history.md#variants-removed-pending-permission) |


For [mixed models](regression.md#elimination-and-numerical-checks), compare sparse factorisation and iterative solves when several large factors are crossed. A likelihood also requires a log determinant. Measure its error and cost alongside the solve. Compare analytic derivatives with the current simplex on weakly identified components and boundary fits. Consider estimated intercept–slope correlation and shape profiling for count and Gamma models.

Compare the [current two-stage draw](tree-algorithms.md#four-ways-to-propose-the-same-tree) for nearest-neighbour interchange (NNI) with drawing an internal edge uniformly and then choosing one of its two alternatives uniformly. Specify how branch lengths change under each move.

Test whether using the edit record to locate affected ancestors can shorten the scan before a likelihood trial. In multiple-try Metropolis, several proposals compete for acceptance. Compare replaying recorded moves with retaining intermediate trees and their partial likelihoods.

For empirical substitution models, compare estimation from observed pairs or complete paths with maximum likelihood over latent histories on fixed trees. Consider an expectation step for jumps and dwell times, then a reversible rate update. Benchmark the effect of sharing a rate matrix across families with different branch lengths and base compositions. Keep block selection, homology grouping and structural state assignment in applications.

For likelihood calculations, investigate how to integrate over lengths shared across sites, compute branch derivatives under mixture models and use [libPLL](https://github.com/xflouris/libpll-2) as an optional numerical library. Extend multivariate diffusion to incomplete observations. Investigate direction numbers for more dimensions in the Sobol sequence.

Compare approximations for closely related samples with the full likelihood, especially when repeated changes affect ancestral states. MAPLE (De Maio et al., 2023, *Maximum-likelihood pandemic-scale phylogenetics*) exploits sparse differences from a reference. Measure accuracy as divergence increases before automating the choice of method.

For insertions and deletions, compare treating a block of gaps as one observation with the [Poisson indel process](sequences.md#poisson-indel-process). Evaluate models in which the insertion rate depends on the current sequence length, such as TKF91. Keep joint searches over trees and alignments in the application.

Compare [distance and agreement rankings](taxon-scores.md) and [tanglegram rankings](tanglegrams.md#ranking-a-tree-sample) with changes in consensus information after pruning. Assess sensitivity to tied orders, reference choice and missing species. Investigate how to preserve both diversity and stability across several trees, and how to classify ties more quickly when the number of selected tips is fixed.

Define the units and objective for each proposed distance that uses branch lengths. For reconciliation, investigate how lengths could affect the costs of duplication, loss, extra lineages or transfer. The existing weighted split comparisons and branch scores have explicit length conventions.

Compare specialised branch-length fitting algorithms against the [dense ordinary and non-negative least-squares fits](rooting.md#fitting-a-fixed-topology) (OLS and NNLS). In a cluster of trees, one can already use the weighted members to estimate branch lengths on the observed medoid. This step is separate from scoring Robinson–Foulds distances or choosing medoids by Partitioning Around Medoids (PAM).

For minimum evolution, compare topology searches using OLS and balanced minimum evolution (BME). Extend the present [BME search by nearest-neighbour interchange](distances.md#balanced-minimum-evolution) to subtree prune and regraft moves. Desper and Gascuel (2002), *Fast and accurate phylogeny reconstruction algorithms based on the minimum-evolution principle*, Journal of Computational Biology 9, 687–705, describe efficient minimum-evolution searches.

Develop supertree methods for combining multiple tree spaces with different taxon sets. Current [tree summaries](summaries.md) use one common taxon set.

Extend the polynomial algorithms for pairs of binary trees to multifurcations of bounded degree. The [agreement subtree calculations](summaries.md#mast-and-kast) find maximum agreement subtrees (MAST) and the tips common to all optima (KAST). The current implementation can also enumerate small inputs and uses a bounded exponential search for multifurcations. Preserve exactness and report when the work limit stops a calculation.

For MAPminer, investigate stronger searches and tighter bounds at each fixed number of removed tips. When there are too many subsets to enumerate, the present heuristic tries exchanges from several reproducible starting sets. A better search could recover optima missed by those runs.

The quartet estimator already searches beyond observed topologies by NNI. Compare broader searches, tighter bounds and an exact solver with a certificate of optimality. For weighted medoids, investigate how to reduce quadratic storage for pair distances while preserving observation weights and tie rules.

When every tree is oriented from the same reference tip, each distinct unrooted split gives one distinct clade. Repeating this count with another common reference tip gives the same total. Investigate roots on internal edges or a criterion that distinguishes tips. Assess the biological evidence for a root separately.

Investigate sparse storage and bias correction for HyperLogLog. For sequence indexing, evaluate spaced seeds, exact encoding of DNA words longer than 32 bases and queries on individual suffix-tree nodes.

For GFF3, consider indexing overlapping intervals, checking ontology terms and `Parent` relationships and interpreting alignment information in `Target` and `Gap`. For trait models, investigate explicit equality constraints on states joined by branches of zero duration.

### Probability and interpretation limits

Compare [conditional clade distributions and greedy split sampling](tree-distributions.md). The implemented CCD1 conditions a division on its parent clade. Investigate CCD0, which uses marginal clade frequencies, CCD2, which also conditions on the sister clade, and maximum-entropy distributions consistent with a feasible set of marginal frequencies.

For partial species splits, study how to generate complete candidates and how missing observations affect support denominators. Compare the unrooted shared-path distance with path and quartet distances on repeated samples of trees.

In split and quartet sampling, several orders of adding compatible splits can lead to the same tree. A Metropolis–Hastings update based on the topology would need the combined probability. Investigate whether this can be computed efficiently for these two greedy sampling procedures.

Develop methods to average over root placements, summarise uncertainty in branch lengths or node ages and adapt proposals during Markov chain Monte Carlo (MCMC). The conditional mean lengths and fixed-topology OLS fits in `tree_lengths.h` give point estimates. Sampling lengths would require a separate probability distribution.

Empirical topology entropy, effective topology counts and credible-set sizes describe diversity. Estimating the effective sample size of an MCMC chain also requires its temporal dependence. Assess which diagnostics help choose between one representative tree, several trees or repeated sampling for a given downstream calculation. Measure how the cost grows with sample size.

### Performance experiments

Library experiments and their saved measurements live in [tests/benchmarks](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks). An evaluation of a particular application fits alongside that program in [curupixa-apps](https://github.com/leomrtns/curupixa-apps). A comparison spanning several packages can become an independent study once another researcher can reproduce its tables from identified data, pinned software and documented commands. When that happens, link its archived release from the relevant method guide and keep small correctness cases in the library tests.

The [70S tree-distance study](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/branch-length-distances) checks H-distance, quartet weights and cophenetic endpoints on small trees against independent definitions and measures them on 24–500 genomes. Extend the study to gene families with paralogs and to changes in branch units and H-distance coefficients. Profile split assignment on distant trees. Compare exact large-tree algorithms for unweighted quartets and test how many sampled quartets distinguish near ties under length weighting.

The [tree appendix](tree-algorithms.md) records measurements of traversal, tree distances, reconciliation and taxon selection. Profile approximate subtree prune and regraft distance (dSPR) on independently generated 500-tip trees separately from pairs differing by few moves. Measure repeated allocation and computation for splits, taxon correspondence and assignment.

Test reusable buffers and fixed taxon orders for patristic distances. For traversal, compare a temporary view of a validated binary tree and inlined calls with the archived build using link-time optimisation. For MCMC, measure repeated traversals of one tree, rollback and likelihood updates on several independent datasets. Record hardware counters alongside elapsed time.

Test whether gene-family preparations can be reused across proposals. Estimate the cost of extending duplication, transfer and loss reconciliation to other starting lineages, hidden duplications and chains of transfers and losses. Investigate differences between dSPR estimates separately from agreement on Robinson–Foulds distances and reconciliation counts.
