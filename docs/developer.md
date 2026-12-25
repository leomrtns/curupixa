# Development and migration

[Capability map](README.md) · [Build and install](build-systems.md) · [Memory](#headers-and-memory-footprint) · [Python](#calling-curupixa-from-python-and-other-languages) · [Migration](#public-api-naming-and-migration) · [Roadmap](#development-roadmap)

The [repository instructions](https://github.com/leomrtns/curupixa/blob/main/AGENTS.md) describe maintenance conventions. To inspect every source and header dependency, run `python3 tools/dependency_graph.py` in a checkout and open `build/dependencies.svg`. The [component diagram](README.md#dependencies) shows the public entry points.

## Technical appendices

- [Subset selection methods](selection-methods.md) derives the objectives and exchange updates, explains the assumptions behind sampling and compares search costs.
- [Tree algorithms and performance](tree-algorithms.md) traces storage, rooting, distance, reconciliation and taxon selection decisions to their algorithms and measurements.
- [Parallelism and vectorisation](performance.md) compares serial calls, reusable batches, worker budgets and compiler optimisations, with timings and allocation counts.

## Library organisation

Curupixá builds a portable [general-purpose library](core.md#building-core), a runtime library and three domain libraries. Each source module belongs to one target. The CMake target `curupixa::curupixa` and pkg-config package `curupixa` select all enabled components.

| Component | CMake target | Library | Scope |
| --- | --- | --- | --- |
| Portable foundation | `curupixa::core` | `libcurupixa_core` | Numerics, statistics, random streams, hashing, containers, files, distances, assignment, graphs, clustering and subset selection. |
| Context runtime | `curupixa::runtime` | `libcurupixa_runtime` | Context logging, terminal formatting, allocation, context generators, index iterators, entropy and timers. |
| General phylogenetics | `curupixa::phylogenetics` | `libcurupixa_phylogenetics` | Trees, sequence data, likelihood, PCM, ASR, parsimony and shared comparison/reconciliation kernels. |
| Gene/species methods | `curupixa::gene_species` | `libcurupixa_gene_species` | Explicit copy-to-species correspondence, LCA reconciliation and paralogy-aware comparison interfaces. |
| Inference | `curupixa::inference` | `libcurupixa_inference` | Conditional-clade probability models, sampling, probability evaluation and caller-directed optimisation. |

Inference links Gene and species trees, which links General phylogenetics. General phylogenetics links Core and Runtime. Runtime also links Core. The [header diagram](README.md#dependencies) shows the corresponding includes under `include/curupixa`. In a full build `curupixa.h` includes `inference.h` and reaches all five components.

### Trees and biological interpretation

A tree records connectivity, optional names and optional lengths. Gene copies are ordinary distinct tips, so likelihood, parsimony, ancestral-state reconstruction and phylogenetic comparative methods can be applied to gene trees directly. An analysis requiring species membership receives that correspondence separately. No function attempts to infer whether a tree represents paralogs by inspecting its labels.

The storage root provides an orientation for traversal. Unrooted RF, split comparisons and quartet comparisons ignore that orientation. Rooted reconciliation and rooted conditional clade models use the supplied root. For unrooted trees the [conditional clade model](tree-distributions.md#conditional-clade-probabilities) orients every tree at the same reference tip. [Tanglegrams](tanglegrams.md) retain rooted subtree blocks and allow circular orders with a movable cut on unrooted sides. General tree storage accepts multifurcations, unary vertices and absent lengths; each algorithm documents the narrower conditions required by its mathematics. DTL and CCD1 require binary inputs after orientation. Likelihood requires branch parameters, whereas the topology comparisons ignore lengths.

### Shared distances without duplicate implementations

`splitset_distances.c` and `spr_distance.c` belong to general phylogenetics. `gene_species_distances.c` prepares comparable splitsets and calls those implementations. `crpx_gene_species_splitsets()` creates one pair of owned splitsets with a common gene-copy bit order. Repeated species leaf IDs expand a species into its gene copies; absent species add no bits. Callers can retain the splitsets and use `crpx_splitset_compare()` or `crpx_splitset_spr_distance()` repeatedly without remapping the original trees. Rebuild the affected splitset after topology or correspondence changes.

These distances assume a specified correspondence. Finding the correspondence that minimises RF or quartet distance for repeated labels requires a separate optimisation. [Paralogy-aware quartets](paralogs.md#paralogy-aware-quartet-objective) use equivalence classes defined by duplication and speciation tags.

### Existing functions by component

| Functions or headers | Component | Shared dependencies |
| --- | --- | --- |
| `numerics.h`, `ctmc.h`, `quasi_sequence.h`, `random_stream.h` | Core | Dense numerical methods, finite Markov chains and caller-owned streams. |
| `hashtable.h`, `global/hash_functions_generators.h`, `file_compression.h` | Core | Byte keys, integer mixers and streams with optional codecs. |
| `distance_matrix.h`, `assignment.h`, `graph.h`, `dendrogram.h` | Core | Packed distances, explicit costs and numbered observations. |
| [`diversity.h`](diversity.md), `neighbours.h` | Core | Distance callbacks, bit sets, similarity matrices, feature rows, positive semidefinite kernels and worker-owned random streams. |
| `global/global_variable.h`, `index_arrangement.h`, `quasi_random.h` | Runtime | Logging, generators and iterators with a context. |
| `tree.h`, `ancestry_index.h`, `topology_randomise.h`, `newick_space.h` | General phylogenetics | Status codes; topology workspaces and numerical primitives where needed. |
| `topology_distance.h`, `splitset_distances.h`, `spr_distance.h`, `quartet_distance.h`, `triplet_distance.h`, `tree_comparison.h`, `tanglegram.h`, `taxon_scores.h` | General phylogenetics | Tree connectivity, split/bit operations, assignment or ancestry primitives. |
| `alignment.h`, `character_data.h`, `length_grid.h`, `substitution_model.h`, `sequence_models.h`, `site_models.h`, `likelihood.h`, `character_analysis.h` | General phylogenetics | Data storage, mappings from observations to tips and caller-owned numerical workspaces. |
| `continuous_traits.h`, `reconstruction.h`, `parsimony.h` | General phylogenetics | Trees and the existing trait or discrete-state calculations. |
| `gaussian.h` (core), `phylogenetic_regression.h`, `trait_association.h` (phylogenetics) | Core or general phylogenetics as indicated | Covariance factors and Gaussian messages; tree preparation is separate from regression. |
| `sampling.h`, `stochastic_mapping.h` | General phylogenetics | Explicit random callbacks, tree builders and existing substitution generators. |
| `clock.h`, `particle_weights.h` | General phylogenetics | Tree/date conversion, existing random callbacks and allocation-free numerical weights. |
| `molecular_clock.h` | Inference | Tree traversals and the existing lognormal probability functions; no particle population. |
| `tree_prior.h` | Inference | General tree constructors, draws and comparison indices. |
| `dtl.h` | General phylogenetics | Explicit correspondence and prepared host-tree states; no inference dependency. |
| `reconciliation.h` | Gene/species methods | Trees and ancestry indices from general phylogenetics. |
| `taxon_map.h`, `gene_species_distances.h`, `paralog_quartets.h` | Gene/species methods | Exact label matching or explicit maps; shared split and dSPR functions. |
| `tree_distribution.h`, `tree_search.h`, `inference.h` | Inference | General trees, caller-owned state and the lower-level reconciliation kernel. |

The [comparative methods guide](traits.md) describes the shared scoring and reconstruction primitives, regression and association. The [sampling guide](priors.md#tree-priors) describes prior conditioning and the lower-level constructors. The [comparison and inference guide](paralogs.md#paralogy-aware-quartet-objective) describes the new function contracts and explicitly records the reference implementations and remaining algorithms. For numerical minimisation use `minimiser_simplex.h` in Core. Species-tree search is a higher-level client of an explicit objective.

### Repeated evaluations and ownership

Prepare immutable data separately from mutable worker storage. Different workers may share a prepared ancestry index, quartet index or conditional-clade model; they need independent mutable workspaces. Use [batches](parallelism.md) for an explicit thread budget per call or run scalar operations in an application pool. [Codec workers](files.md#codec-workers-and-memory) have separate per-stream limits.

Concurrent jobs can also share immutable character data, substitution models, read-only trees and prepared likelihood bindings. Each job needs its own numerical workspaces, random streams, output arrays and mutable result objects. Retaining a character-data reference is atomic; retaining a live reference does not allow mutation or destruction of an object another worker still uses. Tree edits, workspace reuse and release of the last ownership reference must wait for the affected jobs to finish.

Runtime contexts serialise their random-generator state and logger with separate locks. Retain a context before passing it to another thread, and use `crpx_logger_get_error()` and `crpx_logger_clear_error()` rather than reading or writing its public `error` field concurrently. Direct access to mutable context fields requires exclusive ownership. Independent streams give reproducible per-job draws regardless of scheduling; a shared context's draw order depends on scheduling.

Error handlers and the last reported status belong to the calling thread. Each application worker installs its own `crpx_status_set_handler()` binding and restores the previous binding before its callback data expires. A shared logging context may be used by those handlers through `crpx_logger_status_callback`; each worker must keep a live context reference. Callbacks run synchronously and may call library functions: recursive diagnostic delivery is suppressed, preserving the original reported error. Callback implementations must synchronise any shared application state they modify.

The [concurrency regression](https://github.com/leomrtns/curupixa/blob/main/tests/test_concurrency.c) compares serial and parallel likelihood evaluations including incremental sessions sharing a gamma table, sampled branch histories and determinantal draws from shared preparations. It also checks simultaneous batches with distinct calling-thread handlers, thread-local diagnostics, shared context lifetimes, generator replacement during draws, cached distance callbacks and cyclic callback rejection. Stochastic mapping uses the library's local-sign log-gamma implementation to avoid writes to libc's process-global `signgam`. Configure the process locale before starting workers. Concurrent changes with `setlocale()` can interfere with standard C character classification and formatted I/O.

`crpx_dli_reconcile()` is the prepared DL/ILS entry point. It returns independent optimum records and uses logical rootedness to select a supplied root or all edges. `crpx_dli_reconcile_all_roots()` uses the same recurrence and additionally retains every candidate in a borrowed `crpx_dli_root_scores` view; `best` contains the independent optima. `crpx_dli_get_root_mapping()` extracts any selected candidate's mapping. Structural validation allocates temporary arrays even when the workspace has spare capacity. The detailed fixed-root interface is retained for its lower-memory and per-node/full-species-lineage contracts.

The prepared likelihood interface retains tip mapping and traversal while recomputing downward partials on each evaluation. Optional incremental sessions in `likelihood_session.h` retain partials and support trial commit/rejection with `tree_edit.h`; see [repeated analyses](moves.md#optional-state-for-repeated-phylogenetic-analyses). Tree-search callbacks must refresh any topology-dependent snapshots when a trial changes the topology.

### Building components

```sh
cmake -S . -B build/shared -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/shared --parallel
ctest --test-dir build/shared --output-on-failure
```
For general phylogenetics alone, add `-DCURUPIXA_BUILD_GENE_SPECIES=OFF -DCURUPIXA_BUILD_INFERENCE=OFF`. Inference requires gene/species methods in this initial build hierarchy. CMake propagates link dependencies automatically:
```cmake
find_package(curupixa CONFIG REQUIRED)
target_link_libraries(my_program PRIVATE curupixa::phylogenetics)
```
Use `curupixa::gene_species`, `curupixa::inference` or `curupixa::curupixa` when those interfaces are needed. The pkg-config packages are `curupixa-core`, `curupixa-runtime`, `curupixa-phylogenetics`, `curupixa-gene-species`, `curupixa-inference` and the umbrella `curupixa`. Replace the former `-lcurupixa` with the flags from pkg-config or list component libraries in dependency order.

Use `curupixa::core` for [graphs, assignment and clustering](graphs.md). The [phylogenetic constructors](distances.md#distance-based-construction) turn Core merge rows into labelled trees. The [sequence-hashing guide](sequences.md#rolling-sequence-hashes) covers the additional split-rotation iterator and its shared integer mixer.

## Headers and memory footprint

Including a header declares functions. The executable’s references and linker options determine which shared libraries the loader maps. File-backed code pages can be shared across processes. Account separately for the arrays allocated by each worker, especially [dense branch-length fits](rooting.md#fitting-a-fixed-topology). [Single linkage from an MST](graphs.md#single-linkage-from-a-minimum-spanning-tree) can use linear working storage with a distance callback.

In the 0.5.0 Linux x86-64 Release build (GCC 14.2, default options), the shared objects occupied approximately 237 KiB for Core, 54 KiB for Runtime, 438 KiB for general phylogenetics, 49 KiB for gene and species trees and 66 KiB for inference. Together they occupied 845 KiB on disk, compared with 842 KiB in the 0.4.0 build. The main difference is which functions a client can use with Core alone.

The footprint measurements below include an earlier monolithic build. The [five component libraries](#library-organisation) have different file sizes and dependency mappings.

Analysis objects own their buffers. For example, a traversal workspace allocates arrays when the caller requests a traversal. The tree stores connectivity separately.

### Public dependency structure

Each public header includes the declarations it needs. Include guards permit repeated inclusion, and the dependency graph is acyclic.

For example, `reconciliation.h` includes `ancestry_index.h`, which includes `tree.h`, which includes standard types and `status.h`. `spr_distance.h` includes `splitset_distances.h`, which includes `tree.h` and `bipartition.h`. None of these paths imports likelihood, SVD, file compression or the global runtime. `context_types.h` provides the context forward declaration for RNG/hash declarations. Raw RNG, hash-generator and bit-operation headers now use only their required standard headers; their source files include implementation dependencies explicitly.

The installed headers include a generated configuration header. The optional check below compiles each header alone and included twice under C17 and C++17 with strict warnings. It also checks forward, reverse and seeded shuffled orders, missing includes and cycles.

```sh
python3 tests/check_headers.py build/package-prefix/include/curupixa
```

Python is needed for this check. CMake can configure, build and run the C regression suite directly.

### Static and shared linking

The default static archive contains one object member per source module. The linker selects members needed to resolve the application's symbols. A tree-only program does not link likelihood, reconciliation, SPR, SVD or GFF3 objects merely because it includes the umbrella. Selection has **source-module granularity**: requesting one function may bring other functions from that same object. This is the normal [GNU linker archive behaviour](https://www.sourceware.org/binutils/docs/ld/Options.html).

The earlier shared build placed the available code and data in one shared object. Linux maps the file into virtual memory; resident memory depends on which pages have been accessed. File size, mapped virtual size, resident size and private dirty pages measure different things. Dependencies such as libm and optionally enabled compression libraries have their own mappings. Curupixa has no library-load constructor that creates trees, random contexts or analysis workspaces. The dynamic loader still uses memory for mappings, relocations and its own bookkeeping.

Static builds already avoid unused algorithm modules. A downstream toolchain can additionally enable function/data sections and linker garbage collection when reducing within-module code matters. Such flags are platform-specific and remain under downstream control. The five targets let a client choose its highest required component.

### Trait-API update measurement

The branchtraits-driven additions retain the 12-byte node layout and add one 64-bit topology generation per tree. The default Release shared library now measures 381,760 bytes on disk (about 373 KiB), mapping 336 KiB virtual, 120 KiB resident and 8 KiB private dirty immediately after loading in the measured process. These figures exclude optional codec libraries and other process dependencies.

Tree-only static clients have identical text/data/bss figures of 22,572/712/8 bytes whether they include `tree.h` or the umbrella. Their executable files differ by eight bytes of file metadata (35,320/35,328 bytes). Neither includes likelihood, ASR, Brownian, PIC or reconciliation symbols. New tree primitives increase the linked tree object, while the optional analysis modules remain absent. The earlier measurements below record the pre-trait-API baseline.

The allocation-instrumented 100-rate test records zero allocation/mapping/validation calls with an already warmed prepared binding. The ordinary repeated one-off interface records 1,000/100/100 respectively under the tested static build. These count library call sites rather than arbitrary loader/libm internals, and measure setup work rather than guaranteeing a machine-independent timing speedup. The prepared path pays its snapshot/preparation cost once; one-off callers do not allocate a snapshot.

### Measured earlier footprint

On Linux x86-64, GCC 13.3.0, Release `-O3 -DNDEBUG`, default hardware options and optional codecs disabled, on 7 November 2026:

| Measurement | Value |
| --- | --- |
| Unstripped shared-library file | 345,624 bytes (about 338 KiB) |
| `.text` section | 199,921 bytes |
| Read-only `.rodata` | 17,360 bytes |
| `.data` / `.bss` | 8 / 8 bytes, excluding relocation/dynamic-loader sections |
| Library mappings immediately after `ctypes.CDLL(..., RTLD_NOW)` | 308 KiB virtual; 120 KiB resident; 8 KiB private dirty |
| Static tree-constructor/destructor client, individual header | 30,752-byte executable; text/data/bss 17,540/704/8 bytes |
| Same static client, umbrella header | Identical executable size and text/data/bss; unused algorithm symbols absent |

The figures from `size -A` and `/proc/self/smaps` cover the shared object before construction of any analysis objects. They exclude Python, libm and loader bookkeeping. Compiler settings, instrumentation, optional dependencies, loader policy and page use affect the measured sizes.

### Where working memory grows

| Object or calculation | Storage driver |
| --- | --- |
| Tree connectivity | 12 bytes per allocated node on the tested ABI; optional labels and lengths have separate allocations. |
| Tree traversal/sister/depth/update workspace | Only arrays requested by flags; capacity reused until freed. |
| Ancestry snapshot | $O(S\log S)$ indices, immutable and shareable across gene-family workers. |
| All-root DLI reconciliation | Prepared species arrays plus $O(G)$ worker capacity, retained for reuse. The optional complete candidate vector is borrowed from that workspace; no per-call owned result is allocated. |
| Split extraction | $O(V\lceil T/64\rceil)$ descendant bitsets. |
| RF-only split comparison | Hash matching of split words, without the assignment matrix. |
| Assignment / greedy dSPR | Quadratic scalar cost matrix; dSPR additionally retains linear lists of split bitsets. No all-pairs disagreement bitsets. |
| Likelihood and parsimony | Character data, model and per-worker partial buffers; see [character analysis](characters.md#likelihood-and-parsimony) for streaming and stored-partial options. |
| Dendrogram | $n-1$ merge records. Direct linkage and NJ use quadratic scratch space. Dense Prim followed by single linkage uses linear scratch space. |
| OLS and NNLS branch lengths | One packed input matrix and two dense arrays of $T(T-1)E/2$ doubles per fit for $E$ distinct splits. |
| Dense SVD, packed distances, NJ/BioNJ and collections | Explicit dense/packed matrices or owned trees, constructed only on request. |

For MPI, each rank owns ordinary local objects. Within a process, workers can share immutable data/models/ancestry snapshots, and use separate mutable workspaces. Reused capacities stay allocated intentionally; `crpx_spr_workspace_clear()` releases its large buffers, and destructors release all object-owned arrays. Storage-size getters include retained capacity while excluding allocator overhead. Callers control how many simultaneous analyses exist.

## Calling Curupixa from Python and other languages

Use `ctypes`, CFFI or a compiled extension to call the exported C functions. The example below uses `ctypes` and a shared build.

### Build shared libraries

```sh
cmake -S . -B build/shared -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/shared --parallel
python3 examples/python_api.py build/shared
```
The [ctypes example](https://github.com/leomrtns/curupixa/blob/main/examples/python_api.py) loads Core and all three domain libraries, constructs trees, maps two gene copies to one species and evaluates a conditional-clade tree probability. It declares every function signature before calling C. On Linux the files are named `libcurupixa_core.so`, `libcurupixa_phylogenetics.so`, `libcurupixa_gene_species.so` and `libcurupixa_inference.so`; macOS shared-library names end in `.dylib`. The build records the libraries' dependencies so that the upper libraries can find the lower ones. For installed packages, the system loader must also be able to find their installation directory.

### Declare types and check errors

With `ctypes`, use `c_void_p` for a pointer to an opaque object, `c_size_t` for `size_t`, and `c_uint32` for a node ID. A pointer returned through an output argument needs `byref()`. Set `argtypes` and `restype` before calling a function; Python's default integer return type cannot safely represent a pointer.

Most calculation functions return `CRPX_OK` (zero) on success. Otherwise, `crpx_status_string()` gives an error description that your wrapper can turn into an exception. Some numerical results can legitimately be negative infinity, for example the log probability of an unsupported tree in the conditional-clade model. Follow the individual function's documented contract rather than interpreting every non-finite value as a failed call.

### Release memory and retain inputs

An object created by `crpx_tree_new()` or `crpx_tree_from_newick()` must eventually be released with `crpx_tree_free()`. Use the corresponding destructor for each other object type. Do not release Curupixa memory through Python's allocator. Put destruction in `finally`, or write a wrapper class with an explicit `close()` method and context-manager support.

Some accessors return a view of arrays that belong to a workspace. Copy these arrays into Python if they must survive another evaluation or destruction of that workspace. Keep Python arrays and callbacks alive for as long as C may use them. In particular, a tree sampler's callback must remain alive throughout the sampling call. The individual headers state whether an input is copied or retained.

### Repeat calculations and use threads

A workspace is an object storing temporary arrays for a calculation. Create it once, reuse it for successive evaluations and destroy it when finished. Prepared indices can similarly avoid repeating tree setup. These are separate from the input tree, so constructing a tree alone does not allocate reconciliation or likelihood arrays.

Use a different mutable workspace for each simultaneous calculation. Share a read-only model or index only where its interface allows this. Python's `ctypes.CDLL` calls can release the interpreter lock, so the Python interpreter does not protect a shared C workspace from concurrent access. Pass serial options to batches in a Python worker pool. For a single call from Python, a typed C batch can use several workers internally and deliver its status on the calling thread.

## Migration coverage

When porting from biomcmc-lib, check types, ownership and failure handling for each call. The table groups replacements by header. [The symbol inventory](https://github.com/leomrtns/curupixa/blob/main/docs/api-migration.csv) lists every parsed function declaration from the legacy public headers and identifies direct name successors separately from interfaces that need manual migration.

The [comparative methods](traits.md) and [tree sampling](priors.md#tree-priors) guides describe additions beyond this legacy inventory.

### Object and error conventions

Analysis objects use constructors returning `crpx_status`; their outputs become `NULL` on failure. Small results expose their fields directly, while larger prepared objects have dedicated interfaces. Each object owns its allocations. New code avoids implicit reference counts and process-global errors. Callers can inspect `crpx_status_string()` and choose whether to retry, propagate, log or stop. Pure numerical distribution functions return `NAN` for invalid parameters; IEEE infinity remains a valid mathematical endpoint.

Read-only objects can be shared where the corresponding header permits it. Tree/alignment/hash mutations require exclusive access. Analysis workspaces and random streams belong to one worker at a time. The lazy distance generator serialises cache changes and callback execution explicitly; separate generators permit independent concurrent callbacks.

### Header coverage

| biomcmc-lib header | Curupixa interface | Implemented capability and remaining difference |
| --- | --- | --- |
| `alignment.h` | `alignment.h` | Owned FASTA/basic NEXUS alignments; names, patterns, site mappings, DNA ambiguity, tip vectors and p/JC69/K2P distances. The accepted NEXUS subset is documented in the header; format-specific legacy helpers do not have aliases. |
| `argtable3.h` | — | Link the third-party command-line parser separately. |
| `bipartition.h` | `bipartition.h` | Checked dynamic bitsets, logical operations, complements, cardinalities, containment, split equivalence/compatibility and canonicalisation. Ownership is independent; padding bits stay zero. |
| `char_vector.h` | `char_vector.h`, `alignment.h`, `file_compression.h` | Owned strings, resize/set/append/select/sort/deduplicate/find. Sequence parsing and file operations belong to separate objects. Fixed-size storage and borrowed writable/refcounted legacy representations are replaced. |
| `clustering_goptics.h` | `clustering_goptics.h` | OPTICS ordering, core/reachability/predecessor arrays and DBSCAN extraction. Uses O(n) working arrays and O(n²) distance queries, rather than an explicit neighbourhood graph. |
| `constant_random_lists.h` | `global/internal_random_constants.h`, private probability constants | Required numerical/hash constants remain internal. Mutable constant-table globals are not a new public API. |
| `distance_generator.h` | `distance_generator.h` | Multi-component symmetric callbacks, optional lazy caching, reset and callback replacement. Each query selects its component explicitly. Failed callbacks do not populate the cache. |
| `distance_matrix.h` | `distance_matrix.h` | Packed symmetric distances and independent species summaries containing means, minima and counts. Overloaded lower/upper triangles become explicit accessors. |
| `empirical_frequency.h` | `empirical_frequency.h` | Typed integer/double index rankings, weighted integer histograms, merging, modes and ranges. Frequencies use checked `uint64_t`; values use `int64_t`. |
| `file_compression.h` | `file_compression.h` | Opaque raw/gzip/bzip2/XZ/Zstandard streams, magic detection, writes and dynamic lines. Optional compression backends remain separate build choices. No shell decompression or process termination. |
| `fortune_cookies.h` | — | Random prose/printing helpers remain outside the phylogenetic API migration. |
| `genetree.h` | `tree.h`, `reconciliation.h`, `spr_distance.h`, `taxon_map.h` | Compose independently owned trees, fixed/all-root reconciliations and mapped RF/hdist/dSPR. Exact whole-name or delimited-field mapping replaces substring guessing. Per-objective root minima can identify different edges. |
| `gff3_format.h` | `gff3_format.h` | Owned GFF3 features, attributes, sequence regions, embedded FASTA and accessors. Coordinates use checked zero-based half-open intervals. See the header for semantic-validation limits. |
| `hashfunctions.h` | `global/hash_functions.h`, `global/hash_functions_generators.h` | Curupixa's existing explicitly seeded hashing family remains available. Byte reads avoid unaligned typed dereferences. Algorithm variants and names differ from biomcmc; hash values are not a cross-library persistence format. |
| `hashtable.h` | `hashtable.h` | Owned byte/string-key maps with deterministic explicit seeds and `uint64_t` values. General byte keys replace specialised legacy string/bipartition wrappers. |
| `hll.h` | `hll.h` | Owned HyperLogLog sketches, insertion, estimate, reset and compatible merges. Inputs must use a consistent hash/seed policy. |
| `kmerhash.h` | `kmerhash.h` | Explicit canonical DNA k-mer iteration for k=1..32, with positions, forward/reverse encodings and seeded hashes. Legacy multi-hash parameter structs and heuristic comparison helpers are not implemented. |
| `likelihood.h` | `likelihood.h`, `substitution_model.h`, `character_analysis.h`, `site_models.h` | Fixed and discretised lengths, independent gamma, exponential and discrete integration, arbitrary generators through 512 states, branch models, site mixtures and ascertainment. The [character guide](characters.md) describes the analytic models, pruning, derivatives and partials. |
| `lowlevel.h` | `global/lowlevel.h`, `lowlevel_algorithms.h`, `status.h` | Recoverable allocation/logging/context handling, checked rectangular minimum-cost assignment, edit distance and string helpers, plus the object status API. Logging configuration is separate from object result status. |
| `newick_space.h` | `newick_space.h`, `tree.h` | Owned weighted tree collections, multi-Newick append, file read/write, cloning and rooted/unrooted topological compaction. Streaming Newick and common NEXUS TREES/TRANSLATE/TREE/UTREE input are supported, including nested comments and quoted labels. |
| `nexus_common.h` | `nexus_common.h`, `alignment.h`, `tree.h` | Nested comment/quote handling, the documented alignment NEXUS subset and iterative Newick parsing. Unrelated low-level parser entry points are consolidated. |
| `parsimony.h` | `parsimony.h`, `character_analysis.h` | Checked equal-cost Sankoff over 64-bit masks, plus a common arbitrary-state data interface and general directed cost matrices. Hard polytomies and ambiguity are supported; proposal caches remain separate. |
| `phylogeny.h` | `character_data.h`, `substitution_model.h`, `likelihood.h` | Immutable character data/models and reusable worker-owned numerical buffers replace monolithic phylogeny state. No cyclic proposal ownership is retained; each evaluation rebuilds edge kernels and partials. |
| `prob_distribution.h` | `prob_distribution.h` | Normal/lognormal/gamma/Poisson/truncated exponential density, CDF and quantiles; gamma categories; explicit-stream sampling; Walker alias sampling; stable log-space operations. Includes fixes described below. |
| `prob_distribution_aux.h` | Private functions inside `prob_distribution.c` | The replacement numerical kernels and coefficient tables are private; [current provenance](probability.md#probability-kernels-and-provenance) records their sources. Their former low-level declarations are not installed as public entry points. |
| `quickselect_quantile.h` | `quickselect_quantile.h` | In-place order statistics and input-preserving scalar/vector quantiles. Bounds/NaNs are checked. The documented legacy `floor(n*p)` order-statistic convention is retained, without interpolation. |
| `random_number.h` | `global/random_number.h` | Synchronised context draws plus reproducible caller-owned `(seed,stream_id)` streams. Stream assignment is explicit for MPI ranks and arbitrary threading systems. |
| `random_number_gen.h` | `global/random_number_generators.h` | Existing curupixa generator family with object-carried state. Algorithm names/state layouts differ; sequences are not promised to match biomcmc. |
| `read_newick_trees.h` | `tree.h`, `newick_space.h` | Iterative Newick parsing/writing with node IDs, polytomies, comments and quoted labels. No conversion through pointer-heavy intermediate node structs. |
| `reconciliation.h` | `reconciliation.h` | Explicit-map, fixed-root binary LCA reconciliation with duplication/loss/extra-lineage results. The same header now provides prepared fixed/all-root DL/ILS, complete root vectors and optional mappings. `ancestry_index.h` provides generic immutable LCA snapshots. |
| `rolling_hash.h` | `rolling_hash.h` | Object-owned rolling hash state for arbitrary bytes. Explicit windows/seeds replace legacy implicit state and DNA-specific conventions. |
| `splitset_distances.h` | `splitset_distances.h`, `lowlevel_algorithms.h` | Independent splitsets, exact RF and minimum-assignment h-distance with gene-copy-expanded species leaf mapping. Unmatched splits receive a positive smaller-side cost. `spr_distance.h` adds the historical greedy dSPR and zero-dummy hdist convention; exact SPR remains a gap. |
| `suffix_tree.h` | `suffix_tree.h` | Owned suffix-array/LCP index with byte-oriented search, including embedded zeros. It replaces the suffix-tree node representation; construction/query complexity differs. |
| `svd.h` | `svd.h` | Owned contiguous dense matrices and validated CSC matrices; conversion/transpose/matvec; thin/truncated SVD and reconstruction. The local scaled Jacobi backend materialises sparse input. Sparse LAS2, SVDLIBC file formats and BLAS/printing helpers are not preserved. |
| `topology_common.h` | `tree.h`, `topology_distance.h` | Stable IDs, compact connectivity, labels/lengths, clone/validation, traversals, ancestry/LCA, reroot and optional analysis workspaces. Monolithic exposed node fields have explicit accessors. |
| `topology_distance.h` | `topology_distance.h` | Ancestry/LCA, patristic queries/matrix and exact rooted/unrooted RF with unique shared leaf labels. `tree_comparison.h` provides prepared path differences and `tree_lengths.h` provides normalisation and fixed-topology least squares. Descendant-leaf vectors and general negative-length correction lack direct successors. |
| `topology_randomise.h` | `topology_randomise.h`, `tree.h` | Explicit-random-source binary construction and NNI/SPR operations, with stated proposal distributions and branch-length policy. Unrooted topology proposals use directed edges. Legacy weighted, short and subtree-restricted SPR laws and quasi-random construction lack direct successors. |
| `topology_space.h` | `newick_space.h` partially | Integer-weighted collections, RF compaction, NEXUS translations, burn-in/thinning selection, merge and frequencies exist. Consensus/support and credible sets are provided by `tree_summary.h` and `tree_representatives.h`; analyses accept optional real weighting factors. Collection multiplicities remain integers. |
| `upgma.h` | `upgma.h` | UPGMA, single linkage, neighbour joining and BioNJ, preserving read-only input and reporting failure. Negative NJ limbs have an explicit caller-selected policy. |

`biomcmc.h` becomes `curupixa.h`; `_header.h` is a source-file template. Neither contains independent object functionality. For MAST and KAST use [tree_representatives.h](summaries.md#mast-and-kast).

### Intentional API and behaviour changes

- Trees use `uint32_t` node IDs and three 32-bit connectivity indices per node (parent/first-child/next-sibling). Optional labels, branch lengths, traversal/depth/sister/update arrays have separate allocations. Tree mutations increment a revision; callers refresh each analysis workspace before using its derived arrays.
- New constructors return status plus an output pointer. New objects have explicit `free()` functions. They do not increment the context's reference counter. Borrowed views remain read-only and their lifetime is documented per header.
- Statistical rankings break ties by original index. Histogram mode ties select the smallest value, whereas biomcmc's decreasing sort favoured the larger value. Histograms report arithmetic overflow and accept an empty sample; querying its mode returns `NOT_FOUND`.
- OPTICS counts the query point in `min_points`, includes neighbours at exactly epsilon and supports `min_points=1`. Core/reachability arrays are indexed by original sample, while `order` maps ordering position to sample. Undefined distances remain `INFINITY`; noise/predecessor absence use `SIZE_MAX`.
- Distance components are explicit query arguments. Invalid component IDs return an error instead of wrapping with modulo. Distance callbacks return a status; incomplete/non-finite results are rejected and never cached.
- Poisson CDF log output now computes the log of the upper gamma tail. Legacy code subtracted a log probability from one. Poisson quantile search uses ordinary CDF values consistently and has a bounded representable mean (`lambda <= 2^52`). Extreme log tails such as `P(X=0 | lambda=1000)` remain representable as `-1000`.
- NaN argument checks use `isnan()`. The legacy `x == NaN` comparisons never detected NaNs. Standard C17 `log1p()`, `expm1()` and `tgamma()` replace redundant implementations; the log-gamma implementation avoids shared `signgam` state.
- Gamma and Poisson samplers carry no writable static caches. The gamma sampler uses local Marsaglia–Tsang proposals. Explicit streams reproduce their own sequence; they do not promise biomcmc sequences or mathematically disjoint substreams.
- General split assignment pads unequal split counts with the smaller-side bit count, giving unmatched splits a positive penalty. The separate `spr_distance.h` interface retains the legacy zero dummy penalty inside its heuristic and labels that convention explicitly. It corrects the skipped single-pair assignment; estimates can differ under equal-cost ties. See [cladistic distances](paralogs.md#mapped-tree-distances).
- The dense SVD backend reports `CONVERGENCE` when the sweep budget is exhausted, and `OVERFLOW` for unrepresentable singular values. It uses local workspaces and sorted thin factors. Its O(rows*columns) materialisation makes it a different scalability choice from legacy sparse LAS2.
- Compression availability is checked before creating output. Unsupported codecs return `UNSUPPORTED`; raw I/O remains available without optional dependencies.

### Likelihood implementation

The [common character-analysis guide](characters.md#likelihood-and-parsimony) describes fixed-edge and sitewise exponential likelihoods and matching parsimony calls. The [reference audit](characters.md#likelihood-reference-audit) distinguishes the implemented per-site prior from an alignment-wide shared-edge marginal. The [likelihood design](characters.md#likelihood-design) documents complexity and the specialised analytic and general four-state kernels.

### Guenomu and genefam-dist algorithms

See the [dSPR and hdist conventions](distances.md#greedy-dspr-and-hdist-conventions), [mapped distances](paralogs.md#mapped-tree-distances) and [reconciliation recurrence](reconciliation.md#recurrence-and-lineage-identity). The prepared evaluator uses Euler-tour range minima by default. Callers with a binary-lifting ancestry index can reuse it. Supply the loss scope and read the root of each optimum separately. The [footprint guide](#headers-and-memory-footprint) describes header dependencies and loading.

For guenomu branch integration, site patterns and phylogeny buffers, see [character models and likelihoods](characters.md#likelihood-and-parsimony) and the [reference likelihood audit](characters.md#likelihood-reference-audit). For tree collections and indexed deduplication see [trees](trees.md). Use [general phylogenetics](summaries.md) for consensus, support and credible sets and [inference](tree-distributions.md) for fitted distributions.

For an MCMC implementation, use the [proposal probabilities](moves.md#proposal-representations-and-exact-reverse-accounting) to calculate the Hastings ratio. Keep the control parser, posterior hierarchy, chain state and checkpoints in the application.

### Trait-analysis additions

See [trees](trees.md) for stable IDs, construction and validation, [discrete characters](characters.md) for prepared likelihoods and [reconstruction](traits.md) for marginal ASR and Sankoff assignments. `continuous_traits.h` adds linear-memory PIC and Brownian ML, with ancestral marginals allocated only on request. These additions leave the score-only interfaces and compact node layout intact.

## Public API naming and migration

### Parallel execution and random streams

The [batch APIs](parallelism.md) add optional entry points. Existing scalar calls and public object layouts remain compatible. For a static OpenMP build, downstream programs need the [OpenMP runtime link](build-systems.md#optional-parallel-execution). The serial build keeps the same link requirements. File workers require explicit [stream options](files.md#codec-workers-and-memory).

Initialise every random stream before use. The four-word xoshiro256++ sequence is unchanged for seeded streams. Restoring an all-zero stream now produces an argument error on use. The [SplitMix normal and gamma routines](probability.md#random-streams-and-reproducibility) fix the order of successive uniforms. Floating-point output can change on builds that previously chose the opposite order.

### Tanglegram search update

The tanglegram constructors and result layout remain available. `crpx_tanglegram_optimise()` and AUTO now use alternating local search. For the former search pass `CRPX_TANGLEGRAM_CERTIFY` to `crpx_tanglegram_search()`. A zero budget permits exhaustive search only in that mode. Use `crpx_tanglegram_score()` for the supplied order. Logically unrooted inputs now permit circular leaf orders. A positive budget counts the initial order, whole passes and search bounds. Recheck limits designed for individual swaps. Tied solutions and heuristic scores can change. See [search modes](tanglegrams.md#optimising-the-orders) and [measurements](tanglegrams.md#benchmark).

### Moving to 0.6.0

Rebuild clients using General phylogenetics, Gene and species trees or Inference. Their shared-library ABI advances to 3 because of public structure and function changes. Core retains ABI 0 and Runtime retains ABI 2. The existing build targets, umbrella headers, tree layout and logical rooting conventions remain available. Use a clean installation prefix to avoid obsolete headers.

| Previous API | Replacement |
| --- | --- |
| `crpx_species_split_project()`, `crpx_species_splits_project()` | [`crpx_species_edge_projection()` and `crpx_species_splitset_projection()`](paralogs.md#species-splits). Drop the shared-species policy. Use `crpx_species_projection`, its shared `present` mask and each row’s `side`. Free with `crpx_species_projection_free()`. |
| `amalgamation.h`, `treespace_sampling.h` | Include [`tree_distribution.h`](tree-distributions.md) or `inference.h`. One `crpx_tree_summary` owns the observations, marginal weights and binary divisions. Free with `crpx_tree_summary_free()`. |
| `crpx_treespace_distribution_new()` | `crpx_tree_summary_new()` for linear factors or `crpx_tree_summary_new_from_log_factors()` for logs. Query `crpx_tree_summary_entries()`, `crpx_tree_summary_is_rooted()` and `crpx_tree_summary_has_ccp()`. |
| `crpx_amalgamation_new()`, `crpx_amalgamation_new_weighted()` | `crpx_tree_summary_new_from_mapped_trees()` takes multiplicities and weights in adjacent arguments. Set at least one to NULL. It accepts unrooted and unresolved trees. Check `crpx_tree_summary_has_ccp()` before using CCP. |
| `crpx_amalgamation_clade_*`, `crpx_amalgamation_split*` | `crpx_tree_summary_component()` and `crpx_tree_summary_division()`. Use `crpx_tree_summary_component_count()`, `crpx_tree_summary_taxa()`, `crpx_tree_summary_sample_count()` and `crpx_tree_summary_total_weight()` for totals. |
| `crpx_treespace_distribution_*` sampling and evaluation | `crpx_tree_distribution_sample()`, `crpx_tree_distribution_log_probability()` and `crpx_tree_distribution_entry_probability()`. Use `CRPX_TREE_SAMPLE_*`, `crpx_tree_sample_mode` and `crpx_tree_sampling_options_init()`. |
| `crpx_amalgamation_sample()`, `crpx_amalgamation_log_probability()` | Use `CRPX_TREE_SAMPLE_CCP` for draws. For repeated mapped scoring use `crpx_tree_ccp_log_probability_oriented()` with `crpx_tree_ccp_workspace_*`. Generated combinations follow the same factorisation. The order of random draws can change. |
| `CRPX_SUMMARY_MAJORITY` | Choose `CRPX_SUMMARY_EXTENDED` explicitly. Enum value zero is invalid. To reproduce a majority-only tree from complete observations, assemble the features with support strictly above 0.5. |
| `crpx_representative_options` | Zero-initialise all fields, then set [`medoid_distance`](summaries.md#medoids-and-distance-choice). Select `CRPX_MEDOID_RF` to retain RF without a warning. |
| `masses[i]`, `covered_mass` | Use `scores[i]` for the [method-specific count or frequency](summaries.md#sets-of-trees) and `coverage` for the combined relative frequency. MAPminer has overlapping groups and sets coverage to NaN. |
| `leading_mass`, `retained_mass` in summary diagnostics | `leading_frequency`, `coverage`. The credible-set threshold is cumulative coverage. The MAPminer threshold applies to one topology. |

The additional [linkages](graphs.md#additional-linkage-rules) and [Zstandard format](files.md#compressed-streams) extend public enums. Update exhaustive switches when recompiling. Clean end of input from `crpx_file_getline()` still returns NOT_FOUND and now leaves the thread's last error and callback untouched. Check read status directly.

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

Core retains ABI 0 and adds entry points. Runtime and general phylogenetics move exported functions to other libraries. Their shared-library ABI and the two dependent libraries advance together to 2 so an installation can keep the previous set alongside them.

### Moving to 0.4.0

Version 0.4.0 makes the prepared reconciliation interfaces the primary APIs. Runtime, phylogenetics, gene/species and inference shared-library ABI versions advance to 1; core retains ABI 0. Recompile downstream consumers and update removed names/signatures below. CMake package-version compatibility follows the minor release while the project is below 1.0. The tree structs' opacity, rootedness flags and CMake target names are unchanged.

| Operation | Naming rule and current examples |
| --- | --- |
| Create/destroy | Matching `*_new()` / `*_free()`; `*_clear()` releases reusable workspace capacity. Source conversions can name their input, such as `*_new_from_index()` or `tree_from_newick()`. |
| Evaluate/score | Compute a value for the supplied tree/model parameters: likelihood evaluation or parsimony scoring. Model-defined latent-state optimisation can be part of that score; these calls do not search alternative input topologies. |
| Search/optimise | State what changes: NNI topology search or tanglegram child-order optimisation. Budgets, local/global guarantees and tie rules are explicit. |
| Reconcile | `crpx_dli_reconcile()` and `crpx_dtl_reconcile()` produce scenario/count results. The gene's logical flag selects fixed-root or root search; both use the same policy. The explicit DLI `*_all_roots()` operation deliberately overrides that choice with a warning. |
| Retrieve mappings | `crpx_dli_get_mapping()` / `crpx_dtl_get_mapping()` copy the selected scenario into caller storage. Detailed-result noun accessors return borrowed arrays; their ownership differs explicitly. |
| Partition/probability | `crpx_dtl_log_partition()` evaluates a fixed rooted gene; it never selects a new root. `crpx_dtl_minimum_cost_history_log_probability()` names exactly which history probability it reports. |

The table maps the former entry points to their replacements. Historical benchmark sources retain the names used at the measured revisions.

| Removed/renamed interface | Replacement / caller change |
| --- | --- |
| `crpx_global_init()` / `crpx_global_finalise()` | `crpx_global_new()` / `crpx_global_free()`; these allocate a context and release an ownership reference. In-place initialisers elsewhere retain `*_init()`. |
| `crpx_dli_evaluate()` | `crpx_dli_reconcile()`, same arguments/result contract. |
| `crpx_dli_mapping()` | `crpx_dli_get_mapping()`. |
| `crpx_reconcile_lca()` and `crpx_reconciliation_*` | `crpx_dli_reconcile_detailed()` and `crpx_dli_details_*`; result type `crpx_dli_details`. Retained for detailed arrays and lower one-off memory. |
| `reconciliation_roots.h` | Include `reconciliation.h` or the gene/species umbrella. The separate slower all-root implementation is removed. |
| `crpx_reconcile_all_roots()` / `crpx_reconcile_all_roots_into()` | `crpx_dli_reconcile_all_roots()`; prepare `crpx_dli_species` and `crpx_dli_workspace` once. The result is borrowed; never free it. |
| A caller-owned ancestry index passed to all-root reconciliation | Create a DLI preparation with `crpx_dli_species_new_from_index()` if sharing that index is useful; the index must outlive the preparation. Otherwise use `crpx_dli_species_new()` for an independent RMQ snapshot. |
| `crpx_reconciliation_workspace_*` | `crpx_dli_workspace_*`. |
| `crpx_root_reconciliation_score` / `crpx_root_reconciliations` | `crpx_dli_root_score` / `crpx_dli_root_scores`; use `view->scores`, `view->count`, `view->best`. Candidate roots are identified by endpoints; do not rely on old row indices. |
| `crpx_root_reconciliations_scores/minima/free()` | Read the borrowed view; optimum records are in `best`. Copy records if they must outlive the next call. There is no owned-result free operation for this view. Singleton endpoint convention is now `(tip,NONE)`. |
| `crpx_reconciliation_root_mapping()` | `crpx_dli_get_root_mapping()` with the selected edge endpoints. |
| `CRPX_RECONCILE_*` / `crpx_reconciliation_scope` | `CRPX_DLI_*` / `crpx_dli_loss_scope`. |
| `crpx_dtl_optimise()` / `crpx_dtl_optimum` | `crpx_dtl_reconcile()` / `crpx_dtl_result`. |
| `crpx_dtl_optimiser_*` | `crpx_dtl_workspace_*`; one workspace also supports the separate log-partition call. |
| `crpx_dtl_evaluate(...MINIMUM_COST...)` | `crpx_dtl_reconcile()`; obtain cost and event counts from its result. The redundant slower minimum-cost recurrence has been deleted. |
| `crpx_dtl_evaluate(...LOG_PARTITION...)` | `crpx_dtl_log_partition()` without a mode argument. The finite-history sum capability remains. |
| `crpx_dtl_traceback()` / `crpx_dtl_optimum_mapping()` | `crpx_dtl_get_mapping(workspace, mapping, capacity, counts_or_NULL)`. |
| `crpx_dtl_optimum_mapping_size()` | `crpx_dtl_mapping_size()`. |
| `crpx_dtl_minimum_log_probability()` | `crpx_dtl_minimum_cost_history_log_probability()`; same fixed-root conditional-history calculation. |
| `crpx_random_normal_fast()` | `crpx_random_normal_polar32()`; same 32-bit-coordinate polar law and random-word consumption, with an explicit precision name. The default `crpx_random_normal()` retains 53-bit uniform coordinates. |
| `crpx_index_permutation_swap_no_checks()` | `crpx_index_permutation_swap_unchecked()`; caller still validates bounds first. |
| `crpx_quasi_random_*_checked()` and void wrappers | One status-returning operation family, with context logging retained. |
| `crpx_quasi_random_reset*()` | `crpx_quasi_random_randomise()` explicitly draws new slopes and resets the point/iteration; it is not a deterministic rewind. |
| `crpx_quasi_random_next_korobov*()` | `crpx_quasi_random_next_additive()`; the implementation draws independent slopes, not structured Korobov generator powers. |
| `crpx_quasi_random_next_halton*()` / `*_halton_original*()` | `crpx_quasi_random_next_reverse_halton()` / `crpx_quasi_random_next_halton_reversed_coordinates()` distinguish digit and coordinate reversal; sample laws are unchanged. Exposed `ko` field is now `slopes`. |
| `new_crpx_quasi_random()` / `del_crpx_quasi_random()` | `crpx_quasi_random_new()` / `crpx_quasi_random_free()`. |
| `del_crpx_index_permutation()` / `del_crpx_index_combination()` | `crpx_index_permutation_free()` / `crpx_index_combination_free()`. |

To obtain just the independent minima, call `crpx_dli_reconcile()`. If you need every candidate, copy the borrowed vector before reusing the workspace. The [gene/species example](https://github.com/leomrtns/curupixa/blob/main/examples/gene_species_distances.c) demonstrates that path.

## Development roadmap

Compare [Core subset selection](diversity.md) and [landmarks](graphs.md#nearest-neighbours-and-landmarks) with external references in genefam-dist, length-stratified anchors in Cumaru and tree-specific phylogenetic diversity. Assess multiple starts and projection choices on Itauba data. Evaluate canopy clustering, Kohonen maps and landmark multidimensional scaling for large tree samples. Measure representation error against full distances. Test whether subsampling preserves rare modes and the rankings of representative trees.

Investigate whether the contribution of each reference tip to unrooted cophenetic distances can inform rogue taxon rankings or diversity selection.

Compare direct NJ*/BioNJ* reconstruction of incomplete matrices with masked-pair imputation and observed-pair least squares. Test noisy, non-additive distances and clade-specific patterns of gene absence. Evaluate OLS minimum-evolution rearrangements and balanced SPR beyond the current NNI search. Species-tree search over projected splits and ASTRAL-Pro quartet classes remains separate from scoring.

Investigate SetSketch alongside HyperLogLog and bottom-k for joint cardinality and similarity. Review homopolymer-specific operations with Tatajuba and keep sequence alignment in the client applications.

### Context and reporting

Consider a read-only description of a run that records the original seed, generator choice and stream identifiers alongside user settings. `crpx_global_t` already stores the active generator state and logger. The original seed and an application's independent stream assignments currently live with the caller. Keep creation optional for numerical and tree operations.

Consider a tree description function for bindings that need a common report of rootedness, tip count, degree, length coverage and validation status. The [first program](README.md#first-program) uses accessors directly. Newick export already covers topology and labels.

### Outstanding algorithms and scale limits

For likelihood, assess shared-edge integration across sites, branch derivatives for mixture models and a possible [libPLL backend](https://github.com/xflouris/libpll-2). Consider multivariate diffusion with incomplete observations and additional documented Sobol dimensions.

Compare optional approximations for closely related samples with the full likelihood, especially when repeated changes affect ancestral states. MAPLE (De Maio et al., 2023, *Maximum-likelihood pandemic-scale phylogenetics*) exploits sparse differences from a reference. Benchmark accuracy as divergence increases before exposing any automatic choice. For indels, compare linked gap blocks with the [Poisson indel process](sequences.md#poisson-indel-process) and assess sequence-length-dependent insertion models such as TKF91. Keep alignment search in the client.

Compare [distance and agreement rankings](taxon-scores.md) and [tanglegram rankings](tanglegrams.md#ranking-a-tree-sample) with changes in consensus information after pruning. Assess sensitivity to tied orders, reference choice and missing species. Investigate joint objectives for diversity and stability across several trees, and faster classification of ties at fixed subset size.

Length-weighted counterparts of topology distances and DL/ILS/DTL reconciliation need explicit objectives and units before implementation. Do not infer an event cost from a branch length automatically. Existing weighted split/branch-score comparisons remain available. Compare tree-specific OLS algorithms against the [dense OLS and NNLS fits](rooting.md#fitting-a-fixed-topology) and investigate minimum-evolution topology search with OLS or BME scoring; consider Desper and Gascuel (2002), *Fast and accurate phylogeny reconstruction algorithms based on the minimum-evolution principle*, Journal of Computational Biology 9:687–705. Cluster-conditional fitting can already compose an assigned medoid's members into a weighted tree space; no fitting occurs during RF scoring or PAM optimisation.

Develop supertree methods for combining multiple tree spaces with different taxon sets. Current [tree summaries](summaries.md) use one common taxon set.

Binary MAST/KAST now use validated polynomial pair dynamic programmes, with full enumeration retained for small inputs. Extend the polynomial implementation to multifurcating bounded-degree trees, which currently use a bounded exponential fallback. Preserve exactness and work-budget reporting. MAPminer now has a reproducible multistart exchange fallback for large layers; stronger searches and improved bounds could reduce missed pruning optima without claiming exhaustive recovery.

The quartet estimator now performs NNI reconstruction beyond observed candidates. Broader search, stronger bounds or a certified exact solver remain possible additions. Weighted medoids retain quadratic pairwise distances; scalable alternatives should preserve observation weights and tie rules.

Pendant-anchor compactness is degenerate: each common reference tip gives a bijection between unrooted splits and oriented clades. A different objective or an explicitly defined family of internal-root placements is needed for a more informative treespace rooting criterion. A computational criterion alone does not establish a biological root.

Consider sparse HyperLogLog and bias correction, spaced seeds, exact k-mer encodings above 32 bases, suffix-tree node queries, indexed GFF3 overlaps, ontology and Parent checks, Target/Gap alignment semantics and explicit equality constraints for zero-duration trait branches.

### Probability and interpretation limits

Compare [CCD1 and greedy split sampling](tree-distributions.md) with CCD0, sister-conditioned CCD2 and maximum-entropy fits for feasible marginal frequencies. For partial species splits, study how to generate complete candidates and how missingness affects support denominators. Compare the unrooted shared-path distance with existing path and quartet distances on repeated tree samples.

Compatible-split and quartet-guided generative modes are stochastic greedy constructions with no exact topology-density evaluator. Do not use an undocumented construction-order probability as a Metropolis–Hastings proposal density. Root-marginalised distributions, branch-length uncertainty/node-age summaries and explicit adaptive-MCMC policies require separate mathematical definitions and validation. Conditional mean edge weights and fixed-topology OLS are now optional APIs in tree_lengths.h; they do not define a generative length distribution.

Empirical topology entropy, effective topology counts and credible-set sizes describe diversity. They do not estimate temporal MCMC effective sample size or universally determine whether one, several or many trees suffice for a downstream calculation. Benchmark scale limits and keep those distinctions visible as the diagnostic API expands.

### Performance experiments

The [tree appendix](tree-algorithms.md) records the traversal, distance, reconciliation and selection results. Profile independent 500-tip dSPR pairs separately from nearby pairs and measure recurring costs for split storage, taxon correspondence and assignment. Test reusable patristic scratch and fixed taxon orders. For traversal, compare a temporary validated binary view and inlining against the archived link-time optimisation build. For MCMC, measure repeated traversals of one tree, rollback and likelihood updates across independent corpora. Record hardware counters alongside elapsed time.

Investigate reuse of gene-family preparations across proposals and the cost of adding other DTL origin conventions, hidden duplications and transfer-loss chains. Investigate dSPR discrepancies separately from matching RF and reconciliation scores.
