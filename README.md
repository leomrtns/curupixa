<img src="docs/curupixa.png" height="170" align="right" alt="Curupixá">

# Curupixá

Curupixá is a C17 library for phylogenetic software and the successor to biomcmc-lib. Its Core library also provides general numerical, statistical and data processing functions.

[Search the manual](https://leomrtns.github.io/curupixa/) · [Capability map](docs/README.md) · [First C program](docs/README.md#first-program) · [API conventions](docs/README.md#api-conventions) · [Installation](docs/build-systems.md) · [Examples](examples)

## Component guides

Choose the row that covers your calculation. Include its header and link the target in the same row. CMake links the libraries it needs. For example, a program that reads a tree and looks up its tip labels in a hash table needs only `<curupixa/phylogenetics.h>` and `curupixa::phylogenetics`. You can create both objects without global initialisation.

| Public entry header | CMake target | Guide and examples |
| --- | --- | --- |
| [`<curupixa/core.h>`](include/curupixa/core.h) | `curupixa::core` | [Core](docs/core.md), [hashes and containers](docs/containers.md), [batches and threads](docs/parallelism.md), [files](docs/files.md), [graphs and clustering](docs/graphs.md), [e-means and vector quantisation](docs/centroids.md), [dimensionality reduction](docs/reduction.md), [Fourier transforms](docs/transforms.md), [affine alignment](docs/affine.md), [assessing partitions](docs/partitions.md), [outliers and distribution changes](docs/outliers.md), [choosing subsets](docs/diversity.md), [matrices, Markov chains, matrix factorisation and Gaussian regression](docs/numerics.md), [generalised linear and mixed models](docs/regression.md), [probability](docs/probability.md#probability-kernels-and-provenance), [statistics](docs/numerics.md#empirical-statistics) and [random streams](docs/probability.md#random-streams-and-reproducibility) |
| [`<curupixa/global/global_variable.h>`](include/curupixa/global/global_variable.h) | `curupixa::runtime` | [Runtime](docs/runtime.md), [context and logging](docs/context.md), [random number generators, iterators and bit operations](docs/generators.md) |
| [`<curupixa/phylogenetics.h>`](include/curupixa/phylogenetics.h) | `curupixa::phylogenetics` | [General phylogenetics](docs/phylogenetics.md), [trees](docs/trees.md), [edits and proposals](docs/moves.md), [distances](docs/distances.md), [summaries](docs/summaries.md), [FASTA, FASTQ and translation](docs/sequences.md), [trait likelihoods and branch derivatives](docs/characters.md), [comparative methods](docs/traits.md) and [duplication, transfer and loss](docs/dtl.md) |
| [`<curupixa/gene_species.h>`](include/curupixa/gene_species.h) | `curupixa::gene_species` | [Gene and species trees](docs/gene_species.md), [gene copies, duplication, loss and incomplete lineage sorting](docs/reconciliation.md), [species splits, family distances and paralog comparisons](docs/paralogs.md) |
| [`<curupixa/inference.h>`](include/curupixa/inference.h) | `curupixa::inference` | [Inference](docs/inference.md), [tree distributions and sampling](docs/tree-distributions.md), [optimisation](docs/tree-search.md), [priors, dates and molecular clocks](docs/priors.md) |
| [`<curupixa/curupixa.h>`](include/curupixa/curupixa.h) | `curupixa::curupixa` | [All enabled components](docs/README.md) |

## Dependencies

An arrow means “includes” in the full build.

![curupixa.h includes inference.h, then gene_species.h, then phylogenetics.h, which includes core.h and global/global_variable.h](docs/dependencies.svg)

Curupixá reads an unmarked Newick tree as rooted. For example, `(A,B,C)` has three children at the root. For an unrooted interpretation declare `[&U]` or call `crpx_tree_unroot()`. The number of children alone cannot establish the biological root. See [reading policies](docs/trees.md#logical-rootedness-and-downstream-migration), [rerooting and branch lengths](docs/rooting.md) and the [0.6.0 migration notes](docs/developer.md#public-api-naming-and-migration).

## Source layout

[Public headers](include/curupixa/) declare the API. When updating a client, use the [migration guide](docs/developer.md#public-api-naming-and-migration) to find the current name for an earlier call. [Source files](src/) contain implementations and private headers. Builds that compiled `lib/*.c` directly now use `src/*.c`. Use the exported CMake targets or pkg-config packages to obtain the include and link flags.

[Tests](tests/) check library results against known expectations. [Examples](examples/) show short C and Python calls to the public API. [Library benchmarks](tests/benchmarks/) contain optional experiments and their measurements. For independently buildable applications, see [Curupixá applications](https://github.com/leomrtns/curupixa-apps).

## Build and test

Start in a checkout with CMake 3.16 or later and a C17 compiler. The tests cover GCC and Clang on POSIX systems.

```sh
cmake -S . -B build/shared -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build/shared --parallel
(cd build/shared && ctest --output-on-failure)
```

By default this builds all five component libraries. Omit `-DBUILD_SHARED_LIBS=ON` for static archives. Compression support and OpenMP compilation use optional local packages. To build general phylogenetics and its prerequisites, add `-DCURUPIXA_BUILD_GENE_SPECIES=OFF -DCURUPIXA_BUILD_INFERENCE=OFF`. See [build options](docs/build-systems.md) for other configurations and Autotools.

## Use Curupixa in your C or C++ project

To build a checked-out copy together with your application, add it as a submodule. For an installed copy, skip this step.

```sh
git submodule add git@github.com:leomrtns/curupixa.git external/curupixa
```

Add these lines to your project's `CMakeLists.txt`.

```cmake
add_subdirectory(external/curupixa)
# Use main.cpp here for a C++ program.
add_executable(my_program main.c)
target_link_libraries(my_program PRIVATE curupixa::phylogenetics)
```

In C or C++ use `#include <curupixa/phylogenetics.h>` for this example. For an installed copy, replace the `add_subdirectory(...)` line with `find_package(curupixa CONFIG REQUIRED)`. See [installation and pkg-config](docs/build-systems.md) for the package names and compiler flags.

## Use from Python

Call the exported C functions through Python's `ctypes`, CFFI or a compiled extension. To run the [ctypes example](examples/python_api.py) against the shared build, use

```sh
python3 examples/python_api.py build/shared
```

A wrapper must declare the C argument and return types, check returned status codes, and release objects with the corresponding Curupixa destructor. The [language binding guide](docs/developer.md#calling-curupixa-from-python-and-other-languages) explains this with a small example.

## Errors and logging

Check for `CRPX_OK` before reading a result from a function that returns `crpx_status`. To [log errors and diagnostics](docs/context.md#recoverable-errors-and-logging), register `crpx_status_set_handler(crpx_logger_status_callback, context)` and `crpx_diagnostic_set_handler(crpx_logger_diagnostic_callback, context)` in each worker. Keep the context alive until both handlers are restored or disabled.

## Repeated calculations and threads

Use [batch calls](docs/parallelism.md) to compare trees or DNA sequences, reconcile gene families, score trees, repeat clustering or sample subsets. Batches run serially by default. Configure `-DCURUPIXA_ENABLE_OPENMP=ON` to accept a thread budget per call. [Compression](docs/files.md#codec-workers-and-memory) has independent per-stream limits.

Allocate one mutable workspace per worker and reuse its temporary arrays across evaluations. Prepared species indices, quartet indices and likelihood bindings also save repeated setup. See [sharing data between workers](docs/developer.md#repeated-evaluations-and-ownership) for the lifetimes of these objects and when to rebuild them. The [validation report](docs/history.md#local-validation) records tested configurations.

## About

Written by Leonardo de Oliveira Martins, Signal Processing Group, University of Liverpool, UK.

Curupixá is a Brazilian tree, *Micropholis venulosa*. Copyright (C) 2022–today Leonardo de Oliveira Martins. Licensed under [MIT](LICENSE), with retained third-party notices in `LICENSES/`. See [references and attribution](docs/references.md) and the [migration inventory](docs/developer.md#migration-coverage). The [logo owl](https://www.flickr.com/photos/biodivlibrary/51267563412/in/album-72157719506234015/) comes from *Fauna japonica*, volume 4, made available by the Biodiversity Heritage Library in the public domain.
