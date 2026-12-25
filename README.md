<img src="recipe/curupixa.png" height="170" align="right" alt="Curupixá">

# Curupixá

Curupixa is a C17 library for phylogenetic software and the successor to biomcmc-lib.

[Search the manual](https://leomrtns.github.io/curupixa/) · [Capability map](docs/README.md) · [First C program](docs/README.md#first-program) · [API conventions](docs/README.md#api-conventions) · [Installation](docs/build-systems.md) · [Examples](examples)

## Component guides

Include the header for the highest component you use. Its CMake target links the prerequisites. Initialisation is per object. For instance, you can read a tree or create a hash table directly.

| Public entry header | CMake target | Guide and examples |
| --- | --- | --- |
| [`<curupixa/core.h>`](include/curupixa/core.h) | `curupixa::core` | [Core](docs/core.md), [hashes and containers](docs/containers.md), [batches and threads](docs/parallelism.md), [files](docs/files.md), [graphs and clustering](docs/graphs.md), [choosing subsets](docs/diversity.md), [matrices, Markov chains, QR, SVD and regression](docs/numerics.md), [probability](docs/probability.md#probability-kernels-and-provenance), [statistics](docs/numerics.md#empirical-statistics) and [random streams](docs/probability.md#random-streams-and-reproducibility) |
| [`<curupixa/global/global_variable.h>`](include/curupixa/global/global_variable.h) | `curupixa::runtime` | [Runtime](docs/runtime.md), [context and logging](docs/context.md), [PRNGs, iterators and bit operations](docs/generators.md) |
| [`<curupixa/phylogenetics.h>`](include/curupixa/phylogenetics.h) | `curupixa::phylogenetics` | [General phylogenetics](docs/phylogenetics.md), [trees](docs/trees.md), [distances](docs/distances.md), [summaries](docs/summaries.md), [FASTA, FASTQ and translation](docs/sequences.md), [trait likelihoods and branch derivatives](docs/characters.md) and [comparative methods](docs/traits.md) |
| [`<curupixa/gene_species.h>`](include/curupixa/gene_species.h) | `curupixa::gene_species` | [Gene and species trees](docs/gene_species.md), [copy maps and DL/ILS reconciliation](docs/reconciliation.md), [species splits, family distances and paralog comparisons](docs/paralogs.md), [DTL reconciliation](docs/dtl.md) |
| [`<curupixa/inference.h>`](include/curupixa/inference.h) | `curupixa::inference` | [Inference](docs/inference.md), [tree distributions and sampling](docs/tree-distributions.md), [optimisation](docs/tree-search.md), [priors, dates and molecular clocks](docs/priors.md) |
| [`<curupixa/curupixa.h>`](include/curupixa/curupixa.h) | `curupixa::curupixa` | [All enabled components](docs/README.md) |

## Dependencies

An arrow means “includes” in the full build.

![curupixa.h includes inference.h, then gene_species.h, then phylogenetics.h, which includes core.h and global/global_variable.h](docs/dependencies.svg)

Trees default to logically rooted, including `(A,B,C)` as an unresolved trifurcation. Explicit unrooted declarations take precedence. See [reading policies](docs/trees.md#logical-rootedness-and-downstream-migration), [rerooting and branch lengths](docs/rooting.md) and the [0.6.0 migration notes](docs/developer.md#public-api-naming-and-migration).

## Source layout

[Public headers](include/curupixa/) declare the API. [Source files](src/) contain implementations and private headers. Builds that compiled `lib/*.c` directly now use `src/*.c`. The exported CMake targets and pkg-config packages supply include and link flags.

## Build and test

Start in a checkout with CMake 3.16 or later and a C17 compiler. The tests cover GCC and Clang on POSIX systems.

```sh
cmake -S . -B build/shared -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build/shared --parallel
ctest --test-dir build/shared --output-on-failure
```

This produces the enabled foundation, runtime and domain libraries. Omit `-DBUILD_SHARED_LIBS=ON` for static archives. Compression support and OpenMP compilation use optional local packages. To build only general phylogenetics, add `-DCURUPIXA_BUILD_GENE_SPECIES=OFF -DCURUPIXA_BUILD_INFERENCE=OFF`. See [build options](docs/build-systems.md) for other configurations and Autotools.

## Use Curupixa in your C or C++ project

Add the repository as a submodule.

```sh
git submodule add git@github.com:leomrtns/curupixa.git external/curupixa
```

Add these lines to your project's `CMakeLists.txt`.

```cmake
add_subdirectory(external/curupixa)
add_executable(my_program main.c)
target_link_libraries(my_program PRIVATE curupixa::phylogenetics)
```

In C or C++ use `#include <curupixa/phylogenetics.h>` for this example. For an installed copy, replace `add_subdirectory()` with `find_package(curupixa CONFIG REQUIRED)`. See [installation and pkg-config](docs/build-systems.md) for the package names and compiler flags.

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

Allocate one mutable workspace per worker and reuse its temporary arrays across evaluations. Prepared species indices, quartet indices and likelihood bindings also save repeated setup. Check their [API guides](docs/README.md) for which preparations can be shared and which edits require rebuilding them. The [validation report](docs/history.md#local-validation) records tested configurations.

## About

Written by Leonardo de Oliveira Martins, Signal Processing Group, University of Liverpool, UK.

Curupixá is a Brazilian tree, *Micropholis venulosa*. Copyright (C) 2022–today Leonardo de Oliveira Martins. Licensed under [MIT](LICENSE), with retained third-party notices in `LICENSES/`. See [references and attribution](docs/references.md) and the [migration inventory](docs/developer.md#migration-coverage). The [logo owl](https://www.flickr.com/photos/biodivlibrary/51267563412/in/album-72157719506234015/) comes from *Fauna japonica*, volume 4, made available by the Biodiversity Heritage Library in the public domain.
