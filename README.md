<img src="recipe/curupixa.png" height="170" align="right" alt="Curupixá">

# Curupixá

Curupixa is a C17 library for phylogenetic software and the successor to biomcmc-lib.

[Search the manual](https://leomrtns.github.io/curupixa/) · [Capability map](docs/README.md) · [First C program](docs/README.md#first-program) · [API conventions](docs/README.md#api-conventions) · [Installation](docs/build-systems.md) · [Examples](examples)

## Component guides

Include the header for the highest component you use. Its CMake target links the prerequisites. Initialisation is per object. For instance, you can read a tree or create a hash table directly.

| Public entry header | CMake target | Guide and examples |
| --- | --- | --- |
| [`<curupixa/core.h>`](include/curupixa/core.h) | `curupixa::core` | [Matrices, QR, SVD, regression](docs/core.md), [probability](docs/core.md#probability-kernels-and-provenance), [statistics](docs/core.md#empirical-statistics) and [random streams](docs/core.md#random-streams-and-reproducibility) |
| [`<curupixa/global/global_variable.h>`](include/curupixa/global/global_variable.h) | `curupixa::runtime` | [Context, logging, PRNGs, hashes and bit operations](docs/runtime.md) |
| [`<curupixa/phylogenetics.h>`](include/curupixa/phylogenetics.h) | `curupixa::phylogenetics` | [General phylogenetics](docs/phylogenetics.md), [trees](docs/trees.md), [distances](docs/distances.md), [summaries](docs/summaries.md), [sequences](docs/sequences.md), [likelihood](docs/characters.md), [comparative methods](docs/traits.md), [hash tables](docs/containers.md#hash-tables) and [clustering](docs/graphs.md) |
| [`<curupixa/gene_species.h>`](include/curupixa/gene_species.h) | `curupixa::gene_species` | [Copy maps, DL/ILS reconciliation and paralog comparisons](docs/gene_species.md), [DTL reconciliation](docs/dtl.md) |
| [`<curupixa/inference.h>`](include/curupixa/inference.h) | `curupixa::inference` | [Tree distributions, sampling and optimisation](docs/inference.md), [priors, dates and molecular clocks](docs/priors.md) |
| [`<curupixa/curupixa.h>`](include/curupixa/curupixa.h) | `curupixa::curupixa` | [All enabled components](docs/README.md) |

## Dependencies

An arrow means “includes” in the full build.

![curupixa.h includes inference.h, then gene_species.h, then phylogenetics.h, which includes core.h and global/global_variable.h](docs/dependencies.svg)

Trees default to logically rooted, including `(A,B,C)` as an unresolved trifurcation. Explicit unrooted declarations take precedence. See [reading policies](docs/trees.md#logical-rootedness-and-downstream-migration), [rerooting and branch lengths](docs/rooting.md) and the [0.4.0 migration table](docs/developer.md#public-api-naming-and-migration).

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

Calculation APIs return recoverable status codes. The application decides whether to continue. Register `crpx_status_set_handler(crpx_logger_status_callback, context)` for returned-status reports and `crpx_diagnostic_set_handler(crpx_logger_diagnostic_callback, context)` for explanatory error, warning and information messages in each worker. Keep the context alive until both bindings are restored or disabled. See [errors and logging](docs/runtime.md#recoverable-errors-and-logging) for registration, ownership and legacy sentinel contracts.

## Repeated calculations and threads

For repeated calculations, create a workspace once and pass it to each evaluation. A workspace stores temporary arrays so that later calls can reuse their memory. Free it when finished. Prepared species indices, quartet indices and likelihood bindings can also save repeated setup. Their headers explain when to rebuild them after changing a tree. Give each concurrent calculation its own mutable workspace. Read-only prepared objects can be shared where their headers permit it. [API guides](docs/README.md) describe the individual calculations and object lifetimes. The [validation report](docs/history.md#local-validation) records tested configurations and current limits.

## About
Written by Leonardo de Oliveira Martins, Signal Processing Group at University of Liverpool. UK. 
Curupixá is a Brazilian tree, *Micropholis venulosa*. Copyright (C) 2022–today Leonardo de Oliveira Martins. Licensed under [MIT](LICENSE), with retained third-party notices in `LICENSES/`. See [references and attribution](docs/references.md) and the [migration inventory](docs/developer.md#migration-coverage). The [logo owl](https://www.flickr.com/photos/biodivlibrary/51267563412/in/album-72157719506234015/) comes from *Fauna japonica*, volume 4, made available by the Biodiversity Heritage Library in the public domain.
