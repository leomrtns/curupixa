<img src="recipe/curupixa.png" height="220" align="right" alt="Curupixá">
# Curupixá
Curupixa is a C17 library for developers writing phylogenetic software and the successor to biomcmc-lib. The public interface is organised into component headers: include the highest-level component needed by your program, or include `<curupixa/curupixa.h>` for the complete interface. The component includes its public prerequisites; its CMake target supplies the corresponding link dependencies.

| Public entry header | Link target | Capabilities and reference |
| --- | --- | --- |
| [`<curupixa/core.h>`](docs/headers/core.md) | `curupixa::core` | Numerical arrays, QR/SVD, matrices, Gaussian calculations, probabilities and explicit random streams; independently buildable without trees. |
| [`<curupixa/phylogenetics.h>`](docs/headers/phylogenetics.md) | `curupixa::phylogenetics` | Includes `core.h`; trees, sequences, comparisons, character calculations, collections and tree summaries. |
| [`<curupixa/gene_species.h>`](docs/headers/gene_species.md) | `curupixa::gene_species` | Includes `phylogenetics.h`; explicit copy/species maps, reconciliation and paralogy-aware comparisons. |
| [`<curupixa/inference.h>`](docs/headers/inference.md) | `curupixa::inference` | Includes `gene_species.h`; fitted tree distributions and sampling, tree priors, clocks and caller-directed optimisation. |
| [`<curupixa/curupixa.h>`](docs/headers/curupixa.md) | `curupixa::curupixa` | All public components enabled in the installation. |

The [documentation entry page](docs/README.md) gives a complete first program and explains ownership and errors. The [header reference](docs/header-reference.md) lists every public header and its functions under its component. The [dependency diagrams](docs/dependencies.md) show the umbrella hierarchy and the full C/H inclusion graph. Optional logging/context support is available beneath phylogenetics; an ordinary tree needs no separately initialised context.

Trees are logically rooted by default, including multifurcating Newick roots such as `(A,B,C)`. Explicit unrooted declarations and reader policies are honoured. Rooted operations check this interpretation flag; it records an input convention rather than evidence of ancestry. See [rootedness and migration](docs/ROOTEDNESS.md) for the change from earlier versions and the calls downstream software must review. The [guide catalogue](docs/guide-catalogue.md) links all scientific, implementation and historical guides; the [future-work register](docs/TODO.md) records remaining capabilities.
## Find the public interface and implementation
The shared [C layout guide](docs/c-style.md) documents the 120-column code style,
140-column block comments and compact control flow, including the formatter command.

Public headers are in [`include/curupixa/`](include/curupixa/). Implementation
files and private headers are in [`src/`](src/); private headers are not
installed. Start with the header for your operation, or a component umbrella.
Each header names its implementing `.c` files, and each source names its public
interface. The [header/source map](docs/source-map.md) provides both directions
and lists direct users of private headers.

The layout now follows Itauba's convention. Public include names, CMake targets
and installed paths are unchanged. Hand-written builds that compiled `lib/*.c`
must use `src/*.c` and add `include/curupixa` (and its `global` subdirectory for
runtime code) to the header search path. Prefer exported CMake targets or
pkg-config. Historical licence audits retain their original recorded paths.
## Build and test
You need CMake 3.16 or later and a C17 compiler. GCC and Clang on POSIX systems are tested. From this checkout:
```sh
cmake -S . -B build/shared -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build/shared --parallel
ctest --test-dir build/shared --output-on-failure
```
This produces the enabled foundation, runtime and domain libraries. Omit `-DBUILD_SHARED_LIBS=ON` for static archives. Compression support and OpenMP compilation are optional; no additional packages are downloaded. To build only general phylogenetics, add `-DCURUPIXA_BUILD_GENE_SPECIES=OFF -DCURUPIXA_BUILD_INFERENCE=OFF`. See [build options](docs/build-systems.md) for other configurations and Autotools.
## Use Curupixa in your C or C++ project
Add the repository as a submodule:
```sh
git submodule add git@github.com:leomrtns/curupixa.git external/curupixa
```
In your project's `CMakeLists.txt`:
```cmake
add_subdirectory(external/curupixa)
add_executable(my_program main.c)
target_link_libraries(my_program PRIVATE curupixa::phylogenetics)
```
Here `curupixa::phylogenetics` is a **CMake target name**, not C, C++ or R syntax. It tells CMake which library to link and where to find its headers. Select `curupixa::gene_species` or `curupixa::inference` when needed; CMake also links their dependencies. `curupixa::curupixa` selects all enabled libraries.
In C or C++, include the interface you need, for example `#include <curupixa/phylogenetics.h>` or `#include <curupixa/gene_species.h>`. Each component header includes its public prerequisites. `curupixa.h` exposes every enabled public component; installed umbrellas are generated for the chosen build, including numerical-only installations. Individual function headers remain an optional narrower alternative. [C examples](examples) show complete calculations.
For an installed copy, replace `add_subdirectory()` with `find_package(curupixa CONFIG REQUIRED)`. Other build systems can obtain compiler and linker flags with `pkg-config --cflags --libs curupixa-phylogenetics`, or select `curupixa-gene-species`, `curupixa-inference` or the umbrella `curupixa` package. Add `--static` for static linking. Installation paths and dependency details are in [Library organisation](docs/library-architecture.md).
## Use from Python
The libraries export C functions and can be called through Python's `ctypes`, CFFI or a compiled extension. There is no packaged Curupixa Python wrapper yet. The runnable [ctypes example](examples/python_api.py) calls the domain libraries:
```sh
python3 examples/python_api.py build/shared
```
A wrapper must declare the C argument and return types, check returned status codes, and release objects with the corresponding Curupixa destructor. The [language binding guide](docs/language-bindings.md) explains this with a small example.
## Errors and logging
Calculation APIs return recoverable status codes; no library API terminates the process.
Register `crpx_status_set_handler(crpx_logger_status_callback, context)` for returned-status reports and `crpx_diagnostic_set_handler(crpx_logger_diagnostic_callback, context)` for explanatory error, warning and information messages in each worker. Keep the context alive until both bindings are restored or disabled. See [errors and logging](docs/runtime-and-hashing.md#recoverable-errors-and-logging)
for registration, ownership and legacy sentinel contracts.
## Repeated calculations and threads
For repeated calculations, create a workspace once and pass it to each evaluation. A workspace stores temporary arrays so that later calls can reuse their memory. Free it when finished. Prepared species indices, quartet indices and likelihood bindings can also save repeated setup; their headers explain when they must be rebuilt after changing a tree.
The libraries do not start worker threads. Your program can run independent calculations concurrently using a separate mutable workspace for each calculation. Read-only prepared objects can be shared where their headers permit it. [API guides](docs/README.md) describe the individual calculations and object lifetimes; [validation](docs/validation.md) records tested configurations and current limits.
## About
Written by Leonardo de Oliveira Martins, Quadram Institute Bioscience, Norwich, UK. Curupixá is a Brazilian tree, *Micropholis venulosa*.
Copyright (C) 2022–today Leonardo de Oliveira Martins. Licensed under [MIT](LICENSE), with retained third-party notices in `LICENSES/`. See [references and attribution](docs/references.md) and the [migration inventory](docs/migration.md).
The [logo owl](https://www.flickr.com/photos/biodivlibrary/51267563412/in/album-72157719506234015/) comes from *Fauna japonica*, volume 4, made available by the Biodiversity Heritage Library in the public domain.
