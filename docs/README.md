# Curupixa developer documentation
Start with the component you use. Its umbrella header includes the prerequisites; its CMake target supplies the libraries to link. The actual C headers contain function contracts, ownership, error handling and references. There are no copied header-reference pages to maintain or read.
## Dependencies
An arrow means “includes”. The hierarchy is also the order in which component guides build on one another. Numerical-only installations expose only their enabled components through `curupixa.h`.

![Public header dependencies: curupixa.h includes inference.h, which includes gene_species.h, phylogenetics.h and core.h in sequence](dependencies.svg)

| Component guide | Actual entry header | CMake target |
| --- | --- | --- |
| [Numerical foundation](core.md) | [core.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) | `curupixa::core` |
| [General phylogenetics](phylogenetics.md) | [phylogenetics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) | `curupixa::phylogenetics` |
| [Gene/species calculations](gene_species.md) | [gene_species.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h) | `curupixa::gene_species` |
| [Inference and tree distributions](inference.md) | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) | `curupixa::inference` |
| All enabled components | [curupixa.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/curupixa.h) | `curupixa::curupixa` |

Public headers live in `include/curupixa/`; implementations and private headers live in `src/`. A component header leads directly to its individual headers. Optional logging/context support is exposed beneath phylogenetics; ordinary trees do not require a runtime context. Rootedness, polytomies and tree representation are explained together in the [phylogenetics guide](phylogenetics.md#logical-rootedness-and-downstream-migration).

[Build/install options](build-systems.md) · [Implementation, compatibility and future work](developer.md) · [References](references.md) · [Historical validation/licence records](history.md) · [Saved benchmark](../benchmarks/tree-pairs-2026-12-21/REPORT.md)

A complete source include graph is an optional diagnostic: run `python3 tools/dependency_graph.py` to write `build/dependencies.svg`. No documentation-generation command is required after editing a header or source file. The recommended reconciliation calls are `crpx_dli_reconcile()` and `crpx_dtl_reconcile()`: rooted genes use the supplied root, unrooted genes search edges. The component guides lead with these calls and explain specialised detailed/vector outputs. Callers upgrading from 0.3.x should read [API migration](developer.md#public-api-naming-and-migration).
## First program
A complete program can include one component header. This example reads and writes a topology using the rooted default. `(A,B,C)` would also be rooted, with its polytomy retained. Use `[&U]` or a reader policy for unrooted input.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>
#include <stdlib.h>

int main (void)
{
  crpx_tree *tree = NULL;
  char *newick = NULL;
  crpx_status status = crpx_tree_from_newick ("((A,B),C);", &tree, NULL);
  if (status == CRPX_OK) status = crpx_tree_to_newick (tree, &newick);
  if (status == CRPX_OK) puts (newick);
  else fprintf (stderr, "%s\n", crpx_status_string (status));
  free (newick);
  crpx_tree_free (tree);
  return status == CRPX_OK ? EXIT_SUCCESS : EXIT_FAILURE;
}
```

For an embedded checkout at `external/curupixa`, the complete CMake file is:

```cmake
cmake_minimum_required(VERSION 3.16)
project(first_curupixa LANGUAGES C)
add_subdirectory(external/curupixa)
add_executable(first_curupixa main.c)
target_link_libraries(first_curupixa PRIVATE curupixa::phylogenetics)
```

With an installed library, replace `add_subdirectory(...)` with `find_package(curupixa CONFIG REQUIRED)`. Build with `cmake -S . -B build` and `cmake --build build`. The [build-system guide](build-systems.md) covers installation, package prefixes and optional codecs; these choices do not change the C declarations above.

## Ownership, errors and concurrent calculations
Status-returning constructors return owned objects through output pointers; legacy context-based pointer-returning constructors report failures through diagnostics/logger bindings. Release each successful object with its matching destructor. Headers identify borrowed views and their lifetimes. Reuse analysis workspaces for repeated calculations, with one mutable workspace/random stream per worker. Immutable prepared objects can be shared where documented.

Check each returned `crpx_status`. Register a per-thread diagnostic handler to route ERROR/WARNING/INFO messages through the logger or your application. Library errors never terminate the host process. See the [logging contracts and example](phylogenetics.md#recoverable-errors-and-logging).
