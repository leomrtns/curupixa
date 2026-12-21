# Curupixá public interfaces
Curupixa is a C17 library with a numerical foundation and progressively dependent phylogenetic components. Choose the highest-level public header needed by your program. It includes the public prerequisites beneath it, so you do not need to reconstruct the header dependency graph or initialise an unrelated analysis object.

Including a header supplies declarations to the compiler. Linking its CMake target supplies the implementations and their library dependencies. For example, `<curupixa/inference.h>` exposes the inference component and its public prerequisites; `curupixa::inference` supplies the corresponding link dependencies. `<curupixa/curupixa.h>` and `curupixa::curupixa` select the complete enabled interface. Installations generate `curupixa.h` for their selected components, including a numerical-only build. The source checkout's umbrella describes the full component hierarchy.
## Component entry points
| Public header | CMake target | What it includes |
| --- | --- | --- |
| [`<curupixa/core.h>`](headers/core.md) | `curupixa::core` | Numerical arrays, matrix operations, probability distributions, explicit random streams and empirical numerical estimates. Independently buildable without trees. |
| [`<curupixa/phylogenetics.h>`](headers/phylogenetics.md) | `curupixa::phylogenetics` | `core.h`, tree and sequence storage, comparisons, character calculations, tree collections and their summaries. |
| [`<curupixa/gene_species.h>`](headers/gene_species.md) | `curupixa::gene_species` | `phylogenetics.h`, explicit gene-copy/species maps, reconciliation and paralogy-aware comparisons. |
| [`<curupixa/inference.h>`](headers/inference.md) | `curupixa::inference` | `gene_species.h`, conditional-clade distributions, tree-distribution sampling, tree priors, clock models and tree search. |
| [`<curupixa/curupixa.h>`](headers/curupixa.md) | `curupixa::curupixa` | All public interfaces enabled in the installation. |

The existing target names are retained. Logging, allocation support and context-based random generators are provided beneath the phylogenetics interface; ordinary trees require no separate context initialisation. The [public header reference](header-reference.md) lists every individual header and its functions under its owning component. Individual headers remain available for applications that prefer narrower includes.
## Reading the reference
Follow a component link above to see its direct includes, public functions and declaration contracts. Those links lead to the individual header pages. The pages copy the technical comments from the maintained public declarations, so ownership and failure behaviour stay beside the functions they describe. Scientific guides explain the algorithms and assumptions in more detail.

The compact dependency diagram below shows public umbrella inclusion. An arrow means “includes”. The [complete file diagrams](dependencies.md) show every maintained C and H file, including private implementation headers, tests and examples. The [source map](source-map.md) provides the corresponding header-to-implementation table.

![Public umbrella inclusion](dependencies/umbrella-headers.svg)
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
## Logical rootedness, ownership and errors
The storage root gives traversal an orientation. Logical rootedness is explicit metadata, and the default interprets that root as rooted, independently of degree. This convention does not supply evidence of ancestry. Explicit `[U]`/`[&U]`, NEXUS `UTREE`, the `*_with_rooting()` readers or `crpx_tree_unroot()` declare unrooted interpretation. The setter `crpx_tree_set_rooted()` remains available, and an explicit rerooting operation marks its result rooted. Rooted-only calculations check the flag and report recoverable errors. See [rootedness and downstream migration](ROOTEDNESS.md) before updating an existing caller.

Tree constructors return owned objects through output pointers. Release each successful object using its matching destructor; borrowed views have lifetimes stated in their header. Prepared models can be read by several workers where documented. Mutable workspaces, output arrays and random streams belong to one calculation at a time.

Calculation APIs return `crpx_status`. A per-thread diagnostic handler can route errors, warnings and information through the existing logger or an application callback; no library call terminates the host process. The [logging and ownership guide](runtime-and-hashing.md) describes registration and context lifetimes. A diagnostic handler does not replace checking an operation's returned status.
## Scientific and implementation guides
The [guide catalogue](guide-catalogue.md) contains every maintained narrative Markdown guide, grouped by purpose. Use it for scientific assumptions, references, build details and historical material. The [future-work register](TODO.md) records remaining capabilities and ideas, including supertree extensions across multiple treespaces. The repository's [AGENTS.md](https://github.com/leomrtns/curupixa/blob/main/AGENTS.md) states the invariants that contributors must preserve.
