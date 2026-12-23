# Curupixá C library

[Run a first program](#first-program) · [API conventions](#api-conventions) · [Build and install](build-systems.md) · [Python](developer.md#calling-curupixa-from-python-and-other-languages)

## Capability map

Choose a row by subject. Follow a topic for the calls, examples and method, or open the header for exact argument types. Include the component header and link the target on the same row.

| Component and CMake target | Topics |
| --- | --- |
| [core.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) · `curupixa::core` | [Linear algebra and regression](core.md#linear-algebra) · [Distributions](core.md#probability-kernels-and-provenance) · [Statistics](core.md#empirical-statistics) · [Random streams](core.md#random-streams-and-reproducibility) · [Status codes](#api-conventions) |
| [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h) · `curupixa::runtime` | [Context and logging](runtime.md) · [PRNGs, hashes and bit operations](runtime.md#generators-and-hashes) |
| [phylogenetics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) · `curupixa::phylogenetics` | [All topics](phylogenetics.md) · [Trees and Newick](trees.md) · [Roots and lengths](rooting.md) · [Distances](distances.md) · [Consensus and tree sets](summaries.md) · [Moves and sampling](moves.md) |
| Same `phylogenetics.h` | [Sequences and files](sequences.md) · [Likelihood and parsimony](characters.md) · [Ancestral states (ASR) and comparative methods (PCM)](traits.md) · [Hash tables](containers.md#hash-tables) · [Quantiles, permutations and optimisation](containers.md) · [Graphs and clustering](graphs.md) |
| [gene_species.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h) · `curupixa::gene_species` | [DL and ILS](gene_species.md) · [DTL](dtl.md) · [Paralogs, maps and distances](gene_species.md#mapped-tree-distances) |
| [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) · `curupixa::inference` | [Distributions and sampling](inference.md) · [Priors and molecular clocks](priors.md) · [Search and Metropolis acceptance](inference.md#independent-optimisation-and-acceptance) |

### Dependencies

Arrows show includes in a full installation. [curupixa.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/curupixa.h) and `curupixa::curupixa` select every enabled component. CMake links the prerequisites automatically. A numerical-only installation exposes core through the same umbrella.

![curupixa.h includes inference.h, then gene_species.h, then phylogenetics.h, which includes core.h and global/global_variable.h](dependencies.svg)

## First program

Save this as `main.c`. The application chooses what to print. The [tree API](trees.md) gives it the number of tips, the number of nodes and the logical rootedness. [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) translates a failure code into a readable message.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>
#include <stdlib.h>

int main (void)
{
  crpx_tree *tree = NULL;
  size_t offset = 0;

  /* Declare the root explicitly. The parser copies the labels and lengths. */
  crpx_status status = crpx_tree_from_newick ("[&R]((A:1,B:1):2,C:3);", &tree, &offset);
  if (status != CRPX_OK) {
    fprintf (stderr, "%s", crpx_status_string (status));
    if (status == CRPX_ERROR_PARSE) fprintf (stderr, " at byte %zu", offset);
    fprintf (stderr, "\n");
    return EXIT_FAILURE;
  }

  /* Query the tree through public accessors while we own it. */
  printf ("%zu tips, %zu nodes, %s\n", crpx_tree_leaf_count (tree), crpx_tree_node_count (tree),
          crpx_tree_is_rooted (tree) ? "rooted" : "unrooted");
  crpx_tree_free (tree);
  return EXIT_SUCCESS;
}
```

With an [installed library](build-systems.md#install-with-cmake) and pkg-config on a POSIX system, build and run it with

```sh
cc -std=c17 main.c -o first $(pkg-config --cflags --libs --static curupixa-phylogenetics)
./first
```

Expected output is `3 tips, 5 nodes, rooted`. To print the topology, call `crpx_tree_to_newick(tree, &text)` with a `char *text`, check the status, print with `printf("%s\n", text)` and release the string with `crpx_tree_string_free(text)`.

For an embedded checkout at `external/curupixa`, save this `CMakeLists.txt` beside `main.c`.

```cmake
cmake_minimum_required(VERSION 3.16)
project(first_curupixa LANGUAGES C)
add_subdirectory(external/curupixa)
add_executable(first_curupixa main.c)
target_link_libraries(first_curupixa PRIVATE curupixa::phylogenetics)
```

Build with `cmake -S . -B build` and `cmake --build build`. For an installed library replace `add_subdirectory(...)` with `find_package(curupixa CONFIG REQUIRED)`.

## API conventions

Start by calling the function you need. Initialisation is per object. A tree, hash table or matrix can be your first object. Use [`crpx_global_t`](runtime.md) for the shared logger, context generator and calls that take a context. For independent random draws initialise a [`crpx_rng_stream`](core.md#random-streams-and-reproducibility) per worker.

| When you see | What to do |
| --- | --- |
| `crpx_status` | Check for `CRPX_OK` before reading a result. The application chooses how to recover. Scalar and pointer functions have individual failure values. [Diagnostics](runtime.md#recoverable-errors-and-logging) can explain a warning even on success. |
| `_new`, `_init`, `_free` | A constructor usually fills a pointer passed by address. Release each owned result with its documented destructor. An initialiser fills caller storage, often an options structure. Initialise options before overriding individual fields. |
| Borrowed pointer | Keep its owner alive. Check the header for invalidation on edit, resize or the next evaluation. Copy values you need to retain. |
| Index, binding or workspace | Prepare fixed data once. Rebuild snapshots after changing their inputs. Give each concurrent calculation its own mutable buffers and streams. Share only documented read-only state. |
| Tree and node IDs | IDs index arrays for that tree. Find tips by label or an explicit map when comparing trees. Check [rooting, degree and length policies](trees.md#logical-rootedness-and-downstream-migration) separately. |

## Reference material

[Method references](references.md) · [API migration](developer.md#public-api-naming-and-migration) · [Implementation and roadmap](developer.md) · [Historical validation](history.md) · [Benchmarks](https://github.com/leomrtns/curupixa/tree/main/benchmarks)
