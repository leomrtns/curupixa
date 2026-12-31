# Curupixá C library

[First program](#first-program) · [API conventions](#api-conventions) · [Build and installation](build-systems.md) · [Reference material](#reference-material)

## Capability map

Each guide lists public headers, functions and examples for one library. Start with the row for your calculation. Include its header and link its CMake target. For example, the General phylogenetics header gives access to trees, hash tables and random streams. For all enabled components, include [`<curupixa/curupixa.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/curupixa.h) and link `curupixa::curupixa`.

| Component guide | What it provides | Header and CMake target |
| --- | --- | --- |
| [Core](core.md) | Fit models, cluster and project vectors, transform signals and align ordered observations. Run batches, sample, sketch sets, read files, find neighbours, solve assignments, detect outliers and select diverse subsets. | [core.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) · `curupixa::core` |
| [Runtime](runtime.md) | Configure logging, select a pseudo-random number generator, enumerate combinations or manipulate individual bits. | [global/global_variable.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/global_variable.h) · `curupixa::runtime` |
| [General phylogenetics](phylogenetics.md) | Read, compare and summarise trees, convert dendrograms into labelled trees, read FASTQ records, translate DNA, propose tree moves, score traits, reconstruct ancestral states and reconcile duplication, transfer and loss. | [phylogenetics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) · `curupixa::phylogenetics` |
| [Gene and species trees](gene_species.md) | Map gene splits to species, aggregate family distances, reconcile duplications, losses and incomplete lineage sorting, and compare trees with paralogs. | [gene_species.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gene_species.h) · `curupixa::gene_species` |
| [Inference](inference.md) | Sample trees from observations, conditional clade probabilities or bipartitions, specify tree priors and molecular clocks, search topologies and evaluate Metropolis proposals. | [inference.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/inference.h) · `curupixa::inference` |

### Dependencies

Arrows show which headers include others in a full installation. CMake links the prerequisites automatically. A build with Core alone installs a `curupixa.h` that includes just Core. In a full build the Runtime entry header covers context and logging. Its [guide](runtime.md) lists separate headers for iterators and randomised sequences.

![curupixa.h includes inference.h, then gene_species.h, then phylogenetics.h, which includes core.h and global/global_variable.h](dependencies.svg)

## First program

Save this example as `main.c`. It reads a Newick string and queries the [tree](trees.md) for its tip count, node count and logical rootedness. On a parse error, `crpx_status_string()` from [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) supplies the message and the reader reports the byte offset.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>
#include <stdlib.h>

int main (void)
{
  crpx_tree *tree = NULL;
  size_t offset = 0;

  /* Declare the root explicitly. The parser copies the labels and lengths. */
  crpx_status status = crpx_tree_new_from_newick ("[&R]((A:1,B:1):2,C:3);", &tree, &offset);
  if (status != CRPX_OK) {
    fprintf (stderr, "%s", crpx_status_string (status));
    if (status == CRPX_ERROR_PARSE) fprintf (stderr, " at byte %zu", offset);
    fprintf (stderr, "\n");
    return EXIT_FAILURE;
  }

  /* Query the tree while it is alive, then release it. */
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

The output `3 tips, 5 nodes, rooted` counts the three labelled tips and two internal nodes, including the root. Curupixá reads unmarked Newick as rooted by default. See [tree declarations](trees.md#logical-rootedness-and-downstream-migration) for unrooted data.

To inspect the tree after changes, pass it to this helper before freeing it. The exported Newick string has its own lifetime.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

crpx_status print_tree (const crpx_tree *tree)
{
  char *text = NULL;
  crpx_status s = crpx_tree_to_newick (tree, &text);
  if (!s) {
    printf ("%s\n", text);
    crpx_tree_string_free (text);  /* Release the string, leaving the tree intact. */
  }
  return s;  /* Status of the Newick conversion. */
}
```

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

You can read a tree, create a hash table or fit a regression without any global setup. Create a [`crpx_global_t`](runtime.md) to configure logging or use the context generator. For independent random draws give each concurrent job a private [`crpx_rng_stream`](probability.md#random-streams-and-reproducibility). A stable job ID keeps its draws reproducible when scheduling changes.

| When you see | What to do |
| --- | --- |
| `crpx_status` | Check for `CRPX_OK` before reading a result. Scalar and pointer functions have individual failure values. [Diagnostics](context.md#recoverable-errors-and-logging) can explain a warning even on success. |
| `_new`, `_init`, `_free` | A constructor usually fills a pointer passed by address. Release each owned result with its documented destructor. An initialiser fills caller storage, often an options structure. Initialise options before overriding individual fields. |
| `_fit`, `_score`, `_evaluate` | Fit parameters to observations, or score supplied inputs. Check the method description for the quantities held fixed. For example, the [two Markov fits](numerics.md#estimating-markov-matrices) use different observations. |
| Borrowed pointer | Keep its owner alive. Check the header for invalidation on edit, resize or the next evaluation. Copy values you need to retain. |
| Index or binding | Prepare a fixed input once, for example the correspondence between tips and rows of a matrix. Rebuild it when that correspondence changes. |
| Workspace | Allocate temporary arrays once and reuse them for later calls. Give each concurrent job its own workspace and random stream. Share read-only inputs where the header permits it. |
| `_batch` | Pass several independent jobs together. Set a thread limit in the [execution options](parallelism.md) to run jobs in parallel. The default is serial. Check the status of each job before using its result. |
| Tree and node IDs | Node identifiers (IDs) index arrays for one tree. Find tips by label or an explicit map when comparing trees. Check [rooting, degree and length policies](trees.md#logical-rootedness-and-downstream-migration) separately. |

If a previous example uses a different function name, consult the [migration table](developer.md#public-api-naming-and-migration).

## Reference material

- [Build and installation](build-systems.md) covers CMake, pkg-config, Autotools, OpenMP and optional compression libraries.
- [Source references and attribution](references.md) connects methods to their publications and records code provenance.
- [Development and migration](developer.md) covers linking, memory, Python bindings, API changes, the development roadmap and technical appendices on subset selection, tree algorithms, parallelism and vectorisation.
- [Historical validation and licence records](history.md) documents earlier numerical tests, [benchmarks](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks) and licence reviews.
