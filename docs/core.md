# Core

[Capability map](README.md) · Include [`<curupixa/core.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) and link `curupixa::core`.

Core works with arrays, byte strings and numbered observations. Its routines use caller-owned data or explicit objects. For a shared logger or context-based generator see [Runtime](runtime.md).

## Numerical methods and data structures

| Topic | Methods |
| --- | --- |
| [Numerics and statistics](numerics.md) | Finite Markov chains, OLS, non-negative least squares, SVD, Gaussian regression, tail estimation and empirical Bayes shrinkage |
| [Probability and random streams](probability.md) | Densities, tail probabilities, quantiles, simulation and reproducible parallel streams |
| [Hash tables, containers and statistics](containers.md) | Byte hashes, integer mixers, string vectors, bit sets, HyperLogLog, MinHash, Count-Min, frequency tables, ranks, quantiles, minimisation and quasi-random points |

## Execution and files

| Topic | Methods |
| --- | --- |
| [Batches and threads](parallelism.md) | Repeated calculations, worker limits, reusable workspaces, error reporting and reproducible job IDs |
| [Files and byte strings](files.md) | Raw, gzip, bzip2, XZ and Zstandard streams, rolling hashes, suffix arrays and edit distance |

## Graphs and selection

| Topic | Methods |
| --- | --- |
| [Graphs, assignment and clustering](graphs.md) | Pairwise distances and completion, bipartite matching, longest increasing subsequences, shortest paths, spanning trees, dendrograms, neighbour joining, nearest neighbours, landmarks, affinity propagation, OPTICS, HDBSCAN*, k-means and k-medoids |
| [Choosing subsets](diversity.md) | Farthest-first, max-sum, robust k-centre, weighted coverage, facility location, projection extremes, simplex volume, log determinants and fixed-size determinantal sampling |

Use [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) for [status codes and error handling](README.md#api-conventions). `crpx_status_string()` describes a status and `crpx_status_set_handler()` registers a callback for the calling thread.

## Building Core

The installed library is `libcurupixa_core`. For pkg-config, use `curupixa-core`.

```sh
cmake -S . -B build/core -DCURUPIXA_BUILD_PHYLOGENETICS=OFF \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/your/prefix
cmake --build build/core --parallel
ctest --test-dir build/core --output-on-failure
cmake --install build/core
```

The default Core build requires a C17 compiler and the platform maths library. Enable [optional codecs](build-systems.md#optional-codecs) for compressed streams. It also builds on Windows. For Autotools use `./configure --disable-phylogenetics`.

Use a fresh build directory when changing defaults. The gene and species tree component inherits the phylogenetics setting. Inference inherits the gene and species tree setting. CMake rejects a component if you explicitly disable its prerequisite.

```cmake
find_package(curupixa CONFIG REQUIRED COMPONENTS core)
target_link_libraries(my_program PRIVATE curupixa::core)
```

### Validation

The Core tests check clustering against known merge distances and NNLS against the optimality conditions for free and bound coefficients. The numerical tests cover analytic least squares, rank rejection with unchanged output, tall and wide decompositions, tiny inputs, null directions, iteration limits, a known SplitMix64 output and distribution moments. Regression, probability, runtime and SVD tests exercise the same kernels through the object APIs. Installation tests link C and C++ clients against Core alone using CMake and pkg-config.
