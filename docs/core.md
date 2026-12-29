# Core

[Capability map](README.md) · Include [`<curupixa/core.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) and link `curupixa::core`.

Use Core for general calculations on arrays, byte strings and numbered observations. You can start with a single function call, for example to hash a string. For repeated calculations, many routines let you prepare an object once and reuse it. For reproducible simulation use a [Core stream](probability.md#random-streams-and-reproducibility) per job. See [Runtime](runtime.md) for shared logging and additional random number generators.

## Numerical methods and statistics

| Topic | Methods |
| --- | --- |
| [Numerics and statistics](numerics.md) | Estimation of transition probabilities and rates for finite Markov chains, ordinary and non-negative least squares, singular value decomposition, Gaussian regression, tail estimation and empirical Bayes shrinkage |
| [Generalised linear and mixed models](regression.md) | Logistic and count regression, Gamma responses, ridge and Firth penalties, random slopes, variance components and marginal likelihoods |
| [Outliers and distribution changes](outliers.md) | Robust scales, projections, empirical tails, Mahalanobis distance, principal components, density, isolation forests, conformal calibration, energy and kernel distances |
| [Probability and random streams](probability.md) | Densities, tail probabilities, quantiles, simulation and reproducible parallel streams |

## Vectors and ordered observations

| Topic | Methods |
| --- | --- |
| [Centroid clustering and vector quantisation](centroids.md) | Mini-batch k-means, e-means, spherical clustering, approximate balancing, individual transfers and online updates |
| [Dimensionality reduction](reduction.md) | Principal components, dense and sparse random projections, randomised singular value decomposition and landmark multidimensional scaling |
| [Signal transforms and cross-correlation](transforms.md) | Real and complex fast Fourier transforms, convolution, lag scores for vector series, cosine and Walsh–Hadamard transforms |
| [Affine alignment](affine.md) | BLOSUM, PAM, estimating and saving custom score tables, repeated vector comparisons, global, local and semi-global alignment, bands and traceback |

## Data structures, execution and files

| Topic | Methods |
| --- | --- |
| [Hash tables, containers and statistics](containers.md) | Byte hashes, integer mixers, string vectors, bit sets, HyperLogLog, MinHash, Count-Min, frequency tables, ranks, quantiles, minimisation and quasi-random points |
| [Batches and threads](parallelism.md) | Repeated calculations, worker limits, reusable workspaces, error reporting and reproducible draws for each job |
| [Files and byte strings](files.md) | Raw, gzip, bzip2, XZ and Zstandard streams, rolling hashes, local minimisers, suffix arrays and bounded or weighted edit distance |

## Graphs and selection

| Topic | Methods |
| --- | --- |
| [Graphs, assignment and clustering](graphs.md) | Pairwise distances and completion, bipartite matching, longest increasing subsequences, shortest paths, spanning trees, dendrograms, neighbour joining, nearest neighbours, outlier scores, classification, regression, landmarks, affinity propagation, OPTICS, HDBSCAN*, k-means and k-medoids |
| [Assessing partitions](partitions.md) | Silhouettes, Dunn, centroid scores, label agreement, matching, information measures and repeated partitions |
| [Choosing subsets](diversity.md) | Selecting observations by distance, coverage, extreme projections, simplex volume or log determinant, and sampling diverse subsets of a fixed size |

Use [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) for [status codes and error handling](README.md#api-conventions). `crpx_status_string()` describes a status and `crpx_status_set_handler()` registers a callback for the calling thread.

## Building Core

The installed library is `libcurupixa_core`. For pkg-config, use `curupixa-core`.

```sh
cmake -S . -B build/core -DCURUPIXA_BUILD_PHYLOGENETICS=OFF \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/your/prefix
cmake --build build/core --parallel
(cd build/core && ctest --output-on-failure)
cmake --install build/core
```

For the default Core build on Unix or Windows, use a C17 compiler and the platform maths library. Enable [optional codecs](build-systems.md#optional-codecs) for compressed streams. For Autotools use `./configure --disable-phylogenetics`.

Use a fresh build directory when changing defaults. The gene and species tree component inherits the phylogenetics setting. Inference inherits the gene and species tree setting. CMake rejects a component if you explicitly disable its prerequisite.

```cmake
find_package(curupixa CONFIG REQUIRED COMPONENTS core)
target_link_libraries(my_program PRIVATE curupixa::core)
```

### Validation

The Core tests check clustering against known merge distances. For non-negative least squares they check optimality conditions for coefficients at zero and above zero. Other tests cover known least-squares solutions, rejection of matrices of deficient rank with unchanged output, singular value decompositions of tall and wide matrices, tiny inputs, null directions, iteration limits, a known SplitMix64 output and distribution moments. Regression, probability and Runtime tests also exercise these calculations through the object interfaces. Installation tests link C and C++ clients against Core alone using CMake and pkg-config.
