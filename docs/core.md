# Core

[Capability map](README.md) · Include [`<curupixa/core.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) and link `curupixa::core`.

Choose Core for numerical work with ordinary arrays or owned matrices. For hash functions and the shared logger use [Runtime](runtime.md). Hash tables, quantiles and histograms are in [General phylogenetics](containers.md).

| Topic | Methods |
| --- | --- |
| [Numerics and statistics](numerics.md) | Least squares, SVD, Gaussian regression, tail estimation and empirical Bayes shrinkage |
| [Probability and random streams](probability.md) | Densities, tail probabilities, quantiles, simulation and reproducible parallel streams |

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

Core requires a C17 compiler and the platform maths library. It also builds on Windows. For Autotools use `./configure --disable-phylogenetics`.

Use a fresh build directory when changing defaults. The gene and species tree component inherits the phylogenetics setting. Inference inherits the gene and species tree setting. CMake rejects a component if you explicitly disable its prerequisite.

```cmake
find_package(curupixa CONFIG REQUIRED COMPONENTS core)
target_link_libraries(my_program PRIVATE curupixa::core)
```

### Validation

The numerical tests cover analytic least squares, rank rejection with unchanged output, tall and wide decompositions, tiny inputs, null directions, iteration limits, a known SplitMix64 output and distribution moments. Regression, probability, runtime and SVD tests exercise the same kernels through the object APIs. Installation tests link C and C++ clients against Core alone using CMake and pkg-config.
