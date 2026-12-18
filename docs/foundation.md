# Numerical foundation

Curupixa's portable foundation is `curupixa::core`, installed as
`libcurupixa_core` and described by pkg-config `curupixa-core`. It contains no
tree algorithms, Python interfaces, OS entropy calls or logging contexts.
Itauba links this target for shared numerical kernels. Applications using both
signal analysis and trees link Itauba and the required Curupixa tree component.

| Header | Use |
| --- | --- |
| `numerics.h` | Array-based pivoted QR least squares and thin Jacobi SVD. |
| `svd.h` | Independently owned dense/sparse matrices and SVD results; uses the same SVD kernel. |
| `random_stream.h` | Reproducible caller-owned xoshiro256++ or one-word SplitMix64 sampling. |
| `prob_distribution.h` | Distribution density/CDF/quantile functions, explicit-stream draws and alias tables. |
| `gaussian.h` | Covariance factors, Gaussian regression and conditional prediction. |
| `empirical_statistics.h` | Generalised Pareto tail fitting/probabilities and normal-mixture empirical-Bayes effect shrinkage. |
| `status.h` | Recoverable status codes, descriptive strings and per-thread diagnostic callbacks. |
| `core.h` | Convenience umbrella for the above headers. |

The historical context interface remains in `global/global_variable.h` and
`global/lowlevel.h`, with its existing logging, allocation and terminal-colour
behaviour. It now belongs to `curupixa::runtime` (`curupixa-runtime` in
pkg-config), which links the portable core. It is built with phylogenetics and
retains its existing platform requirements. Itauba's numerical routines do not
require a runtime context. This split changes build organisation, not error or
logging policy: calling applications still decide how to handle every failure.
The optional per-thread status callback in `status.h` can report errors without
linking the runtime. To connect it to a runtime logger, see
[recoverable errors and logging](runtime-and-hashing.md#recoverable-errors-and-logging).

## Building only the foundation

The empirical-statistics functions use supplied numerical arrays and no external statistical runtime. `crpx_pareto_tail_fit` fits strict threshold excesses by probability-weighted moments; `crpx_pareto_tail_probability` returns both a tail probability and its logarithm. Negative shapes have a finite endpoint, so extrapolation can give a model probability zero. Neither extrapolation nor threshold selection is a distribution-free calibration guarantee. See Hosking and Wallis (1987), doi:[10.2307/1269343](https://doi.org/10.2307/1269343).

`crpx_normal_shrinkage` fits weights on a supplied centred-normal scale grid, including an atom at zero. It requires estimates and positive standard errors across features, and returns posterior means, standard deviations, local false-sign/discovery rates and convergence. The `null_weight` parameter is the Dirichlet count for the atom (1: unpenalised; 10: null-biased). It uses a normal observation likelihood and treats feature independence as a working assumption. It does not transform p-values into effects. All scratch state is per-call; memory is proportional to feature count plus grid size rather than their product. See Stephens (2017), doi:[10.1093/biostatistics/kxw041](https://doi.org/10.1093/biostatistics/kxw041). These portable primitives are used by Obuina and are available to other consumers without a tree dependency.

```sh
cmake -S . -B build/core -DCURUPIXA_BUILD_PHYLOGENETICS=OFF \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/your/prefix
cmake --build build/core --parallel
ctest --test-dir build/core --output-on-failure
cmake --install build/core
```

Use a fresh build directory when changing defaults. Gene/species methods default
to the phylogenetics setting; inference defaults to the gene/species setting.
Explicitly enabling either without its prerequisite is an error. Core-only builds
need a C17 compiler and the platform maths library, with no external numerical
dependency. The portable core also builds on Windows without the POSIX runtime.
Autotools clients can use `./configure --disable-phylogenetics`.

```cmake
find_package(curupixa CONFIG REQUIRED COMPONENTS core)
target_link_libraries(my_program PRIVATE curupixa::core)
```

```c
#include <curupixa/numerics.h>

/* Three observations, intercept and slope, row-major; residual is orthogonal
   to both columns. No matrix descriptor or context is needed. */
double design[] = {1,-1, 1,0, 1,1}, response[] = {0,0,6}, beta[2];
crpx_status status = crpx_lstsq (design, 3, 2, response, beta);
/* On success beta is {2,3}. Caller owns all buffers. Inspect status on error. */
```

## Shared implementations and numerical contracts

QR and SVD were consolidated from the independently written MIT Itauba
implementations. Existing Curupixa `crpx_svd_decompose()` calls the array kernel;
it still owns its result and honours requested retained rank. Gaussian regression
shares Householder arithmetic while retaining its whitened triangular factor for
coefficient covariance and REML, which a coefficient-only solve cannot supply.
PCA and signal-specific methods remain in Itauba. No code was copied from GPL
genefam-dist or the unlicensed Specimage implementation.

The array API reads finite observation-by-variable matrices and commits results
only on success. QR rejects dependent columns rather than silently returning an
arbitrary solution. SVD reports completed sweeps and maximum visited resolved
column correlation. Its stopping thresholds are dimensionless; it deflates
directions below four machine epsilons times the scaled input Frobenius norm.
This avoids rank-deficient subnormal stalls while preserving uniformly tiny
well-conditioned inputs. These dense backends target small/moderate matrices;
their language alone does not establish a speed advantage over BLAS/LAPACK.

## Random streams and reproducibility

Existing xoshiro256++ stream initialisation, jumps and generated bits remain
unchanged. Integer range reduction uses portable 32-bit limbs for the same
multiply-high mapping, instead of requiring a compiler's 128-bit integer type.
The original context generator catalogue remains in the runtime library.

The one-word SplitMix64 interface preserves Itauba's existing state layout and
sampling sequence. Assign a seed directly to the caller-owned `uint64_t` word,
then pass its address to `crpx_splitmix_uniform()`, `crpx_splitmix_normal()`,
`crpx_splitmix_gamma()` or `crpx_splitmix_trunc_normal()`. Its normal sampler has
no hidden cached second value. Gamma has unit scale; the truncated normal has
support `[0,infinity)`. Rejection loops in these samplers have finite bounds;
invalid parameters or exhausted attempts return NaN for the caller to handle.
Distribution functions for the existing xoshiro family retain their historical
algorithms and parameter conventions. In particular, gamma distribution APIs
use a rate, whereas the one-word primitive uses unit scale.

Independent workers use separate mutable stream objects. Never share a stream
concurrently without synchronisation. Random results are reproducible within a
fixed implementation and floating-point environment; cross-platform bitwise
equality of transcendental functions is not promised. Neither generator is
cryptographic.

## Validation

The new numerical suite checks analytic least squares, rank rejection without
output mutation, tall/wide decomposition, tiny-scale inputs, null-direction
deflation, iteration limits, a known SplitMix64 output and independently known
distribution moments. Existing owned-SVD, Gaussian regression, probability and
runtime suites exercise the consolidated kernels through their original APIs.
Core-only installed C/C++ consumers and pkg-config checks establish that no tree
or context library is required by the foundation.
