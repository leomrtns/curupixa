# core.h — numerical foundation
Numerical arrays, linear algebra, probabilities and explicit random streams. Include `<curupixa/core.h>` and link `curupixa::core`. [Read the actual public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h). These guides document API use and methods alongside the linked headers, which provide declarations and detailed argument contracts.

## Numerical foundation

Curupixa's portable foundation is `curupixa::core`, installed as `libcurupixa_core` and described by pkg-config `curupixa-core`. It contains no tree algorithms, Python interfaces, OS entropy calls or logging contexts. Itauba links this target for shared numerical kernels. Applications using both signal analysis and trees link Itauba and the required Curupixa tree component.

| Header | Use |
| --- | --- |
| [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | Array-based pivoted QR least squares and thin Jacobi SVD. |
| [svd.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) | Independently owned dense/sparse matrices and SVD results; uses the same SVD kernel. |
| [random_stream.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h) | Reproducible caller-owned xoshiro256++ or one-word SplitMix64 sampling. |
| [prob_distribution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/prob_distribution.h) | Distribution density/CDF/quantile functions, explicit-stream draws and alias tables. |
| [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | Covariance factors, Gaussian regression and conditional prediction. |
| [empirical_statistics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_statistics.h) | Generalised Pareto tail fitting/probabilities and normal-mixture empirical-Bayes effect shrinkage. |
| [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) | Recoverable status codes, descriptive strings and per-thread diagnostic callbacks. |
| [core.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/core.h) | Convenience umbrella for the above headers. |

The historical context interface remains in `global/global_variable.h` and `global/lowlevel.h`, with its existing logging, allocation and terminal-colour behaviour. It now belongs to `curupixa::runtime` (`curupixa-runtime` in pkg-config), which links the portable core. It is built with phylogenetics and retains its existing platform requirements. Itauba's numerical routines do not require a runtime context. This split changes build organisation, not error or logging policy: calling applications still decide how to handle every failure. The optional per-thread status callback in `status.h` can report errors without linking the runtime. To connect it to a runtime logger, see [recoverable errors and logging](phylogenetics.md#recoverable-errors-and-logging).

### Building only the foundation

The empirical-statistics functions use supplied numerical arrays and no external statistical runtime. `crpx_pareto_tail_fit` fits strict threshold excesses by probability-weighted moments; `crpx_pareto_tail_probability` returns both a tail probability and its logarithm. Negative shapes have a finite endpoint, so extrapolation can give a model probability zero. Neither extrapolation nor threshold selection is a distribution-free calibration guarantee. See Hosking and Wallis (1987), doi:[10.2307/1269343](https://doi.org/10.2307/1269343).

`crpx_normal_shrinkage` fits weights on a supplied centred-normal scale grid, including an atom at zero. It requires estimates and positive standard errors across features, and returns posterior means, standard deviations, local false-sign/discovery rates and convergence. The `null_weight` parameter is the Dirichlet count for the atom (1: unpenalised; 10: null-biased). It uses a normal observation likelihood and treats feature independence as a working assumption. It does not transform p-values into effects. All scratch state is per-call; memory is proportional to feature count plus grid size rather than their product. See Stephens (2017), doi:[10.1093/biostatistics/kxw041](https://doi.org/10.1093/biostatistics/kxw041). These portable primitives are used by Obuina and are available to other consumers without a tree dependency.

```sh
cmake -S . -B build/core -DCURUPIXA_BUILD_PHYLOGENETICS=OFF \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/your/prefix
cmake --build build/core --parallel
ctest --test-dir build/core --output-on-failure
cmake --install build/core
```

Use a fresh build directory when changing defaults. Gene/species methods default to the phylogenetics setting; inference defaults to the gene/species setting. Explicitly enabling either without its prerequisite is an error. Core-only builds need a C17 compiler and the platform maths library, with no external numerical dependency. The portable core also builds on Windows without the POSIX runtime. Autotools clients can use `./configure --disable-phylogenetics`.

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

### Shared implementations and numerical contracts

QR and SVD were consolidated from the independently written MIT Itauba implementations. Existing Curupixa `crpx_svd_decompose()` calls the array kernel; it still owns its result and honours requested retained rank. Gaussian regression shares Householder arithmetic while retaining its whitened triangular factor for coefficient covariance and REML, which a coefficient-only solve cannot supply. PCA and signal-specific methods remain in Itauba. No code was copied from GPL genefam-dist or the unlicensed Specimage implementation.

The array API reads finite observation-by-variable matrices and commits results only on success. QR rejects dependent columns rather than silently returning an arbitrary solution. SVD reports completed sweeps and maximum visited resolved column correlation. Its stopping thresholds are dimensionless; it deflates directions below four machine epsilons times the scaled input Frobenius norm. This avoids rank-deficient subnormal stalls while preserving uniformly tiny well-conditioned inputs. These dense backends target small/moderate matrices; their language alone does not establish a speed advantage over BLAS/LAPACK.

### Random streams and reproducibility

Existing xoshiro256++ stream initialisation, jumps and generated bits remain unchanged. Integer range reduction uses portable 32-bit limbs for the same multiply-high mapping, instead of requiring a compiler's 128-bit integer type. The original context generator catalogue remains in the runtime library.

The one-word SplitMix64 interface preserves Itauba's existing state layout and sampling sequence. Assign a seed directly to the caller-owned `uint64_t` word, then pass its address to `crpx_splitmix_uniform()`, `crpx_splitmix_normal()`, `crpx_splitmix_gamma()` or `crpx_splitmix_trunc_normal()`. Its normal sampler has no hidden cached second value. Gamma has unit scale; the truncated normal has support `[0,infinity)`. Rejection loops in these samplers have finite bounds; invalid parameters or exhausted attempts return NaN for the caller to handle. Distribution functions for the existing xoshiro family retain their historical algorithms and parameter conventions. In particular, gamma distribution APIs use a rate, whereas the one-word primitive uses unit scale.

Independent workers use separate mutable stream objects. Never share a stream concurrently without synchronisation. Random results are reproducible within a fixed implementation and floating-point environment; cross-platform bitwise equality of transcendental functions is not promised. Neither generator is cryptographic.

### Validation

The numerical suite checks analytic least squares, rank rejection without output mutation, tall/wide decomposition, tiny-scale inputs, null-direction deflation, iteration limits, a known SplitMix64 output and independently known distribution moments. Existing owned-SVD, Gaussian regression, probability and runtime suites exercise the consolidated kernels through their original APIs. Core-only installed C/C++ consumers and pkg-config checks establish that no tree or context library is required by the foundation.

## Probability kernels and provenance
Historical review: the [MIT transition record](history.md#mit-transition-and-incorporated-code) supersedes statements below about the current project licence and unresolved items.

The public `prob_distribution.h` interface retains its existing signatures: gamma takes shape and rate, normal takes mean and standard deviation, and `log_p` selects log probabilities or log probability inputs for quantiles. The R-derived numerical kernels have been replaced. The library uses standard C maths; it has no R, GSL, SciPy or C++ runtime dependency.

Log-gamma is portable to MSVC as well as Unix toolchains. It uses standard `tgamma` on `[1/2,32]`, recurrence for smaller positive arguments, and the Stirling expansion through inverse power 11 for larger arguments. Reflection handles negative non-integers, with the sine argument reduced before evaluation and a logarithmic near-pole form for subnormal distances. The sign is computed locally: no `lgamma_r` symbol or process-global `signgam` is required. The expansion is an original implementation of the mathematical formula in [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1), using Bernoulli-number ratios, not copied numerical source. Poles and non-finite values follow the documented `crpx_lgammafn` contract.
### Source provenance
| Files | Current source and method |
| --- | --- |
| `probability_special_internal.c`, `probability_coefficients_internal.h` | C17 adaptation of the inverse-normal rational approximation and Temme gamma expansion from SciPy/Xsf commit `31177fd9a458539cf05c04d215341245d0245e53`. The coefficient tables and adapted calculations are BSD-3-Clause; SciPy and Stephen L. Moshier notices are retained in `LICENSES/`. Gamma series, continued fractions, log-tail evaluation and bracketed inversion follow the mathematical definitions below. |
| `prob_distribution.c`, `probability_sampling.c` | Public compatibility functions and libm operations, with random-state consumers in a separate object so scalar-only static clients do not pull in RNG implementations. Previously added Curupixa alias sampling and gamma categories are retained. Normal sampling now uses the polar method; Poisson sampling uses product inversion below mean 10 and Hoermann PTRS above it. Gamma sampling retains the Marsaglia–Tsang method. |
| `probability_extra.c` | New closed-form exponential, Weibull and logistic calculations, plus chi-square wrappers over gamma. These implementations were written for Curupixa. |
| `index_arrangement.c` | Newly written lexicographic permutation/combination traversal and composition. Permutation validation uses a bit set for up to 64 elements and a membership array for larger inputs; combination validation is linear. The public types and function parameters remain available. |
| `quasi_random.c`, `quasi_sequence.c` | The context-based interface now calls the independently implemented checked sequence module. Prime bases are generated there. The historical GSL/Trolltech constants file, including its disabled copied block, has been removed. |

SciPy/Xsf's own BSD licence and its separately documented Cephes BSD grant are included in source distributions and installed notices. No third-party GPL implementation was imported for these replacements. New Curupixa code retains the project's current GPL notice; this work does not change the repository's overall licence. The replacements address the R/GSL/qrng items in the [earlier provenance audit](history.md#mit-relicensing-feasibility-audit). The [RNG/hash cleanup](phylogenetics.md#random-generators-and-hashes) addresses further entries; other provenance and source-distribution findings still need review before a permissive release; this is not a declaration that the whole repository is cleared.

The mathematical references are [DLMF gamma series and fractions](https://dlmf.nist.gov/8.25), [uniform asymptotics](https://dlmf.nist.gov/8.12), [normal error functions](https://dlmf.nist.gov/7.2), and [Marsaglia and Tsang (2000)](https://doi.org/10.1145/358407.358414). Hoermann's PTRS is described in *The transformed rejection method for generating Poisson random variables*, Insurance: Mathematics and Economics 12 (1993), 39–45. The methods' dates alone do not determine their numerical quality or speed.
### Numerical behaviour
Gamma CDFs use direct lower or upper calculations and a uniform expansion around the large-shape transition. Quantiles use a bracketed log-tail solver with safeguarded higher-order steps. Normal CDFs use libm erfc, with a log-tail expansion after ordinary probabilities underflow. The inverse normal accepts log probabilities directly, including values far below the range of ordinary probabilities. `crpx_pgamma_tail()` and `crpx_pnorm_tail()` expose direct upper tails so callers need not subtract from a rounded value of one.

New exponential functions take a rate. Weibull functions take shape and scale. Logistic functions take location and scale; chi-square functions take degrees of freedom. All follow the existing d/p/q naming and `log_p` conventions. Their log calculations retain small tails and avoid unnecessary overflow. New tests include extreme tails, independently calculated fixtures and defining distribution identities.

Sampling sequences and consumption of random draws change for normal, gamma and Poisson draws. Reproducibility holds for identical streams and calls within this implementation, with no promise of reproducing the old generator outputs. The legacy Halton constructor now rejects dimensions outside 1..2048, matching the checked backend rather than reusing prime bases to invent additional coordinates. Original Halton retains its reversed coordinate order. Index structures should still be constructed through their constructors; the quasi-random object now owns backend objects too.
### Validation and timing
All existing regression suites run against the new implementation. Optional `tests/check_probability_reference.py` compares 5,000 gamma log CDF points and 1,000 gamma quantiles against SciPy, and checks extreme normal log tails with mpmath. The checked shape range for that comparison is `1e-5..1e5`; the worst observed scaled log-CDF error was `1.15e-14`. Larger-shape regression fixtures were calculated separately from high-precision defining series, rather than treating a reference library as infallible. In particular, the lower gamma log probability at shape `1e9`, argument `999000000` is approximately `-504.70739622249588484486`.

Local comparisons against commit `16a1862` showed substantial gains for Poisson generation: 20,000 draws took approximately 0.0012 versus 0.0066 seconds at mean 1, 0.0048 versus 0.0128 at mean 10, 0.0036 versus 0.0361 at mean 1,000, and 0.0033 versus 0.2257 at mean one million. Normal/gamma CDF performance improved or remained comparable in the mixed scalar cases tried. Some inverse-normal and inverse-gamma cases were slower, often by roughly 20–40%; timing varied between runs. The documented inverse-function trade-off was accepted for this revision. No blanket claim that every replacement is faster is made. Accuracy, permissive source provenance and measured costs are recorded separately so further tuning can be assessed against the same contracts.
