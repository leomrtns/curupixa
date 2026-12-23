# Numerics, probability and statistics

[Capability map](README.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Choose core for numerical work with ordinary arrays or owned matrices. For hash functions and the shared logger use [runtime](runtime.md). Hash tables, quantiles and histograms are in [phylogenetics](containers.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Least squares and SVD](#linear-algebra) | [numerics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/numerics.h) | `crpx_lstsq()`, `crpx_svd_array()` |
| [Dense and sparse matrices](#linear-algebra) | [svd.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/svd.h) | `crpx_matrix_from_array()`, `crpx_sparse_matrix_new()`, `crpx_svd_decompose()` |
| [Gaussian regression and prediction](#covariance-and-regression) | [gaussian.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/gaussian.h) | `crpx_covariance_new()`, `crpx_gaussian_regression()`, `crpx_gaussian_predict()` |
| [Tails and effect shrinkage](#empirical-statistics) | [empirical_statistics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/empirical_statistics.h) | `crpx_pareto_tail_fit()`, `crpx_normal_shrinkage()` |
| [Random streams](#random-streams-and-reproducibility) | [random_stream.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h) | `crpx_rng_stream_init()`, `crpx_rng_stream_range()` |
| [Densities, tails, quantiles and draws](#probability-kernels-and-provenance) | [prob_distribution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/prob_distribution.h) | `crpx_pnorm_tail()`, `crpx_qgamma()`, `crpx_discrete_sampler_new()` |
| [Errors and diagnostics](README.md#api-conventions) | [status.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/status.h) | `crpx_status_string()`, `crpx_status_set_handler()` |

## Linear algebra

Use `crpx_lstsq()` for full-rank least squares. Pass a flat row-major array with one row per observation. This function fits an intercept and slope to three observations. The caller provides two doubles for the result.

```c
#include <curupixa/core.h>

crpx_status fit_line (double beta[2])
{
  const double design[] = {1, -1,  1, 0,  1, 1};
  const double response[] = {0, 0, 6};
  /* With columns (1, x) the fitted coefficients are (2, 3). */
  return crpx_lstsq (design, 3, 2, response, beta);
}
```

`crpx_svd_array()` computes a thin Jacobi decomposition in caller buffers. For an owned result use `crpx_matrix_from_array()`, `crpx_svd_decompose()` and `crpx_svd_reconstruct()`. The singular values, left vectors and transposed right vectors are borrowed from the result. Release it with `crpx_svd_free()` and the matrix with `crpx_matrix_free()`.

For element access use `crpx_matrix_get()` and `crpx_matrix_set()` or borrow the row-major buffer through `crpx_matrix_const_data()`. `crpx_matrix_transpose()` returns an owned matrix. `crpx_matrix_multiply_vector()` applies the matrix to a vector. Inspect the decomposition with `crpx_svd_singular_values()`, `crpx_svd_left_vectors()` and `crpx_svd_right_vectors_transposed()`.

Use `crpx_sparse_matrix_from_dense()` to compress a dense matrix. `crpx_sparse_matrix_offsets()` gives the column boundaries into `crpx_sparse_matrix_row_indices()` and `crpx_sparse_matrix_values()`. For sparse matrix-vector products use `crpx_sparse_matrix_multiply_vector()` on compressed columns. `crpx_svd_decompose_sparse()` materialises a dense matrix, so budget storage for every entry. Release the original with `crpx_sparse_matrix_free()`. For $m\ge n$, dense QR and each full one-sided Jacobi sweep cost $O(mn^2)$.

The array API reads finite observation-by-variable matrices and writes results on success. QR rejects dependent columns. SVD reports completed sweeps and the maximum correlation encountered between resolved columns. Its dimensionless stopping criterion deflates directions below four machine epsilons times the scaled input Frobenius norm. This avoids stalls on subnormal residuals while preserving uniformly tiny well-conditioned inputs. For large dense problems, benchmark these kernels against BLAS/LAPACK on representative matrices.

## Covariance and regression

Given a positive definite covariance $C$, `crpx_covariance_new()` computes its Cholesky factor in cubic time and quadratic space. Reuse the factor in `crpx_covariance_solve()` or fit $y\sim N(X\beta,\sigma^2 C)$ by whitening and Householder QR. Include the intercept as a design column. For $n>p>0$ observations and predictors, maximum likelihood uses $\mathrm{RSS}/n$ and restricted maximum likelihood uses $\mathrm{RSS}/(n-p)$.

```c
#include <curupixa/core.h>

crpx_status fit_gls (const crpx_covariance *factor, const double *x, const double *y,
                     crpx_regression_result **fit)
{
  crpx_regression_workspace *work = NULL;
  *fit = NULL;
  crpx_status status = crpx_regression_workspace_new (&work);
  /* Two columns in x, REML enabled. Reuse work inside a loop over responses. */
  if (status == CRPX_OK) status = crpx_gaussian_regression (factor, x, 2, y, true, work, fit);
  crpx_regression_workspace_free (work);  /* *fit owns its coefficients. */
  return status;
}
```

Read `fit->coefficients`, `fit->coefficient_covariance` and `fit->log_likelihood` before `crpx_regression_result_free(fit)`. A singular design returns `CRPX_ERROR_INVALID_ARGUMENT`. Zero residual variation gives a boundary fit. `crpx_gaussian_prediction_new()` prepares conditional prediction and `crpx_gaussian_predict()` evaluates it. For a binary response use `crpx_logistic_mixed_fit()`, an approximate penalised quasi-likelihood fit. Release independent results and factors with `crpx_gaussian_prediction_free()`, `crpx_logistic_result_free()` and `crpx_covariance_free()`. See [phylogenetic regression](traits.md#continuous-traits-and-regression) for constructing covariance from a tree.

## Empirical statistics

For a generalised Pareto tail, pass `crpx_pareto_tail_fit()` an explicit threshold and a minimum of at least 20 observations strictly above it. The fit uses probability-weighted moments and requires variation among the excesses. A fitted shape of one or more implies an infinite mean and is rejected. For a value at or above the threshold, `crpx_pareto_tail_probability()` returns the estimated upper-tail probability and its logarithm, including the fitted tail mass. A negative shape gives a finite endpoint. Above it the model assigns probability zero. Calibration depends on the threshold and tail model.

For empirical Bayes shrinkage, supply `crpx_normal_shrinkage()` with effect estimates and positive standard errors. The working likelihood treats features as independent normal observations. Start the centred-normal prior scale grid at zero for a point mass, then supply strictly increasing positive scales. The Dirichlet count `null_weight` for the point mass gives unpenalised fitting at 1 and favours the null at 10.

Expectation maximisation estimates mixture weights. Inspect `converged` even on success, as the last iterate is available at the iteration limit. The result owns posterior means, standard deviations, local false-sign rates and local false-discovery rates. Release it with `crpx_shrinkage_free()`. Scratch storage per call grows linearly with the sum of feature and grid counts.

- [Hosking and Wallis (1987)](https://doi.org/10.2307/1269343). Generalised Pareto fitting by probability-weighted moments.
- [Stephens (2017)](https://doi.org/10.1093/biostatistics/kxw041). Unimodal shrinkage and local false-sign rates.

## Random streams and reproducibility

Initialise a stream once per independent sequence. A stable job ID gives repeatable draws regardless of worker scheduling. A seed of zero is deterministic here. See [context seeds and jumps](runtime.md#generators-and-hashes) for the other seed convention and disjoint blocks.

```c
#include <curupixa/core.h>

crpx_status draw_category (crpx_rng_stream *stream, size_t *index)
{
  /* Initialise the caller's stream once with crpx_rng_stream_init (&rng, 123, 0). */
  const double weights[] = {1, 3, 6};
  crpx_discrete_sampler_t table = NULL;
  crpx_status status = crpx_discrete_sampler_new (weights, 3, &table);
  /* Keep the table for repeated draws. Index 2 has probability 0.6. */
  if (status == CRPX_OK) status = crpx_discrete_sampler_sample (table, stream, index);
  crpx_discrete_sampler_free (table);
  return status;
}
```

Walker alias sampling takes linear preparation and constant work per draw. `crpx_discrete_sampler_pdf()` retrieves a category probability. To draw directly from standard families, call `crpx_rng_norm()`, `crpx_rng_lnorm()`, `crpx_rng_gamma()` or `crpx_rng_pois()`.

Existing xoshiro256++ stream initialisation, jumps and generated bits remain unchanged. Integer range reduction uses portable 32-bit limbs for the same multiply-high mapping, instead of requiring a compiler's 128-bit integer type. The original context generator catalogue remains in the runtime library.

For a one-word SplitMix64 stream, assign a seed directly to the caller-owned `uint64_t` word, then pass its address to `crpx_splitmix_uniform()`, `crpx_splitmix_normal()`, `crpx_splitmix_gamma()` or `crpx_splitmix_trunc_normal()`. Its normal sampler has no hidden cached second value. Gamma has unit scale; the truncated normal has support `[0,infinity)`. Rejection loops in these samplers have finite bounds; invalid parameters or exhausted attempts return NaN for the caller to handle. Distribution functions for the existing xoshiro family retain their historical algorithms and parameter conventions. In particular, gamma distribution APIs use a rate, whereas the one-word primitive uses unit scale.

Independent workers use separate mutable stream objects. Never share a stream concurrently without synchronisation. Random results are reproducible within a fixed implementation and floating-point environment; cross-platform bitwise equality of transcendental functions is not promised. Neither generator is cryptographic.

## Probability kernels and provenance

| Distribution | Density or mass | Cumulative probability | Quantile |
| --- | --- | --- | --- |
| Normal | `crpx_dnorm()` | `crpx_pnorm()` | `crpx_qnorm()` |
| Lognormal | `crpx_dlnorm()` | `crpx_plnorm()` | `crpx_qlnorm()` |
| Gamma | `crpx_dgamma()` | `crpx_pgamma()` | `crpx_qgamma()` |
| Chi-square | `crpx_dchisq()` | `crpx_pchisq()` | `crpx_qchisq()` |
| Poisson | `crpx_dpois()` | `crpx_ppois()` | `crpx_qpois()` |
| Exponential | `crpx_dexp()` | `crpx_pexp()` | `crpx_qexp()` |
| Discrete truncated exponential | `crpx_dexp_dt()` | `crpx_pexp_dt()` | `crpx_qexp_dt()` |
| Weibull | `crpx_dweibull()` | `crpx_pweibull()` | `crpx_qweibull()` |
| Logistic | `crpx_dlogis()` | `crpx_plogis()` | `crpx_qlogis()` |

The prefixes `d`, `p` and `q` select density or mass, cumulative probability and quantile. For example, `crpx_pnorm_tail(3, 0, 1, true, true)` gives the log upper tail above three standard deviations. `crpx_qnorm(p, 0, 1, true)` takes a log probability as input. Use `crpx_logspace_add()` and `crpx_logspace_sub()` for sums and differences in log space.

| Suffix | Parameters |
| --- | --- |
| `norm`, `lnorm` | Mean and standard deviation on the normal or log scale |
| `gamma`, `chisq` | Shape and rate, or degrees of freedom. `crpx_discrete_gamma()` returns category means |
| `pois` | Mean count |
| `exp`, `exp_dt` | Positive rate $\lambda$. For `exp_dt` supply an integer maximum $m\ge0$ for mass proportional to $e^{-\lambda d}$ on $d=0,\ldots,m$ |
| `weibull`, `logis` | Shape and scale, or location and scale |

Log-gamma is portable to MSVC as well as Unix toolchains. It uses standard `tgamma` on `[1/2,32]`, recurrence for smaller positive arguments, and the Stirling expansion through inverse power 11 for larger arguments. Reflection handles negative non-integers, with the sine argument reduced before evaluation and a logarithmic near-pole form for subnormal distances. The sign is computed locally: no `lgamma_r` symbol or process-global `signgam` is required. The expansion is an original implementation of the mathematical formula in [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1), using Bernoulli-number ratios, not copied numerical source. Poles and non-finite values follow the documented `crpx_lgammafn` contract.

### Source provenance

| Files | Current source and method |
| --- | --- |
| `probability_special_internal.c`, `probability_coefficients_internal.h` | C17 adaptation of the inverse-normal rational approximation and Temme gamma expansion from SciPy/Xsf commit `31177fd9a458539cf05c04d215341245d0245e53`. The coefficient tables and adapted calculations are BSD-3-Clause; SciPy and Stephen L. Moshier notices are retained in `LICENSES/`. Gamma series, continued fractions, log-tail evaluation and bracketed inversion follow the mathematical definitions below. |
| `prob_distribution.c`, `probability_sampling.c` | Public compatibility functions and libm operations, with random-state consumers in a separate object so scalar-only static clients do not pull in RNG implementations. Previously added Curupixa alias sampling and gamma categories are retained. Normal sampling now uses the polar method; Poisson sampling uses product inversion below mean 10 and Hoermann PTRS above it. Gamma sampling retains the Marsaglia–Tsang method. |
| `probability_extra.c` | New closed-form exponential, Weibull and logistic calculations, plus chi-square wrappers over gamma. These implementations were written for Curupixa. |
| `index_arrangement.c` | Newly written lexicographic permutation/combination traversal and composition. Permutation validation uses a bit set for up to 64 elements and a membership array for larger inputs; combination validation is linear. The public types and function parameters remain available. |
| `quasi_random.c`, `quasi_sequence.c` | The context-based interface now calls the independently implemented checked sequence module. Prime bases are generated there. The historical GSL/Trolltech constants file, including its disabled copied block, has been removed. |

SciPy/Xsf and Cephes notices accompany the [MIT distribution](history.md#mit-transition-and-incorporated-code). The [source history](history.md#mit-relicensing-feasibility-audit) records the earlier R and GSL kernels.

- NIST DLMF. [Gamma series and fractions](https://dlmf.nist.gov/8.25), [uniform asymptotics](https://dlmf.nist.gov/8.12) and [normal error functions](https://dlmf.nist.gov/7.2).
- [Marsaglia and Tsang (2000)](https://doi.org/10.1145/358407.358414). Gamma random variates.
- Hörmann (1993), *The transformed rejection method for generating Poisson random variables*, Insurance: Mathematics and Economics 12, 39–45. Poisson PTRS sampling.

### Numerical behaviour

Gamma CDFs use direct lower or upper calculations and a uniform expansion around the large-shape transition. Quantiles use a bracketed log-tail solver with safeguarded higher-order steps. Normal CDFs use libm erfc, with a log-tail expansion after ordinary probabilities underflow. The inverse normal accepts log probabilities directly, including values far below the range of ordinary probabilities. `crpx_pgamma_tail()` and `crpx_pnorm_tail()` expose direct upper tails so callers need not subtract from a rounded value of one.

New exponential functions take a rate. Weibull functions take shape and scale. Logistic functions take location and scale; chi-square functions take degrees of freedom. All follow the existing d/p/q naming and `log_p` conventions. Their log calculations retain small tails and avoid unnecessary overflow. New tests include extreme tails, independently calculated fixtures and defining distribution identities.

Sampling sequences and consumption of random draws change for normal, gamma and Poisson draws. Reproducibility holds for identical streams and calls within this implementation, with no promise of reproducing the old generator outputs. The legacy Halton constructor now rejects dimensions outside 1..2048, matching the checked backend rather than reusing prime bases to invent additional coordinates. Original Halton retains its reversed coordinate order. Index structures should still be constructed through their constructors; the quasi-random object now owns backend objects too.

### Validation and timing

The optional script `tests/check_probability_reference.py` compares 5,000 gamma log CDF points and 1,000 gamma quantiles against SciPy, and checks extreme normal log tails with mpmath. The checked shape range for that comparison is `1e-5..1e5`; the worst observed scaled log-CDF error was `1.15e-14`. Larger-shape regression fixtures were calculated separately from high-precision defining series, rather than treating a reference library as infallible. In particular, the lower gamma log probability at shape `1e9`, argument `999000000` is approximately `-504.70739622249588484486`.

Local comparisons against commit `16a1862` showed substantial gains for Poisson generation: 20,000 draws took approximately 0.0012 versus 0.0066 seconds at mean 1, 0.0048 versus 0.0128 at mean 10, 0.0036 versus 0.0361 at mean 1,000, and 0.0033 versus 0.2257 at mean one million. Normal/gamma CDF performance improved or remained comparable in the mixed scalar cases tried. Some inverse-normal and inverse-gamma cases were slower, often by roughly 20–40%; timing varied between runs.

## Numerical foundation

The installed library is `libcurupixa_core` and its pkg-config name is `curupixa-core`. The Gaussian routines retain the whitened triangular factor for coefficient covariance and REML.

### Building only the foundation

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

### Validation

The numerical suite checks analytic least squares, rank rejection without output mutation, tall/wide decomposition, tiny-scale inputs, null-direction deflation, iteration limits, a known SplitMix64 output and independently known distribution moments. Existing owned-SVD, Gaussian regression, probability and runtime suites exercise the consolidated kernels through their original APIs. Core-only installed C/C++ consumers and pkg-config checks establish that no tree or context library is required by the foundation.
